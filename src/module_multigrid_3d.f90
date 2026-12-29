!===============================================================================
! Module      : module_multigrid_3d
! Description : Solveur et préconditionneur Multigrille Géométrique 3D (GMG
!               V-cycle) parallèle MPI-3 (mpi_f08) pour opérateurs elliptiques
!               7-points centrés (complément de Schur BT-SBP, Poisson, Laplacien).
!               - Semi-grossissement automatique par axe (puissances de 2 ou
!                 grilles anisotropes multi-processus)
!               - Lissage Red-Black Gauss-Seidel (RB-GS) à parité globale
!                 (i_g + j_g + k_g) mod 2 invariante par partition MPI
!               - Restriction conservative par volumes finis & prolongation
!                 constante par blocs avec mise à l'échelle exacte 3D
!               - Politique Zero-Allocation durant les cycles V
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_multigrid_3d
  use mpi_f08
  use module_precision,   only: dp, ip
  use module_mesh_3d,     only: mesh_3d_t
  use module_fields_3d,   only: halo_buffers_3d_t
  use module_mpi_comm_3d, only: exchange_halos_6faces_3d, global_sum, global_all_logical
  implicit none
  private

  public :: mg_level_3d_t, mg_3d_t
  public :: mg_init_3d, mg_update_operator_3d, mg_vcycle_3d, mg_destroy_3d

  !-----------------------------------------------------------------------------
  ! Niveau individuel de la hiérarchie multigrille 3D
  !-----------------------------------------------------------------------------
  type :: mg_level_3d_t
     type(mesh_3d_t)         :: mesh
     logical                 :: coarsen_x = .false.
     logical                 :: coarsen_y = .false.
     logical                 :: coarsen_z = .false.
     real(dp), allocatable   :: aW(:, :, :), aE(:, :, :)
     real(dp), allocatable   :: aS(:, :, :), aN(:, :, :)
     real(dp), allocatable   :: aB(:, :, :), aF(:, :, :)
     real(dp), allocatable   :: aP(:, :, :)
     real(dp), allocatable   :: x(:, :, :), b(:, :, :), r(:, :, :)
     type(halo_buffers_3d_t) :: halos
  end type mg_level_3d_t

  !-----------------------------------------------------------------------------
  ! Hiérarchie Multigrille Géométrique 3D (V-cycle)
  !-----------------------------------------------------------------------------
  type :: mg_3d_t
     integer(ip) :: n_levels      = 0_ip
     integer(ip) :: nu_pre        = 2_ip
     integer(ip) :: nu_post       = 2_ip
     integer(ip) :: coarse_sweeps = 16_ip
     real(dp)    :: omega         = 1.0_dp
     logical     :: zero_mean     = .false.
     logical     :: is_init       = .false.
     type(mg_level_3d_t), allocatable :: lvl(:)
  end type mg_3d_t

contains

  subroutine alloc_level_arrays(lv)
    type(mg_level_3d_t), intent(inout) :: lv
    integer(ip) :: nx, ny, nz

    nx = lv%mesh%nx_local; ny = lv%mesh%ny_local; nz = lv%mesh%nz_local

    allocate(lv%aW(nx, ny, nz), source=0.0_dp)
    allocate(lv%aE(nx, ny, nz), source=0.0_dp)
    allocate(lv%aS(nx, ny, nz), source=0.0_dp)
    allocate(lv%aN(nx, ny, nz), source=0.0_dp)
    allocate(lv%aB(nx, ny, nz), source=0.0_dp)
    allocate(lv%aF(nx, ny, nz), source=0.0_dp)
    allocate(lv%aP(nx, ny, nz), source=1.0_dp)

    allocate(lv%x(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(lv%b(nx, ny, nz),             source=0.0_dp)
    allocate(lv%r(nx, ny, nz),             source=0.0_dp)

    allocate(lv%halos%send_w(0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(lv%halos%recv_w(0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(lv%halos%send_e(0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(lv%halos%recv_e(0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(lv%halos%send_s(0:nx+1, 0:nz+1), source=0.0_dp)
    allocate(lv%halos%recv_s(0:nx+1, 0:nz+1), source=0.0_dp)
    allocate(lv%halos%send_n(0:nx+1, 0:nz+1), source=0.0_dp)
    allocate(lv%halos%recv_n(0:nx+1, 0:nz+1), source=0.0_dp)
    allocate(lv%halos%send_b(0:nx+1, 0:ny+1), source=0.0_dp)
    allocate(lv%halos%recv_b(0:nx+1, 0:ny+1), source=0.0_dp)
    allocate(lv%halos%send_f(0:nx+1, 0:ny+1), source=0.0_dp)
    allocate(lv%halos%recv_f(0:nx+1, 0:ny+1), source=0.0_dp)
  end subroutine alloc_level_arrays

  !=============================================================================
  ! Routine : mg_init_3d
  ! Rôle    : Construit la hiérarchie de niveaux (avec semi-grossissement MPI)
  !           et pré-alloue tous les tableaux et tampons de communication.
  !=============================================================================
  subroutine mg_init_3d(mg, fine_mesh, max_levels, nu_pre, nu_post, coarse_sweeps, omega, zero_mean)
    type(mg_3d_t),   intent(inout) :: mg
    type(mesh_3d_t), intent(in)    :: fine_mesh
    integer(ip),     intent(in)    :: max_levels, nu_pre, nu_post, coarse_sweeps
    real(dp),        intent(in)    :: omega
    logical,         intent(in)    :: zero_mean

    integer(ip) :: l, n_max, nx_l, ny_l, nz_l, nx_g, ny_g, nz_g
    logical     :: cx, cy, cz
    type(mesh_3d_t), allocatable :: meshes(:)
    logical,         allocatable :: c_flags(:, :)

    call mg_destroy_3d(mg)

    n_max = max(1_ip, max_levels)
    allocate(meshes(n_max), c_flags(3, n_max))
    c_flags = .false.

    meshes(1) = fine_mesh
    mg%n_levels = 1_ip

    do l = 1_ip, n_max - 1_ip
       nx_l = meshes(l)%nx_local
       ny_l = meshes(l)%ny_local
       nz_l = meshes(l)%nz_local

       cx = global_all_logical(nx_l >= 2_ip .and. mod(nx_l, 2_ip) == 0_ip, fine_mesh%comm)
       cy = global_all_logical(ny_l >= 2_ip .and. mod(ny_l, 2_ip) == 0_ip, fine_mesh%comm)
       cz = global_all_logical(nz_l >= 2_ip .and. mod(nz_l, 2_ip) == 0_ip, fine_mesh%comm)

       if (.not. (cx .or. cy .or. cz)) exit

       c_flags(1, l) = cx
       c_flags(2, l) = cy
       c_flags(3, l) = cz

       meshes(l+1) = meshes(l)
       if (cx) then
          nx_g = meshes(l)%nx_global / 2_ip
          meshes(l+1)%nx_global      = nx_g
          meshes(l+1)%nx_local       = nx_l / 2_ip
          meshes(l+1)%i_start_global = (meshes(l)%i_start_global - 1_ip) / 2_ip + 1_ip
          meshes(l+1)%dx             = 2.0_dp * meshes(l)%dx
       end if
       if (cy) then
          ny_g = meshes(l)%ny_global / 2_ip
          meshes(l+1)%ny_global      = ny_g
          meshes(l+1)%ny_local       = ny_l / 2_ip
          meshes(l+1)%j_start_global = (meshes(l)%j_start_global - 1_ip) / 2_ip + 1_ip
          meshes(l+1)%dy             = 2.0_dp * meshes(l)%dy
       end if
       if (cz) then
          nz_g = meshes(l)%nz_global / 2_ip
          meshes(l+1)%nz_global      = nz_g
          meshes(l+1)%nz_local       = nz_l / 2_ip
          meshes(l+1)%k_start_global = (meshes(l)%k_start_global - 1_ip) / 2_ip + 1_ip
          meshes(l+1)%dz             = 2.0_dp * meshes(l)%dz
       end if

       mg%n_levels = l + 1_ip
       if (meshes(l+1)%nx_global <= 2_ip .and. meshes(l+1)%ny_global <= 2_ip .and. &
           meshes(l+1)%nz_global <= 2_ip) exit
    end do

    allocate(mg%lvl(mg%n_levels))
    do l = 1_ip, mg%n_levels
       mg%lvl(l)%mesh      = meshes(l)
       mg%lvl(l)%coarsen_x = c_flags(1, l)
       mg%lvl(l)%coarsen_y = c_flags(2, l)
       mg%lvl(l)%coarsen_z = c_flags(3, l)
       call alloc_level_arrays(mg%lvl(l))
    end do

    mg%nu_pre        = max(1_ip, nu_pre)
    mg%nu_post       = max(1_ip, nu_post)
    mg%coarse_sweeps = max(4_ip, coarse_sweeps)
    mg%omega         = omega
    mg%zero_mean     = zero_mean
    mg%is_init       = .true.
  end subroutine mg_init_3d

  !=============================================================================
  ! Routine : mg_update_operator_3d
  ! Rôle    : Copie le stencil fin 7-points et construit par agglomération
  !           volumes finis (avec mise à l'échelle 1/2 par axe grossi) tous
  !           les opérateurs grossiers de la hiérarchie.
  !=============================================================================
  subroutine mg_update_operator_3d(mg, aW, aE, aS, aN, aB, aF, aP)
    type(mg_3d_t), intent(inout) :: mg
    real(dp),      intent(in)    :: aW(:, :, :), aE(:, :, :)
    real(dp),      intent(in)    :: aS(:, :, :), aN(:, :, :)
    real(dp),      intent(in)    :: aB(:, :, :), aF(:, :, :)
    real(dp),      intent(in)    :: aP(:, :, :)

    integer(ip) :: l, ic, jc, kc, nx_c, ny_c, nz_c
    integer(ip) :: i0, i1, j0, j1, k0, k1, i, j, k
    real(dp)    :: sx, sy, sz, sum_w, sum_e, sum_s, sum_n, sum_b, sum_f, sum_m, m_f, s_m

    if (.not. mg%is_init) return

    mg%lvl(1)%aW = aW; mg%lvl(1)%aE = aE
    mg%lvl(1)%aS = aS; mg%lvl(1)%aN = aN
    mg%lvl(1)%aB = aB; mg%lvl(1)%aF = aF
    mg%lvl(1)%aP = aP

    do l = 1_ip, mg%n_levels - 1_ip
       nx_c = mg%lvl(l+1)%mesh%nx_local
       ny_c = mg%lvl(l+1)%mesh%ny_local
       nz_c = mg%lvl(l+1)%mesh%nz_local

       sx = merge(0.5_dp, 1.0_dp, mg%lvl(l)%coarsen_x)
       sy = merge(0.5_dp, 1.0_dp, mg%lvl(l)%coarsen_y)
       sz = merge(0.5_dp, 1.0_dp, mg%lvl(l)%coarsen_z)
       ! Facteur modéré pour l'excès diagonal (termes Dirichlet / masse)
       s_m = 0.5_dp * (sx + sy + sz) / 1.5_dp

       do kc = 1_ip, nz_c
          k0 = merge(2_ip * kc - 1_ip, kc, mg%lvl(l)%coarsen_z)
          k1 = merge(2_ip * kc,        kc, mg%lvl(l)%coarsen_z)
          do jc = 1_ip, ny_c
             j0 = merge(2_ip * jc - 1_ip, jc, mg%lvl(l)%coarsen_y)
             j1 = merge(2_ip * jc,        jc, mg%lvl(l)%coarsen_y)
             do ic = 1_ip, nx_c
                i0 = merge(2_ip * ic - 1_ip, ic, mg%lvl(l)%coarsen_x)
                i1 = merge(2_ip * ic,        ic, mg%lvl(l)%coarsen_x)

                sum_w = 0.0_dp; sum_e = 0.0_dp
                do k = k0, k1
                   do j = j0, j1
                      sum_w = sum_w + mg%lvl(l)%aW(i0, j, k)
                      sum_e = sum_e + mg%lvl(l)%aE(i1, j, k)
                   end do
                end do

                sum_s = 0.0_dp; sum_n = 0.0_dp
                do k = k0, k1
                   do i = i0, i1
                      sum_s = sum_s + mg%lvl(l)%aS(i, j0, k)
                      sum_n = sum_n + mg%lvl(l)%aN(i, j1, k)
                   end do
                end do

                sum_b = 0.0_dp; sum_f = 0.0_dp
                do j = j0, j1
                   do i = i0, i1
                      sum_b = sum_b + mg%lvl(l)%aB(i, j, k0)
                      sum_f = sum_f + mg%lvl(l)%aF(i, j, k1)
                   end do
                end do

                sum_m = 0.0_dp
                do k = k0, k1
                   do j = j0, j1
                      do i = i0, i1
                         m_f = mg%lvl(l)%aP(i, j, k) - ( &
                               mg%lvl(l)%aW(i, j, k) + mg%lvl(l)%aE(i, j, k) + &
                               mg%lvl(l)%aS(i, j, k) + mg%lvl(l)%aN(i, j, k) + &
                               mg%lvl(l)%aB(i, j, k) + mg%lvl(l)%aF(i, j, k))
                         sum_m = sum_m + max(0.0_dp, m_f)
                      end do
                   end do
                end do

                mg%lvl(l+1)%aW(ic, jc, kc) = sx * sum_w
                mg%lvl(l+1)%aE(ic, jc, kc) = sx * sum_e
                mg%lvl(l+1)%aS(ic, jc, kc) = sy * sum_s
                mg%lvl(l+1)%aN(ic, jc, kc) = sy * sum_n
                mg%lvl(l+1)%aB(ic, jc, kc) = sz * sum_b
                mg%lvl(l+1)%aF(ic, jc, kc) = sz * sum_f
                mg%lvl(l+1)%aP(ic, jc, kc) = mg%lvl(l+1)%aW(ic, jc, kc) + mg%lvl(l+1)%aE(ic, jc, kc) + &
                                             mg%lvl(l+1)%aS(ic, jc, kc) + mg%lvl(l+1)%aN(ic, jc, kc) + &
                                             mg%lvl(l+1)%aB(ic, jc, kc) + mg%lvl(l+1)%aF(ic, jc, kc) + &
                                             s_m * sum_m
                if (mg%lvl(l+1)%aP(ic, jc, kc) <= 1.0e-30_dp) mg%lvl(l+1)%aP(ic, jc, kc) = 1.0_dp
             end do
          end do
       end do
    end do
  end subroutine mg_update_operator_3d

  !-----------------------------------------------------------------------------
  ! Lisseur Red-Black Gauss-Seidel (RB-GS) 3D à parité globale invariante MPI
  !-----------------------------------------------------------------------------
  subroutine rb_gs_smooth_3d(lv, n_sweeps, omega, skip_first_sync)
    type(mg_level_3d_t), intent(inout) :: lv
    integer(ip),         intent(in)    :: n_sweeps
    real(dp),            intent(in)    :: omega
    logical,             intent(in), optional :: skip_first_sync

    integer(ip) :: sweep, color, i, j, k, nx, ny, nz, ig0, jg0, kg0, i_start
    real(dp)    :: rhs_eff, x_new, om1
    logical     :: skip0

    nx  = lv%mesh%nx_local; ny = lv%mesh%ny_local; nz = lv%mesh%nz_local
    ig0 = lv%mesh%i_start_global - 1_ip
    jg0 = lv%mesh%j_start_global - 1_ip
    kg0 = lv%mesh%k_start_global - 1_ip
    om1 = 1.0_dp - omega
    skip0 = .false.; if (present(skip_first_sync)) skip0 = skip_first_sync

    do sweep = 1_ip, n_sweeps
       do color = 0_ip, 1_ip
          if (.not. (skip0 .and. sweep == 1_ip .and. color == 0_ip)) then
             call exchange_halos_6faces_3d(lv%x, lv%mesh, lv%halos)
          end if
          do k = 1_ip, nz
             do j = 1_ip, ny
                i_start = 1_ip + mod(color + ig0 + jg0 + kg0 + j + k + 1_ip, 2_ip)
                do i = i_start, nx, 2_ip
                   rhs_eff = lv%b(i, j, k) &
                           + lv%aW(i, j, k) * lv%x(i-1, j, k) + lv%aE(i, j, k) * lv%x(i+1, j, k) &
                           + lv%aS(i, j, k) * lv%x(i, j-1, k) + lv%aN(i, j, k) * lv%x(i, j+1, k) &
                           + lv%aB(i, j, k) * lv%x(i, j, k-1) + lv%aF(i, j, k) * lv%x(i, j, k+1)
                   x_new = rhs_eff / lv%aP(i, j, k)
                   lv%x(i, j, k) = om1 * lv%x(i, j, k) + omega * x_new
                end do
             end do
          end do
       end do
    end do
  end subroutine rb_gs_smooth_3d

  !-----------------------------------------------------------------------------
  ! Calcul du résidu r = b - A x et restriction conservative sur niveau l+1
  !-----------------------------------------------------------------------------
  subroutine compute_residual_and_restrict(fine, coarse)
    type(mg_level_3d_t), intent(inout) :: fine, coarse
    integer(ip) :: i, j, k, nx, ny, nz, ic, jc, kc, nx_c, ny_c, nz_c
    integer(ip) :: i0, i1, j0, j1, k0, k1
    real(dp)    :: ax, s

    nx = fine%mesh%nx_local; ny = fine%mesh%ny_local; nz = fine%mesh%nz_local
    call exchange_halos_6faces_3d(fine%x, fine%mesh, fine%halos)

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             ax = fine%aP(i, j, k) * fine%x(i, j, k) &
                - fine%aW(i, j, k) * fine%x(i-1, j, k) - fine%aE(i, j, k) * fine%x(i+1, j, k) &
                - fine%aS(i, j, k) * fine%x(i, j-1, k) - fine%aN(i, j, k) * fine%x(i, j+1, k) &
                - fine%aB(i, j, k) * fine%x(i, j, k-1) - fine%aF(i, j, k) * fine%x(i, j, k+1)
             fine%r(i, j, k) = fine%b(i, j, k) - ax
          end do
       end do
    end do

    nx_c = coarse%mesh%nx_local; ny_c = coarse%mesh%ny_local; nz_c = coarse%mesh%nz_local
    do kc = 1_ip, nz_c
       k0 = merge(2_ip * kc - 1_ip, kc, fine%coarsen_z)
       k1 = merge(2_ip * kc,        kc, fine%coarsen_z)
       do jc = 1_ip, ny_c
          j0 = merge(2_ip * jc - 1_ip, jc, fine%coarsen_y)
          j1 = merge(2_ip * jc,        jc, fine%coarsen_y)
          do ic = 1_ip, nx_c
             i0 = merge(2_ip * ic - 1_ip, ic, fine%coarsen_x)
             i1 = merge(2_ip * ic,        ic, fine%coarsen_x)
             s = 0.0_dp
             do k = k0, k1
                do j = j0, j1
                   do i = i0, i1
                      s = s + fine%r(i, j, k)
                   end do
                end do
             end do
             coarse%b(ic, jc, kc) = s
          end do
       end do
    end do
  end subroutine compute_residual_and_restrict

  !-----------------------------------------------------------------------------
  ! Prolongation par blocs (x_fine <- x_fine + P x_coarse)
  !-----------------------------------------------------------------------------
  subroutine prolongate_and_add(coarse, fine)
    type(mg_level_3d_t), intent(in)    :: coarse
    type(mg_level_3d_t), intent(inout) :: fine
    integer(ip) :: ic, jc, kc, nx_c, ny_c, nz_c, i0, i1, j0, j1, k0, k1, i, j, k
    real(dp)    :: val

    nx_c = coarse%mesh%nx_local; ny_c = coarse%mesh%ny_local; nz_c = coarse%mesh%nz_local
    do kc = 1_ip, nz_c
       k0 = merge(2_ip * kc - 1_ip, kc, fine%coarsen_z)
       k1 = merge(2_ip * kc,        kc, fine%coarsen_z)
       do jc = 1_ip, ny_c
          j0 = merge(2_ip * jc - 1_ip, jc, fine%coarsen_y)
          j1 = merge(2_ip * jc,        jc, fine%coarsen_y)
          do ic = 1_ip, nx_c
             i0 = merge(2_ip * ic - 1_ip, ic, fine%coarsen_x)
             i1 = merge(2_ip * ic,        ic, fine%coarsen_x)
             val = coarse%x(ic, jc, kc)
             do k = k0, k1
                do j = j0, j1
                   do i = i0, i1
                      fine%x(i, j, k) = fine%x(i, j, k) + val
                   end do
                end do
             end do
          end do
       end do
    end do
  end subroutine prolongate_and_add

  !-----------------------------------------------------------------------------
  ! Descente / Remontée récursive V-cycle sur le niveau l
  !-----------------------------------------------------------------------------
  recursive subroutine vcycle_recursive(mg, l, is_zero)
    type(mg_3d_t), intent(inout) :: mg
    integer(ip),   intent(in)    :: l
    logical,       intent(in)    :: is_zero

    integer(ip) :: nx, ny, nz
    real(dp)    :: s_loc, mean_x, n_glob

    if (l == mg%n_levels) then
       call rb_gs_smooth_3d(mg%lvl(l), mg%coarse_sweeps, mg%omega, skip_first_sync=is_zero)
       if (mg%zero_mean) then
          nx = mg%lvl(l)%mesh%nx_local; ny = mg%lvl(l)%mesh%ny_local; nz = mg%lvl(l)%mesh%nz_local
          s_loc  = sum(mg%lvl(l)%x(1:nx, 1:ny, 1:nz))
          n_glob = real(mg%lvl(l)%mesh%nx_global, dp) * real(mg%lvl(l)%mesh%ny_global, dp) * &
                   real(mg%lvl(l)%mesh%nz_global, dp)
          mean_x = global_sum(s_loc, mg%lvl(l)%mesh%comm) / max(1.0_dp, n_glob)
          mg%lvl(l)%x(1:nx, 1:ny, 1:nz) = mg%lvl(l)%x(1:nx, 1:ny, 1:nz) - mean_x
       end if
       return
    end if

    ! Pré-lissage
    call rb_gs_smooth_3d(mg%lvl(l), mg%nu_pre, mg%omega, skip_first_sync=is_zero)

    ! Résidu & restriction vers l+1
    call compute_residual_and_restrict(mg%lvl(l), mg%lvl(l+1))

    ! Initialisation nulle de la correction grossière & appel récursif
    mg%lvl(l+1)%x = 0.0_dp
    call vcycle_recursive(mg, l + 1_ip, .true.)

    ! Prolongation & correction
    call prolongate_and_add(mg%lvl(l+1), mg%lvl(l))

    ! Post-lissage
    call rb_gs_smooth_3d(mg%lvl(l), mg%nu_post, mg%omega, skip_first_sync=.false.)
  end subroutine vcycle_recursive

  !=============================================================================
  ! Routine : mg_vcycle_3d
  ! Rôle    : Applique n_cycles V-cycles 3D sur b_in -> x_out (x_out = 0 initial
  !           si zero_init = .true., idéal en préconditionneur Krylov).
  !=============================================================================
  subroutine mg_vcycle_3d(mg, b_in, x_out, n_cycles, zero_init)
    type(mg_3d_t), intent(inout) :: mg
    real(dp),      intent(in)    :: b_in(:, :, :)
    real(dp),      intent(inout) :: x_out(0:, 0:, 0:)
    integer(ip),   intent(in), optional :: n_cycles
    logical,       intent(in), optional :: zero_init

    integer(ip) :: cyc, n_cyc, nx, ny, nz
    logical     :: do_zero
    real(dp)    :: s_loc, mean_x, n_glob

    if (.not. mg%is_init) return

    n_cyc   = 1_ip;   if (present(n_cycles))  n_cyc   = max(1_ip, n_cycles)
    do_zero = .true.; if (present(zero_init)) do_zero = zero_init

    nx = mg%lvl(1)%mesh%nx_local; ny = mg%lvl(1)%mesh%ny_local; nz = mg%lvl(1)%mesh%nz_local
    mg%lvl(1)%b(1:nx, 1:ny, 1:nz) = b_in(1:nx, 1:ny, 1:nz)
    if (do_zero) then
       mg%lvl(1)%x = 0.0_dp
    else
       mg%lvl(1)%x(1:nx, 1:ny, 1:nz) = x_out(1:nx, 1:ny, 1:nz)
    end if

    do cyc = 1_ip, n_cyc
       call vcycle_recursive(mg, 1_ip, do_zero .and. (cyc == 1_ip))
    end do

    if (mg%zero_mean) then
       s_loc  = sum(mg%lvl(1)%x(1:nx, 1:ny, 1:nz))
       n_glob = real(mg%lvl(1)%mesh%nx_global, dp) * real(mg%lvl(1)%mesh%ny_global, dp) * &
                real(mg%lvl(1)%mesh%nz_global, dp)
       mean_x = global_sum(s_loc, mg%lvl(1)%mesh%comm) / max(1.0_dp, n_glob)
       mg%lvl(1)%x(1:nx, 1:ny, 1:nz) = mg%lvl(1)%x(1:nx, 1:ny, 1:nz) - mean_x
    end if

    call exchange_halos_6faces_3d(mg%lvl(1)%x, mg%lvl(1)%mesh, mg%lvl(1)%halos)
    x_out(0:nx+1, 0:ny+1, 0:nz+1) = mg%lvl(1)%x(0:nx+1, 0:ny+1, 0:nz+1)
  end subroutine mg_vcycle_3d

  !=============================================================================
  ! Routine : mg_destroy_3d
  !=============================================================================
  subroutine mg_destroy_3d(mg)
    type(mg_3d_t), intent(inout) :: mg
    if (allocated(mg%lvl)) deallocate(mg%lvl)
    mg%n_levels = 0_ip
    mg%is_init  = .false.
  end subroutine mg_destroy_3d

end module module_multigrid_3d
