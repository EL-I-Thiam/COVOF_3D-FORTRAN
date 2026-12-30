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

  public :: mg_level_3d_t, mg_coarse_agglom_t, mg_3d_t
  public :: mg_init_3d, mg_update_operator_3d, mg_vcycle_3d, mg_destroy_3d

  integer(ip), parameter :: COARSE_AGGLOM_MAX_CELLS = 512_ip

  !-----------------------------------------------------------------------------
  ! Agglomération MPI du niveau grossier sur le rang 0 (Zero-Allocation)
  ! Élimine 2*coarse_sweeps barrières halos MPI par V-cycle sur grilles grossières
  !-----------------------------------------------------------------------------
  type :: mg_coarse_agglom_t
     logical     :: active = .false.
     integer(ip) :: n_loc  = 0_ip
     integer(ip) :: nxg = 0_ip, nyg = 0_ip, nzg = 0_ip
     integer(ip), allocatable :: meta(:, :)
     integer(ip), allocatable :: counts(:), displs(:)
     integer(ip), allocatable :: op_counts(:), op_displs(:)
     real(dp),    allocatable :: send_buf(:), recv_buf(:)
     real(dp),    allocatable :: send_op(:),  recv_op(:)
     real(dp),    allocatable :: g_aW(:, :, :), g_aE(:, :, :)
     real(dp),    allocatable :: g_aS(:, :, :), g_aN(:, :, :)
     real(dp),    allocatable :: g_aB(:, :, :), g_aF(:, :, :)
     real(dp),    allocatable :: g_aP(:, :, :)
     real(dp),    allocatable :: g_b(:, :, :),  g_x(:, :, :)
  end type mg_coarse_agglom_t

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
     type(mg_coarse_agglom_t)         :: agglom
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

    call init_coarse_agglom(mg%agglom, mg%lvl(mg%n_levels)%mesh)
  end subroutine mg_init_3d

  !-----------------------------------------------------------------------------
  ! Initialisation de l'agglomération du niveau grossier sur le rang 0
  !-----------------------------------------------------------------------------
  subroutine init_coarse_agglom(ag, cmesh)
    type(mg_coarse_agglom_t), intent(inout) :: ag
    type(mesh_3d_t),          intent(in)    :: cmesh

    integer(ip) :: n_glob, n_procs, r, ierr, disp, cnt
    integer(ip) :: meta_loc(6)
    integer(ip), allocatable :: meta_tmp(:)

    ag%active = .false.
    n_procs = cmesh%size
    n_glob  = cmesh%nx_global * cmesh%ny_global * cmesh%nz_global
    if (n_procs <= 1_ip .or. n_glob > COARSE_AGGLOM_MAX_CELLS .or. n_glob <= 0_ip) return

    ag%active = .true.
    ag%nxg    = cmesh%nx_global
    ag%nyg    = cmesh%ny_global
    ag%nzg    = cmesh%nz_global
    ag%n_loc  = cmesh%nx_local * cmesh%ny_local * cmesh%nz_local

    allocate(ag%send_buf(max(1_ip, ag%n_loc)), source=0.0_dp)
    allocate(ag%send_op(max(1_ip, 7_ip * ag%n_loc)), source=0.0_dp)

    meta_loc = [cmesh%nx_local, cmesh%ny_local, cmesh%nz_local, &
                cmesh%i_start_global, cmesh%j_start_global, cmesh%k_start_global]

    if (cmesh%rank == 0_ip) then
       allocate(meta_tmp(6_ip * n_procs), source=0_ip)
       allocate(ag%meta(6, 0:n_procs-1), source=0_ip)
       allocate(ag%counts(0:n_procs-1), ag%displs(0:n_procs-1), source=0_ip)
       allocate(ag%op_counts(0:n_procs-1), ag%op_displs(0:n_procs-1), source=0_ip)
    else
       allocate(meta_tmp(1), source=0_ip)
       allocate(ag%counts(1), ag%displs(1), ag%op_counts(1), ag%op_displs(1), source=0_ip)
    end if

    call MPI_Gather(meta_loc, 6_ip, MPI_INTEGER, meta_tmp, 6_ip, MPI_INTEGER, 0_ip, cmesh%comm, ierr)

    if (cmesh%rank == 0_ip) then
       disp = 0_ip
       do r = 0_ip, n_procs - 1_ip
          ag%meta(:, r) = meta_tmp(6_ip * r + 1_ip : 6_ip * r + 6_ip)
          cnt = ag%meta(1, r) * ag%meta(2, r) * ag%meta(3, r)
          ag%counts(r)    = cnt
          ag%displs(r)    = disp
          ag%op_counts(r) = 7_ip * cnt
          ag%op_displs(r) = 7_ip * disp
          disp = disp + cnt
       end do
       allocate(ag%recv_buf(max(1_ip, disp)), source=0.0_dp)
       allocate(ag%recv_op(max(1_ip, 7_ip * disp)), source=0.0_dp)
       allocate(ag%g_aW(ag%nxg, ag%nyg, ag%nzg), source=0.0_dp)
       allocate(ag%g_aE(ag%nxg, ag%nyg, ag%nzg), source=0.0_dp)
       allocate(ag%g_aS(ag%nxg, ag%nyg, ag%nzg), source=0.0_dp)
       allocate(ag%g_aN(ag%nxg, ag%nyg, ag%nzg), source=0.0_dp)
       allocate(ag%g_aB(ag%nxg, ag%nyg, ag%nzg), source=0.0_dp)
       allocate(ag%g_aF(ag%nxg, ag%nyg, ag%nzg), source=0.0_dp)
       allocate(ag%g_aP(ag%nxg, ag%nyg, ag%nzg), source=1.0_dp)
       allocate(ag%g_b(ag%nxg, ag%nyg, ag%nzg),  source=0.0_dp)
       allocate(ag%g_x(0:ag%nxg+1, 0:ag%nyg+1, 0:ag%nzg+1), source=0.0_dp)
    else
       allocate(ag%recv_buf(1), ag%recv_op(1), source=0.0_dp)
    end if
    deallocate(meta_tmp)
  end subroutine init_coarse_agglom

  !-----------------------------------------------------------------------------
  ! Rassemblement de l'opérateur grossier 7-points sur le rang 0 (1 fois/pas)
  !-----------------------------------------------------------------------------
  subroutine gather_coarse_operator(ag, lv)
    type(mg_coarse_agglom_t), intent(inout) :: ag
    type(mg_level_3d_t),      intent(in)    :: lv

    integer(ip) :: i, j, k, nx, ny, nz, pos, r, ierr
    integer(ip) :: rnx, rny, rnz, is0, js0, ks0

    if (.not. ag%active) return
    nx = lv%mesh%nx_local; ny = lv%mesh%ny_local; nz = lv%mesh%nz_local

    pos = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             ag%send_op(pos + 1_ip) = lv%aW(i, j, k)
             ag%send_op(pos + 2_ip) = lv%aE(i, j, k)
             ag%send_op(pos + 3_ip) = lv%aS(i, j, k)
             ag%send_op(pos + 4_ip) = lv%aN(i, j, k)
             ag%send_op(pos + 5_ip) = lv%aB(i, j, k)
             ag%send_op(pos + 6_ip) = lv%aF(i, j, k)
             ag%send_op(pos + 7_ip) = lv%aP(i, j, k)
             pos = pos + 7_ip
          end do
       end do
    end do

    call MPI_Gatherv(ag%send_op, 7_ip * ag%n_loc, MPI_DOUBLE_PRECISION, &
                     ag%recv_op, ag%op_counts, ag%op_displs, MPI_DOUBLE_PRECISION, &
                     0_ip, lv%mesh%comm, ierr)

    if (lv%mesh%rank == 0_ip) then
       do r = 0_ip, lv%mesh%size - 1_ip
          rnx = ag%meta(1, r); rny = ag%meta(2, r); rnz = ag%meta(3, r)
          is0 = ag%meta(4, r) - 1_ip; js0 = ag%meta(5, r) - 1_ip; ks0 = ag%meta(6, r) - 1_ip
          pos = ag%op_displs(r)
          do k = 1_ip, rnz
             do j = 1_ip, rny
                do i = 1_ip, rnx
                   ag%g_aW(is0 + i, js0 + j, ks0 + k) = ag%recv_op(pos + 1_ip)
                   ag%g_aE(is0 + i, js0 + j, ks0 + k) = ag%recv_op(pos + 2_ip)
                   ag%g_aS(is0 + i, js0 + j, ks0 + k) = ag%recv_op(pos + 3_ip)
                   ag%g_aN(is0 + i, js0 + j, ks0 + k) = ag%recv_op(pos + 4_ip)
                   ag%g_aB(is0 + i, js0 + j, ks0 + k) = ag%recv_op(pos + 5_ip)
                   ag%g_aF(is0 + i, js0 + j, ks0 + k) = ag%recv_op(pos + 6_ip)
                   ag%g_aP(is0 + i, js0 + j, ks0 + k) = ag%recv_op(pos + 7_ip)
                   pos = pos + 7_ip
                end do
             end do
          end do
       end do
    end if
  end subroutine gather_coarse_operator

  !-----------------------------------------------------------------------------
  ! Résolution locale sur le rang 0 du niveau grossier (zéro barrière interne)
  ! Parité globale Red-Black strictement identique au lisseur distribué MPI
  !-----------------------------------------------------------------------------
  subroutine solve_coarse_agglom(mg, lv, is_zero)
    type(mg_3d_t),       intent(inout) :: mg
    type(mg_level_3d_t), intent(inout) :: lv
    logical,             intent(in)    :: is_zero

    integer(ip) :: i, j, k, nx, ny, nz, pos, r, ierr, sweep, color, i_start
    integer(ip) :: rnx, rny, rnz, is0, js0, ks0, nxg, nyg, nzg
    real(dp)    :: om1, omega, rhs_eff, x_new, mean_x, n_tot

    nx = lv%mesh%nx_local; ny = lv%mesh%ny_local; nz = lv%mesh%nz_local

    pos = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             pos = pos + 1_ip
             mg%agglom%send_buf(pos) = lv%b(i, j, k)
          end do
       end do
    end do

    call MPI_Gatherv(mg%agglom%send_buf, mg%agglom%n_loc, MPI_DOUBLE_PRECISION, &
                     mg%agglom%recv_buf, mg%agglom%counts, mg%agglom%displs, &
                     MPI_DOUBLE_PRECISION, 0_ip, lv%mesh%comm, ierr)

    if (.not. is_zero) then
       if (lv%mesh%rank == 0_ip) mg%agglom%g_x = 0.0_dp
       pos = 0_ip
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                pos = pos + 1_ip
                mg%agglom%send_buf(pos) = lv%x(i, j, k)
             end do
          end do
       end do
       call MPI_Gatherv(mg%agglom%send_buf, mg%agglom%n_loc, MPI_DOUBLE_PRECISION, &
                        mg%agglom%recv_buf, mg%agglom%counts, mg%agglom%displs, &
                        MPI_DOUBLE_PRECISION, 0_ip, lv%mesh%comm, ierr)
       if (lv%mesh%rank == 0_ip) then
          do r = 0_ip, lv%mesh%size - 1_ip
             rnx = mg%agglom%meta(1, r); rny = mg%agglom%meta(2, r); rnz = mg%agglom%meta(3, r)
             is0 = mg%agglom%meta(4, r) - 1_ip
             js0 = mg%agglom%meta(5, r) - 1_ip
             ks0 = mg%agglom%meta(6, r) - 1_ip
             pos = mg%agglom%displs(r)
             do k = 1_ip, rnz
                do j = 1_ip, rny
                   do i = 1_ip, rnx
                      pos = pos + 1_ip
                      mg%agglom%g_x(is0 + i, js0 + j, ks0 + k) = mg%agglom%recv_buf(pos)
                   end do
                end do
             end do
          end do
       end if
       ! Re-rassemblement de b après écrasement de recv_buf (cas rare n_levels==1)
       pos = 0_ip
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                pos = pos + 1_ip
                mg%agglom%send_buf(pos) = lv%b(i, j, k)
             end do
          end do
       end do
       call MPI_Gatherv(mg%agglom%send_buf, mg%agglom%n_loc, MPI_DOUBLE_PRECISION, &
                        mg%agglom%recv_buf, mg%agglom%counts, mg%agglom%displs, &
                        MPI_DOUBLE_PRECISION, 0_ip, lv%mesh%comm, ierr)
    end if

    if (lv%mesh%rank == 0_ip) then
       nxg = mg%agglom%nxg; nyg = mg%agglom%nyg; nzg = mg%agglom%nzg
       do r = 0_ip, lv%mesh%size - 1_ip
          rnx = mg%agglom%meta(1, r); rny = mg%agglom%meta(2, r); rnz = mg%agglom%meta(3, r)
          is0 = mg%agglom%meta(4, r) - 1_ip
          js0 = mg%agglom%meta(5, r) - 1_ip
          ks0 = mg%agglom%meta(6, r) - 1_ip
          pos = mg%agglom%displs(r)
          do k = 1_ip, rnz
             do j = 1_ip, rny
                do i = 1_ip, rnx
                   pos = pos + 1_ip
                   mg%agglom%g_b(is0 + i, js0 + j, ks0 + k) = mg%agglom%recv_buf(pos)
                end do
             end do
          end do
       end do

       if (is_zero) mg%agglom%g_x = 0.0_dp
       omega = mg%omega
       om1   = 1.0_dp - omega

       do sweep = 1_ip, mg%coarse_sweeps
          do color = 0_ip, 1_ip
             if (.not. (is_zero .and. sweep == 1_ip .and. color == 0_ip)) then
                if (lv%mesh%periodic_x) then
                   mg%agglom%g_x(0,       1:nyg, 1:nzg) = mg%agglom%g_x(nxg, 1:nyg, 1:nzg)
                   mg%agglom%g_x(nxg + 1, 1:nyg, 1:nzg) = mg%agglom%g_x(1,   1:nyg, 1:nzg)
                end if
                if (lv%mesh%periodic_y) then
                   mg%agglom%g_x(1:nxg, 0,       1:nzg) = mg%agglom%g_x(1:nxg, nyg, 1:nzg)
                   mg%agglom%g_x(1:nxg, nyg + 1, 1:nzg) = mg%agglom%g_x(1:nxg, 1,   1:nzg)
                end if
                if (lv%mesh%periodic_z) then
                   mg%agglom%g_x(1:nxg, 1:nyg, 0)       = mg%agglom%g_x(1:nxg, 1:nyg, nzg)
                   mg%agglom%g_x(1:nxg, 1:nyg, nzg + 1) = mg%agglom%g_x(1:nxg, 1:nyg, 1)
                end if
             end if
             do k = 1_ip, nzg
                do j = 1_ip, nyg
                   i_start = 1_ip + mod(color + j + k + 1_ip, 2_ip)
                   do i = i_start, nxg, 2_ip
                      rhs_eff = mg%agglom%g_b(i, j, k) &
                              + mg%agglom%g_aW(i, j, k) * mg%agglom%g_x(i-1, j, k) &
                              + mg%agglom%g_aE(i, j, k) * mg%agglom%g_x(i+1, j, k) &
                              + mg%agglom%g_aS(i, j, k) * mg%agglom%g_x(i, j-1, k) &
                              + mg%agglom%g_aN(i, j, k) * mg%agglom%g_x(i, j+1, k) &
                              + mg%agglom%g_aB(i, j, k) * mg%agglom%g_x(i, j, k-1) &
                              + mg%agglom%g_aF(i, j, k) * mg%agglom%g_x(i, j, k+1)
                      x_new = rhs_eff / mg%agglom%g_aP(i, j, k)
                      mg%agglom%g_x(i, j, k) = om1 * mg%agglom%g_x(i, j, k) + omega * x_new
                   end do
                end do
             end do
          end do
       end do

       if (mg%zero_mean) then
          n_tot  = real(nxg, dp) * real(nyg, dp) * real(nzg, dp)
          mean_x = sum(mg%agglom%g_x(1:nxg, 1:nyg, 1:nzg)) / max(1.0_dp, n_tot)
          mg%agglom%g_x(1:nxg, 1:nyg, 1:nzg) = mg%agglom%g_x(1:nxg, 1:nyg, 1:nzg) - mean_x
       end if

       do r = 0_ip, lv%mesh%size - 1_ip
          rnx = mg%agglom%meta(1, r); rny = mg%agglom%meta(2, r); rnz = mg%agglom%meta(3, r)
          is0 = mg%agglom%meta(4, r) - 1_ip
          js0 = mg%agglom%meta(5, r) - 1_ip
          ks0 = mg%agglom%meta(6, r) - 1_ip
          pos = mg%agglom%displs(r)
          do k = 1_ip, rnz
             do j = 1_ip, rny
                do i = 1_ip, rnx
                   pos = pos + 1_ip
                   mg%agglom%recv_buf(pos) = mg%agglom%g_x(is0 + i, js0 + j, ks0 + k)
                end do
             end do
          end do
       end do
    end if

    call MPI_Scatterv(mg%agglom%recv_buf, mg%agglom%counts, mg%agglom%displs, &
                      MPI_DOUBLE_PRECISION, mg%agglom%send_buf, mg%agglom%n_loc, &
                      MPI_DOUBLE_PRECISION, 0_ip, lv%mesh%comm, ierr)

    pos = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             pos = pos + 1_ip
             lv%x(i, j, k) = mg%agglom%send_buf(pos)
          end do
       end do
    end do
  end subroutine solve_coarse_agglom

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

    call gather_coarse_operator(mg%agglom, mg%lvl(mg%n_levels))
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
       if (mg%agglom%active) then
          call solve_coarse_agglom(mg, mg%lvl(l), is_zero)
       else
          call rb_gs_smooth_3d(mg%lvl(l), mg%coarse_sweeps, mg%omega, skip_first_sync=is_zero)
          if (mg%zero_mean) then
             nx = mg%lvl(l)%mesh%nx_local; ny = mg%lvl(l)%mesh%ny_local; nz = mg%lvl(l)%mesh%nz_local
             s_loc  = sum(mg%lvl(l)%x(1:nx, 1:ny, 1:nz))
             n_glob = real(mg%lvl(l)%mesh%nx_global, dp) * real(mg%lvl(l)%mesh%ny_global, dp) * &
                      real(mg%lvl(l)%mesh%nz_global, dp)
             mean_x = global_sum(s_loc, mg%lvl(l)%mesh%comm) / max(1.0_dp, n_glob)
             mg%lvl(l)%x(1:nx, 1:ny, 1:nz) = mg%lvl(l)%x(1:nx, 1:ny, 1:nz) - mean_x
          end if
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
    if (allocated(mg%agglom%meta))      deallocate(mg%agglom%meta)
    if (allocated(mg%agglom%counts))    deallocate(mg%agglom%counts)
    if (allocated(mg%agglom%displs))    deallocate(mg%agglom%displs)
    if (allocated(mg%agglom%op_counts)) deallocate(mg%agglom%op_counts)
    if (allocated(mg%agglom%op_displs)) deallocate(mg%agglom%op_displs)
    if (allocated(mg%agglom%send_buf))  deallocate(mg%agglom%send_buf)
    if (allocated(mg%agglom%recv_buf))  deallocate(mg%agglom%recv_buf)
    if (allocated(mg%agglom%send_op))   deallocate(mg%agglom%send_op)
    if (allocated(mg%agglom%recv_op))   deallocate(mg%agglom%recv_op)
    if (allocated(mg%agglom%g_aW))      deallocate(mg%agglom%g_aW)
    if (allocated(mg%agglom%g_aE))      deallocate(mg%agglom%g_aE)
    if (allocated(mg%agglom%g_aS))      deallocate(mg%agglom%g_aS)
    if (allocated(mg%agglom%g_aN))      deallocate(mg%agglom%g_aN)
    if (allocated(mg%agglom%g_aB))      deallocate(mg%agglom%g_aB)
    if (allocated(mg%agglom%g_aF))      deallocate(mg%agglom%g_aF)
    if (allocated(mg%agglom%g_aP))      deallocate(mg%agglom%g_aP)
    if (allocated(mg%agglom%g_b))       deallocate(mg%agglom%g_b)
    if (allocated(mg%agglom%g_x))       deallocate(mg%agglom%g_x)
    mg%agglom%active = .false.
    mg%n_levels = 0_ip
    mg%is_init  = .false.
  end subroutine mg_destroy_3d

end module module_multigrid_3d
