!===============================================================================
! Module      : module_linear_solvers_3d
! Description : Solveurs de Krylov matrix-free parallèles MPI-3 (mpi_f08) pour
!               COVOF-3D :
!               - BiCGSTAB(2) (Sleijpen & van der Vorst 1993)
!               - BiCGSTAB (van der Vorst 1992)
!               - PCG (Conjugate Gradient préconditionné)
!               - GMRES(m) redémarré (Saad & Schultz 1986)
!               - Solveur Poisson/Laplacien 3D dédié PCG + Multigrille GMG 3D
!               - Préconditionneurs : NONE, JACOBI, ILU0, RB-SSOR (parité
!                 globale 3D), BT-SBP (Schur 7-points) et BT-SBP + GMG
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_linear_solvers_3d
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use module_precision,     only: dp, ip
  use module_constants
  use module_config,        only: config_t
  use module_mesh_3d,       only: mesh_3d_t
  use module_fields_3d,     only: flow_fields_3d_t
  use module_mpi_comm_3d,   only: global_dot_product, global_norm2, global_sum, &
                                  exchange_halos_6faces_3d, sync_cell_scalar_3d, sync_u_3d, sync_v_3d, sync_w_3d
  use module_multigrid_3d,  only: mg_3d_t, mg_init_3d, mg_update_operator_3d, mg_vcycle_3d, mg_destroy_3d
  use module_navier_stokes_3d, only: navier_stokes_3d_t, &
                                     is_u_face_in_obstacle_3d, is_v_face_in_obstacle_3d, is_w_face_in_obstacle_3d, &
                                     get_u_obstacle_perm_3d, get_v_obstacle_perm_3d, get_w_obstacle_perm_3d, &
                                     apply_Fvw_3d, apply_Fuw_3d, apply_Fuv_3d, apply_Np_3d
  implicit none
  private

  abstract interface
     subroutine custom_precond_3d_proc(ns, mesh, cfg, src, dst)
       use module_precision, only: dp
       use module_mesh_3d,   only: mesh_3d_t
       use module_config,    only: config_t
       import :: navier_stokes_3d_t
       type(navier_stokes_3d_t), intent(inout) :: ns
       type(mesh_3d_t),          intent(in)    :: mesh
       type(config_t),           intent(in)    :: cfg
       real(dp),                 intent(in)    :: src(:)
       real(dp),                 intent(out)   :: dst(:)
     end subroutine custom_precond_3d_proc
  end interface

  procedure(custom_precond_3d_proc), pointer, public :: custom_precond_3d_hook => null()

  public :: custom_precond_3d_proc
  public :: apply_preconditioner_3d
  public :: solve_linear_system_3d
  public :: solve_bicgstab2_3d, solve_bicgstab_3d, solve_cg_3d, solve_gmres_3d
  public :: solve_poisson_3d
  public :: free_linear_solver_workspace_3d

  ! Tampon Krylov persistant (Zero-Allocation dans la boucle temporelle, sans aliasing avec ns)
  real(dp), allocatable, save :: kry_buf(:, :)

contains

  subroutine ensure_krylov_buf(n, ncols)
    integer(ip), intent(in) :: n, ncols
    if (allocated(kry_buf)) then
       if (size(kry_buf, 1) >= n .and. size(kry_buf, 2) >= ncols) return
       deallocate(kry_buf)
    end if
    allocate(kry_buf(max(1_ip, n), max(1_ip, ncols)))
  end subroutine ensure_krylov_buf

  subroutine free_linear_solver_workspace_3d()
    if (allocated(kry_buf)) deallocate(kry_buf)
  end subroutine free_linear_solver_workspace_3d

  !-----------------------------------------------------------------------------
  ! Lissage Red-Black Gauss-Seidel 3D (parité globale invariante MPI) sur 7-pts
  !-----------------------------------------------------------------------------
  subroutine rb_gs_7pt_block(mesh, nx_b, ny_b, nz_b, aW, aE, aS, aN, aB, aF, aP, &
                             rhs_b, x_3d, n_sweeps, omega, bufs)
    use module_fields_3d, only: halo_buffers_3d_t
    type(mesh_3d_t),         intent(in)    :: mesh
    integer(ip),             intent(in)    :: nx_b, ny_b, nz_b, n_sweeps
    real(dp),                intent(in)    :: aW(nx_b, ny_b, nz_b), aE(nx_b, ny_b, nz_b)
    real(dp),                intent(in)    :: aS(nx_b, ny_b, nz_b), aN(nx_b, ny_b, nz_b)
    real(dp),                intent(in)    :: aB(nx_b, ny_b, nz_b), aF(nx_b, ny_b, nz_b)
    real(dp),                intent(in)    :: aP(nx_b, ny_b, nz_b), rhs_b(nx_b, ny_b, nz_b)
    real(dp),                intent(inout) :: x_3d(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),                intent(in)    :: omega
    type(halo_buffers_3d_t), intent(inout) :: bufs

    integer(ip) :: sweep, color, i, j, k, ig0, jg0, kg0, i_start
    real(dp)    :: val, om1, xm, xp, ym, yp, zm, zp

    ig0 = mesh%i_start_global - 1_ip
    jg0 = mesh%j_start_global - 1_ip
    kg0 = mesh%k_start_global - 1_ip
    om1 = 1.0_dp - omega
    x_3d = 0.0_dp

    do sweep = 1_ip, n_sweeps
       do color = 0_ip, 1_ip
          if (.not. (sweep == 1_ip .and. color == 0_ip)) then
             call exchange_halos_6faces_3d(x_3d, mesh, bufs)
          end if
          do k = 1_ip, nz_b
             do j = 1_ip, ny_b
                i_start = 1_ip + mod(color + ig0 + jg0 + kg0 + j + k + 1_ip, 2_ip)
                do i = i_start, nx_b, 2_ip
                   xm = x_3d(i-1, j, k)
                   if (i <= mesh%nx_local) then
                      xp = x_3d(i+1, j, k)
                   else
                      xp = 0.0_dp
                   end if
                   ym = x_3d(i, j-1, k)
                   if (j <= mesh%ny_local) then
                      yp = x_3d(i, j+1, k)
                   else
                      yp = 0.0_dp
                   end if
                   zm = x_3d(i, j, k-1)
                   if (k <= mesh%nz_local) then
                      zp = x_3d(i, j, k+1)
                   else
                      zp = 0.0_dp
                   end if
                   val = (rhs_b(i,j,k) + aW(i,j,k)*xm + aE(i,j,k)*xp + &
                                         aS(i,j,k)*ym + aN(i,j,k)*yp + &
                                         aB(i,j,k)*zm + aF(i,j,k)*zp) / max(1.0e-30_dp, aP(i,j,k))
                   x_3d(i, j, k) = om1 * x_3d(i, j, k) + omega * val
                end do
             end do
          end do
       end do
    end do
  end subroutine rb_gs_7pt_block

  !=============================================================================
  ! Routine : apply_preconditioner_3d (dst = P^{-1} src)
  ! Conforme à El Ouafa et al. (C&F 2023 Alg. 2 & Fluids 2024) :
  !  - PRECOND_BT_PCD_GMG : Schur PCD Éq. 20-21 (incompressible) / Schur SPD
  !    compressible (chi_T/dt) + Remontée Block Gauss-Seidel 3D (Fvw, Fuw, Fuv)
  !    + 4 Multigrilles GMG 3D (pcd_mg/schur_mg, w_mg, v_mg, u_mg)
  !  - PRECOND_BT_SBP_GMG : Schur diag-lumped (gère Brinkman/Biofilm/Compress.)
  !    + Remontée Block Gauss-Seidel 3D (Fvw, Fuw, Fuv) + 4 Multigrilles GMG 3D
  !  - PRECOND_BLOCK_TRIANGULAR : BT-SBP avec lissage RB-GS + remontée BGS 3D
  !=============================================================================
  subroutine apply_preconditioner_3d(ns, mesh, cfg, src, dst, fields_opt, dt_opt)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    real(dp),                 intent(in)    :: src(:)
    real(dp),                 intent(out)   :: dst(:)
    type(flow_fields_3d_t),   intent(in), optional :: fields_opt
    real(dp),                 intent(in), optional :: dt_opt

    integer(ip) :: i, j, k, dof, nu, nv, nw, np, n, nx, ny, nz, u_nx, v_ny, w_nz
    real(dp)    :: ax, ay, az, dvol, dt_safe, c_time, mean_rp, sum_loc, n_glob
    logical     :: is_wall, use_mg_vel, use_bgs

    n  = ns%n_owned_total
    nu = ns%n_owned_u; nv = ns%n_owned_v; nw = ns%n_owned_w; np = ns%n_owned_p
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    u_nx = ns%u_nx; v_ny = ns%v_ny; w_nz = ns%w_nz
    dvol    = mesh%dx * mesh%dy * mesh%dz
    dt_safe = 1.0_dp
    if (present(dt_opt)) dt_safe = max(1.0e-15_dp, dt_opt)

    if (.not. cfg%use_precond .or. cfg%precond_type == PRECOND_NONE) then
       dst(1:n) = src(1:n)
       return
    end if

    select case (cfg%precond_type)
    case (PRECOND_JACOBI, PRECOND_ILU0)
       do i = 1_ip, nu
          dst(i) = src(i) / max(1.0e-30_dp, abs(ns%diag_u(i))) * sign(1.0_dp, ns%diag_u(i))
       end do
       do i = 1_ip, nv
          dst(nu + i) = src(nu + i) / max(1.0e-30_dp, abs(ns%diag_v(i))) * sign(1.0_dp, ns%diag_v(i))
       end do
       do i = 1_ip, nw
          dst(nu + nv + i) = src(nu + nv + i) / max(1.0e-30_dp, abs(ns%diag_w(i))) * sign(1.0_dp, ns%diag_w(i))
       end do
       if (cfg%solver_type == SOLVER_MONOLITHIC) then
          do i = 1_ip, np
             dst(nu + nv + nw + i) = src(nu + nv + nw + i) / max(1.0e-30_dp, abs(ns%diag_p(i))) * &
                                     sign(1.0_dp, ns%diag_p(i))
          end do
       end if

    case (PRECOND_SSOR, PRECOND_RB_SSOR, PRECOND_BLOCK_TRIANGULAR, PRECOND_BT_SBP_GMG, PRECOND_BT_PCD_GMG)
       ax = mesh%dy * mesh%dz; ay = mesh%dx * mesh%dz; az = mesh%dx * mesh%dy
       ns%pre_ru = 0.0_dp; ns%pre_rv = 0.0_dp; ns%pre_rw = 0.0_dp

       if (cfg%solver_type == SOLVER_MONOLITHIC .and. &
           (cfg%precond_type == PRECOND_BLOCK_TRIANGULAR .or. &
            cfg%precond_type == PRECOND_BT_SBP_GMG .or. &
            cfg%precond_type == PRECOND_BT_PCD_GMG)) then
          ns%pre_rp = 0.0_dp
          dof = nu + nv + nw
          do k = 1_ip, nz
             do j = 1_ip, ny
                do i = 1_ip, nx
                   dof = dof + 1_ip
                   ns%pre_rhs_p(i, j, k) = src(dof)
                end do
             end do
          end do

          !---------------------------------------------------------------------
          ! 1. Inversion approchée du complément de Schur pression S_p^{-1}
          !    - Incompressible PCD (El Ouafa C&F 2023 Éq. 20-21) :
          !      r_p = (mu/dvol)*z_p + A_p^(1/rho)^{-1} (N_p^(1) + c/dt*M_p)(z_p/dvol)
          !    - SBP / Compressible (El Ouafa Fluids 2024) :
          !      S_comp * r_p = z_p via GMG 3D (inclut chi_T/dt*dvol + Brinkman)
          !---------------------------------------------------------------------
          if (cfg%precond_type == PRECOND_BT_PCD_GMG .and. (.not. cfg%compressible) .and. &
              ns%pcd_mg%is_init .and. present(fields_opt)) then
             ns%pre_pcd_tmp = 0.0_dp
             c_time  = merge(1.5_dp, 1.0_dp, cfg%time_scheme == TIME_SCHEME_GEAR .and. fields_opt%has_nm1)
             do k = 1_ip, nz
                do j = 1_ip, ny
                   do i = 1_ip, nx
                      ns%pre_pcd_tmp(i, j, k) = ns%pre_rhs_p(i, j, k) / dvol
                      ns%pre_rp_visc(i, j, k) = (fields_opt%mu(i, j, k) / dvol) * ns%pre_rhs_p(i, j, k)
                   end do
                end do
             end do
             call sync_cell_scalar_3d(mesh, ns%pre_pcd_tmp, ns%halos)
             if (mesh%is_boundary_left)   ns%pre_pcd_tmp(0,    :, :) = ns%pre_pcd_tmp(1,  :, :)
             if (mesh%is_boundary_right)  ns%pre_pcd_tmp(nx+1, :, :) = ns%pre_pcd_tmp(nx, :, :)
             if (mesh%is_boundary_bottom) ns%pre_pcd_tmp(:, 0,    :) = ns%pre_pcd_tmp(:, 1,  :)
             if (mesh%is_boundary_top)    ns%pre_pcd_tmp(:, ny+1, :) = ns%pre_pcd_tmp(:, ny, :)
             if (mesh%is_boundary_back)   ns%pre_pcd_tmp(:, :, 0)    = ns%pre_pcd_tmp(:, :, 1)
             if (mesh%is_boundary_front)  ns%pre_pcd_tmp(:, :, nz+1) = ns%pre_pcd_tmp(:, :, nz)

             if (cfg%enable_convection) then
                call apply_Np_3d(mesh, fields_opt, ns%pre_pcd_tmp, ns%pre_pcd_rhs)
             else
                ns%pre_pcd_rhs = 0.0_dp
             end if
             ns%pre_pcd_rhs = ns%pre_pcd_rhs + (c_time / dt_safe) * ns%pre_rhs_p
             call mg_vcycle_3d(ns%pcd_mg, ns%pre_pcd_rhs, ns%pre_rp, n_cycles=1_ip, zero_init=.true.)
             ns%pre_rp(1:nx, 1:ny, 1:nz) = ns%pre_rp(1:nx, 1:ny, 1:nz) + ns%pre_rp_visc
          else if ((cfg%precond_type == PRECOND_BT_SBP_GMG .or. cfg%precond_type == PRECOND_BT_PCD_GMG) .and. &
                   ns%schur_mg%is_init) then
             call mg_vcycle_3d(ns%schur_mg, ns%pre_rhs_p, ns%pre_rp, n_cycles=1_ip, zero_init=.true.)
          else
             call rb_gs_7pt_block(mesh, nx, ny, nz, ns%schur_aW, ns%schur_aE, ns%schur_aS, ns%schur_aN, &
                                  ns%schur_aB, ns%schur_aF, ns%schur_aP, ns%pre_rhs_p, ns%pre_rp, &
                                  8_ip, 1.15_dp, ns%halos)
          end if

          if (.not. cfg%compressible) then
             sum_loc = sum(ns%pre_rp(1:nx, 1:ny, 1:nz))
             n_glob  = real(mesh%nx_global, dp) * real(mesh%ny_global, dp) * real(mesh%nz_global, dp)
             mean_rp = global_sum(sum_loc, mesh%comm) / max(1.0_dp, n_glob)
             ns%pre_rp(1:nx, 1:ny, 1:nz) = ns%pre_rp(1:nx, 1:ny, 1:nz) - mean_rp
          end if
          call sync_cell_scalar_3d(mesh, ns%pre_rp, ns%halos)

          !---------------------------------------------------------------------
          ! 2. Second membres corrigés : z_u <- z_u - B_pu^T * r_p (BC_NEUMANN inclus)
          !---------------------------------------------------------------------
          dof = 0_ip
          do k = 1_ip, nz
             do j = 1_ip, ny
                do i = 1_ip, u_nx
                   dof = dof + 1_ip
                   is_wall = (i == 1_ip .and. mesh%is_boundary_left .and. &
                              (cfg%bc_left%btype == BC_DIRICHLET .or. cfg%bc_left%btype == BC_FREESLIP)) .or. &
                             (i == u_nx .and. mesh%is_boundary_right .and. &
                              (cfg%bc_right%btype == BC_DIRICHLET .or. cfg%bc_right%btype == BC_FREESLIP)) .or. &
                             (is_u_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                              get_u_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
                   if (is_wall .or. (i == 1_ip .and. mesh%is_boundary_left) .or. &
                       (i == u_nx .and. mesh%is_boundary_right)) then
                      ns%pre_rhs_u(i, j, k) = src(dof)
                   else
                      ns%pre_rhs_u(i, j, k) = src(dof) - (ns%pre_rp(i, j, k) - ns%pre_rp(i-1, j, k)) * ax
                   end if
                end do
             end do
          end do

          do k = 1_ip, nz
             do j = 1_ip, v_ny
                do i = 1_ip, nx
                   dof = dof + 1_ip
                   is_wall = (j == 1_ip .and. mesh%is_boundary_bottom .and. &
                              (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP)) .or. &
                             (j == v_ny .and. mesh%is_boundary_top .and. &
                              (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP)) .or. &
                             (is_v_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                              get_v_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
                   if (is_wall .or. (j == 1_ip .and. mesh%is_boundary_bottom) .or. &
                       (j == v_ny .and. mesh%is_boundary_top)) then
                      ns%pre_rhs_v(i, j, k) = src(dof)
                   else
                      ns%pre_rhs_v(i, j, k) = src(dof) - (ns%pre_rp(i, j, k) - ns%pre_rp(i, j-1, k)) * ay
                   end if
                end do
             end do
          end do

          do k = 1_ip, w_nz
             do j = 1_ip, ny
                do i = 1_ip, nx
                   dof = dof + 1_ip
                   is_wall = (k == 1_ip .and. mesh%is_boundary_back .and. &
                              (cfg%bc_back%btype == BC_DIRICHLET .or. cfg%bc_back%btype == BC_FREESLIP)) .or. &
                             (k == w_nz .and. mesh%is_boundary_front .and. &
                              (cfg%bc_front%btype == BC_DIRICHLET .or. cfg%bc_front%btype == BC_FREESLIP)) .or. &
                             (is_w_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                              get_w_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
                   if (is_wall .or. (k == 1_ip .and. mesh%is_boundary_back) .or. &
                       (k == w_nz .and. mesh%is_boundary_front)) then
                      ns%pre_rhs_w(i, j, k) = src(dof)
                   else
                      ns%pre_rhs_w(i, j, k) = src(dof) - (ns%pre_rp(i, j, k) - ns%pre_rp(i, j, k-1)) * az
                   end if
                end do
             end do
          end do

          !---------------------------------------------------------------------
          ! 3. Remontée Block Gauss-Seidel 3D complète (El Ouafa C&F 2023 Alg.2)
          !    w -> update(v, u) via F_vw, F_uw -> v -> update(u) via F_uv -> u
          !    avec GMG 3D dédié sur F_ww, F_vv, F_uu (4 Multigrilles)
          !---------------------------------------------------------------------
          use_mg_vel = (cfg%precond_type == PRECOND_BT_SBP_GMG .or. cfg%precond_type == PRECOND_BT_PCD_GMG) &
                       .and. ns%u_mg%is_init .and. ns%v_mg%is_init .and. ns%w_mg%is_init
          use_bgs    = present(fields_opt)

          ! 3a. Résolution F_ww * r_w = z_w
          call solve_vel_block_w(ns, mesh, cfg, use_mg_vel)
          if (use_bgs) then
             call sync_w_3d(mesh, ns%pre_rw, ns%halos)
             call apply_Fvw_3d(mesh, cfg, fields_opt, ns%pre_rw, ns%pre_rhs_v)
             call apply_Fuw_3d(mesh, cfg, fields_opt, ns%pre_rw, ns%pre_rhs_u)
          end if

          ! 3b. Résolution F_vv * r_v = z_v
          call solve_vel_block_v(ns, mesh, cfg, use_mg_vel)
          if (use_bgs) then
             call sync_v_3d(mesh, ns%pre_rv, ns%halos)
             call apply_Fuv_3d(mesh, cfg, fields_opt, ns%pre_rv, ns%pre_rhs_u)
          end if

          ! 3c. Résolution F_uu * r_u = z_u
          call solve_vel_block_u(ns, mesh, cfg, use_mg_vel)

          dof = 0_ip
          do k = 1_ip, nz; do j = 1_ip, ny; do i = 1_ip, u_nx
             dof = dof + 1_ip; dst(dof) = ns%pre_ru(i, j, k)
          end do; end do; end do
          do k = 1_ip, nz; do j = 1_ip, v_ny; do i = 1_ip, nx
             dof = dof + 1_ip; dst(dof) = ns%pre_rv(i, j, k)
          end do; end do; end do
          do k = 1_ip, w_nz; do j = 1_ip, ny; do i = 1_ip, nx
             dof = dof + 1_ip; dst(dof) = ns%pre_rw(i, j, k)
          end do; end do; end do
          do k = 1_ip, nz; do j = 1_ip, ny; do i = 1_ip, nx
             dof = dof + 1_ip; dst(dof) = ns%pre_rp(i, j, k)
          end do; end do; end do
       else
          ! RB-SSOR découplé sur les blocs vitesse (et pression si monolithique)
          dof = 0_ip
          do k = 1_ip, nz; do j = 1_ip, ny; do i = 1_ip, u_nx
             dof = dof + 1_ip; ns%pre_rhs_u(i,j,k) = src(dof)
          end do; end do; end do
          do k = 1_ip, nz; do j = 1_ip, v_ny; do i = 1_ip, nx
             dof = dof + 1_ip; ns%pre_rhs_v(i,j,k) = src(dof)
          end do; end do; end do
          do k = 1_ip, w_nz; do j = 1_ip, ny; do i = 1_ip, nx
             dof = dof + 1_ip; ns%pre_rhs_w(i,j,k) = src(dof)
          end do; end do; end do

          call rb_gs_7pt_block(mesh, u_nx, ny, nz, ns%u_aW, ns%u_aE, ns%u_aS, ns%u_aN, &
                               ns%u_aB, ns%u_aF, ns%u_aP, ns%pre_rhs_u, ns%pre_ru, 2_ip, 1.0_dp, ns%halos)
          call rb_gs_7pt_block(mesh, nx, v_ny, nz, ns%v_aW, ns%v_aE, ns%v_aS, ns%v_aN, &
                               ns%v_aB, ns%v_aF, ns%v_aP, ns%pre_rhs_v, ns%pre_rv, 2_ip, 1.0_dp, ns%halos)
          call rb_gs_7pt_block(mesh, nx, ny, w_nz, ns%w_aW, ns%w_aE, ns%w_aS, ns%w_aN, &
                               ns%w_aB, ns%w_aF, ns%w_aP, ns%pre_rhs_w, ns%pre_rw, 2_ip, 1.0_dp, ns%halos)

          dof = 0_ip
          do k = 1_ip, nz; do j = 1_ip, ny; do i = 1_ip, u_nx
             dof = dof + 1_ip; dst(dof) = ns%pre_ru(i, j, k)
          end do; end do; end do
          do k = 1_ip, nz; do j = 1_ip, v_ny; do i = 1_ip, nx
             dof = dof + 1_ip; dst(dof) = ns%pre_rv(i, j, k)
          end do; end do; end do
          do k = 1_ip, w_nz; do j = 1_ip, ny; do i = 1_ip, nx
             dof = dof + 1_ip; dst(dof) = ns%pre_rw(i, j, k)
          end do; end do; end do

          if (cfg%solver_type == SOLVER_MONOLITHIC) then
             do k = 1_ip, nz; do j = 1_ip, ny; do i = 1_ip, nx
                dof = dof + 1_ip; ns%pre_rhs_p(i,j,k) = src(dof)
             end do; end do; end do
             call rb_gs_7pt_block(mesh, nx, ny, nz, ns%schur_aW, ns%schur_aE, ns%schur_aS, ns%schur_aN, &
                                  ns%schur_aB, ns%schur_aF, ns%schur_aP, ns%pre_rhs_p, ns%pre_rp, &
                                  2_ip, 1.0_dp, ns%halos)
             dof = nu + nv + nw
             do k = 1_ip, nz; do j = 1_ip, ny; do i = 1_ip, nx
                dof = dof + 1_ip; dst(dof) = ns%pre_rp(i, j, k)
             end do; end do; end do
          end if
       end if

    case (PRECOND_CUSTOM)
       if (associated(custom_precond_3d_hook)) then
          call custom_precond_3d_hook(ns, mesh, cfg, src, dst)
       else
          dst(1:n) = src(1:n)
       end if

    case default
       dst(1:n) = src(1:n)
    end select
  end subroutine apply_preconditioner_3d

  !-----------------------------------------------------------------------------
  ! Résolution d'un bloc vitesse Fu, Fv ou Fw via GMG 3D (ou RB-GS)
  !-----------------------------------------------------------------------------
  subroutine solve_vel_block_u(ns, mesh, cfg, use_mg)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    logical,                  intent(in)    :: use_mg
    integer(ip) :: nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    ns%pre_ru = 0.0_dp
    if (use_mg .and. ns%u_mg%is_init) then
       ns%pre_b_mg = ns%pre_rhs_u(1:nx, 1:ny, 1:nz)
       if (mesh%is_boundary_right) then
          if (cfg%bc_right%btype == BC_NEUMANN) then
             ns%pre_b_mg(nx, :, :) = ns%pre_b_mg(nx, :, :) + ns%u_aE(nx, :, :) * &
                (ns%pre_rhs_u(nx+1, :, :) / max(1.0e-30_dp, ns%u_aP(nx+1, :, :)))
          else
             ns%pre_ru(nx+1, 1:ny, 1:nz) = ns%pre_rhs_u(nx+1, :, :) / max(1.0e-30_dp, ns%u_aP(nx+1, :, :))
             ns%pre_b_mg(nx, :, :) = ns%pre_b_mg(nx, :, :) + ns%u_aE(nx, :, :) * ns%pre_ru(nx+1, 1:ny, 1:nz)
          end if
       end if
       call mg_vcycle_3d(ns%u_mg, ns%pre_b_mg, ns%pre_ru, n_cycles=1_ip, zero_init=.true.)
       if (mesh%is_boundary_right) then
          if (cfg%bc_right%btype == BC_NEUMANN) then
             ns%pre_ru(nx+1, 1:ny, 1:nz) = ns%pre_ru(nx, 1:ny, 1:nz) + &
                ns%pre_rhs_u(nx+1, :, :) / max(1.0e-30_dp, ns%u_aP(nx+1, :, :))
          else
             ns%pre_ru(nx+1, 1:ny, 1:nz) = ns%pre_rhs_u(nx+1, :, :) / max(1.0e-30_dp, ns%u_aP(nx+1, :, :))
          end if
       end if
    else
       call rb_gs_7pt_block(mesh, ns%u_nx, ny, nz, ns%u_aW, ns%u_aE, ns%u_aS, ns%u_aN, &
                            ns%u_aB, ns%u_aF, ns%u_aP, ns%pre_rhs_u, ns%pre_ru, 3_ip, 1.0_dp, ns%halos)
    end if
  end subroutine solve_vel_block_u

  subroutine solve_vel_block_v(ns, mesh, cfg, use_mg)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    logical,                  intent(in)    :: use_mg
    integer(ip) :: nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    ns%pre_rv = 0.0_dp
    if (use_mg .and. ns%v_mg%is_init) then
       ns%pre_b_mg = ns%pre_rhs_v(1:nx, 1:ny, 1:nz)
       if (mesh%is_boundary_top) then
          if (cfg%bc_top%btype == BC_NEUMANN) then
             ns%pre_b_mg(:, ny, :) = ns%pre_b_mg(:, ny, :) + ns%v_aN(:, ny, :) * &
                (ns%pre_rhs_v(:, ny+1, :) / max(1.0e-30_dp, ns%v_aP(:, ny+1, :)))
          else
             ns%pre_rv(1:nx, ny+1, 1:nz) = ns%pre_rhs_v(:, ny+1, :) / max(1.0e-30_dp, ns%v_aP(:, ny+1, :))
             ns%pre_b_mg(:, ny, :) = ns%pre_b_mg(:, ny, :) + ns%v_aN(:, ny, :) * ns%pre_rv(1:nx, ny+1, 1:nz)
          end if
       end if
       call mg_vcycle_3d(ns%v_mg, ns%pre_b_mg, ns%pre_rv, n_cycles=1_ip, zero_init=.true.)
       if (mesh%is_boundary_top) then
          if (cfg%bc_top%btype == BC_NEUMANN) then
             ns%pre_rv(1:nx, ny+1, 1:nz) = ns%pre_rv(1:nx, ny, 1:nz) + &
                ns%pre_rhs_v(:, ny+1, :) / max(1.0e-30_dp, ns%v_aP(:, ny+1, :))
          else
             ns%pre_rv(1:nx, ny+1, 1:nz) = ns%pre_rhs_v(:, ny+1, :) / max(1.0e-30_dp, ns%v_aP(:, ny+1, :))
          end if
       end if
    else
       call rb_gs_7pt_block(mesh, nx, ns%v_ny, nz, ns%v_aW, ns%v_aE, ns%v_aS, ns%v_aN, &
                            ns%v_aB, ns%v_aF, ns%v_aP, ns%pre_rhs_v, ns%pre_rv, 3_ip, 1.0_dp, ns%halos)
    end if
  end subroutine solve_vel_block_v

  subroutine solve_vel_block_w(ns, mesh, cfg, use_mg)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    logical,                  intent(in)    :: use_mg
    integer(ip) :: nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    ns%pre_rw = 0.0_dp
    if (use_mg .and. ns%w_mg%is_init) then
       ns%pre_b_mg = ns%pre_rhs_w(1:nx, 1:ny, 1:nz)
       if (mesh%is_boundary_front) then
          if (cfg%bc_front%btype == BC_NEUMANN) then
             ns%pre_b_mg(:, :, nz) = ns%pre_b_mg(:, :, nz) + ns%w_aF(:, :, nz) * &
                (ns%pre_rhs_w(:, :, nz+1) / max(1.0e-30_dp, ns%w_aP(:, :, nz+1)))
          else
             ns%pre_rw(1:nx, 1:ny, nz+1) = ns%pre_rhs_w(:, :, nz+1) / max(1.0e-30_dp, ns%w_aP(:, :, nz+1))
             ns%pre_b_mg(:, :, nz) = ns%pre_b_mg(:, :, nz) + ns%w_aF(:, :, nz) * ns%pre_rw(1:nx, 1:ny, nz+1)
          end if
       end if
       call mg_vcycle_3d(ns%w_mg, ns%pre_b_mg, ns%pre_rw, n_cycles=1_ip, zero_init=.true.)
       if (mesh%is_boundary_front) then
          if (cfg%bc_front%btype == BC_NEUMANN) then
             ns%pre_rw(1:nx, 1:ny, nz+1) = ns%pre_rw(1:nx, 1:ny, nz) + &
                ns%pre_rhs_w(:, :, nz+1) / max(1.0e-30_dp, ns%w_aP(:, :, nz+1))
          else
             ns%pre_rw(1:nx, 1:ny, nz+1) = ns%pre_rhs_w(:, :, nz+1) / max(1.0e-30_dp, ns%w_aP(:, :, nz+1))
          end if
       end if
    else
       call rb_gs_7pt_block(mesh, nx, ny, ns%w_nz, ns%w_aW, ns%w_aE, ns%w_aS, ns%w_aN, &
                            ns%w_aB, ns%w_aF, ns%w_aP, ns%pre_rhs_w, ns%pre_rw, 3_ip, 1.0_dp, ns%halos)
    end if
  end subroutine solve_vel_block_w

  !=============================================================================
  ! BiCGSTAB (préconditionnement à droite : A P^{-1} y = b, x = P^{-1} y)
  !=============================================================================
  subroutine solve_bicgstab_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    type(flow_fields_3d_t),   intent(in)    :: fields_ref
    real(dp),                 intent(in)    :: dt
    real(dp),                 intent(in)    :: b(:)
    real(dp),                 intent(inout) :: x(:)
    integer(ip),              intent(out)   :: iters

    integer(ip) :: n, k
    real(dp) :: nrm_b, nrm_r, rho_k, rho_new, alpha, omega, beta, r0v, tt, ts, tol_abs

    n = ns%n_owned_total
    call ensure_krylov_buf(n, 8_ip)

    associate(r => kry_buf(1:n, 1), r0 => kry_buf(1:n, 2), p => kry_buf(1:n, 3), &
              v => kry_buf(1:n, 4), s  => kry_buf(1:n, 5), t => kry_buf(1:n, 6), &
              y => kry_buf(1:n, 7), z  => kry_buf(1:n, 8))
      call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, x, v)
      r = b(1:n) - v
      nrm_b = max(1.0e-30_dp, global_norm2(b(1:n), n, mesh%comm))
      nrm_r = global_norm2(r, n, mesh%comm)
      tol_abs = cfg%tol * nrm_b
      iters = 0_ip
      if (nrm_r <= tol_abs) return

      r0 = r; p = 0.0_dp; v = 0.0_dp
      rho_k = 1.0_dp; alpha = 1.0_dp; omega = 1.0_dp

      do k = 1_ip, cfg%max_iter
         iters = k
         rho_new = global_dot_product(r0, r, n, mesh%comm)
         if (abs(rho_new) < 1.0e-30_dp .or. .not. ieee_is_finite(rho_new)) exit
         beta = (rho_new / rho_k) * (alpha / max(1.0e-30_dp, omega))
         p = r + beta * (p - omega * v)
         call apply_preconditioner_3d(ns, mesh, cfg, p, y, fields_ref, dt)
         call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, y, v)
         r0v = global_dot_product(r0, v, n, mesh%comm)
         if (abs(r0v) < 1.0e-30_dp .or. .not. ieee_is_finite(r0v)) exit
         alpha = rho_new / r0v
         s = r - alpha * v
         nrm_r = global_norm2(s, n, mesh%comm)
         if (nrm_r <= tol_abs) then
            x(1:n) = x(1:n) + alpha * y
            exit
         end if
         call apply_preconditioner_3d(ns, mesh, cfg, s, z, fields_ref, dt)
         call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, z, t)
         tt = global_dot_product(t, t, n, mesh%comm)
         ts = global_dot_product(t, s, n, mesh%comm)
         if (abs(tt) < 1.0e-30_dp) exit
         omega = ts / tt
         x(1:n) = x(1:n) + alpha * y + omega * z
         r = s - omega * t
         nrm_r = global_norm2(r, n, mesh%comm)
         if (nrm_r <= tol_abs .or. abs(omega) < 1.0e-30_dp) exit
         rho_k = rho_new
      end do
    end associate
  end subroutine solve_bicgstab_3d

  !=============================================================================
  ! BiCGSTAB(2) (Sleijpen & van der Vorst 1993, préconditionnement à droite,
  ! minimisation MR(2) normalisée et invariante d'échelle)
  !=============================================================================
  subroutine solve_bicgstab2_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    type(flow_fields_3d_t),   intent(in)    :: fields_ref
    real(dp),                 intent(in)    :: dt
    real(dp),                 intent(in)    :: b(:)
    real(dp),                 intent(inout) :: x(:)
    integer(ip),              intent(out)   :: iters

    integer(ip) :: n, k
    real(dp) :: nrm_b, nrm_r, tol_abs
    real(dp) :: rho0, rho1, alpha, beta, gamma_v
    real(dp) :: sigma11, sigma12, sigma22, rhs1, rhs2
    real(dp) :: rn1, rn2, inv_rn1, inv_rn2, c12, b1_mr, b2_mr, det, gamma1, gamma2

    n = ns%n_owned_total
    call ensure_krylov_buf(n, 9_ip)

    associate(r_tilde => kry_buf(1:n, 1), r0 => kry_buf(1:n, 2), r1 => kry_buf(1:n, 3), &
              r2      => kry_buf(1:n, 4), u0 => kry_buf(1:n, 5), u1 => kry_buf(1:n, 6), &
              u2      => kry_buf(1:n, 7), z  => kry_buf(1:n, 8), w_mr => kry_buf(1:n, 9))
      call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, x, r1)
      r0      = b(1:n) - r1
      nrm_b   = max(1.0e-30_dp, global_norm2(b(1:n), n, mesh%comm))
      nrm_r   = global_norm2(r0, n, mesh%comm)
      tol_abs = cfg%tol * nrm_b
      iters   = 0_ip
      if (nrm_r <= tol_abs) return

      r_tilde = r0
      u0      = 0.0_dp
      rho0    = 1.0_dp
      alpha   = 0.0_dp
      gamma2  = 1.0_dp

      do k = 1_ip, cfg%max_iter
         iters = k
         rho0  = -gamma2 * rho0
         if (abs(rho0) < 1.0e-300_dp) exit

         ! Demi-pas BiCG 1
         rho1 = global_dot_product(r_tilde, r0, n, mesh%comm)
         if (abs(rho1) < 1.0e-300_dp .or. .not. ieee_is_finite(rho1)) exit
         beta = alpha * (rho1 / rho0)
         rho0 = rho1
         u0   = r0 - beta * u0
         call apply_preconditioner_3d(ns, mesh, cfg, u0, z, fields_ref, dt)
         call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, z, u1)
         gamma_v = global_dot_product(r_tilde, u1, n, mesh%comm)
         if (abs(gamma_v) < 1.0e-300_dp .or. .not. ieee_is_finite(gamma_v)) exit
         alpha  = rho0 / gamma_v
         r0     = r0 - alpha * u1
         x(1:n) = x(1:n) + alpha * z
         nrm_r  = global_norm2(r0, n, mesh%comm)
         if (nrm_r <= tol_abs) exit

         call apply_preconditioner_3d(ns, mesh, cfg, r0, z, fields_ref, dt)
         call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, z, r1)

         ! Demi-pas BiCG 2
         rho1 = global_dot_product(r_tilde, r1, n, mesh%comm)
         if (abs(rho1) < 1.0e-300_dp .or. .not. ieee_is_finite(rho1)) exit
         beta = alpha * (rho1 / rho0)
         rho0 = rho1
         u0   = r0 - beta * u0
         u1   = r1 - beta * u1
         call apply_preconditioner_3d(ns, mesh, cfg, u1, z, fields_ref, dt)
         call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, z, u2)
         gamma_v = global_dot_product(r_tilde, u2, n, mesh%comm)
         if (abs(gamma_v) < 1.0e-300_dp .or. .not. ieee_is_finite(gamma_v)) exit
         alpha = rho0 / gamma_v
         call apply_preconditioner_3d(ns, mesh, cfg, u0, z, fields_ref, dt)
         x(1:n) = x(1:n) + alpha * z
         r0     = r0 - alpha * u1
         r1     = r1 - alpha * u2
         nrm_r  = global_norm2(r0, n, mesh%comm)
         if (nrm_r <= tol_abs) exit

         call apply_preconditioner_3d(ns, mesh, cfg, r1, z, fields_ref, dt)
         call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, z, r2)

         ! Minimisation MR(2) normalisée (sans débordement flottant)
         sigma11 = global_dot_product(r1, r1, n, mesh%comm)
         sigma12 = global_dot_product(r1, r2, n, mesh%comm)
         sigma22 = global_dot_product(r2, r2, n, mesh%comm)
         rhs1    = global_dot_product(r0, r1, n, mesh%comm)
         rhs2    = global_dot_product(r0, r2, n, mesh%comm)

         rn1 = sqrt(max(0.0_dp, sigma11))
         rn2 = sqrt(max(0.0_dp, sigma22))
         if (rn1 < 1.0e-300_dp) then
            exit
         else if (rn2 < 1.0e-300_dp) then
            gamma1 = rhs1 / sigma11
            gamma2 = 0.0_dp
         else
            inv_rn1 = 1.0_dp / rn1
            inv_rn2 = 1.0_dp / rn2
            c12     = sigma12 * inv_rn1 * inv_rn2
            b1_mr   = rhs1 * inv_rn1
            b2_mr   = rhs2 * inv_rn2
            det     = 1.0_dp - c12 * c12
            if (abs(det) < 1.0e-14_dp) then
               gamma1 = b1_mr * inv_rn1
               gamma2 = 0.0_dp
            else
               gamma1 = (b1_mr - c12 * b2_mr) / (det * rn1)
               gamma2 = (b2_mr - c12 * b1_mr) / (det * rn2)
            end if
         end if

         ! Mise à jour x <- x + P^{-1}(gamma1 * r0 + gamma2 * r1)
         w_mr   = gamma1 * r0 + gamma2 * r1
         call apply_preconditioner_3d(ns, mesh, cfg, w_mr, z, fields_ref, dt)
         x(1:n) = x(1:n) + z
         r0     = r0 - gamma1 * r1 - gamma2 * r2
         u0     = u0 - gamma1 * u1 - gamma2 * u2

         nrm_r = global_norm2(r0, n, mesh%comm)
         if (nrm_r <= tol_abs .or. .not. ieee_is_finite(nrm_r) .or. abs(gamma2) < 1.0e-300_dp) exit
      end do
    end associate
  end subroutine solve_bicgstab2_3d

  !=============================================================================
  ! PCG (Gradient Conjugué Préconditionné)
  !=============================================================================
  subroutine solve_cg_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    type(flow_fields_3d_t),   intent(in)    :: fields_ref
    real(dp),                 intent(in)    :: dt
    real(dp),                 intent(in)    :: b(:)
    real(dp),                 intent(inout) :: x(:)
    integer(ip),              intent(out)   :: iters

    integer(ip) :: n, k
    real(dp) :: nrm_b, nrm_r, rz_old, rz_new, pap, alpha, beta, tol_abs

    n = ns%n_owned_total
    call ensure_krylov_buf(n, 4_ip)

    associate(r => kry_buf(1:n, 1), z => kry_buf(1:n, 2), &
              p => kry_buf(1:n, 3), ap => kry_buf(1:n, 4))
      call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, x, ap)
      r = b(1:n) - ap
      nrm_b   = max(1.0e-30_dp, global_norm2(b(1:n), n, mesh%comm))
      nrm_r   = global_norm2(r, n, mesh%comm)
      tol_abs = cfg%tol * nrm_b
      iters   = 0_ip
      if (nrm_r <= tol_abs) return

      call apply_preconditioner_3d(ns, mesh, cfg, r, z, fields_ref, dt)
      p = z
      rz_old = global_dot_product(r, z, n, mesh%comm)

      do k = 1_ip, cfg%max_iter
         iters = k
         call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, p, ap)
         pap = global_dot_product(p, ap, n, mesh%comm)
         if (abs(pap) < 1.0e-30_dp) exit
         alpha  = rz_old / pap
         x(1:n) = x(1:n) + alpha * p
         r      = r - alpha * ap
         nrm_r  = global_norm2(r, n, mesh%comm)
         if (nrm_r <= tol_abs) exit
         call apply_preconditioner_3d(ns, mesh, cfg, r, z, fields_ref, dt)
         rz_new = global_dot_product(r, z, n, mesh%comm)
         if (abs(rz_old) < 1.0e-30_dp) exit
         beta   = rz_new / rz_old
         p      = z + beta * p
         rz_old = rz_new
      end do
    end associate
  end subroutine solve_cg_3d

  !=============================================================================
  ! GMRES(m) redémarré (préconditionnement à droite)
  !=============================================================================
  subroutine solve_gmres_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    type(flow_fields_3d_t),   intent(in)    :: fields_ref
    real(dp),                 intent(in)    :: dt
    real(dp),                 intent(in)    :: b(:)
    real(dp),                 intent(inout) :: x(:)
    integer(ip),              intent(out)   :: iters

    integer(ip), parameter :: M_RESTART = 30_ip
    integer(ip) :: n, m, j, i, k_used
    real(dp), allocatable :: V(:, :), Z(:, :), w(:), r(:)
    real(dp) :: H(M_RESTART + 1, M_RESTART), cs(M_RESTART), sn(M_RESTART)
    real(dp) :: g(M_RESTART + 1), y(M_RESTART)
    real(dp) :: nrm_b, beta, tol_abs, hij, temp, denom

    n = ns%n_owned_total
    m = min(M_RESTART, max(1_ip, cfg%max_iter))
    allocate(V(n, m + 1), Z(n, m), w(n), r(n))

    nrm_b   = max(1.0e-30_dp, global_norm2(b(1:n), n, mesh%comm))
    tol_abs = cfg%tol * nrm_b
    iters   = 0_ip

    do while (iters < cfg%max_iter)
       call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, x, w)
       r    = b(1:n) - w
       beta = global_norm2(r, n, mesh%comm)
       if (beta <= tol_abs) exit

       V(:, 1) = r / beta
       g       = 0.0_dp
       g(1)    = beta
       H       = 0.0_dp
       k_used  = 0_ip

       do j = 1_ip, m
          if (iters >= cfg%max_iter) exit
          iters  = iters + 1_ip
          k_used = j

          call apply_preconditioner_3d(ns, mesh, cfg, V(:, j), Z(:, j), fields_ref, dt)
          call ns%apply_system_matrix(mesh, cfg, fields_ref, dt, Z(:, j), w)

          ! Arnoldi Gram-Schmidt modifié
          do i = 1_ip, j
             hij    = global_dot_product(w, V(:, i), n, mesh%comm)
             H(i, j) = hij
             w       = w - hij * V(:, i)
          end do
          H(j + 1_ip, j) = global_norm2(w, n, mesh%comm)
          if (H(j + 1_ip, j) > 1.0e-30_dp) V(:, j + 1_ip) = w / H(j + 1_ip, j)

          ! Rotations de Givens
          do i = 1_ip, j - 1_ip
             temp           =  cs(i) * H(i, j) + sn(i) * H(i + 1_ip, j)
             H(i + 1_ip, j) = -sn(i) * H(i, j) + cs(i) * H(i + 1_ip, j)
             H(i, j)        = temp
          end do
          denom = hypot(H(j, j), H(j + 1_ip, j))
          if (denom <= 1.0e-30_dp) exit
          cs(j)          = H(j, j) / denom
          sn(j)          = H(j + 1_ip, j) / denom
          H(j, j)        = cs(j) * H(j, j) + sn(j) * H(j + 1_ip, j)
          H(j + 1_ip, j) = 0.0_dp
          g(j + 1_ip)    = -sn(j) * g(j)
          g(j)           =  cs(j) * g(j)

          if (abs(g(j + 1_ip)) <= tol_abs) exit
       end do

       ! Substitution arrière sur H(1:k_used, 1:k_used)
       y = 0.0_dp
       do i = k_used, 1_ip, -1_ip
          temp = g(i)
          do j = i + 1_ip, k_used
             temp = temp - H(i, j) * y(j)
          end do
          if (abs(H(i, i)) > 1.0e-30_dp) y(i) = temp / H(i, i)
       end do
       do j = 1_ip, k_used
          x(1:n) = x(1:n) + y(j) * Z(:, j)
       end do
       if (abs(g(k_used + 1_ip)) <= tol_abs) exit
    end do
  end subroutine solve_gmres_3d

  !=============================================================================
  ! Dispatch principal des solveurs linéaires Navier-Stokes 3D
  !=============================================================================
  subroutine solve_linear_system_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    type(navier_stokes_3d_t), intent(inout) :: ns
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    type(flow_fields_3d_t),   intent(in)    :: fields_ref
    real(dp),                 intent(in)    :: dt
    real(dp),                 intent(in)    :: b(:)
    real(dp),                 intent(inout) :: x(:)
    integer(ip),              intent(out)   :: iters

    select case (cfg%linear_solver)
    case (LINEAR_BICGSTAB)
       call solve_bicgstab_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    case (LINEAR_CG)
       call solve_cg_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    case (LINEAR_GMRES)
       call solve_gmres_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    case default
       call solve_bicgstab2_3d(ns, mesh, cfg, fields_ref, dt, b, x, iters)
    end select
  end subroutine solve_linear_system_3d

  !=============================================================================
  ! Routine : solve_poisson_3d
  ! Rôle    : Solveur elliptique 7-points SPD 3D par PCG préconditionné par
  !           Multigrille Géométrique 3D (GMG V-cycle) ou Jacobi. Utilisé par
  !           le mode LAPLACIAN 3D et par STANDARD_PROJECTION.
  !=============================================================================
  subroutine solve_poisson_3d(mesh, aW, aE, aS, aN, aB, aF, aP, rhs, sol, &
                              tol, max_iter, iters, zero_mean, use_mg)
    use module_fields_3d, only: halo_buffers_3d_t
    type(mesh_3d_t), intent(in)    :: mesh
    real(dp),        intent(in)    :: aW(:, :, :), aE(:, :, :)
    real(dp),        intent(in)    :: aS(:, :, :), aN(:, :, :)
    real(dp),        intent(in)    :: aB(:, :, :), aF(:, :, :), aP(:, :, :)
    real(dp),        intent(in)    :: rhs(:, :, :)
    real(dp),        intent(inout) :: sol(0:, 0:, 0:)
    real(dp),        intent(in)    :: tol
    integer(ip),     intent(in)    :: max_iter
    integer(ip),     intent(out)   :: iters
    logical,         intent(in)    :: zero_mean, use_mg

    type(mg_3d_t)           :: mg
    type(halo_buffers_3d_t) :: bufs
    integer(ip)             :: nx, ny, nz, n, i, j, k, iter, dof
    real(dp)                :: nrm_b, nrm_r, rz_old, rz_new, pap, alpha, beta, mean_v, n_glob
    real(dp), allocatable   :: r(:), z(:), p(:), q_vec(:), b_v(:)
    real(dp), allocatable   :: p_3d(:, :, :), r_3d(:, :, :), z_3d(:, :, :)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    n  = nx * ny * nz
    n_glob = real(mesh%nx_global, dp) * real(mesh%ny_global, dp) * real(mesh%nz_global, dp)

    allocate(bufs%send_w(0:ny+1, 0:nz+1), bufs%recv_w(0:ny+1, 0:nz+1))
    allocate(bufs%send_e(0:ny+1, 0:nz+1), bufs%recv_e(0:ny+1, 0:nz+1))
    allocate(bufs%send_s(0:nx+1, 0:nz+1), bufs%recv_s(0:nx+1, 0:nz+1))
    allocate(bufs%send_n(0:nx+1, 0:nz+1), bufs%recv_n(0:nx+1, 0:nz+1))
    allocate(bufs%send_b(0:nx+1, 0:ny+1), bufs%recv_b(0:nx+1, 0:ny+1))
    allocate(bufs%send_f(0:nx+1, 0:ny+1), bufs%recv_f(0:nx+1, 0:ny+1))

    if (use_mg) then
       call mg_init_3d(mg, mesh, 6_ip, 2_ip, 2_ip, 16_ip, 1.0_dp, zero_mean)
       call mg_update_operator_3d(mg, aW, aE, aS, aN, aB, aF, aP)
    end if

    allocate(r(n), z(n), p(n), q_vec(n), b_v(n))
    allocate(p_3d(0:nx+1, 0:ny+1, 0:nz+1), r_3d(nx, ny, nz), z_3d(0:nx+1, 0:ny+1, 0:nz+1))

    call sync_cell_scalar_3d(mesh, sol, bufs)
    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             b_v(dof)   = rhs(i, j, k)
             q_vec(dof) = aP(i,j,k)*sol(i,j,k) - aW(i,j,k)*sol(i-1,j,k) - aE(i,j,k)*sol(i+1,j,k) &
                                               - aS(i,j,k)*sol(i,j-1,k) - aN(i,j,k)*sol(i,j+1,k) &
                                               - aB(i,j,k)*sol(i,j,k-1) - aF(i,j,k)*sol(i,j,k+1)
          end do
       end do
    end do

    r     = b_v - q_vec
    nrm_b = max(1.0e-30_dp, global_norm2(b_v, n, mesh%comm))
    nrm_r = global_norm2(r, n, mesh%comm)
    iters = 0_ip
    if (nrm_r <= tol * nrm_b) then
       if (use_mg) call mg_destroy_3d(mg)
       return
    end if

    call precond_poisson(r, z)
    p      = z
    rz_old = global_dot_product(r, z, n, mesh%comm)

    do iter = 1_ip, max_iter
       iters = iter
       call matvec_poisson(p, q_vec)
       pap = global_dot_product(p, q_vec, n, mesh%comm)
       if (abs(pap) < 1.0e-30_dp) exit
       alpha = rz_old / pap

       dof = 0_ip
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                dof = dof + 1_ip
                sol(i, j, k) = sol(i, j, k) + alpha * p(dof)
             end do
          end do
       end do

       r     = r - alpha * q_vec
       nrm_r = global_norm2(r, n, mesh%comm)
       if (nrm_r <= tol * nrm_b) exit

       call precond_poisson(r, z)
       rz_new = global_dot_product(r, z, n, mesh%comm)
       if (abs(rz_old) < 1.0e-30_dp) exit
       beta   = rz_new / rz_old
       p      = z + beta * p
       rz_old = rz_new
    end do

    if (zero_mean) then
       mean_v = global_sum(sum(sol(1:nx, 1:ny, 1:nz)), mesh%comm) / max(1.0_dp, n_glob)
       sol(1:nx, 1:ny, 1:nz) = sol(1:nx, 1:ny, 1:nz) - mean_v
    end if
    call sync_cell_scalar_3d(mesh, sol, bufs)
    if (use_mg) call mg_destroy_3d(mg)

  contains

    subroutine matvec_poisson(v_in, v_out)
      real(dp), intent(in)  :: v_in(n)
      real(dp), intent(out) :: v_out(n)
      integer(ip) :: ii, jj, kk, dd

      p_3d = 0.0_dp
      dd = 0_ip
      do kk = 1_ip, nz
         do jj = 1_ip, ny
            do ii = 1_ip, nx
               dd = dd + 1_ip
               p_3d(ii, jj, kk) = v_in(dd)
            end do
         end do
      end do
      call exchange_halos_6faces_3d(p_3d, mesh, bufs)
      dd = 0_ip
      do kk = 1_ip, nz
         do jj = 1_ip, ny
            do ii = 1_ip, nx
               dd = dd + 1_ip
               v_out(dd) = aP(ii,jj,kk)*p_3d(ii,jj,kk) &
                         - aW(ii,jj,kk)*p_3d(ii-1,jj,kk) - aE(ii,jj,kk)*p_3d(ii+1,jj,kk) &
                         - aS(ii,jj,kk)*p_3d(ii,jj-1,kk) - aN(ii,jj,kk)*p_3d(ii,jj+1,kk) &
                         - aB(ii,jj,kk)*p_3d(ii,jj,kk-1) - aF(ii,jj,kk)*p_3d(ii,jj,kk+1)
            end do
         end do
      end do
    end subroutine matvec_poisson

    subroutine precond_poisson(r_in, z_out)
      real(dp), intent(in)  :: r_in(n)
      real(dp), intent(out) :: z_out(n)
      integer(ip) :: ii, jj, kk, dd

      if (use_mg) then
         dd = 0_ip
         do kk = 1_ip, nz
            do jj = 1_ip, ny
               do ii = 1_ip, nx
                  dd = dd + 1_ip
                  r_3d(ii, jj, kk) = r_in(dd)
               end do
            end do
         end do
         call mg_vcycle_3d(mg, r_3d, z_3d, n_cycles=1_ip, zero_init=.true.)
         dd = 0_ip
         do kk = 1_ip, nz
            do jj = 1_ip, ny
               do ii = 1_ip, nx
                  dd = dd + 1_ip
                  z_out(dd) = z_3d(ii, jj, kk)
               end do
            end do
         end do
      else
         dd = 0_ip
         do kk = 1_ip, nz
            do jj = 1_ip, ny
               do ii = 1_ip, nx
                  dd = dd + 1_ip
                  z_out(dd) = r_in(dd) / max(1.0e-30_dp, aP(ii, jj, kk))
               end do
            end do
         end do
      end if
    end subroutine precond_poisson
  end subroutine solve_poisson_3d

end module module_linear_solvers_3d
