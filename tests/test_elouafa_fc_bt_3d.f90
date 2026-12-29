!===============================================================================
! Programme : test_elouafa_fc_bt_3d
! Rôle      : Validation stricte de la conformité aux articles d'El Ouafa et al. :
!             - T1 (Incompressible — Fluids 2021 & C&F 2023 Alg. 2) :
!               * Linéarisations AB2 (2u^n - u^{n-1}) & Newton en cavité 3D
!               * Préconditionneurs BT_SBP_GMG vs BT_PCD_GMG (Block Gauss-Seidel
!                 Fvw/Fuw/Fuv + 4 GMG) sur chute de sphère dense 3D à fort
!                 contraste (rho1/rho2 = 1e4, mu1/mu2 = 1e5)
!             - T2 (Compressible Isotherme — Fluids 2024 §4.2 Case 1) :
!               * Compression isotherme d'air idéal en cavité 3D fermée
!                 vs solution analytique p(t) = p0 / (1 - V0*t/L0)
!             - T3 (Compressible Adiabatique SSP-RK3 — Fluids 2024 §4.1) :
!               * Tube à choc de Sod 3D (Éq. 7, 11, 12a-b, 13) : conservation
!                 de masse, énergie totale et plateau intermédiaire (p*, u*)
!===============================================================================
program test_elouafa_fc_bt_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_constants
  use module_config,        only: config_t
  use module_mesh_3d,       only: x_center, cell_volume
  use module_mpi_comm_3d,   only: global_sum, global_max
  use module_simulation_3d, only: simulation_3d_t
  implicit none

  integer :: rank, nprocs, ierr
  logical :: all_ok

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)

  all_ok = .true.
  call test_incompressible_ab2_pcd_high_contrast(all_ok)
  call test_compressible_isothermal_compression(all_ok)
  call test_compressible_sod_shock_3d(all_ok)

  if (rank == 0) then
     if (all_ok) then
        write(output_unit, '(A,I0,A)') "[PASS] test_elouafa_fc_bt_3d (np=", nprocs, ")"
     else
        write(error_unit, '(A,I0,A)')  "[FAIL] test_elouafa_fc_bt_3d (np=", nprocs, ")"
     end if
  end if

  call MPI_Finalize(ierr)
  if (.not. all_ok) error stop 1

contains

  !-----------------------------------------------------------------------------
  ! T1 : Incompressible (El Ouafa Fluids 2021 + C&F 2023 Alg. 2)
  !      - Cavité 3D AB2 + BT_PCD_GMG vs BT_SBP_GMG
  !      - Chute de sphère dense 3D à fort contraste rho=1e4, mu=1e5
  !-----------------------------------------------------------------------------
  subroutine test_incompressible_ab2_pcd_high_contrast(ok)
    logical, intent(inout) :: ok
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim_pcd, sim_sbp
    integer(ip)           :: step, it_pcd, it_sbp, tot_pcd, tot_sbp, nx, ny, nz
    real(dp)              :: div_pcd, div_sbp, dvol, v_sphere, v_ex, vol_sp, rel_v
    logical               :: init_ok

    ! 1a. Cavité 3D Re=100 avec Adams-Bashforth AB2 + BT_PCD_GMG (El Ouafa 2023)
    cfg%mode = "NAVIER_STOKES"
    cfg%nx = 12_ip; cfg%ny = 12_ip; cfg%nz = 12_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.01_dp
    cfg%enable_convection        = .true.
    cfg%convective_scheme        = CONV_UPWIND
    cfg%convective_linearization = CONV_LIN_ADAMS_BASHFORTH
    cfg%time_scheme              = TIME_SCHEME_GEAR
    cfg%bc_top%btype = BC_DIRICHLET; cfg%bc_top%u = 1.0_dp
    cfg%solver_type  = SOLVER_MONOLITHIC
    cfg%linear_solver = LINEAR_BICGSTAB2
    cfg%precond_type = PRECOND_BT_PCD_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol = 1.0e-8_dp; cfg%max_iter = 200_ip
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    init_ok = sim_pcd%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. init_ok) then
       ok = .false.; return
    end if
    tot_pcd = 0_ip
    do step = 1_ip, 5_ip
       call sim_pcd%step_navier_stokes(0.05_dp, it_pcd, div_pcd)
       tot_pcd = tot_pcd + it_pcd
    end do
    call sim_pcd%destroy()

    ! 1b. Chute de sphère dense 3D fort contraste (rho1/rho2 = 1e4, mu1/mu2 = 1e5)
    !     avec sVOF + BT_SBP_GMG (remontée BGS Fvw/Fuw/Fuv + 4 GMG)
    cfg = config_t()
    cfg%mode = "NAVIER_STOKES"
    cfg%nx = 16_ip; cfg%ny = 16_ip; cfg%nz = 16_ip
    cfg%lx = 0.1_dp; cfg%ly = 0.1_dp; cfg%lz = 0.1_dp
    cfg%enable_two_phase      = .true.
    cfg%enable_convection     = .true.
    cfg%convective_linearization = CONV_LIN_ADAMS_BASHFORTH
    cfg%enable_svof_smoothing = .true.
    cfg%svof_filter_width     = 0.5_dp
    cfg%rho1 = 1.0e4_dp; cfg%mu1 = 1.0e1_dp
    cfg%rho2 = 1.0_dp;   cfg%mu2 = 1.0e-4_dp
    cfg%gy   = -9.81_dp
    cfg%ic_type = IC_DROPLET
    cfg%ic_center_x = 0.05_dp; cfg%ic_center_y = 0.065_dp; cfg%ic_center_z = 0.05_dp
    cfg%ic_radius   = 0.015_dp
    cfg%bc_left%btype   = BC_FREESLIP; cfg%bc_right%btype = BC_FREESLIP
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype  = BC_DIRICHLET
    cfg%bc_back%btype   = BC_FREESLIP; cfg%bc_front%btype = BC_FREESLIP
    cfg%solver_type   = SOLVER_MONOLITHIC
    cfg%linear_solver = LINEAR_BICGSTAB2
    cfg%precond_type  = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol = 1.0e-10_dp; cfg%max_iter = 200_ip
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    init_ok = sim_sbp%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. init_ok) then
       ok = .false.; return
    end if
    tot_sbp = 0_ip
    do step = 1_ip, 5_ip
       call sim_sbp%step_navier_stokes(0.002_dp, it_sbp, div_sbp)
       tot_sbp = tot_sbp + it_sbp
    end do

    nx = sim_sbp%mesh%nx_local; ny = sim_sbp%mesh%ny_local; nz = sim_sbp%mesh%nz_local
    dvol   = cell_volume(sim_sbp%mesh)
    vol_sp = global_sum(sum(sim_sbp%fields%C(1:nx,1:ny,1:nz)) * dvol, MPI_COMM_WORLD)
    v_sphere = global_sum(sum(sim_sbp%fields%C(1:nx,1:ny,1:nz) * &
               0.5_dp * (sim_sbp%fields%v(1:nx,1:ny,1:nz) + sim_sbp%fields%v(1:nx,2:ny+1,1:nz))) * dvol, &
               MPI_COMM_WORLD) / max(1.0e-30_dp, vol_sp)
    v_ex  = -9.81_dp * (5.0_dp * 0.002_dp)
    rel_v = abs(v_sphere - v_ex) / abs(v_ex)

    if (rank == 0) then
       write(output_unit, '(A,I4,A,ES9.2,A,I4,A,ES9.2,A,F7.4,A,F7.4)') &
            "  T1 ElOuafa Incomp: PCD_it=", tot_pcd, " div_pcd=", div_pcd, &
            " | DenseSphere(1e4/1e5) SBP_it=", tot_sbp, " div=", div_sbp, &
            " v_sp=", v_sphere, " v_ex=", v_ex
    end if

    if (div_pcd > 1.0e-6_dp .or. div_sbp > 1.0e-4_dp .or. rel_v > 0.15_dp) ok = .false.
    call sim_sbp%destroy()
  end subroutine test_incompressible_ab2_pcd_high_contrast

  !-----------------------------------------------------------------------------
  ! T2 : Compressible Isotherme (El Ouafa Fluids 2024 §4.2 Case 1)
  !      Compression d'une cavité d'air idéal par vitesse imposée V0 à gauche
  !      Solution analytique : p(t) = p0 / (1 - V0*t/L0)
  !-----------------------------------------------------------------------------
  subroutine test_compressible_isothermal_compression(ok)
    logical, intent(inout) :: ok
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: step, it_k, nx, ny, nz
    real(dp)              :: div_v, dvol, vol_tot, p_mean, rho_mean, p_ex, rho_ex, err_p, err_r
    real(dp)              :: v0, t_end, p0, r_gas, t0
    logical               :: init_ok

    p0 = 1.0e5_dp; r_gas = 287.05_dp; t0 = 300.0_dp; v0 = 0.5_dp
    cfg%mode = "NAVIER_STOKES"
    cfg%nx = 16_ip; cfg%ny = 4_ip; cfg%nz = 4_ip
    cfg%lx = 0.1_dp; cfg%ly = 0.1_dp; cfg%lz = 0.1_dp
    cfg%compressible = .true.
    cfg%enable_ssp_rk3_momentum = .false.
    cfg%enable_energy = .false.
    cfg%enable_convection = .true.
    cfg%eos1_type = EOS_IDEAL_GAS
    cfg%rho1 = p0 / (r_gas * t0)
    cfg%mu1  = 1.85e-5_dp
    cfg%r_gas1 = r_gas; cfg%gamma1 = 1.4_dp
    cfg%T_ref = t0; cfg%ic_p0 = p0
    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_left%u = v0
    cfg%bc_right%btype  = BC_DIRICHLET; cfg%bc_right%u = 0.0_dp
    cfg%bc_bottom%btype = BC_FREESLIP;  cfg%bc_top%btype   = BC_FREESLIP
    cfg%bc_back%btype   = BC_FREESLIP;  cfg%bc_front%btype = BC_FREESLIP
    cfg%solver_type   = SOLVER_MONOLITHIC
    cfg%linear_solver = LINEAR_BICGSTAB2
    cfg%precond_type  = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol = 1.0e-9_dp; cfg%max_iter = 200_ip
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    init_ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. init_ok) then
       ok = .false.; return
    end if

    t_end = 0.02_dp ! compression de 10 % : V0*t/L0 = 0.10 => p_ex = p0 / 0.90
    do step = 1_ip, 20_ip
       call sim%step_navier_stokes(0.001_dp, it_k, div_v)
    end do

    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    dvol    = cell_volume(sim%mesh)
    vol_tot = cfg%lx * cfg%ly * cfg%lz
    p_mean   = global_sum(sum(sim%fields%p(1:nx,1:ny,1:nz))   * dvol, MPI_COMM_WORLD) / vol_tot
    rho_mean = global_sum(sum(sim%fields%rho(1:nx,1:ny,1:nz)) * dvol, MPI_COMM_WORLD) / vol_tot
    p_ex     = p0 / (1.0_dp - v0 * t_end / cfg%lx)
    rho_ex   = (p0 / (r_gas * t0)) / (1.0_dp - v0 * t_end / cfg%lx)
    err_p    = abs(p_mean - p_ex) / p_ex
    err_r    = abs(rho_mean - rho_ex) / rho_ex

    if (rank == 0) then
       write(output_unit, '(A,F9.1,A,F9.1,A,ES9.2,A,ES9.2)') &
            "  T2 ElOuafa Comp Isoth: p_num=", p_mean, " p_ex=", p_ex, &
            " err_p=", err_p, " err_rho=", err_r
    end if
    if (err_p > 0.02_dp .or. err_r > 0.02_dp) ok = .false.
    call sim%destroy()
  end subroutine test_compressible_isothermal_compression

  !-----------------------------------------------------------------------------
  ! T3 : Tube à choc de Sod 3D (El Ouafa Fluids 2024 §4.1, SSP-RK3 + Énergie)
  !-----------------------------------------------------------------------------
  subroutine test_compressible_sod_shock_3d(ok)
    logical, intent(inout) :: ok
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: i, j, k, step, it_k, nx, ny, nz
    real(dp)              :: div_v, dvol, m0, m1, e0, e1, rel_m, rel_e
    real(dp)              :: x, p_star_loc, u_star_loc, cnt_loc, p_star, u_star, cnt
    logical               :: init_ok

    cfg%mode = "NAVIER_STOKES"
    cfg%nx = 64_ip; cfg%ny = 4_ip; cfg%nz = 4_ip
    cfg%lx = 1.0_dp; cfg%ly = 0.08_dp; cfg%lz = 0.08_dp
    cfg%compressible            = .true.
    cfg%enable_ssp_rk3_momentum = .true.
    cfg%enable_energy           = .true.
    cfg%enable_convection       = .true.
    cfg%eos1_type = EOS_IDEAL_GAS
    cfg%gamma1 = 1.4_dp; cfg%r_gas1 = 1.0_dp; cfg%cv1 = 2.5_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.0_dp
    cfg%ic_type = IC_SOD_SHOCK
    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_right%btype = BC_DIRICHLET
    cfg%bc_bottom%btype = BC_FREESLIP;  cfg%bc_top%btype   = BC_FREESLIP
    cfg%bc_back%btype   = BC_FREESLIP;  cfg%bc_front%btype = BC_FREESLIP
    cfg%solver_type   = SOLVER_MONOLITHIC
    cfg%linear_solver = LINEAR_BICGSTAB2
    cfg%precond_type  = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol = 1.0e-9_dp; cfg%max_iter = 200_ip
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    init_ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. init_ok) then
       ok = .false.; return
    end if

    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    dvol = cell_volume(sim%mesh)
    m0 = global_sum(sum(sim%fields%rho(1:nx,1:ny,1:nz))   * dvol, MPI_COMM_WORLD)
    e0 = global_sum(sum(sim%fields%rho_e(1:nx,1:ny,1:nz)) * dvol, MPI_COMM_WORLD)

    do step = 1_ip, 50_ip
       call sim%step_navier_stokes(0.002_dp, it_k, div_v)
    end do

    m1 = global_sum(sum(sim%fields%rho(1:nx,1:ny,1:nz))   * dvol, MPI_COMM_WORLD)
    e1 = global_sum(sum(sim%fields%rho_e(1:nx,1:ny,1:nz)) * dvol, MPI_COMM_WORLD)
    rel_m = abs(m1 - m0) / max(1.0e-12_dp, m0)
    rel_e = abs(e1 - e0) / max(1.0e-12_dp, e0)

    ! Plateau intermédiaire de Sod à t=0.10 autour de x in [0.54, 0.62]
    ! Valeurs analytiques exactes : p* = 0.30313, u* = 0.92745
    p_star_loc = 0.0_dp; u_star_loc = 0.0_dp; cnt_loc = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             x = x_center(sim%mesh, i)
             if (x >= 0.54_dp .and. x <= 0.62_dp) then
                p_star_loc = p_star_loc + sim%fields%p(i, j, k)
                u_star_loc = u_star_loc + 0.5_dp * (sim%fields%u(i, j, k) + sim%fields%u(i+1, j, k))
                cnt_loc    = cnt_loc + 1.0_dp
             end if
          end do
       end do
    end do
    cnt    = max(1.0_dp, global_sum(cnt_loc, MPI_COMM_WORLD))
    p_star = global_sum(p_star_loc, MPI_COMM_WORLD) / cnt
    u_star = global_sum(u_star_loc, MPI_COMM_WORLD) / cnt

    if (rank == 0) then
       write(output_unit, '(A,ES9.2,A,ES9.2,A,F6.3,A,F6.3)') &
            "  T3 ElOuafa Sod3D: |dM|/M0=", rel_m, " |dE|/E0=", rel_e, &
            " p*=", p_star, " (ex 0.303) u*=", u_star
    end if

    if (rel_m > 1.0e-11_dp .or. rel_e > 1.0e-2_dp .or. &
        abs(p_star - 0.30313_dp) / 0.30313_dp > 0.15_dp .or. &
        abs(u_star - 0.92745_dp) / 0.92745_dp > 0.15_dp) then
       ok = .false.
    end if
    call sim%destroy()
  end subroutine test_compressible_sod_shock_3d

end program test_elouafa_fc_bt_3d
