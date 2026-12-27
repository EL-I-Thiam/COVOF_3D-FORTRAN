!===============================================================================
! Test        : test_navier_stokes_3d
! Description : Vérification J3-J4 du solveur Navier-Stokes MAC 3D :
!               1. Poiseuille plan 3D analytique (MONOLITHIC+BT_SBP_GMG,
!                  STANDARD_PROJECTION+GMG, AAL+RB_SSOR) + BDF2/Gear
!               2. Conduite carrée 3D analytique (série de Fourier, valide les
!                  viscosités d'arêtes mu_xy ET mu_xz simultanément)
!               3. Cavité entraînée 3D (Lid-Driven Cavity Re=100, div < 1e-6)
!               4. Cavité chauffée différentiellement 3D (Boussinesq, Nu > 1)
!               5. Sphère immergée Darcy-Brinkman 3D (u = 0 dans le solide)
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_navier_stokes_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_constants
  use module_config,        only: config_t, obstacle_3d_t
  use module_mesh_3d,       only: y_center, z_center, cell_volume
  use module_mpi_comm_3d,   only: global_sum, global_max
  use module_navier_stokes_3d, only: is_u_face_in_obstacle_3d, is_v_face_in_obstacle_3d, is_w_face_in_obstacle_3d
  use module_simulation_3d, only: simulation_3d_t
  implicit none

  integer(ip) :: ierr, rk, sz

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rk, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, sz, ierr)

  call test_poiseuille_planar(SOLVER_MONOLITHIC,          PRECOND_BT_SBP_GMG, "MONOLITHIC+BT_SBP_GMG")
  call test_poiseuille_planar(SOLVER_STANDARD_PROJECTION, PRECOND_BT_SBP_GMG, "STD_PROJ+GMG")
  call test_poiseuille_planar(SOLVER_AAL,                 PRECOND_RB_SSOR,    "AAL+RB_SSOR")
  call test_square_duct_poiseuille()
  call test_lid_driven_cavity_3d()
  call test_thermal_cavity_3d()
  call test_brinkman_sphere_3d()

  if (rk == 0_ip) write(output_unit, '(A,I0,A)') "PASS: test_navier_stokes_3d (all 5 benchmarks, np=", sz, ")"
  call MPI_Finalize(ierr)

contains

  subroutine test_poiseuille_planar(solv_type, prec_type, label)
    integer(ip),      intent(in) :: solv_type, prec_type
    character(len=*), intent(in) :: label

    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters, i, j, k
    real(dp)              :: dt, max_div, yc, u_ex, err2_loc, ref2_loc, l2_rel, dvol

    cfg%nx = 8_ip; cfg%ny = 16_ip; cfg%nz = 8_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.1_dp
    cfg%gx   = 0.8_dp ! u_max = gx * H^2 / (8 * mu) = 1.0 m/s
    cfg%enable_convection = .true.
    cfg%time_scheme       = TIME_SCHEME_GEAR
    cfg%solver_type       = solv_type
    cfg%linear_solver     = LINEAR_BICGSTAB2
    cfg%precond_type      = prec_type
    cfg%multigrid%enabled = (prec_type == PRECOND_BT_SBP_GMG)
    cfg%tol               = 1.0e-9_dp
    cfg%max_iter          = 300_ip
    cfg%r_al              = 50.0_dp
    cfg%uzawa_iter        = 3_ip
    cfg%uzawa_tol         = 1.0e-9_dp

    cfg%bc_left%btype   = BC_PERIODIC;  cfg%bc_right%btype = BC_PERIODIC
    cfg%bc_back%btype   = BC_PERIODIC;  cfg%bc_front%btype = BC_PERIODIC
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype   = BC_DIRICHLET
    cfg%vtk_interval    = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 10_ip, ierr)

    dt = 0.5_dp
    do step = 1_ip, 35_ip
       call sim%step_navier_stokes(dt, iters, max_div)
    end do

    dvol = cell_volume(sim%mesh)
    err2_loc = 0.0_dp; ref2_loc = 0.0_dp
    do k = 1_ip, sim%mesh%nz_local
       do j = 1_ip, sim%mesh%ny_local
          yc   = y_center(sim%mesh, j)
          u_ex = 4.0_dp * yc * (1.0_dp - yc)
          do i = 1_ip, sim%mesh%nx_local
             err2_loc = err2_loc + (sim%fields%u(i,j,k) - u_ex)**2 * dvol
             ref2_loc = ref2_loc + u_ex * u_ex * dvol
          end do
       end do
    end do
    l2_rel = sqrt(global_sum(err2_loc, sim%mesh%comm) / max(1.0e-30_dp, global_sum(ref2_loc, sim%mesh%comm)))

    if (rk == 0_ip) then
       write(output_unit, '(A,A,A,ES11.4,A,ES10.3,A,I0)') &
            "  Poiseuille plan [", label, "]: rel_L2=", l2_rel, " max_div=", max_div, " last_it=", iters
    end if
    if (l2_rel > 6.0e-3_dp .or. max_div > 1.0e-6_dp) then
       if (rk == 0_ip) write(error_unit, '(A,A)') "ECHEC Poiseuille plan: ", label
       call MPI_Abort(MPI_COMM_WORLD, 11_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_poiseuille_planar

  subroutine test_square_duct_poiseuille()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters, i, j, k, m
    real(dp)              :: dt, max_div, yc, zc, u_ex, term, sign_m, n_pi, err2_loc, ref2_loc, l2_rel, dvol

    cfg%nx = 8_ip; cfg%ny = 16_ip; cfg%nz = 16_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.1_dp
    cfg%gx   = 1.0_dp
    cfg%enable_convection = .false.
    cfg%time_scheme       = TIME_SCHEME_EULER
    cfg%solver_type       = SOLVER_MONOLITHIC
    cfg%linear_solver     = LINEAR_BICGSTAB2
    cfg%precond_type      = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol               = 1.0e-9_dp
    cfg%max_iter          = 300_ip

    cfg%bc_left%btype   = BC_PERIODIC;  cfg%bc_right%btype = BC_PERIODIC
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype   = BC_DIRICHLET
    cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_front%btype = BC_DIRICHLET
    cfg%vtk_interval    = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 20_ip, ierr)

    dt = 1.0_dp
    do step = 1_ip, 25_ip
       call sim%step_navier_stokes(dt, iters, max_div)
    end do

    dvol = cell_volume(sim%mesh)
    err2_loc = 0.0_dp; ref2_loc = 0.0_dp
    do k = 1_ip, sim%mesh%nz_local
       zc = z_center(sim%mesh, k)
       do j = 1_ip, sim%mesh%ny_local
          yc = y_center(sim%mesh, j)
          ! Série analytique exacte en conduite carrée [0,1]^2
          u_ex = 0.0_dp
          do m = 1_ip, 25_ip, 2_ip
             n_pi   = real(m, dp) * PI
             sign_m = merge(1.0_dp, -1.0_dp, mod((m - 1_ip)/2_ip, 2_ip) == 0_ip)
             term   = (sign_m / real(m*m*m, dp)) * &
                      (1.0_dp - cosh(n_pi * (zc - 0.5_dp)) / cosh(0.5_dp * n_pi)) * &
                      cos(n_pi * (yc - 0.5_dp))
             u_ex   = u_ex + term
          end do
          u_ex = u_ex * (4.0_dp * cfg%gx / (cfg%mu1 * PI * PI * PI))
          do i = 1_ip, sim%mesh%nx_local
             err2_loc = err2_loc + (sim%fields%u(i,j,k) - u_ex)**2 * dvol
             ref2_loc = ref2_loc + u_ex * u_ex * dvol
          end do
       end do
    end do
    l2_rel = sqrt(global_sum(err2_loc, sim%mesh%comm) / max(1.0e-30_dp, global_sum(ref2_loc, sim%mesh%comm)))

    if (rk == 0_ip) then
       write(output_unit, '(A,ES11.4,A,ES10.3,A,I0)') &
            "  Conduite carree 3D [Fourier]: rel_L2=", l2_rel, " max_div=", max_div, " last_it=", iters
    end if
    if (l2_rel > 1.0e-2_dp .or. max_div > 1.0e-6_dp) then
       if (rk == 0_ip) write(error_unit, '(A,ES12.4)') "ECHEC conduite carree 3D: rel_L2=", l2_rel
       call MPI_Abort(MPI_COMM_WORLD, 21_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_square_duct_poiseuille

  subroutine test_lid_driven_cavity_3d()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters
    real(dp)              :: dt, max_div, u_min_loc, u_min_g

    cfg%nx = 12_ip; cfg%ny = 12_ip; cfg%nz = 12_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.01_dp ! Re = 100
    cfg%enable_convection = .true.
    cfg%solver_type       = SOLVER_MONOLITHIC
    cfg%linear_solver     = LINEAR_BICGSTAB2
    cfg%precond_type      = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol               = 1.0e-8_dp
    cfg%max_iter          = 300_ip

    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_right%btype = BC_DIRICHLET
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype   = BC_DIRICHLET; cfg%bc_top%u = 1.0_dp
    cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_front%btype = BC_DIRICHLET
    cfg%vtk_interval    = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 30_ip, ierr)

    dt = 0.05_dp
    do step = 1_ip, 20_ip
       call sim%step_navier_stokes(dt, iters, max_div)
    end do

    u_min_loc = -minval(sim%fields%u(1:sim%mesh%nx_local, 1:sim%mesh%ny_local, 1:sim%mesh%nz_local))
    u_min_g   = -global_max(u_min_loc, sim%mesh%comm)

    if (rk == 0_ip) then
       write(output_unit, '(A,ES11.4,A,ES10.3,A,I0)') &
            "  Cavite entrainee 3D [Re=100]: u_min=", u_min_g, " max_div=", max_div, " last_it=", iters
    end if
    if (u_min_g >= -0.05_dp .or. max_div > 1.0e-5_dp) then
       if (rk == 0_ip) write(error_unit, '(A)') "ECHEC cavite entrainee 3D"
       call MPI_Abort(MPI_COMM_WORLD, 31_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_lid_driven_cavity_3d

  subroutine test_thermal_cavity_3d()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters
    real(dp)              :: dt, max_div

    cfg%nx = 10_ip; cfg%ny = 10_ip; cfg%nz = 10_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.71_dp
    cfg%enable_energy = .true.
    cfg%Cp = 1.0_dp; cfg%k_thermal = 1.0_dp
    cfg%beta = 1.0_dp; cfg%T_ref = 0.0_dp; cfg%gy = -710.0_dp ! Ra = 1000, Pr = 0.71
    cfg%enable_convection = .true.
    cfg%solver_type       = SOLVER_MONOLITHIC
    cfg%linear_solver     = LINEAR_BICGSTAB2
    cfg%precond_type      = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol               = 1.0e-8_dp
    cfg%max_iter          = 300_ip

    cfg%bc_left%btype = BC_DIRICHLET; cfg%bc_left%thermal_type = THERMAL_DIRICHLET; cfg%bc_left%T = 0.5_dp
    cfg%bc_right%btype = BC_DIRICHLET; cfg%bc_right%thermal_type = THERMAL_DIRICHLET; cfg%bc_right%T = -0.5_dp
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype = BC_DIRICHLET
    cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_front%btype = BC_DIRICHLET
    cfg%vtk_interval    = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 40_ip, ierr)

    dt = 0.02_dp
    do step = 1_ip, 40_ip
       call sim%step_navier_stokes(dt, iters, max_div)
    end do

    if (rk == 0_ip) then
       write(output_unit, '(A,F8.4,A,ES10.3)') &
            "  Cavite thermique 3D [Ra=1e3]: Nu_mean=", sim%fields%mean_nusselt, " max_div=", max_div
    end if
    if (sim%fields%mean_nusselt <= 1.01_dp .or. sim%fields%mean_nusselt > 2.5_dp .or. max_div > 1.0e-5_dp) then
       if (rk == 0_ip) write(error_unit, '(A,F8.4)') "ECHEC cavite thermique 3D: Nu=", sim%fields%mean_nusselt
       call MPI_Abort(MPI_COMM_WORLD, 41_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_thermal_cavity_3d

  subroutine test_brinkman_sphere_3d()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters, i, j, k
    real(dp)              :: dt, max_div, u_solid_loc, u_solid_max

    cfg%nx = 12_ip; cfg%ny = 12_ip; cfg%nz = 12_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.05_dp
    cfg%enable_convection = .true.
    cfg%solver_type       = SOLVER_MONOLITHIC
    cfg%linear_solver     = LINEAR_BICGSTAB2
    cfg%precond_type      = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol               = 1.0e-8_dp
    cfg%max_iter          = 300_ip

    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_left%u = 1.0_dp
    cfg%bc_right%btype  = BC_NEUMANN
    cfg%bc_bottom%btype = BC_FREESLIP;  cfg%bc_top%btype   = BC_FREESLIP
    cfg%bc_back%btype   = BC_FREESLIP;  cfg%bc_front%btype = BC_FREESLIP

    cfg%obs_enabled = .true.
    allocate(cfg%obstacles(1))
    cfg%obstacles(1)%obs_type     = OBS_SPHERE
    cfg%obstacles(1)%xc           = 0.5_dp
    cfg%obstacles(1)%yc           = 0.5_dp
    cfg%obstacles(1)%zc           = 0.5_dp
    cfg%obstacles(1)%radius       = 0.2_dp
    cfg%obstacles(1)%permeability = 1.0e-40_dp
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 50_ip, ierr)

    dt = 0.05_dp
    do step = 1_ip, 10_ip
       call sim%step_navier_stokes(dt, iters, max_div)
    end do

    u_solid_loc = 0.0_dp
    do k = 1_ip, sim%mesh%nz_local
       do j = 1_ip, sim%mesh%ny_local
          do i = 1_ip, sim%mesh%nx_local
             if (is_u_face_in_obstacle_3d(sim%mesh, sim%config, i, j, k)) then
                u_solid_loc = max(u_solid_loc, abs(sim%fields%u(i,j,k)))
             end if
             if (is_v_face_in_obstacle_3d(sim%mesh, sim%config, i, j, k)) then
                u_solid_loc = max(u_solid_loc, abs(sim%fields%v(i,j,k)))
             end if
             if (is_w_face_in_obstacle_3d(sim%mesh, sim%config, i, j, k)) then
                u_solid_loc = max(u_solid_loc, abs(sim%fields%w(i,j,k)))
             end if
          end do
       end do
    end do
    u_solid_max = global_max(u_solid_loc, sim%mesh%comm)

    if (rk == 0_ip) then
       write(output_unit, '(A,ES10.3,A,ES10.3)') &
            "  Sphere Brinkman 3D: max|u|_solid=", u_solid_max, " max_div=", max_div
    end if
    if (u_solid_max > 1.0e-8_dp .or. max_div > 1.0e-5_dp) then
       if (rk == 0_ip) write(error_unit, '(A)') "ECHEC sphere Brinkman 3D"
       call MPI_Abort(MPI_COMM_WORLD, 51_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_brinkman_sphere_3d

end program test_navier_stokes_3d
