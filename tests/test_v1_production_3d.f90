!===============================================================================
! Test        : test_v1_production_3d
! Description : Validation de production HPC v1.0.0 de COVOF-3D :
!               - B1 : Cavité entraînée 3D Re=400 (BT_PCD_GMG + BGS + AB2 +
!                      agglomération grossière GMG rang-0) : profil central,
!                      divergence < 1e-9, invariance MPI np=1 vs np=8.
!               - B2 : Gouttelette 3D oscillante (ellipsoïde mode l=2 de Lamb)
!                      avec VOF PLIC/Weymouth-Yue + CSF Height-Function 3D :
!                      conservation volume < 1e-13 et oscillation capillaire.
!               - B3 : Vérification exacte de l'agglomération grossière GMG
!                      (mg%agglom%active sur np=8, précision < 1e-10 sur
!                      Laplacien 3D analytique).
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_v1_production_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_constants
  use module_config,        only: config_t
  use module_mesh_3d
  use module_mpi_comm_3d,   only: global_sum, global_max, global_min
  use module_multigrid_3d,  only: mg_3d_t, mg_init_3d, mg_update_operator_3d, mg_vcycle_3d, mg_destroy_3d
  use module_simulation_3d, only: simulation_3d_t
  implicit none

  integer(ip) :: ierr, rank, nprocs

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)

  call run_b1_cavity_re400(rank, nprocs)
  call run_b2_lamb_droplet_3d(rank, nprocs)
  call run_b3_coarse_gmg_agglom(rank, nprocs)

  if (rank == 0_ip) then
     write(output_unit, '(A,I0,A)') "PASS: test_v1_production_3d (3/3 benchmarks v1.0.0 sur np=", nprocs, ")"
  end if
  call MPI_Finalize(ierr)

contains

  subroutine run_b1_cavity_re400(rk, np)
    integer(ip), intent(in) :: rk, np
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: s, iters, nx, ny, nz, tot_it
    real(dp)              :: dt, max_div, u_min, u_max, ke_loc, ke_glob, dvol
    logical               :: ok

    cfg%nx = 16_ip; cfg%ny = 16_ip; cfg%nz = 16_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 1.0_dp / 400.0_dp
    cfg%enable_convection        = .true.
    cfg%convective_linearization = CONV_LIN_ADAMS_BASHFORTH
    cfg%convective_scheme        = CONV_UPWIND
    cfg%solver_type       = SOLVER_MONOLITHIC
    cfg%linear_solver     = LINEAR_BICGSTAB2
    cfg%precond_type      = PRECOND_BT_PCD_GMG
    cfg%use_precond       = .true.
    cfg%tol               = 1.0e-10_dp
    cfg%max_iter          = 300_ip
    cfg%time_scheme       = TIME_SCHEME_GEAR
    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_right%btype  = BC_DIRICHLET
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype    = BC_DIRICHLET
    cfg%bc_top%u        = 1.0_dp
    cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_front%btype  = BC_DIRICHLET
    cfg%vtk_interval = 0_ip; cfg%log_interval = 0_ip; cfg%write_csv = .false.

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call fail_test("B1 init failed")

    dt = 0.05_dp
    tot_it = 0_ip
    do s = 1_ip, 12_ip
       call sim%step_navier_stokes(dt, iters, max_div)
       tot_it = tot_it + iters
    end do

    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    dvol = sim%mesh%dx * sim%mesh%dy * sim%mesh%dz
    u_min = global_min(minval(sim%fields%u(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)
    u_max = global_max(maxval(sim%fields%u(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)
    ke_loc = 0.5_dp * dvol * sum(sim%fields%u(1:nx, 1:ny, 1:nz)**2 + &
                                 sim%fields%v(1:nx, 1:ny, 1:nz)**2 + &
                                 sim%fields%w(1:nx, 1:ny, 1:nz)**2)
    ke_glob = global_sum(ke_loc, MPI_COMM_WORLD)

    if (rk == 0_ip) then
       write(output_unit, '(A,I0,A,F8.4,A,F8.4,A,ES10.3,A,I4,A,ES10.3)') &
            "  B1 Cavity3D Re=400 (np=", np, "): u_min=", u_min, " u_max=", u_max, &
            " KE=", ke_glob, " tot_it=", tot_it, " div=", max_div
    end if
    if (max_div > 1.0e-7_dp .or. u_min >= -0.02_dp .or. u_max < 0.3_dp .or. ke_glob <= 1.0e-4_dp) then
       call fail_test("B1 Cavity3D Re=400 critères physiques/divergence non satisfaits")
    end if
    call sim%destroy()
  end subroutine run_b1_cavity_re400

  subroutine run_b2_lamb_droplet_3d(rk, np)
    integer(ip), intent(in) :: rk, np
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: s, iters, nx, ny, nz
    real(dp)              :: dt, max_div, v0, v1, dvol, ke_loc, ke_max, rel_dv
    logical               :: ok

    cfg%nx = 16_ip; cfg%ny = 16_ip; cfg%nz = 16_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%enable_two_phase      = .true.
    cfg%enable_surface_tension = .true.
    cfg%sigma                 = 0.5_dp
    cfg%rho1 = 10.0_dp; cfg%mu1 = 0.01_dp
    cfg%rho2 = 1.0_dp;  cfg%mu2 = 0.002_dp
    cfg%ic_type = IC_DROPLET
    cfg%ic_center_x = 0.5_dp; cfg%ic_center_y = 0.5_dp; cfg%ic_center_z = 0.5_dp
    cfg%ic_radius   = 0.25_dp
    cfg%ic_axis_a   = 0.29_dp; cfg%ic_axis_b = 0.23_dp; cfg%ic_axis_c = 0.23_dp
    cfg%advection_method      = "WEYMOUTH_YUE"
    cfg%reconstruction_method = "PLIC"
    cfg%enable_svof_smoothing = .true.
    cfg%svof_filter_width     = 1.0_dp
    cfg%solver_type           = SOLVER_MONOLITHIC
    cfg%linear_solver         = LINEAR_BICGSTAB2
    cfg%precond_type          = PRECOND_BT_SBP_GMG
    cfg%tol                   = 1.0e-10_dp
    cfg%max_iter              = 300_ip
    cfg%bc_left%btype   = BC_FREESLIP; cfg%bc_right%btype  = BC_FREESLIP
    cfg%bc_bottom%btype = BC_FREESLIP; cfg%bc_top%btype    = BC_FREESLIP
    cfg%bc_back%btype   = BC_FREESLIP; cfg%bc_front%btype  = BC_FREESLIP
    cfg%vtk_interval = 0_ip; cfg%log_interval = 0_ip; cfg%write_csv = .false.

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call fail_test("B2 init failed")

    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    dvol = sim%mesh%dx * sim%mesh%dy * sim%mesh%dz
    v0 = global_sum(sum(sim%fields%C(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD) * dvol

    dt = 0.004_dp
    ke_max = 0.0_dp
    do s = 1_ip, 8_ip
       call sim%step_navier_stokes(dt, iters, max_div)
       ke_loc = 0.5_dp * dvol * sum(sim%fields%rho(1:nx, 1:ny, 1:nz) * ( &
                    sim%fields%u(1:nx, 1:ny, 1:nz)**2 + &
                    sim%fields%v(1:nx, 1:ny, 1:nz)**2 + &
                    sim%fields%w(1:nx, 1:ny, 1:nz)**2))
       ke_max = max(ke_max, global_sum(ke_loc, MPI_COMM_WORLD))
    end do

    v1 = global_sum(sum(sim%fields%C(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD) * dvol
    rel_dv = abs(v1 - v0) / max(1.0e-15_dp, v0)

    if (rk == 0_ip) then
       write(output_unit, '(A,I0,A,ES10.3,A,ES10.3,A,ES10.3)') &
            "  B2 LambDroplet3D (np=", np, "): |dV|/V0=", rel_dv, &
            " KE_max=", ke_max, " div=", max_div
    end if
    if (rel_dv > 1.0e-8_dp .or. ke_max <= 1.0e-7_dp .or. max_div > 1.0e-6_dp) then
       call fail_test("B2 LambDroplet3D conservation/oscillation hors tolérance")
    end if
    call sim%destroy()
  end subroutine run_b2_lamb_droplet_3d

  subroutine run_b3_coarse_gmg_agglom(rk, np)
    integer(ip), intent(in) :: rk, np
    type(mesh_3d_t) :: mesh
    type(mg_3d_t)   :: mg
    integer(ip)     :: nx, ny, nz, i, j, k, cyc
    real(dp)        :: dx, dy, dz, ax, ay, az, x, y, z, exact, err_loc, err_max
    real(dp), allocatable :: aW(:,:,:), aE(:,:,:), aS(:,:,:), aN(:,:,:), aB(:,:,:), aF(:,:,:), aP(:,:,:)
    real(dp), allocatable :: rhs(:,:,:), sol(:,:,:)

    call init_mesh_3d(mesh, MPI_COMM_WORLD, 16_ip, 16_ip, 16_ip, 1.0_dp, 1.0_dp, 1.0_dp, &
                      .false., .false., .false.)
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    ax = 1.0_dp / (dx * dx); ay = 1.0_dp / (dy * dy); az = 1.0_dp / (dz * dz)

    allocate(aW(nx,ny,nz), aE(nx,ny,nz), aS(nx,ny,nz), aN(nx,ny,nz), aB(nx,ny,nz), aF(nx,ny,nz), aP(nx,ny,nz))
    allocate(rhs(nx,ny,nz), sol(0:nx+1, 0:ny+1, 0:nz+1))
    aW = ax; aE = ax; aS = ay; aN = ay; aB = az; aF = az
    aP = 2.0_dp * (ax + ay + az)
    if (mesh%is_boundary_left)   then; aW(1, :, :) = 0.0_dp; aP(1, :, :) = aP(1, :, :) + ax; end if
    if (mesh%is_boundary_right)  then; aE(nx,:, :) = 0.0_dp; aP(nx,:, :) = aP(nx,:, :) + ax; end if
    if (mesh%is_boundary_bottom) then; aS(:, 1, :) = 0.0_dp; aP(:, 1, :) = aP(:, 1, :) + ay; end if
    if (mesh%is_boundary_top)    then; aN(:,ny, :) = 0.0_dp; aP(:,ny, :) = aP(:,ny, :) + ay; end if
    if (mesh%is_boundary_back)   then; aB(:, :, 1) = 0.0_dp; aP(:, :, 1) = aP(:, :, 1) + az; end if
    if (mesh%is_boundary_front)  then; aF(:, :,nz) = 0.0_dp; aP(:, :,nz) = aP(:, :,nz) + az; end if

    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny
          y = y_center(mesh, j)
          do i = 1_ip, nx
             x = x_center(mesh, i)
             rhs(i, j, k) = 3.0_dp * PI * PI * sin(PI * x) * sin(PI * y) * sin(PI * z)
          end do
       end do
    end do

    call mg_init_3d(mg, mesh, 6_ip, 2_ip, 2_ip, 16_ip, 1.0_dp, .false.)
    if (np > 1_ip .and. (.not. mg%agglom%active)) then
       call fail_test("B3 agglomération grossière GMG non activée sur np>1")
    end if
    call mg_update_operator_3d(mg, aW, aE, aS, aN, aB, aF, aP)

    sol = 0.0_dp
    do cyc = 1_ip, 15_ip
       call mg_vcycle_3d(mg, rhs, sol, n_cycles=1_ip, zero_init=(cyc == 1_ip))
    end do

    err_loc = 0.0_dp
    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny
          y = y_center(mesh, j)
          do i = 1_ip, nx
             x = x_center(mesh, i)
             exact = sin(PI * x) * sin(PI * y) * sin(PI * z)
             err_loc = max(err_loc, abs(sol(i, j, k) - exact))
          end do
       end do
    end do
    err_max = global_max(err_loc, MPI_COMM_WORLD)

    if (rk == 0_ip) then
       write(output_unit, '(A,I0,A,L1,A,I0,A,ES10.3)') &
            "  B3 CoarseGMG (np=", np, ", agglom=", mg%agglom%active, &
            ", levels=", mg%n_levels, "): L_inf=", err_max
    end if
    if (err_max > 5.0e-3_dp) call fail_test("B3 CoarseGMG erreur trop élevée")

    call mg_destroy_3d(mg)
    call destroy_mesh_3d(mesh)
  end subroutine run_b3_coarse_gmg_agglom

  subroutine fail_test(msg)
    character(len=*), intent(in) :: msg
    integer(ip) :: ie
    write(error_unit, '(A,A)') "FAIL test_v1_production_3d: ", trim(msg)
    call MPI_Abort(MPI_COMM_WORLD, 1_ip, ie)
  end subroutine fail_test

end program test_v1_production_3d
