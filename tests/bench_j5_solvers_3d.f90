!===============================================================================
! Benchmark   : bench_j5_solvers_3d
! Description : Batterie de confrontation J5 (Semaine 1) des solveurs,
!               préconditionneurs, temps de calcul et benchmarks physiques 3D :
!               - Mode --quick    : CTest rapide (elliptique 32^3 + matrice 16^3)
!               - Mode --elliptic : Poisson 3D 32^3 & 64^3 (PCG+GMG vs Jacobi)
!               - Mode --matrix   : 8 couples Solveur x Precond sur cavité 3D 32^3
!               - Mode --grid64   : Confrontation 64^3 (>1M DDLs) en Release
!               - Mode --validate : LDC 3D Re=100, Cavité thermique Ra=1e4,
!                                   Sphère Darcy-Brinkman Re=20 (Cd)
!               - Mode --full     : Exécute elliptic + matrix + validate + grid64
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program bench_j5_solvers_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,         only: dp, ip
  use module_constants
  use module_config,            only: config_t
  use module_mesh_3d
  use module_mpi_comm_3d,       only: global_sum, global_max
  use module_navier_stokes_3d,  only: get_u_brinkman_coeff_3d
  use module_linear_solvers_3d, only: solve_poisson_3d
  use module_simulation_3d,     only: simulation_3d_t
  implicit none

  integer(ip)       :: ierr, rk, sz, argc
  character(len=64) :: mode_arg

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rk, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, sz, ierr)

  mode_arg = "--quick"
  argc = command_argument_count()
  if (argc >= 1_ip) call get_command_argument(1_ip, mode_arg)

  if (rk == 0_ip) then
     write(output_unit, '(A)') "=============================================================================="
     write(output_unit, '(A,A,A,I0)') " COVOF-3D J5 Benchmark Suite | mode=", trim(mode_arg), " | MPI np=", sz
     write(output_unit, '(A)') "=============================================================================="
  end if

  select case (trim(mode_arg))
  case ("--quick")
     call run_elliptic_confrontation(32_ip, .false.)
     call run_solver_matrix(16_ip, 8_ip)
  case ("--elliptic")
     call run_elliptic_confrontation(32_ip, .true.)
     call run_elliptic_confrontation(64_ip, .true.)
  case ("--matrix")
     call run_solver_matrix(32_ip, 10_ip)
  case ("--grid64")
     call run_grid64_confrontation(5_ip)
  case ("--validate")
     call run_j5_physics_validation()
  case ("--full")
     call run_elliptic_confrontation(32_ip, .true.)
     call run_elliptic_confrontation(64_ip, .true.)
     call run_solver_matrix(32_ip, 10_ip)
     call run_j5_physics_validation()
     call run_grid64_confrontation(5_ip)
  case default
     if (rk == 0_ip) write(error_unit, '(A,A)') "Mode inconnu: ", trim(mode_arg)
     call MPI_Abort(MPI_COMM_WORLD, 1_ip, ierr)
  end select

  if (rk == 0_ip) write(output_unit, '(A,A,A,I0,A)') "PASS: bench_j5_solvers_3d [", trim(mode_arg), ", np=", sz, "]"
  call MPI_Finalize(ierr)

contains

  !=============================================================================
  ! Batterie A : Confrontation Elliptique 3D (PCG+GMG vs PCG+Jacobi)
  !=============================================================================
  subroutine run_elliptic_confrontation(ng, do_jacobi)
    integer(ip), intent(in) :: ng
    logical,     intent(in) :: do_jacobi

    type(mesh_3d_t) :: mesh
    integer(ip)     :: i, j, k, nx, ny, nz, it_mg, it_jac
    real(dp)        :: dx, dy, dz, ax, ay, az, dvol, xc, yc, zc, ex
    real(dp)        :: c_x, c_y, c_z, t0, t1, t_mg, t_jac, l2_mg, l2_jac, err2_loc
    real(dp), allocatable :: aW(:,:,:), aE(:,:,:), aS(:,:,:), aN(:,:,:), aB(:,:,:), aF(:,:,:), aP(:,:,:)
    real(dp), allocatable :: rhs(:,:,:), sol(:,:,:)

    call init_mesh_3d(mesh, MPI_COMM_WORLD, ng, ng, ng, 1.0_dp, 1.0_dp, 1.0_dp, .false., .false., .false.)
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    ax = dy*dz; ay = dx*dz; az = dx*dy; dvol = dx*dy*dz
    c_x = ax / dx; c_y = ay / dy; c_z = az / dz

    allocate(aW(nx,ny,nz), aE(nx,ny,nz), aS(nx,ny,nz), aN(nx,ny,nz), aB(nx,ny,nz), aF(nx,ny,nz), aP(nx,ny,nz))
    allocate(rhs(nx,ny,nz), sol(0:nx+1, 0:ny+1, 0:nz+1))

    do k = 1_ip, nz
       zc = z_center(mesh, k)
       do j = 1_ip, ny
          yc = y_center(mesh, j)
          do i = 1_ip, nx
             xc = x_center(mesh, i)
             aW(i,j,k) = merge(0.0_dp, c_x, i == 1_ip .and. mesh%is_boundary_left)
             aE(i,j,k) = merge(0.0_dp, c_x, i == nx   .and. mesh%is_boundary_right)
             aS(i,j,k) = merge(0.0_dp, c_y, j == 1_ip .and. mesh%is_boundary_bottom)
             aN(i,j,k) = merge(0.0_dp, c_y, j == ny   .and. mesh%is_boundary_top)
             aB(i,j,k) = merge(0.0_dp, c_z, k == 1_ip .and. mesh%is_boundary_back)
             aF(i,j,k) = merge(0.0_dp, c_z, k == nz   .and. mesh%is_boundary_front)
             aP(i,j,k) = aW(i,j,k) + aE(i,j,k) + aS(i,j,k) + aN(i,j,k) + aB(i,j,k) + aF(i,j,k)
             if (i == 1_ip .and. mesh%is_boundary_left)   aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_x
             if (i == nx   .and. mesh%is_boundary_right)  aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_x
             if (j == 1_ip .and. mesh%is_boundary_bottom) aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_y
             if (j == ny   .and. mesh%is_boundary_top)    aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_y
             if (k == 1_ip .and. mesh%is_boundary_back)   aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_z
             if (k == nz   .and. mesh%is_boundary_front)  aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_z
             rhs(i,j,k) = 3.0_dp * PI * PI * sin(PI * xc) * sin(PI * yc) * sin(PI * zc) * dvol
          end do
       end do
    end do

    sol = 0.0_dp
    call MPI_Barrier(mesh%comm, ierr)
    t0 = MPI_Wtime()
    call solve_poisson_3d(mesh, aW, aE, aS, aN, aB, aF, aP, rhs, sol, 1.0e-10_dp, 1000_ip, it_mg, .false., .true.)
    call MPI_Barrier(mesh%comm, ierr)
    t1 = MPI_Wtime()
    t_mg = t1 - t0

    err2_loc = 0.0_dp
    do k = 1_ip, nz
       zc = z_center(mesh, k)
       do j = 1_ip, ny
          yc = y_center(mesh, j)
          do i = 1_ip, nx
             xc = x_center(mesh, i)
             ex = sin(PI * xc) * sin(PI * yc) * sin(PI * zc)
             err2_loc = err2_loc + (sol(i,j,k) - ex)**2 * dvol
          end do
       end do
    end do
    l2_mg = sqrt(global_sum(err2_loc, mesh%comm))

    if (do_jacobi) then
       sol = 0.0_dp
       call MPI_Barrier(mesh%comm, ierr)
       t0 = MPI_Wtime()
       call solve_poisson_3d(mesh, aW, aE, aS, aN, aB, aF, aP, rhs, sol, 1.0e-10_dp, 1000_ip, it_jac, .false., .false.)
       call MPI_Barrier(mesh%comm, ierr)
       t1 = MPI_Wtime()
       t_jac = t1 - t0

       err2_loc = 0.0_dp
       do k = 1_ip, nz
          zc = z_center(mesh, k)
          do j = 1_ip, ny
             yc = y_center(mesh, j)
             do i = 1_ip, nx
                xc = x_center(mesh, i)
                ex = sin(PI * xc) * sin(PI * yc) * sin(PI * zc)
                err2_loc = err2_loc + (sol(i,j,k) - ex)**2 * dvol
             end do
          end do
       end do
       l2_jac = sqrt(global_sum(err2_loc, mesh%comm))
       if (rk == 0_ip) then
          write(output_unit, '(A,I0,A,I0,A,F8.2,A,ES10.3,A,I0,A,F8.2,A,F6.2,A)') &
               "[ELLIPTIC ", ng, "^3] PCG+GMG: it=", it_mg, " t=", t_mg*1.0e3_dp, "ms L2=", l2_mg, &
               " | PCG+Jacobi: it=", it_jac, " t=", t_jac*1.0e3_dp, "ms | speedup=", t_jac / max(1.0e-9_dp, t_mg), "x"
       end if
       if (abs(l2_mg - l2_jac) > 1.0e-7_dp) call MPI_Abort(MPI_COMM_WORLD, 2_ip, ierr)
    else
       if (rk == 0_ip) then
          write(output_unit, '(A,I0,A,I0,A,F8.2,A,ES10.3)') &
               "[ELLIPTIC ", ng, "^3] PCG+GMG: it=", it_mg, " t=", t_mg*1.0e3_dp, "ms L2=", l2_mg
       end if
    end if

    call destroy_mesh_3d(mesh)
  end subroutine run_elliptic_confrontation

  !=============================================================================
  ! Helper : lance un couple (Solveur, Krylov, Préconditionneur) sur Cavité 3D
  !=============================================================================
  subroutine run_one_cavity_config(ng, n_steps, dt, reynolds, solv_t, lin_t, prec_t, label)
    integer(ip),      intent(in) :: ng, n_steps, solv_t, lin_t, prec_t
    real(dp),         intent(in) :: dt, reynolds
    character(len=*), intent(in) :: label

    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters, sum_iters
    real(dp)              :: t0, t1, elapsed, max_div, u_min_loc, u_min_g

    cfg%nx = ng; cfg%ny = ng; cfg%nz = ng
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 1.0_dp / reynolds
    cfg%enable_convection = .true.
    cfg%time_scheme       = TIME_SCHEME_GEAR
    cfg%solver_type       = solv_t
    cfg%linear_solver     = lin_t
    cfg%precond_type      = prec_t
    cfg%multigrid%enabled = (prec_t == PRECOND_BT_SBP_GMG)
    cfg%tol               = 1.0e-7_dp
    cfg%max_iter          = 400_ip
    cfg%r_al              = 10.0_dp
    cfg%adaptative_al     = (solv_t == SOLVER_AAL)
    cfg%k_aal             = 100.0_dp
    cfg%uzawa_iter        = 3_ip
    cfg%uzawa_tol         = 1.0e-7_dp

    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_right%btype = BC_DIRICHLET
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype   = BC_DIRICHLET; cfg%bc_top%u = 1.0_dp
    cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_front%btype = BC_DIRICHLET
    cfg%vtk_interval    = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 10_ip, ierr)

    sum_iters = 0_ip
    max_div   = 0.0_dp
    call MPI_Barrier(sim%mesh%comm, ierr)
    t0 = MPI_Wtime()
    do step = 1_ip, n_steps
       call sim%step_navier_stokes(dt, iters, max_div)
       sum_iters = sum_iters + iters
    end do
    call MPI_Barrier(sim%mesh%comm, ierr)
    t1 = MPI_Wtime()
    elapsed = t1 - t0

    u_min_loc = -minval(sim%fields%u(1:sim%mesh%nx_local, 1:sim%mesh%ny_local, 1:sim%mesh%nz_local))
    u_min_g   = -global_max(u_min_loc, sim%mesh%comm)

    if (rk == 0_ip) then
       write(output_unit, '(A28,A,F7.2,A,F8.3,A,F8.2,A,ES9.2,A,F9.5)') &
            adjustl(label), " | avg_it=", real(sum_iters, dp)/real(n_steps, dp), &
            " | tot=", elapsed, "s | ", (elapsed/real(n_steps, dp))*1.0e3_dp, " ms/step | div=", &
            max_div, " | u_min=", u_min_g
    end if
    call sim%destroy()
  end subroutine run_one_cavity_config

  !=============================================================================
  ! Batterie B : Matrice complète des 8 couples Solveur x Préconditionneur
  !=============================================================================
  subroutine run_solver_matrix(ng, n_steps)
    integer(ip), intent(in) :: ng, n_steps

    if (rk == 0_ip) then
       write(output_unit, '(A)') "------------------------------------------------------------------------------"
       write(output_unit, '(A,I0,A,I0,A)') &
            " [BATTERIE B] Confrontation 8 couples sur Cavite 3D Re=100 (", ng, "^3, ", n_steps, " pas)"
       write(output_unit, '(A)') "------------------------------------------------------------------------------"
    end if

    call run_one_cavity_config(ng, n_steps, 0.05_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_BICGSTAB2, PRECOND_BT_SBP_GMG, "1. MONO + BiCGSTAB2 + BT-GMG")
    call run_one_cavity_config(ng, n_steps, 0.05_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_BICGSTAB2, PRECOND_BLOCK_TRIANGULAR, "2. MONO + BiCGSTAB2 + BT-RB ")
    call run_one_cavity_config(ng, n_steps, 0.05_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_GMRES, PRECOND_BT_SBP_GMG, "3. MONO + GMRES(30) + BT-GMG")
    call run_one_cavity_config(ng, n_steps, 0.05_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_BICGSTAB, PRECOND_BT_SBP_GMG, "4. MONO + BiCGSTAB  + BT-GMG")
    call run_one_cavity_config(ng, n_steps, 0.05_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_BICGSTAB2, PRECOND_RB_SSOR, "5. MONO + BiCGSTAB2 + RBSSOR")
    call run_one_cavity_config(ng, n_steps, 0.05_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_BICGSTAB2, PRECOND_JACOBI, "6. MONO + BiCGSTAB2 + JACOBI")
    call run_one_cavity_config(ng, n_steps, 0.05_dp, 100.0_dp, &
         SOLVER_STANDARD_PROJECTION, LINEAR_BICGSTAB2, PRECOND_BT_SBP_GMG, "7. STD_PROJ + BiCG2 + GMG   ")
    call run_one_cavity_config(ng, n_steps, 0.05_dp, 100.0_dp, &
         SOLVER_AAL, LINEAR_BICGSTAB2, PRECOND_RB_SSOR, "8. AAL + BiCGSTAB2  + RBSSOR")
  end subroutine run_solver_matrix

  !=============================================================================
  ! Batterie D : Confrontation 64^3 (262 144 mailles, > 1.05M DDLs monolithiques)
  !=============================================================================
  subroutine run_grid64_confrontation(n_steps)
    integer(ip), intent(in) :: n_steps

    if (rk == 0_ip) then
       write(output_unit, '(A)') "------------------------------------------------------------------------------"
       write(output_unit, '(A,I0,A,I0,A)') &
            " [BATTERIE D] Confrontation 64^3 (>1.05M DDLs, ", n_steps, " pas, np=", sz, ")"
       write(output_unit, '(A)') "------------------------------------------------------------------------------"
    end if

    call run_one_cavity_config(64_ip, n_steps, 0.025_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_BICGSTAB2, PRECOND_BT_SBP_GMG, "1. MONO + BiCGSTAB2 + BT-GMG")
    call run_one_cavity_config(64_ip, n_steps, 0.025_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_BICGSTAB,  PRECOND_BT_SBP_GMG, "2. MONO + BiCGSTAB  + BT-GMG")
    call run_one_cavity_config(64_ip, n_steps, 0.025_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_GMRES,     PRECOND_BT_SBP_GMG, "3. MONO + GMRES(30) + BT-GMG")
    call run_one_cavity_config(64_ip, n_steps, 0.025_dp, 100.0_dp, &
         SOLVER_MONOLITHIC, LINEAR_BICGSTAB2, PRECOND_BLOCK_TRIANGULAR, "4. MONO + BiCGSTAB2 + BT-RB ")
    call run_one_cavity_config(64_ip, n_steps, 0.025_dp, 100.0_dp, &
         SOLVER_STANDARD_PROJECTION, LINEAR_BICGSTAB2, PRECOND_BT_SBP_GMG, "5. STD_PROJ + BiCG2 + GMG   ")
  end subroutine run_grid64_confrontation

  !=============================================================================
  ! Batterie C : Validation Quantitative Littérature 3D (J5)
  !=============================================================================
  subroutine run_j5_physics_validation()
    if (rk == 0_ip) then
       write(output_unit, '(A)') "------------------------------------------------------------------------------"
       write(output_unit, '(A)') " [BATTERIE C] Validation Quantitative J5 (LDC 3D, Cavite Ra=1e4, Sphere Cd)"
       write(output_unit, '(A)') "------------------------------------------------------------------------------"
    end if

    call validate_ldc_re100_32()
    call validate_thermal_ra1e4()
    call validate_brinkman_sphere_cd()
  end subroutine run_j5_physics_validation

  ! V1 : Cavité entraînée 3D Re=100 sur 32^3 vs Albensoeder & Kuhlmann (2005)
  subroutine validate_ldc_re100_32()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters, i, j, k, ig, kg
    real(dp)              :: dt, max_div, diff_loc, diff_g, t0, t1
    real(dp)              :: u_min_mid_loc, u_min_mid, u_val

    cfg%nx = 32_ip; cfg%ny = 32_ip; cfg%nz = 32_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.01_dp ! Re = 100
    cfg%enable_convection = .true.
    cfg%convective_scheme = CONV_CENTERED
    cfg%time_scheme       = TIME_SCHEME_GEAR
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
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 20_ip, ierr)

    dt = 0.1_dp
    t0 = MPI_Wtime()
    do step = 1_ip, 80_ip
       call sim%step_navier_stokes(dt, iters, max_div)
       diff_loc = maxval(abs(sim%fields%u(1:sim%mesh%nx_local, 1:sim%mesh%ny_local, 1:sim%mesh%nz_local) - &
                             sim%fields%u_old(1:sim%mesh%nx_local, 1:sim%mesh%ny_local, 1:sim%mesh%nz_local)))
       diff_g   = global_max(diff_loc, sim%mesh%comm)
       if (step > 10_ip .and. diff_g < 1.0e-5_dp) exit
    end do
    t1 = MPI_Wtime()

    ! Minimum de u sur la ligne médiane (x = 0.5 -> face ig=17, z = 0.5 -> moyenne kg=16,17)
    u_min_mid_loc = 0.0_dp
    do k = 1_ip, sim%mesh%nz_local
       kg = sim%mesh%k_start_global + k - 1_ip
       if (kg == 16_ip .or. kg == 17_ip) then
          do i = 1_ip, sim%ns_solver%u_nx
             ig = sim%mesh%i_start_global + i - 1_ip
             if (ig == 17_ip) then
                do j = 1_ip, sim%mesh%ny_local
                   u_val = -sim%fields%u(i, j, k)
                   u_min_mid_loc = max(u_min_mid_loc, u_val)
                end do
             end if
          end do
       end if
    end do
    u_min_mid = -global_max(u_min_mid_loc, sim%mesh%comm)

    if (rk == 0_ip) then
       write(output_unit, '(A,F8.5,A,I0,A,F6.2,A,ES9.2)') &
            "  [V1 LDC 3D Re=100, 32^3] u_min(x=0.5,z=0.5)=", u_min_mid, &
            " (ref AK05: -0.215) | steps=", step, " t=", t1-t0, "s | div=", max_div
    end if
    if (abs(u_min_mid + 0.215_dp) > 0.015_dp) then
       if (rk == 0_ip) write(error_unit, '(A,F8.5)') "ECHEC V1 LDC 3D Re=100: u_min=", u_min_mid
       call MPI_Abort(MPI_COMM_WORLD, 21_ip, ierr)
    end if
    call sim%destroy()
  end subroutine validate_ldc_re100_32

  ! V2 : Cavité différentiellement chauffée 3D Ra=1e4, Pr=0.71 vs Tric et al. (2000)
  subroutine validate_thermal_ra1e4()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters
    real(dp)              :: dt, max_div, diff_loc, diff_g, t0, t1, nu_val

    cfg%nx = 24_ip; cfg%ny = 24_ip; cfg%nz = 24_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.71_dp
    cfg%enable_energy = .true.
    cfg%Cp = 1.0_dp; cfg%k_thermal = 1.0_dp
    cfg%beta = 1.0_dp; cfg%T_ref = 0.0_dp; cfg%gy = -7100.0_dp ! Ra = 1e4, Pr = 0.71
    cfg%enable_convection = .true.
    cfg%convective_scheme = CONV_CENTERED
    cfg%time_scheme       = TIME_SCHEME_GEAR
    cfg%solver_type       = SOLVER_MONOLITHIC
    cfg%linear_solver     = LINEAR_BICGSTAB2
    cfg%precond_type      = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol               = 1.0e-8_dp
    cfg%max_iter          = 300_ip

    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_left%thermal_type  = THERMAL_DIRICHLET; cfg%bc_left%T  =  0.5_dp
    cfg%bc_right%btype  = BC_DIRICHLET; cfg%bc_right%thermal_type = THERMAL_DIRICHLET; cfg%bc_right%T = -0.5_dp
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype          = BC_DIRICHLET
    cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_front%btype        = BC_DIRICHLET
    cfg%vtk_interval    = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 30_ip, ierr)

    dt = 0.01_dp
    t0 = MPI_Wtime()
    do step = 1_ip, 150_ip
       call sim%step_navier_stokes(dt, iters, max_div)
       diff_loc = maxval(abs(sim%fields%T(1:sim%mesh%nx_local, 1:sim%mesh%ny_local, 1:sim%mesh%nz_local) - &
                             sim%fields%T_old(1:sim%mesh%nx_local, 1:sim%mesh%ny_local, 1:sim%mesh%nz_local)))
       diff_g   = global_max(diff_loc, sim%mesh%comm)
       if (step > 20_ip .and. diff_g < 1.0e-5_dp) exit
    end do
    t1 = MPI_Wtime()
    nu_val = sim%fields%mean_nusselt

    if (rk == 0_ip) then
       write(output_unit, '(A,F8.4,A,I0,A,F6.2,A,ES9.2)') &
            "  [V2 Thermique 3D Ra=1e4, 24^3] Nu_mean=", nu_val, &
            " (ref Tric00: 2.054) | steps=", step, " t=", t1-t0, "s | div=", max_div
    end if
    if (abs(nu_val - 2.054_dp) / 2.054_dp > 0.08_dp) then
       if (rk == 0_ip) write(error_unit, '(A,F8.4)') "ECHEC V2 Thermique 3D Ra=1e4: Nu=", nu_val
       call MPI_Abort(MPI_COMM_WORLD, 31_ip, ierr)
    end if
    call sim%destroy()
  end subroutine validate_thermal_ra1e4

  ! V3 : Sphère immergée Darcy-Brinkman 3D Re=20 (force de traînée pénalisée)
  subroutine validate_brinkman_sphere_cd()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: step, iters, i, j, k
    real(dp)              :: dt, max_div, dvol, f_drag_loc, f_drag, cd_num, cd_sn, radius, t0, t1

    radius = 0.2_dp ! Diamètre D = 0.4 m dans boîte [0,4] x [0,2] x [0,2] -> Re = rho*U*D/mu = 20
    cfg%nx = 48_ip; cfg%ny = 24_ip; cfg%nz = 24_ip
    cfg%lx = 4.0_dp; cfg%ly = 2.0_dp; cfg%lz = 2.0_dp
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.02_dp
    cfg%enable_convection = .true.
    cfg%convective_scheme = CONV_UPWIND
    cfg%time_scheme       = TIME_SCHEME_GEAR
    cfg%solver_type       = SOLVER_MONOLITHIC
    cfg%linear_solver     = LINEAR_BICGSTAB2
    cfg%precond_type      = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol               = 1.0e-8_dp
    cfg%max_iter          = 400_ip

    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_left%u = 1.0_dp
    cfg%bc_right%btype  = BC_NEUMANN
    cfg%bc_bottom%btype = BC_FREESLIP;  cfg%bc_top%btype   = BC_FREESLIP
    cfg%bc_back%btype   = BC_FREESLIP;  cfg%bc_front%btype = BC_FREESLIP

    cfg%obs_enabled = .true.
    allocate(cfg%obstacles(1))
    cfg%obstacles(1)%obs_type     = OBS_SPHERE
    cfg%obstacles(1)%xc           = 1.2_dp
    cfg%obstacles(1)%yc           = 1.0_dp
    cfg%obstacles(1)%zc           = 1.0_dp
    cfg%obstacles(1)%radius       = radius
    cfg%obstacles(1)%permeability = 1.0e-6_dp ! Pénalisation Darcy-Brinkman (Angot 1999)
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 40_ip, ierr)

    dt = 0.1_dp
    t0 = MPI_Wtime()
    do step = 1_ip, 35_ip
       call sim%step_navier_stokes(dt, iters, max_div)
    end do
    t1 = MPI_Wtime()

    dvol = cell_volume(sim%mesh)
    f_drag_loc = 0.0_dp
    do k = 1_ip, sim%mesh%nz_local
       do j = 1_ip, sim%mesh%ny_local
          do i = 1_ip, sim%mesh%nx_local
             f_drag_loc = f_drag_loc + get_u_brinkman_coeff_3d(sim%mesh, sim%config, sim%fields, i, j, k, dvol) * &
                          sim%fields%u(i, j, k)
          end do
       end do
    end do
    f_drag = global_sum(f_drag_loc, sim%mesh%comm)
    cd_num = f_drag / (0.5_dp * cfg%rho1 * 1.0_dp * PI * radius * radius)
    cd_sn  = (24.0_dp / 20.0_dp) * (1.0_dp + 0.15_dp * (20.0_dp ** 0.687_dp))

    if (rk == 0_ip) then
       write(output_unit, '(A,F7.3,A,F6.3,A,F6.2,A,ES9.2)') &
            "  [V3 Sphere Brinkman Re=20, 48x24x24] Cd=", cd_num, &
            " (Schiller-Naumann infini: ", cd_sn, ") | t=", t1-t0, "s | div=", max_div
    end if
    if (cd_num < 1.8_dp .or. cd_num > 4.2_dp .or. max_div > 1.0e-5_dp) then
       if (rk == 0_ip) write(error_unit, '(A,F8.4,A,ES9.2)') &
            "ECHEC V3 Sphere Brinkman: Cd=", cd_num, " max_div=", max_div
       call MPI_Abort(MPI_COMM_WORLD, 41_ip, ierr)
    end if
    call sim%destroy()
  end subroutine validate_brinkman_sphere_cd

end program bench_j5_solvers_3d
