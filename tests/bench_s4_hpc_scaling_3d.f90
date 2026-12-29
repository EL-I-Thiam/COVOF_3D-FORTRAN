!===============================================================================
! Benchmark HPC : bench_s4_hpc_scaling_3d
! Description   : Campagne de scalabilité forte (64^3) et faible (32^3/rang)
!                 Semaine 4 sur la cavité entraînée 3D Re=100 (MONOLITHIC +
!                 BiCGSTAB2 + BT_SBP_GMG & BT_PCD_GMG, Zero-Allocation).
! Usage         : mpirun -np <P> ./bench_s4_hpc_scaling_3d [--strong|--weak] [--pcd]
! Standard      : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program bench_s4_hpc_scaling_3d
  use, intrinsic :: iso_fortran_env, only: output_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_constants
  use module_config,        only: config_t
  use module_simulation_3d, only: simulation_3d_t
  implicit none

  type(MPI_Comm)        :: comm
  type(config_t)        :: cfg
  type(simulation_3d_t) :: sim
  integer               :: ierr, rank, nprocs, iarg, nargs
  integer(ip)           :: st, n_steps, it_k, it_tot, nx, ny, nz
  integer(ip)           :: dims(3)
  real(dp)              :: t0, t1, wall_s, ms_step, dofs_tot, mdofs_s, div_m
  character(len=64)     :: arg, mode_str, prec_str
  logical               :: do_weak, use_pcd, ok

  call MPI_Init(ierr)
  comm = MPI_COMM_WORLD
  call MPI_Comm_rank(comm, rank, ierr)
  call MPI_Comm_size(comm, nprocs, ierr)

  do_weak = .false.; use_pcd = .false.; n_steps = 5_ip
  nargs = command_argument_count()
  do iarg = 1, nargs
     call get_command_argument(iarg, arg)
     if (trim(arg) == "--weak")   do_weak = .true.
     if (trim(arg) == "--strong") do_weak = .false.
     if (trim(arg) == "--pcd")    use_pcd = .true.
  end do

  if (do_weak) then
     dims = 0_ip
     call MPI_Dims_create(nprocs, 3, dims, ierr)
     nx = 24_ip * dims(1); ny = 24_ip * dims(2); nz = 24_ip * dims(3)
     mode_str = "WEAK_24^3/rank"
  else
     nx = 64_ip; ny = 64_ip; nz = 64_ip
     mode_str = "STRONG_64^3"
  end if

  cfg%nx = nx; cfg%ny = ny; cfg%nz = nz
  cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
  cfg%rho1 = 1.0_dp; cfg%mu1 = 0.01_dp
  cfg%enable_convection        = .true.
  cfg%convective_scheme        = CONV_UPWIND
  cfg%convective_linearization = CONV_LIN_ADAMS_BASHFORTH
  cfg%time_scheme              = TIME_SCHEME_GEAR
  cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_right%btype = BC_DIRICHLET
  cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype   = BC_DIRICHLET; cfg%bc_top%u = 1.0_dp
  cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_front%btype = BC_DIRICHLET
  cfg%solver_type     = SOLVER_MONOLITHIC
  cfg%linear_solver   = LINEAR_BICGSTAB2
  if (use_pcd) then
     cfg%precond_type = PRECOND_BT_PCD_GMG
     prec_str = "BT_PCD_GMG"
  else
     cfg%precond_type = PRECOND_BT_SBP_GMG
     prec_str = "BT_SBP_GMG"
  end if
  cfg%use_precond             = .true.
  cfg%tol                     = 1.0e-7_dp
  cfg%max_iter                = 100_ip
  cfg%multigrid%enabled       = .true.
  cfg%multigrid%max_levels    = 6_ip
  cfg%multigrid%nu_pre        = 2_ip
  cfg%multigrid%nu_post       = 2_ip
  cfg%multigrid%coarse_sweeps = 16_ip

  ok = sim%init_from_config(comm, cfg)
  if (.not. ok) error stop 1

  ! Warm-up (1 pas hors chronomètre)
  call sim%step_navier_stokes(0.05_dp, it_k, div_m)

  call MPI_Barrier(comm, ierr)
  t0 = MPI_Wtime()
  it_tot = 0_ip
  do st = 1_ip, n_steps
     call sim%step_navier_stokes(0.05_dp, it_k, div_m)
     it_tot = it_tot + it_k
  end do
  call MPI_Barrier(comm, ierr)
  t1 = MPI_Wtime()

  wall_s   = max(1.0e-9_dp, t1 - t0)
  ms_step  = 1.0e3_dp * wall_s / real(n_steps, dp)
  dofs_tot = 4.0_dp * real(nx, dp) * real(ny, dp) * real(nz, dp)
  mdofs_s  = (dofs_tot * real(n_steps, dp) / wall_s) * 1.0e-6_dp

  if (rank == 0) then
     write(output_unit, '(A,1X,A,1X,A,I0,A,I0,A,I0,A,I0,A,F8.1,A,F6.2,A,F6.2,A,ES8.2)') &
          "[BENCH_S4]", trim(mode_str), trim(prec_str) // " np=", nprocs, &
          " grid=", nx, "x", ny, "x", nz, &
          " ms/step=", ms_step, " it/step=", real(it_tot, dp)/real(n_steps, dp), &
          " MDOFs/s=", mdofs_s, " div=", div_m
  end if

  call sim%destroy()
  call MPI_Finalize(ierr)
end program bench_s4_hpc_scaling_3d
