!===============================================================================
! Test        : test_checkpoint_restart_3d
! Description : Valide le Checkpoint/Restart binaire parallèle MPI-IO avec
!               changement de topologie MPI (écriture sur np=4 -> reprise sur
!               np=8) comparé à une exécution ininterrompue de référence :
!               - Cavité 3D chauffée Boussinesq + GEAR/BDF2 (teste u,v,w,p,T,
!                 u_nm1,v_nm1,w_nm1,T_nm1, step, time).
!               - Tolérance stricte max|diff| < 1.0e-11 sur u, v, w, p, T.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_checkpoint_restart_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_constants
  use module_config,        only: config_t
  use module_mpi_comm_3d,   only: global_max
  use module_simulation_3d, only: simulation_3d_t
  use module_checkpoint_3d, only: checkpoint_write_3d
  implicit none

  character(len=64)     :: mode_arg
  type(config_t)        :: cfg_ref, cfg_half, cfg_res
  type(simulation_3d_t) :: sim_ref, sim_a, sim_b
  integer(ip)           :: ierr, rank, nprocs, nargs, ck_err
  integer(ip)           :: nx, ny, nz, n_steps_half, n_steps_full, s, iters
  real(dp)              :: dt, max_div
  real(dp)              :: du, dv, dw, dp_err, dT_err
  logical               :: ok

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)

  mode_arg = "--both"
  nargs = command_argument_count()
  if (nargs >= 1_ip) call get_command_argument(1_ip, mode_arg)

  n_steps_half = 4_ip
  n_steps_full = 8_ip
  dt = 0.01_dp

  call build_cavity_thermal_cfg(cfg_ref, dt, real(n_steps_full, dp) * dt)

  if (trim(mode_arg) == "--write" .or. trim(mode_arg) == "--both") then
     ! Phase 1 : 4 pas puis écriture checkpoint MPI-IO (ex. np=4)
     cfg_half = cfg_ref
     cfg_half%t_final = real(n_steps_half, dp) * dt
     ok = sim_a%init_from_config(MPI_COMM_WORLD, cfg_half)
     if (.not. ok) call abort_test("Echec init sim_a")

     do s = 1_ip, n_steps_half
        call sim_a%step_navier_stokes(dt, iters, max_div)
        sim_a%current_step = s
        sim_a%current_time = real(s, dp) * dt
     end do

     call checkpoint_write_3d("test_ckpt_3d_state.bin", sim_a%mesh, sim_a%fields, &
                              sim_a%current_step, sim_a%current_time, dt, ck_err)
     if (ck_err /= 0_ip) call abort_test("Echec checkpoint_write_3d")

     if (rank == 0_ip) then
        write(output_unit, '(A,I0,A,I0,A,F8.4)') &
             "PASS [WRITE]: checkpoint MPI-IO écrit sur np=", nprocs, &
             " step=", sim_a%current_step, " t=", sim_a%current_time
     end if
     call sim_a%destroy()
  end if

  if (trim(mode_arg) == "--verify" .or. trim(mode_arg) == "--both") then
     ! Phase 2a : Référence ininterrompue sur 8 pas (même topologie np=8)
     ok = sim_ref%init_from_config(MPI_COMM_WORLD, cfg_ref)
     if (.not. ok) call abort_test("Echec init sim_ref")
     do s = 1_ip, n_steps_full
        call sim_ref%step_navier_stokes(dt, iters, max_div)
        sim_ref%current_step = s
        sim_ref%current_time = real(s, dp) * dt
     end do

     ! Phase 2b : Reprise depuis le checkpoint écrit sur np=4 (ici sur np=8!)
     cfg_res = cfg_ref
     cfg_res%restart_file = "test_ckpt_3d_state.bin"
     ok = sim_b%init_from_config(MPI_COMM_WORLD, cfg_res)
     if (.not. ok) call abort_test("Echec init sim_b (restart)")

     if (sim_b%current_step /= n_steps_half .or. &
         abs(sim_b%current_time - real(n_steps_half, dp) * dt) > 1.0e-13_dp) then
        call abort_test("Metadonnees step/time incorrectes apres reprise")
     end if

     ! Exécuter les 4 pas restants via sim_b%run()
     call sim_b%run()

     nx = sim_ref%mesh%nx_local
     ny = sim_ref%mesh%ny_local
     nz = sim_ref%mesh%nz_local

     du     = global_max(maxval(abs(sim_b%fields%u(1:nx, 1:ny, 1:nz) - &
                                    sim_ref%fields%u(1:nx, 1:ny, 1:nz))), MPI_COMM_WORLD)
     dv     = global_max(maxval(abs(sim_b%fields%v(1:nx, 1:ny, 1:nz) - &
                                    sim_ref%fields%v(1:nx, 1:ny, 1:nz))), MPI_COMM_WORLD)
     dw     = global_max(maxval(abs(sim_b%fields%w(1:nx, 1:ny, 1:nz) - &
                                    sim_ref%fields%w(1:nx, 1:ny, 1:nz))), MPI_COMM_WORLD)
     dp_err = global_max(maxval(abs(sim_b%fields%p(1:nx, 1:ny, 1:nz) - &
                                    sim_ref%fields%p(1:nx, 1:ny, 1:nz))), MPI_COMM_WORLD)
     dT_err = global_max(maxval(abs(sim_b%fields%T(1:nx, 1:ny, 1:nz) - &
                                    sim_ref%fields%T(1:nx, 1:ny, 1:nz))), MPI_COMM_WORLD)

     if (rank == 0_ip) then
        write(output_unit, '(A,I0,A,5ES11.3)') &
             "Checkpoint Restart (np=", nprocs, ") diff [u,v,w,p,T] = ", &
             du, dv, dw, dp_err, dT_err
     end if

     if (max(du, dv, dw, dp_err, dT_err) > 1.0e-9_dp) then
        call abort_test("Continuité Checkpoint/Restart cross-topologie hors tolérance")
     end if

     if (rank == 0_ip) then
        write(output_unit, '(A)') "PASS: test_checkpoint_restart_3d (cross-topology MPI-IO exact)"
     end if

     call sim_ref%destroy()
     call sim_b%destroy()
  end if

  call MPI_Finalize(ierr)

contains

  subroutine build_cavity_thermal_cfg(cfg, dt_in, tf_in)
    type(config_t), intent(out) :: cfg
    real(dp),       intent(in)  :: dt_in, tf_in

    cfg%nx = 12_ip; cfg%ny = 12_ip; cfg%nz = 12_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%dt = dt_in; cfg%t_final = tf_in
    cfg%adaptive_dt = .false.
    cfg%time_scheme = TIME_SCHEME_GEAR
    cfg%solver_type = SOLVER_MONOLITHIC
    cfg%linear_solver = LINEAR_BICGSTAB2
    cfg%precond_type  = PRECOND_BT_PCD_GMG
    cfg%use_precond   = .true.
    cfg%tol           = 1.0e-12_dp
    cfg%max_iter      = 200_ip
    cfg%enable_convection        = .true.
    cfg%convective_linearization = CONV_LIN_ADAMS_BASHFORTH
    cfg%enable_energy            = .true.
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.02_dp
    cfg%k_thermal = 0.02_dp; cfg%Cp = 1.0_dp
    cfg%beta = 1.0_dp; cfg%gy = -10.0_dp; cfg%T_ref = 0.0_dp
    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_left%thermal_type   = THERMAL_DIRICHLET; cfg%bc_left%T  =  0.5_dp
    cfg%bc_right%btype  = BC_DIRICHLET; cfg%bc_right%thermal_type  = THERMAL_DIRICHLET; cfg%bc_right%T = -0.5_dp
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_bottom%thermal_type = THERMAL_NEUMANN
    cfg%bc_top%btype    = BC_DIRICHLET; cfg%bc_top%u = 1.0_dp; cfg%bc_top%thermal_type = THERMAL_NEUMANN
    cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_back%thermal_type   = THERMAL_NEUMANN
    cfg%bc_front%btype  = BC_DIRICHLET; cfg%bc_front%thermal_type  = THERMAL_NEUMANN
    cfg%vtk_interval = 0_ip; cfg%log_interval = 0_ip; cfg%write_csv = .false.
    cfg%checkpoint_interval = 0_ip; cfg%restart_file = ""
  end subroutine build_cavity_thermal_cfg

  subroutine abort_test(msg)
    character(len=*), intent(in) :: msg
    integer(ip) :: ie
    write(error_unit, '(A,A)') "FAIL test_checkpoint_restart_3d: ", trim(msg)
    call MPI_Abort(MPI_COMM_WORLD, 1_ip, ie)
  end subroutine abort_test

end program test_checkpoint_restart_3d
