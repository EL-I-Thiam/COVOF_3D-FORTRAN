!===============================================================================
! Test Unitaire : test_compressible_nasg_3d
! Description   : Validation Semaine 4 (np=1 et np=8) du noyau Compressible
!                 All-Mach 3D complet :
!   T1. Onde acoustique sphérique 3D (IC_ACOUSTIC_PULSE, EOS_IDEAL_GAS) :
!       propagation radiale à célérité c_s, symétrie sphérique 3D, conservation
!       de masse et décroissance d'amplitude 1/r.
!   T2. Diphasique compressible NASG (eau raide p_inf=7.028e8 Pa) + bulle de
!       gaz parfait surpressurisée (Rayleigh-Plesset 3D) : expansion de bulle,
!       positivité (rho, p, T > 0) et stabilité BT_SBP_GMG.
!   T3. Couplage compressible C-AAL (SOLVER_CAAL) sur compression isotherme 3D :
!       accord avec la loi analytique de Boyle-Mariotte p0 / (1 - U*t/L).
! Standard      : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_compressible_nasg_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_constants
  use module_eos,           only: eos_compute_sound_speed
  use module_config,        only: config_t
  use module_mesh_3d,       only: x_center, y_center, z_center
  use module_mpi_comm_3d,   only: global_sum, global_max, global_min
  use module_simulation_3d, only: simulation_3d_t
  implicit none

  type(MPI_Comm) :: comm
  integer :: ierr, rank, nprocs
  logical :: all_ok

  call MPI_Init(ierr)
  comm = MPI_COMM_WORLD
  call MPI_Comm_rank(comm, rank, ierr)
  call MPI_Comm_size(comm, nprocs, ierr)

  all_ok = .true.
  call run_t1_spherical_acoustic_3d(comm, rank, all_ok)
  call run_t2_nasg_bubble_3d(comm, rank, all_ok)
  call run_t3_caal_compression_3d(comm, rank, all_ok)

  if (rank == 0) then
     if (all_ok) then
        write(output_unit, '(A,I0,A)') "[PASS] test_compressible_nasg_3d (np=", nprocs, ")"
     else
        write(error_unit,  '(A,I0,A)') "[FAIL] test_compressible_nasg_3d (np=", nprocs, ")"
     end if
  end if

  call MPI_Finalize(ierr)
  if (.not. all_ok) error stop 1

contains

  subroutine setup_base_comp_cfg(cfg, nx, ny, nz, lx, ly, lz)
    type(config_t), intent(out) :: cfg
    integer(ip),    intent(in)  :: nx, ny, nz
    real(dp),       intent(in)  :: lx, ly, lz
    cfg%nx = nx; cfg%ny = ny; cfg%nz = nz
    cfg%lx = lx; cfg%ly = ly; cfg%lz = lz
    cfg%bc_left%btype   = BC_FREESLIP; cfg%bc_right%btype = BC_FREESLIP
    cfg%bc_bottom%btype = BC_FREESLIP; cfg%bc_top%btype   = BC_FREESLIP
    cfg%bc_back%btype   = BC_FREESLIP; cfg%bc_front%btype = BC_FREESLIP
    cfg%multigrid%enabled       = .true.
    cfg%multigrid%max_levels    = 4_ip
    cfg%multigrid%nu_pre        = 2_ip
    cfg%multigrid%nu_post       = 2_ip
    cfg%multigrid%coarse_sweeps = 12_ip
    cfg%use_precond = .true.
    cfg%tol         = 1.0e-10_dp
    cfg%max_iter    = 200_ip
  end subroutine setup_base_comp_cfg

  !-----------------------------------------------------------------------------
  ! T1 : Onde acoustique sphérique 3D (IC_ACOUSTIC_PULSE, EOS_IDEAL_GAS)
  !-----------------------------------------------------------------------------
  subroutine run_t1_spherical_acoustic_3d(comm, rank, all_ok)
    type(MPI_Comm), intent(in)    :: comm
    integer,        intent(in)    :: rank
    logical,        intent(inout) :: all_ok

    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: i, j, k, st, it_k, nx, ny, nz
    real(dp)              :: dt, div_m, cs_th, p0, m0, m1, rel_dm
    real(dp)              :: dp_center0, dp_center1, dp_ring, r_dist, x, y, z
    real(dp)              :: dp_x, dp_y, dp_z, asym
    logical               :: ok

    call setup_base_comp_cfg(cfg, 16_ip, 16_ip, 16_ip, 1.0_dp, 1.0_dp, 1.0_dp)
    p0 = 1.0e5_dp
    cfg%compressible            = .true.
    cfg%enable_ssp_rk3_momentum = .true.
    cfg%enable_energy           = .true.
    cfg%enable_convection       = .true.
    cfg%eos1_type               = EOS_IDEAL_GAS
    cfg%gamma1                  = 1.4_dp
    cfg%r_gas1                  = 287.05_dp
    cfg%cv1                     = 717.625_dp
    cfg%T_ref                   = 300.0_dp
    cfg%mu1                     = 1.8e-5_dp
    cfg%k_thermal               = 0.026_dp
    cfg%Cp                      = 1004.675_dp
    cfg%ic_type                 = IC_ACOUSTIC_PULSE
    cfg%ic_p0                   = p0
    cfg%ic_pert_amp             = 200.0_dp
    cfg%ic_center_x             = 0.5_dp
    cfg%ic_center_y             = 0.5_dp
    cfg%ic_center_z             = 0.5_dp
    cfg%ic_radius               = 0.10_dp
    cfg%solver_type             = SOLVER_MONOLITHIC
    cfg%linear_solver           = LINEAR_BICGSTAB2
    cfg%precond_type            = PRECOND_BT_SBP_GMG

    ok = sim%init_from_config(comm, cfg)
    if (.not. ok) then
       all_ok = .false.; return
    end if

    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    cs_th = eos_compute_sound_speed(EOS_IDEAL_GAS, 1.16_dp, 0.0_dp, p0, 300.0_dp, 1.4_dp, 287.05_dp)
    m0 = global_sum(sum(sim%fields%rho(1:nx,1:ny,1:nz)), comm)
    dp_center0 = global_max(maxval(sim%fields%p(1:nx,1:ny,1:nz) - p0), comm)

    dt = 5.0e-5_dp
    do st = 1_ip, 10_ip
       call sim%step_navier_stokes(dt, it_k, div_m)
    end do

    m1 = global_sum(sum(sim%fields%rho(1:nx,1:ny,1:nz)), comm)
    rel_dm = abs(m1 - m0) / max(1.0e-30_dp, m0)

    dp_center1 = 0.0_dp; dp_ring = 0.0_dp
    dp_x = 0.0_dp; dp_y = 0.0_dp; dp_z = 0.0_dp
    do k = 1_ip, nz
       z = z_center(sim%mesh, k)
       do j = 1_ip, ny
          y = y_center(sim%mesh, j)
          do i = 1_ip, nx
             x = x_center(sim%mesh, i)
             r_dist = sqrt((x - 0.5_dp)**2 + (y - 0.5_dp)**2 + (z - 0.5_dp)**2)
             if (r_dist < 0.09_dp) dp_center1 = max(dp_center1, abs(sim%fields%p(i,j,k) - p0))
             if (r_dist > 0.14_dp .and. r_dist < 0.28_dp) dp_ring = max(dp_ring, sim%fields%p(i,j,k) - p0)
             if (abs(y - 0.5_dp) < 0.05_dp .and. abs(z - 0.5_dp) < 0.05_dp .and. abs(x - 0.68_dp) < 0.05_dp) &
                  dp_x = max(dp_x, sim%fields%p(i,j,k) - p0)
             if (abs(x - 0.5_dp) < 0.05_dp .and. abs(z - 0.5_dp) < 0.05_dp .and. abs(y - 0.68_dp) < 0.05_dp) &
                  dp_y = max(dp_y, sim%fields%p(i,j,k) - p0)
             if (abs(x - 0.5_dp) < 0.05_dp .and. abs(y - 0.5_dp) < 0.05_dp .and. abs(z - 0.68_dp) < 0.05_dp) &
                  dp_z = max(dp_z, sim%fields%p(i,j,k) - p0)
          end do
       end do
    end do
    dp_center1 = global_max(dp_center1, comm)
    dp_ring    = global_max(dp_ring, comm)
    dp_x = global_max(dp_x, comm); dp_y = global_max(dp_y, comm); dp_z = global_max(dp_z, comm)
    asym = max(abs(dp_x - dp_y), abs(dp_x - dp_z)) / max(1.0_dp, abs(dp_x))

    if (rank == 0) then
       write(output_unit, '(A,F6.1,A,F6.1,A,F6.1,A,ES9.2,A,ES9.2)') &
            "  T1 Acoustic3D: cs=", cs_th, " dp_c=", dp_center0, "->", dp_center1, &
            " dp_ring=", dp_ring, " asym=", asym
       write(output_unit, '(A,ES9.2)') "     |dM|/M0=", rel_dm
    end if
    if (rel_dm > 1.0e-10_dp .or. dp_center1 >= 0.7_dp * dp_center0 .or. dp_ring < 5.0_dp .or. asym > 1.0e-6_dp) then
       all_ok = .false.
    end if
    call sim%destroy()
  end subroutine run_t1_spherical_acoustic_3d

  !-----------------------------------------------------------------------------
  ! T2 : Bulle de gaz parfait dans eau compressible NASG (Rayleigh-Plesset 3D)
  !-----------------------------------------------------------------------------
  subroutine run_t2_nasg_bubble_3d(comm, rank, all_ok)
    type(MPI_Comm), intent(in)    :: comm
    integer,        intent(in)    :: rank
    logical,        intent(inout) :: all_ok

    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: i, j, k, st, it_k, nx, ny, nz
    real(dp)              :: div_m, p_min, rho_min, vol_g0, vol_g1, u_rad_max, x, y, z, r_d, ur
    logical               :: ok

    call setup_base_comp_cfg(cfg, 16_ip, 16_ip, 16_ip, 1.0_dp, 1.0_dp, 1.0_dp)
    cfg%enable_two_phase        = .true.
    cfg%compressible            = .true.
    cfg%enable_ssp_rk3_momentum = .false.
    cfg%enable_energy           = .false.
    cfg%enable_convection       = .true.
    ! Phase 1 (C=1) : Eau liquide NASG (p_inf = 7.028e8 Pa, Le Métayer & Saurel 2016)
    cfg%eos1_type = EOS_NASG;      cfg%rho1 = 1000.0_dp; cfg%mu1 = 1.0e-3_dp
    cfg%gamma1    = 1.19_dp;       cfg%cv1  = 3610.0_dp; cfg%p_inf1 = 7.028e8_dp; cfg%b_nasg1 = 6.61e-4_dp
    ! Phase 2 (C=0) : Bulle d'air gaz parfait
    cfg%eos2_type = EOS_IDEAL_GAS; cfg%rho2 = 1.2_dp;    cfg%mu2 = 1.8e-5_dp
    cfg%gamma2    = 1.4_dp;        cfg%r_gas2 = 287.05_dp; cfg%cv2 = 717.625_dp
    cfg%T_ref     = 300.0_dp
    cfg%ic_type   = IC_BUBBLE
    cfg%ic_p0     = 1.0e5_dp
    cfg%ic_center_x = 0.5_dp; cfg%ic_center_y = 0.5_dp; cfg%ic_center_z = 0.5_dp
    cfg%ic_radius   = 0.20_dp
    cfg%solver_type   = SOLVER_MONOLITHIC
    cfg%linear_solver = LINEAR_BICGSTAB2
    cfg%precond_type  = PRECOND_BT_SBP_GMG
    cfg%tol           = 1.0e-9_dp

    ok = sim%init_from_config(comm, cfg)
    if (.not. ok) then
       all_ok = .false.; return
    end if
    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local

    ! Surpression initiale dans la bulle (p_in = 1.5e5 Pa > p_out = 1.0e5 Pa)
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (sim%fields%C(i,j,k) < 0.5_dp) then
                sim%fields%p(i,j,k) = 1.5e5_dp
             else
                sim%fields%p(i,j,k) = 1.0e5_dp
             end if
          end do
       end do
    end do
    sim%fields%p_old = sim%fields%p
    vol_g0 = global_sum(sum(1.0_dp - sim%fields%C(1:nx,1:ny,1:nz)), comm)

    do st = 1_ip, 5_ip
       call sim%step_navier_stokes(2.0e-4_dp, it_k, div_m)
    end do

    vol_g1  = global_sum(sum(1.0_dp - sim%fields%C(1:nx,1:ny,1:nz)), comm)
    p_min   = global_min(minval(sim%fields%p(1:nx,1:ny,1:nz)), comm)
    rho_min = global_min(minval(sim%fields%rho(1:nx,1:ny,1:nz)), comm)
    u_rad_max = 0.0_dp
    do k = 1_ip, nz
       z = z_center(sim%mesh, k)
       do j = 1_ip, ny
          y = y_center(sim%mesh, j)
          do i = 1_ip, nx
             x = x_center(sim%mesh, i)
             r_d = sqrt((x - 0.5_dp)**2 + (y - 0.5_dp)**2 + (z - 0.5_dp)**2)
             if (r_d > 0.05_dp) then
                ur = ((x - 0.5_dp) * 0.5_dp*(sim%fields%u(i,j,k)+sim%fields%u(i+1,j,k)) + &
                      (y - 0.5_dp) * 0.5_dp*(sim%fields%v(i,j,k)+sim%fields%v(i,j+1,k)) + &
                      (z - 0.5_dp) * 0.5_dp*(sim%fields%w(i,j,k)+sim%fields%w(i,j,k+1))) / r_d
                u_rad_max = max(u_rad_max, ur)
             end if
          end do
       end do
    end do
    u_rad_max = global_max(u_rad_max, comm)

    if (rank == 0) then
       write(output_unit, '(A,F7.2,A,F7.2,A,ES9.2,A,ES9.2,A,ES9.2)') &
            "  T2 NASG Bubble3D: Vg=", vol_g0, "->", vol_g1, " u_rad=", u_rad_max, &
            " p_min=", p_min, " rho_min=", rho_min
    end if
    if (p_min <= 0.0_dp .or. rho_min <= 0.0_dp .or. u_rad_max <= 1.0e-3_dp .or. vol_g1 < vol_g0) then
       all_ok = .false.
    end if
    call sim%destroy()
  end subroutine run_t2_nasg_bubble_3d

  !-----------------------------------------------------------------------------
  ! T3 : Compression isotherme 3D par C-AAL (SOLVER_CAAL, Boyle-Mariotte)
  !-----------------------------------------------------------------------------
  subroutine run_t3_caal_compression_3d(comm, rank, all_ok)
    type(MPI_Comm), intent(in)    :: comm
    integer,        intent(in)    :: rank
    logical,        intent(inout) :: all_ok

    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: st, it_k, nx, ny, nz
    real(dp)              :: dt, t_tot, div_m, p_avg, p_ex, err_p, p0, u_in
    logical               :: ok

    call setup_base_comp_cfg(cfg, 12_ip, 6_ip, 6_ip, 1.0_dp, 0.5_dp, 0.5_dp)
    p0 = 1.0e5_dp; u_in = 1.0_dp; dt = 0.005_dp
    cfg%compressible            = .true.
    cfg%enable_ssp_rk3_momentum = .false.
    cfg%enable_energy           = .false.
    cfg%enable_convection       = .true.
    cfg%eos1_type               = EOS_IDEAL_GAS
    cfg%gamma1                  = 1.4_dp
    cfg%r_gas1                  = 287.05_dp
    cfg%T_ref                   = 300.0_dp
    cfg%rho1                    = p0 / (287.05_dp * 300.0_dp)
    cfg%mu1                     = 1.8e-5_dp
    cfg%ic_type                 = IC_UNIFORM
    cfg%ic_p0                   = p0
    cfg%bc_left%btype           = BC_DIRICHLET; cfg%bc_left%u = u_in
    cfg%bc_right%btype          = BC_DIRICHLET; cfg%bc_right%u = 0.0_dp
    cfg%solver_type             = SOLVER_CAAL
    cfg%adaptative_al           = .true.
    cfg%aal_mode                = AAL_PHYSICAL
    cfg%k_aal                   = 50.0_dp
    cfg%uzawa_iter              = 8_ip
    cfg%uzawa_tol               = 1.0e-7_dp
    cfg%linear_solver           = LINEAR_BICGSTAB2
    cfg%precond_type            = PRECOND_RB_SSOR
    cfg%tol                     = 1.0e-9_dp
    cfg%max_iter                = 300_ip

    ok = sim%init_from_config(comm, cfg)
    if (.not. ok) then
       all_ok = .false.; return
    end if
    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local

    do st = 1_ip, 10_ip
       call sim%step_navier_stokes(dt, it_k, div_m)
    end do
    t_tot = 10.0_dp * dt
    p_ex  = p0 / (1.0_dp - u_in * t_tot / cfg%lx)
    p_avg = global_sum(sum(sim%fields%p(1:nx,1:ny,1:nz)), comm) / real(cfg%nx * cfg%ny * cfg%nz, dp)
    err_p = abs(p_avg - p_ex) / p_ex

    if (rank == 0) then
       write(output_unit, '(A,F9.1,A,F9.1,A,ES9.2)') &
            "  T3 C-AAL Comp3D: p_num=", p_avg, " p_ex=", p_ex, " err_p=", err_p
    end if
    if (err_p > 0.04_dp) all_ok = .false.
    call sim%destroy()
  end subroutine run_t3_caal_compression_3d

end program test_compressible_nasg_3d
