!===============================================================================
! Test Unitaire : test_tensorial_aal_3d
! Description   : Vérification stricte Fortran 2018 / MPI-3 (np=1 et np=8) de :
!   T1. Équivalence exacte (précision machine) entre le tenseur Newtonien par
!       défaut et la décomposition tensorielle 4-viscosités (Caltagirone &
!       Vincent 2001 / Vincent JCP 2014 Éq. 5-7) lorsque
!       (kappa, zeta, eta, lambda) = (2*mu, 2*mu, mu, 0).
!   T2. Pénalisation visqueuse scindée (SVP) et 4 lois visqueuses numériques
!       NVL1..NVL4 sur grilles duales (Vincent JCP 2014 Éq. 22) + rotation
!       rigide libre d'une sphère solide (mu_s/mu_f = 1000) dans un
!       cisaillement de Couette 3D (D_solid << D_fluid, omega_z ~ -gamma/2).
!   T3. Conformité AAL physique (Vincent et al. C&F 2004 Éq. 14-15 : sans
!       plancher r_al dans l'air, gravité + tension superficielle) et 3AL
!       algébrique (Vincent JCP 2014 Éq. 10) + étape 3 projection correctrice.
! Standard      : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_tensorial_aal_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,        only: dp, ip
  use module_constants
  use module_config,           only: config_t
  use module_mesh_3d,          only: y_center
  use module_mpi_comm_3d,      only: global_sum, global_max
  use module_navier_stokes_3d, only: compute_tensorial_viscosities_3d
  use module_simulation_3d,    only: simulation_3d_t
  implicit none

  type(MPI_Comm) :: comm
  integer :: ierr, rank, nprocs
  logical :: all_ok

  call MPI_Init(ierr)
  comm = MPI_COMM_WORLD
  call MPI_Comm_rank(comm, rank, ierr)
  call MPI_Comm_size(comm, nprocs, ierr)

  all_ok = .true.
  call run_t1_newtonian_equivalence(comm, rank, all_ok)
  call run_t2_svp_nvl_and_rigid_rotation(comm, rank, all_ok)
  call run_t3_aal_physical_and_3al(comm, rank, all_ok)

  if (rank == 0) then
     if (all_ok) then
        write(output_unit, '(A,I0,A)') "[PASS] test_tensorial_aal_3d (np=", nprocs, ")"
     else
        write(error_unit,  '(A,I0,A)') "[FAIL] test_tensorial_aal_3d (np=", nprocs, ")"
     end if
  end if

  call MPI_Finalize(ierr)
  if (.not. all_ok) error stop 1

contains

  subroutine setup_base_cfg(cfg, nx, ny, nz, lx, ly, lz)
    type(config_t), intent(out) :: cfg
    integer(ip),    intent(in)  :: nx, ny, nz
    real(dp),       intent(in)  :: lx, ly, lz
    cfg%nx = nx; cfg%ny = ny; cfg%nz = nz
    cfg%lx = lx; cfg%ly = ly; cfg%lz = lz
    cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_right%btype = BC_DIRICHLET
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype   = BC_DIRICHLET
    cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_front%btype = BC_DIRICHLET
    cfg%multigrid%enabled       = .true.
    cfg%multigrid%max_levels    = 4_ip
    cfg%multigrid%nu_pre        = 2_ip
    cfg%multigrid%nu_post       = 2_ip
    cfg%multigrid%coarse_sweeps = 12_ip
    cfg%use_precond = .true.
    cfg%tol         = 1.0e-11_dp
    cfg%max_iter    = 200_ip
  end subroutine setup_base_cfg

  !-----------------------------------------------------------------------------
  ! T1 : Équivalence exacte NEWTONIAN (défaut) vs TENSORIAL (2*mu, 2*mu, mu, 0)
  !-----------------------------------------------------------------------------
  subroutine run_t1_newtonian_equivalence(comm, rank, all_ok)
    type(MPI_Comm), intent(in)    :: comm
    integer,        intent(in)    :: rank
    logical,        intent(inout) :: all_ok

    type(config_t)        :: cfg_n, cfg_t
    type(simulation_3d_t) :: sim_n, sim_t
    integer(ip)           :: st, it_n, it_t, nx, ny, nz
    real(dp)              :: div_n, div_t, du_loc, dp_loc, du_max, dp_max
    logical               :: ok

    call setup_base_cfg(cfg_n, 12_ip, 12_ip, 12_ip, 1.0_dp, 1.0_dp, 1.0_dp)
    cfg_n%rho1 = 1.0_dp; cfg_n%mu1 = 0.01_dp
    cfg_n%enable_convection = .true.
    cfg_n%convective_scheme = CONV_UPWIND
    cfg_n%bc_top%u          = 1.0_dp
    cfg_n%solver_type       = SOLVER_MONOLITHIC
    cfg_n%linear_solver     = LINEAR_BICGSTAB2
    cfg_n%precond_type      = PRECOND_BT_SBP_GMG
    cfg_n%viscous_model     = VISCOUS_NEWTONIAN

    cfg_t = cfg_n
    cfg_t%viscous_model = VISCOUS_TENSORIAL
    cfg_t%kappa_ratio   = 2.0_dp
    cfg_t%zeta_ratio    = 2.0_dp
    cfg_t%eta_ratio     = 1.0_dp

    ok = sim_n%init_from_config(comm, cfg_n) .and. sim_t%init_from_config(comm, cfg_t)
    if (.not. ok) then
       all_ok = .false.; return
    end if

    do st = 1_ip, 4_ip
       call sim_n%step_navier_stokes(0.05_dp, it_n, div_n)
       call sim_t%step_navier_stokes(0.05_dp, it_t, div_t)
    end do

    nx = sim_n%mesh%nx_local; ny = sim_n%mesh%ny_local; nz = sim_n%mesh%nz_local
    du_loc = maxval(abs(sim_t%fields%u(1:nx,1:ny,1:nz) - sim_n%fields%u(1:nx,1:ny,1:nz)))
    du_loc = max(du_loc, maxval(abs(sim_t%fields%v(1:nx,1:ny,1:nz) - sim_n%fields%v(1:nx,1:ny,1:nz))))
    du_loc = max(du_loc, maxval(abs(sim_t%fields%w(1:nx,1:ny,1:nz) - sim_n%fields%w(1:nx,1:ny,1:nz))))
    dp_loc = maxval(abs(sim_t%fields%p(1:nx,1:ny,1:nz) - sim_n%fields%p(1:nx,1:ny,1:nz)))
    du_max = global_max(du_loc, comm)
    dp_max = global_max(dp_loc, comm)

    if (rank == 0) then
       write(output_unit, '(A,ES10.2,A,ES10.2,A,ES10.2)') &
            "  T1 Tensorial==Newtonian: max|du|=", du_max, " max|dp|=", dp_max, " div=", div_t
    end if
    if (du_max > 1.0e-9_dp .or. dp_max > 1.0e-8_dp .or. div_t > 1.0e-8_dp) all_ok = .false.

    call sim_n%destroy()
    call sim_t%destroy()
  end subroutine run_t1_newtonian_equivalence

  !-----------------------------------------------------------------------------
  ! T2 : Lois NVL1..NVL4 sur grilles duales (Vincent JCP 2014 Éq. 22) +
  !      Rotation rigide libre d'une sphère solide (mu_s/mu_f=1000) en Couette
  !-----------------------------------------------------------------------------
  subroutine run_t2_svp_nvl_and_rigid_rotation(comm, rank, all_ok)
    type(MPI_Comm), intent(in)    :: comm
    integer,        intent(in)    :: rank
    logical,        intent(inout) :: all_ok

    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: i, j, k, st, it_k, nx, ny, nz
    real(dp)              :: div_m, dx, dy, dz, dudx, dvdy, dwdz, dudy, dvdx, d_norm, om_z
    real(dp)              :: d_sol_sum, d_flu_sum, om_sol_sum, n_sol, n_flu
    real(dp)              :: d_sol_g, d_flu_g, om_sol_g, n_sol_g, n_flu_g, ratio_d, om_mean
    real(dp)              :: k_nvl2, k_nvl3, k_nvl4, z_nvl2, z_nvl3, z_nvl4
    logical               :: ok

    call setup_base_cfg(cfg, 16_ip, 16_ip, 16_ip, 1.0_dp, 1.0_dp, 1.0_dp)
    cfg%enable_two_phase  = .true.
    cfg%enable_convection = .false.
    cfg%rho1 = 1.0_dp; cfg%mu1 = 1000.0_dp  ! Sphère solide C=1 (mu_s = 1000 * mu_f)
    cfg%rho2 = 1.0_dp; cfg%mu2 = 1.0_dp     ! Fluide porteur C=0 (tau_visc ~ 0.1 s)
    cfg%ic_type     = IC_DROPLET
    cfg%ic_center_x = 0.5_dp; cfg%ic_center_y = 0.5_dp; cfg%ic_center_z = 0.5_dp
    cfg%ic_radius   = 0.22_dp
    cfg%bc_left%btype   = BC_PERIODIC;  cfg%bc_right%btype = BC_PERIODIC
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_bottom%u    = -0.5_dp
    cfg%bc_top%btype    = BC_DIRICHLET; cfg%bc_top%u       =  0.5_dp
    cfg%bc_back%btype   = BC_FREESLIP;  cfg%bc_front%btype = BC_FREESLIP
    cfg%viscous_model   = VISCOUS_TENSORIAL
    cfg%tensorial_nvl   = NVL_HARMONIC
    cfg%solver_type     = SOLVER_MONOLITHIC
    cfg%linear_solver   = LINEAR_BICGSTAB2
    cfg%precond_type    = PRECOND_BT_SBP_GMG
    cfg%tol             = 1.0e-9_dp
    cfg%max_iter        = 300_ip

    ok = sim%init_from_config(comm, cfg)
    if (.not. ok) then
       all_ok = .false.; return
    end if

    ! Vérification directe des 4 lois NVL1..NVL4 sur l'interface (C in (0.1, 0.9))
    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    sim%config%tensorial_nvl = NVL_ARITHMETIC
    call compute_tensorial_viscosities_3d(sim%fields, sim%mesh, sim%config)
    k_nvl2 = global_sum(sum(sim%fields%kappa_v(1:nx,1:ny,1:nz)), comm)
    z_nvl2 = global_sum(sum(sim%fields%zeta_xy(1:nx,1:ny,1:nz)), comm)

    sim%config%tensorial_nvl = NVL_HARMONIC
    call compute_tensorial_viscosities_3d(sim%fields, sim%mesh, sim%config)
    k_nvl3 = global_sum(sum(sim%fields%kappa_v(1:nx,1:ny,1:nz)), comm)
    z_nvl3 = global_sum(sum(sim%fields%zeta_xy(1:nx,1:ny,1:nz)), comm)

    sim%config%tensorial_nvl = NVL_MIXED
    call compute_tensorial_viscosities_3d(sim%fields, sim%mesh, sim%config)
    k_nvl4 = global_sum(sum(sim%fields%kappa_v(1:nx,1:ny,1:nz)), comm)
    z_nvl4 = global_sum(sum(sim%fields%zeta_xy(1:nx,1:ny,1:nz)), comm)

    ! NVL4 : kappa == NVL2 (arithmétique) et zeta == NVL3 (harmonique), avec NVL3 < NVL2
    if (abs(k_nvl4 - k_nvl2) / max(1.0_dp, k_nvl2) > 1.0e-12_dp) all_ok = .false.
    if (abs(z_nvl4 - z_nvl3) / max(1.0_dp, z_nvl3) > 1.0e-12_dp) all_ok = .false.
    if (.not. (k_nvl3 < k_nvl2 .and. z_nvl3 < z_nvl2)) all_ok = .false.

    ! Simulation cisaillement de Couette 3D avec NVL3 (défaut Vincent JCP 2014)
    sim%config%tensorial_nvl = NVL_HARMONIC
    call compute_tensorial_viscosities_3d(sim%fields, sim%mesh, sim%config)
    do st = 1_ip, 4_ip
       call sim%step_navier_stokes(1.0_dp, it_k, div_m)
    end do

    dx = sim%mesh%dx; dy = sim%mesh%dy; dz = sim%mesh%dz
    d_sol_sum = 0.0_dp; d_flu_sum = 0.0_dp; om_sol_sum = 0.0_dp
    n_sol = 0.0_dp; n_flu = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dudx = (sim%fields%u(i+1,j,k) - sim%fields%u(i,j,k)) / dx
             dvdy = (sim%fields%v(i,j+1,k) - sim%fields%v(i,j,k)) / dy
             dwdz = (sim%fields%w(i,j,k+1) - sim%fields%w(i,j,k)) / dz
             dudy = 0.25_dp * ((sim%fields%u(i,j+1,k) - sim%fields%u(i,j-1,k)) + &
                               (sim%fields%u(i+1,j+1,k) - sim%fields%u(i+1,j-1,k))) / dy
             dvdx = 0.25_dp * ((sim%fields%v(i+1,j,k) - sim%fields%v(i-1,j,k)) + &
                               (sim%fields%v(i+1,j+1,k) - sim%fields%v(i-1,j+1,k))) / dx
             d_norm = sqrt(dudx*dudx + dvdy*dvdy + dwdz*dwdz + 0.5_dp * (dudy + dvdx)**2)
             om_z   = 0.5_dp * (dvdx - dudy)
             if (sim%fields%C(i,j,k) > 0.99_dp .and. &
                 min(sim%fields%C(i-1,j,k), sim%fields%C(i+1,j,k), &
                     sim%fields%C(i,j-1,k), sim%fields%C(i,j+1,k)) > 0.99_dp) then
                d_sol_sum  = d_sol_sum  + d_norm
                om_sol_sum = om_sol_sum + om_z
                n_sol      = n_sol      + 1.0_dp
             else if (sim%fields%C(i,j,k) < 0.01_dp .and. j > 1_ip .and. j < ny) then
                d_flu_sum = d_flu_sum + d_norm
                n_flu     = n_flu     + 1.0_dp
             end if
          end do
       end do
    end do
    d_sol_g  = global_sum(d_sol_sum, comm);  n_sol_g = global_sum(n_sol, comm)
    d_flu_g  = global_sum(d_flu_sum, comm);  n_flu_g = global_sum(n_flu, comm)
    om_sol_g = global_sum(om_sol_sum, comm)
    ratio_d  = (d_sol_g / max(1.0_dp, n_sol_g)) / max(1.0e-12_dp, d_flu_g / max(1.0_dp, n_flu_g))
    om_mean  = om_sol_g / max(1.0_dp, n_sol_g)

    if (rank == 0) then
       write(output_unit, '(A,F7.4,A,F7.4,A,ES10.2)') &
            "  T2 SVP RigidSphere: D_sol/D_flu=", ratio_d, " omega_z=", om_mean, " (ref -0.50) div=", div_m
    end if
    if (ratio_d > 0.05_dp .or. om_mean > -0.25_dp .or. om_mean < -0.75_dp .or. div_m > 1.0e-5_dp) then
       all_ok = .false.
    end if
    call sim%destroy()
  end subroutine run_t2_svp_nvl_and_rigid_rotation

  !-----------------------------------------------------------------------------
  ! T3 : Conformité AAL physique (Vincent C&F 2004 Éq. 14-15) et 3AL algébrique
  !      (Vincent JCP 2014 Éq. 10) + projection correctrice étape 3
  !-----------------------------------------------------------------------------
  subroutine run_t3_aal_physical_and_3al(comm, rank, all_ok)
    type(MPI_Comm), intent(in)    :: comm
    integer,        intent(in)    :: rank
    logical,        intent(inout) :: all_ok

    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    integer(ip)           :: i, j, k, st, it_k, nx, ny, nz
    real(dp)              :: r_h_sum, r_l_sum, n_h, n_l, r_h_g, r_l_g
    real(dp)              :: ratio_phys, ratio_3al, r_if_0, r_if_sig
    real(dp)              :: div_phys, div_3al, err2, ref2, yc, u_ex, u_num, l2_phys, l2_3al
    logical               :: ok

    ! T3a : Vérification de la mise à l'échelle locale r_aal en diphasique 1000:1
    call setup_base_cfg(cfg, 12_ip, 12_ip, 12_ip, 1.0_dp, 1.0_dp, 1.0_dp)
    cfg%enable_two_phase       = .true.
    cfg%enable_surface_tension = .true.
    cfg%sigma                  = 0.0_dp
    cfg%gy                     = -9.81_dp
    cfg%rho1 = 1000.0_dp; cfg%mu1 = 1.0e-2_dp
    cfg%rho2 = 1.0_dp;    cfg%mu2 = 1.0e-5_dp
    cfg%ic_type     = IC_DROPLET
    cfg%ic_center_x = 0.5_dp; cfg%ic_center_y = 0.5_dp; cfg%ic_center_z = 0.5_dp
    cfg%ic_radius   = 0.25_dp
    cfg%solver_type   = SOLVER_AAL
    cfg%adaptative_al = .true.
    cfg%aal_mode      = AAL_PHYSICAL
    cfg%k_aal         = 100.0_dp
    cfg%r_al          = 500.0_dp  ! Vérifie que ce plancher n'écrase PLUS la phase légère !

    ok = sim%init_from_config(comm, cfg)
    if (.not. ok) then
       all_ok = .false.; return
    end if
    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local

    call sim%ns_solver%compute_adaptative_r_al(sim%mesh, sim%config, sim%fields, 0.01_dp)
    r_h_sum = 0.0_dp; r_l_sum = 0.0_dp; n_h = 0.0_dp; n_l = 0.0_dp; r_if_0 = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (sim%fields%C(i,j,k) > 0.99_dp) then
                r_h_sum = r_h_sum + sim%fields%r_aal(i,j,k); n_h = n_h + 1.0_dp
             else if (sim%fields%C(i,j,k) < 0.01_dp) then
                r_l_sum = r_l_sum + sim%fields%r_aal(i,j,k); n_l = n_l + 1.0_dp
             else
                r_if_0 = max(r_if_0, sim%fields%r_aal(i,j,k))
             end if
          end do
       end do
    end do
    r_h_g = global_sum(r_h_sum, comm) / max(1.0_dp, global_sum(n_h, comm))
    r_l_g = global_sum(r_l_sum, comm) / max(1.0_dp, global_sum(n_l, comm))
    r_if_0 = global_max(r_if_0, comm)
    ratio_phys = r_h_g / max(1.0e-30_dp, r_l_g)

    ! Activation tension superficielle : r_aal à l'interface doit augmenter (Éq. 14)
    sim%config%sigma = 1.0e5_dp
    call sim%ns_solver%compute_adaptative_r_al(sim%mesh, sim%config, sim%fields, 0.01_dp)
    r_if_sig = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (sim%fields%C(i,j,k) > 0.01_dp .and. sim%fields%C(i,j,k) < 0.99_dp) then
                r_if_sig = max(r_if_sig, sim%fields%r_aal(i,j,k))
             end if
          end do
       end do
    end do
    r_if_sig = global_max(r_if_sig, comm)

    ! 3AL algébrique (Vincent JCP 2014 Éq. 10)
    sim%config%sigma    = 0.0_dp
    sim%config%aal_mode = AAL_ALGEBRAIC
    call sim%ns_solver%compute_adaptative_r_al(sim%mesh, sim%config, sim%fields, 0.01_dp)
    r_h_sum = 0.0_dp; r_l_sum = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (sim%fields%C(i,j,k) > 0.99_dp) r_h_sum = r_h_sum + sim%fields%r_aal(i,j,k)
             if (sim%fields%C(i,j,k) < 0.01_dp) r_l_sum = r_l_sum + sim%fields%r_aal(i,j,k)
          end do
       end do
    end do
    r_h_g = global_sum(r_h_sum, comm) / max(1.0_dp, global_sum(n_h, comm))
    r_l_g = global_sum(r_l_sum, comm) / max(1.0_dp, global_sum(n_l, comm))
    ratio_3al = r_h_g / max(1.0e-30_dp, r_l_g)
    call sim%destroy()

    ! T3b : Poiseuille 3D avec AAL physique + projection correctrice étape 3
    call setup_base_cfg(cfg, 12_ip, 12_ip, 8_ip, 1.0_dp, 1.0_dp, 0.5_dp)
    cfg%rho1 = 1.0_dp; cfg%mu1 = 0.1_dp; cfg%gx = 0.8_dp
    cfg%enable_convection        = .false.
    cfg%bc_left%btype            = BC_PERIODIC; cfg%bc_right%btype = BC_PERIODIC
    cfg%bc_bottom%btype          = BC_DIRICHLET; cfg%bc_top%btype  = BC_DIRICHLET
    cfg%bc_back%btype            = BC_FREESLIP;  cfg%bc_front%btype = BC_FREESLIP
    cfg%solver_type              = SOLVER_AAL
    cfg%adaptative_al            = .false.  ! Vérifie que SOLVER_AAL active r_aal même si false !
    cfg%aal_mode                 = AAL_PHYSICAL
    cfg%aal_projection_corrector = .true.
    cfg%k_aal                    = 50.0_dp
    cfg%uzawa_iter               = 3_ip
    cfg%linear_solver            = LINEAR_BICGSTAB2
    cfg%precond_type             = PRECOND_RB_SSOR
    cfg%tol                      = 1.0e-9_dp
    cfg%max_iter                 = 300_ip

    ok = sim%init_from_config(comm, cfg)
    if (.not. ok) then
       all_ok = .false.; return
    end if
    do st = 1_ip, 16_ip
       call sim%step_navier_stokes(0.5_dp, it_k, div_phys)
    end do
    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    err2 = 0.0_dp; ref2 = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          yc   = y_center(sim%mesh, j)
          u_ex = (cfg%gx / (2.0_dp * cfg%mu1)) * yc * (1.0_dp - yc)
          do i = 1_ip, nx
             u_num = 0.5_dp * (sim%fields%u(i,j,k) + sim%fields%u(i+1,j,k))
             err2  = err2 + (u_num - u_ex)**2
             ref2  = ref2 + u_ex**2
          end do
       end do
    end do
    l2_phys = sqrt(global_sum(err2, comm) / max(1.0e-30_dp, global_sum(ref2, comm)))
    call sim%destroy()

    ! T3c : Poiseuille 3D avec 3AL algébrique + Décomposition Tensorielle + étape 3
    cfg%viscous_model = VISCOUS_TENSORIAL
    cfg%aal_mode      = AAL_ALGEBRAIC
    ok = sim%init_from_config(comm, cfg)
    if (.not. ok) then
       all_ok = .false.; return
    end if
    do st = 1_ip, 16_ip
       call sim%step_navier_stokes(0.5_dp, it_k, div_3al)
    end do
    err2 = 0.0_dp; ref2 = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          yc   = y_center(sim%mesh, j)
          u_ex = (cfg%gx / (2.0_dp * cfg%mu1)) * yc * (1.0_dp - yc)
          do i = 1_ip, nx
             u_num = 0.5_dp * (sim%fields%u(i,j,k) + sim%fields%u(i+1,j,k))
             err2  = err2 + (u_num - u_ex)**2
             ref2  = ref2 + u_ex**2
          end do
       end do
    end do
    l2_3al = sqrt(global_sum(err2, comm) / max(1.0e-30_dp, global_sum(ref2, comm)))
    call sim%destroy()

    if (rank == 0) then
       write(output_unit, '(A,F7.1,A,F7.1,A,ES8.2,A,ES8.2,A,ES9.2,A,ES9.2,A,ES9.2,A,ES9.2)') &
            "  T3 AAL/3AL: rH/rL(phys)=", ratio_phys, " (3AL)=", ratio_3al, &
            " r_if=", r_if_0, "->", r_if_sig, &
            " L2(phys)=", l2_phys, " div=", div_phys, " L2(3AL+Tens)=", l2_3al, " div=", div_3al
    end if
    if (ratio_phys < 100.0_dp .or. ratio_3al < 100.0_dp .or. r_if_sig <= r_if_0) all_ok = .false.
    if (l2_phys > 0.03_dp .or. div_phys > 1.0e-11_dp) all_ok = .false.
    if (l2_3al  > 0.03_dp .or. div_3al  > 1.0e-11_dp) all_ok = .false.
  end subroutine run_t3_aal_physical_and_3al

end program test_tensorial_aal_3d
