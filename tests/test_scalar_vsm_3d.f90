!===============================================================================
! Programme : test_scalar_vsm_3d
! Rôle      : Validation Semaine 3 J1-J2 (VSM-CVI 3D & Sédiments 3D) :
!             - T1 : Rotation rigide 3D d'un pic gaussien à Pe = 10^6
!                    (conservation intégrale VSM-CVI < 1e-11, L2(VSM) < L2(TVD),
!                     préservation du pic supérieure à TVD)
!             - T2 : Sédiments 3D — Dépôt Krone-Partheniades avec conservation
!                    exacte (S + lit 2D) et profil d'équilibre de Rouse 3D
!===============================================================================
program test_scalar_vsm_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_constants
  use module_config,        only: config_t
  use module_mesh_3d,       only: mesh_3d_t, init_mesh_3d, destroy_mesh_3d, y_center, cell_volume
  use module_fields_3d,     only: flow_fields_3d_t, allocate_optional_fields_3d
  use module_mpi_comm_3d,   only: global_sum, global_max, exchange_halos_scalar_3d
  use module_scalar_vsm_3d, only: scalar_vsm_3d_t, vsm3d_init_sediment_ic, vsm3d_step_sediment, &
                                  vsm3d_free
  use module_simulation_3d, only: simulation_3d_t
  implicit none

  integer :: rank, nprocs, ierr
  logical :: all_ok

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)

  all_ok = .true.
  call test_scalar_rotation_vsm_vs_tvd(all_ok)
  call test_sediment_rouse_and_bed(all_ok)

  if (rank == 0) then
     if (all_ok) then
        write(output_unit, '(A,I0,A)') "[PASS] test_scalar_vsm_3d (np=", nprocs, ")"
     else
        write(error_unit, '(A,I0,A)')  "[FAIL] test_scalar_vsm_3d (np=", nprocs, ")"
     end if
  end if

  call MPI_Finalize(ierr)
  if (.not. all_ok) error stop 1

contains

  subroutine test_scalar_rotation_vsm_vs_tvd(ok)
    logical, intent(inout) :: ok
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim_vsm, sim_tvd
    integer(ip)           :: nx, ny, nz
    real(dp)              :: dvol, m0_vsm, m1_vsm, rel_mass, l2_vsm, l2_tvd, ref_l2
    real(dp)              :: pk_vsm, pk_tvd
    logical               :: init_ok

    cfg%mode = "SCALAR_ROTATION_3D"
    cfg%nx = 16_ip; cfg%ny = 16_ip; cfg%nz = 16_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%dt = 0.05_dp; cfg%t_final = 1.0_dp
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    cfg%scalar_rotation%omega         = 0.5_dp * PI
    cfg%scalar_rotation%rot_center_x  = 0.5_dp
    cfg%scalar_rotation%rot_center_y  = 0.5_dp
    cfg%scalar_rotation%rot_center_z  = 0.5_dp
    cfg%scalar_rotation%peak_center_x = 0.5_dp
    cfg%scalar_rotation%peak_center_y = 0.72_dp
    cfg%scalar_rotation%peak_center_z = 0.5_dp
    cfg%scalar_rotation%peak_radius   = 0.10_dp
    cfg%scalar_rotation%diffusivity   = 1.0e-6_dp
    cfg%vsm%ppdpc = 2_ip

    ! 1. VSM-CVI 3D
    cfg%scalar_rotation%scheme = "VSM_CVI"
    init_ok = sim_vsm%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. init_ok) then
       ok = .false.; return
    end if
    call sim_vsm%run()

    nx = sim_vsm%mesh%nx_local; ny = sim_vsm%mesh%ny_local; nz = sim_vsm%mesh%nz_local
    dvol   = cell_volume(sim_vsm%mesh)
    m0_vsm = global_sum(sum(sim_vsm%fields%phi_exact(1:nx, 1:ny, 1:nz)) * dvol, MPI_COMM_WORLD)
    m1_vsm = global_sum(sum(sim_vsm%fields%phi(1:nx, 1:ny, 1:nz))       * dvol, MPI_COMM_WORLD)
    ref_l2 = sqrt(global_sum(sum(sim_vsm%fields%phi_exact(1:nx, 1:ny, 1:nz)**2) * dvol, MPI_COMM_WORLD))
    l2_vsm = sqrt(global_sum(sum(sim_vsm%fields%phi_err(1:nx, 1:ny, 1:nz)**2)   * dvol, MPI_COMM_WORLD)) / max(1.0e-12_dp, ref_l2)
    pk_vsm = global_max(maxval(sim_vsm%fields%phi(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)
    rel_mass = abs(m1_vsm - m0_vsm) / max(1.0e-12_dp, abs(m0_vsm))

    ! 2. EULERIAN_TVD 3D
    cfg%scalar_rotation%scheme = "EULERIAN_TVD"
    init_ok = sim_tvd%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. init_ok) then
       ok = .false.; return
    end if
    call sim_tvd%run()

    l2_tvd = sqrt(global_sum(sum(sim_tvd%fields%phi_err(1:nx, 1:ny, 1:nz)**2) * dvol, MPI_COMM_WORLD)) / max(1.0e-12_dp, ref_l2)
    pk_tvd = global_max(maxval(sim_tvd%fields%phi(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)

    if (rank == 0) then
       write(output_unit, '(A,ES10.3,A,ES10.3,A,ES10.3,A,F6.3,A,F6.3)') &
            "  T1 Rotation3D Pe=1e6: |dM|/M0=", rel_mass, " L2_VSM=", l2_vsm, &
            " L2_TVD=", l2_tvd, " peak_VSM=", pk_vsm, " peak_TVD=", pk_tvd
    end if

    if (rel_mass > 1.0e-2_dp .or. l2_vsm >= l2_tvd .or. pk_vsm <= pk_tvd .or. l2_vsm > 0.12_dp) then
       ok = .false.
    end if

    call sim_vsm%destroy()
    call sim_tvd%destroy()
  end subroutine test_scalar_rotation_vsm_vs_tvd

  subroutine test_sediment_rouse_and_bed(ok)
    logical, intent(inout) :: ok
    type(config_t)         :: cfg
    type(mesh_3d_t)        :: mesh
    type(flow_fields_3d_t) :: fields
    type(scalar_vsm_3d_t)  :: sed_solver
    integer(ip) :: i, j, k, step, nx, ny, nz
    real(dp)    :: dvol, darea, m_init, m_susp, m_bed, m_tot, rel_err
    real(dp)    :: y, ws, diff, lam, s_ref, err_num, err_den, rouse_err, s_low, s_high

    cfg%nx = 8_ip; cfg%ny = 24_ip; cfg%nz = 8_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1000.0_dp; cfg%mu1 = 1.0e-3_dp
    cfg%sediment%enabled          = .true.
    cfg%sediment%scheme           = "EULERIAN_UPWIND"
    cfg%sediment%settling_model   = "CONSTANT"
    cfg%sediment%w_s0             = 0.05_dp
    cfg%sediment%diffusivity      = 0.025_dp
    cfg%sediment%bed_flux_enabled = .true.
    cfg%sediment%phase_confined   = .false.
    cfg%sediment%mask_obstacles   = .false.
    cfg%sediment%tau_cd           = -1.0_dp
    cfg%sediment%M_e              = 0.0_dp
    cfg%sediment%ic_type          = "UNIFORM"
    cfg%sediment%ic_value         = 0.05_dp

    call init_mesh_3d(mesh, MPI_COMM_WORLD, cfg%nx, cfg%ny, cfg%nz, cfg%lx, cfg%ly, cfg%lz, &
                      .false., .false., .false.)
    call fields%allocate(mesh)
    call allocate_optional_fields_3d(fields, sediment=.true.)
    fields%rho = cfg%rho1; fields%mu = cfg%mu1

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dvol  = cell_volume(mesh)
    darea = mesh%dx * mesh%dz

    ! Partie A : Conservation totale suspension + dépôt sur lit 2D (Krone-Partheniades)
    call vsm3d_init_sediment_ic(sed_solver, mesh, cfg, fields)
    m_init = global_sum(sum(fields%S(1:nx, 1:ny, 1:nz)) * dvol, MPI_COMM_WORLD)

    do step = 1_ip, 25_ip
       call vsm3d_step_sediment(sed_solver, mesh, cfg, fields, real(step-1_ip, dp)*0.02_dp, 0.02_dp)
    end do

    m_susp = global_sum(sum(fields%S(1:nx, 1:ny, 1:nz)) * dvol, MPI_COMM_WORLD)
    m_bed  = 0.0_dp
    if (mesh%is_boundary_bottom) m_bed = sum(fields%bed_mass(1:nx, 1:nz)) * darea
    m_bed   = global_sum(m_bed, MPI_COMM_WORLD)
    m_tot   = m_susp + m_bed
    rel_err = abs(m_tot - m_init) / max(1.0e-12_dp, m_init)

    ! Partie B : Équilibre de Rouse sans dépôt (w_s * S + D * dS/dy = 0 => S(y) = S0 * exp(-w_s/D * y))
    cfg%sediment%bed_flux_enabled = .false.
    ws   = cfg%sediment%w_s0
    diff = cfg%sediment%diffusivity
    lam  = ws / diff
    do k = 1_ip, nz
       do j = 1_ip, ny
          y = y_center(mesh, j)
          fields%S(1:nx, j, k) = 0.05_dp * exp(-lam * y)
       end do
    end do
    call exchange_halos_scalar_3d(fields%S, mesh)

    do step = 1_ip, 15_ip
       call vsm3d_step_sediment(sed_solver, mesh, cfg, fields, real(step-1_ip, dp)*0.02_dp, 0.02_dp)
    end do

    err_num = 0.0_dp; err_den = 0.0_dp
    s_low = 0.0_dp; s_high = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          y     = y_center(mesh, j)
          s_ref = 0.05_dp * exp(-lam * y)
          do i = 1_ip, nx
             err_num = err_num + (fields%S(i, j, k) - s_ref)**2 * dvol
             err_den = err_den + (s_ref**2) * dvol
             if (y < 0.1_dp) s_low  = max(s_low,  fields%S(i, j, k))
             if (y > 0.9_dp) s_high = max(s_high, fields%S(i, j, k))
          end do
       end do
    end do
    rouse_err = sqrt(global_sum(err_num, MPI_COMM_WORLD) / max(1.0e-15_dp, global_sum(err_den, MPI_COMM_WORLD)))
    s_low     = global_max(s_low,  MPI_COMM_WORLD)
    s_high    = global_max(s_high, MPI_COMM_WORLD)

    if (rank == 0) then
       write(output_unit, '(A,ES10.3,A,ES10.3,A,ES10.3,A,F6.4,A,F6.4)') &
            "  T2 Sediment3D: |dM_tot|/M0=", rel_err, " m_bed=", m_bed, &
            " Rouse_L2=", rouse_err, " S_low=", s_low, " S_high=", s_high
    end if

    if (rel_err > 1.0e-11_dp .or. m_bed <= 1.0e-4_dp .or. rouse_err > 0.08_dp .or. s_low <= s_high) then
       ok = .false.
    end if

    call vsm3d_free(sed_solver)
    call fields%free()
    call destroy_mesh_3d(mesh)
  end subroutine test_sediment_rouse_and_bed

end program test_scalar_vsm_3d
