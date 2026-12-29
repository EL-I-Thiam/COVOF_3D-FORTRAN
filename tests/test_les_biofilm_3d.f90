!===============================================================================
! Programme : test_les_biofilm_3d
! Rôle      : Validation Semaine 3 J3-J4 (LES 3D & Biofilm Paliers B0-B4) :
!             - T1 : Annulation laminaire exacte WALE & Vreman (< 1e-12) sur
!                    Poiseuille plan 3D vs activation sur vortex 3D Taylor-Green
!                    + loi de paroi de Nikuradse
!             - T2 : Module de Thiele 3D analytique (Palier B2 Monod 1er ordre,
!                    erreur L2 vs cosh(phi_T*y)/cosh(phi_T*L) < 2%)
!             - T3 : Biofilm B1 Kozeny-Carman + B3 FCT 3D (plafond 1-eps_min) +
!                    B4 Rhéologie Herschel-Bulkley & sloughing von Mises 3D
!===============================================================================
program test_les_biofilm_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_constants
  use module_config,        only: config_t, biofilm_les_factor
  use module_mesh_3d,       only: mesh_3d_t, init_mesh_3d, destroy_mesh_3d, &
                                  x_face, y_face, z_face, x_center, y_center, z_center, cell_volume
  use module_fields_3d,     only: flow_fields_3d_t, allocate_optional_fields_3d
  use module_mpi_comm_3d,   only: global_sum, global_max, exchange_halos_velocity_3d, &
                                  exchange_halos_scalar_3d
  use module_turbulence_3d, only: update_turbulence_viscosity_3d, nikuradse_wall_stress_3d
  use module_biofilm_3d,    only: biofilm3d_init_fields, biofilm3d_apply_rheology_and_sloughing, &
                                  biofilm3d_step_growth
  use module_scalar_vsm_3d, only: scalar_vsm_3d_t, vsm3d_step_scalar, vsm3d_free
  implicit none

  integer :: rank, nprocs, ierr
  logical :: all_ok

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)

  all_ok = .true.
  call test_les_laminar_and_vortex(all_ok)
  call test_biofilm_thiele_3d(all_ok)
  call test_biofilm_fct_rheology_sloughing(all_ok)

  if (rank == 0) then
     if (all_ok) then
        write(output_unit, '(A,I0,A)') "[PASS] test_les_biofilm_3d (np=", nprocs, ")"
     else
        write(error_unit, '(A,I0,A)')  "[FAIL] test_les_biofilm_3d (np=", nprocs, ")"
     end if
  end if

  call MPI_Finalize(ierr)
  if (.not. all_ok) error stop 1

contains

  subroutine test_les_laminar_and_vortex(ok)
    logical, intent(inout) :: ok
    type(config_t)         :: cfg
    type(mesh_3d_t)        :: mesh
    type(flow_fields_3d_t) :: fields
    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: x, y, z, r_wale, r_vrem, r_smag, v_wale, v_vrem, tau_v, tau_cd, tau_log

    cfg%nx = 16_ip; cfg%ny = 16_ip; cfg%nz = 16_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1000.0_dp; cfg%mu1 = 1.0e-3_dp
    cfg%turbulence%enabled = .true.

    call init_mesh_3d(mesh, MPI_COMM_WORLD, cfg%nx, cfg%ny, cfg%nz, cfg%lx, cfg%ly, cfg%lz, &
                      .true., .false., .true.)
    call fields%allocate(mesh)
    call allocate_optional_fields_3d(fields, turbulence=.true.)
    fields%rho = cfg%rho1; fields%mu = cfg%mu1
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    ! 1. Poiseuille laminaire plan 3D : u(y) = 4*y*(1-y), v = w = 0
    fields%v = 0.0_dp; fields%w = 0.0_dp
    do k = 0_ip, nz + 1_ip
       do j = 0_ip, ny + 1_ip
          y = y_center(mesh, j)
          fields%u(:, j, k) = 4.0_dp * y * (1.0_dp - y)
       end do
    end do
    call exchange_halos_velocity_3d(fields, mesh)

    cfg%turbulence%model = "WALE"
    call update_turbulence_viscosity_3d(fields, mesh, cfg)
    r_wale = global_max(maxval(fields%mu_t(1:nx, 1:ny, 1:nz)) / cfg%mu1, MPI_COMM_WORLD)

    cfg%turbulence%model = "VREMAN"
    call update_turbulence_viscosity_3d(fields, mesh, cfg)
    r_vrem = global_max(maxval(fields%mu_t(1:nx, 1:ny, 1:nz)) / cfg%mu1, MPI_COMM_WORLD)

    cfg%turbulence%model = "SMAGORINSKY"
    call update_turbulence_viscosity_3d(fields, mesh, cfg)
    r_smag = global_max(maxval(fields%mu_t(1:nx, 1:ny, 1:nz)) / cfg%mu1, MPI_COMM_WORLD)

    ! 2. Vortex 3D solénoïdal Taylor-Green
    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny
          y = y_center(mesh, j)
          do i = 1_ip, nx + 1_ip
             x = x_face(mesh, i)
             fields%u(i, j, k) = sin(2.0_dp * PI * x) * cos(2.0_dp * PI * y) * cos(2.0_dp * PI * z)
          end do
       end do
    end do
    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny + 1_ip
          y = y_face(mesh, j)
          do i = 1_ip, nx
             x = x_center(mesh, i)
             fields%v(i, j, k) = -cos(2.0_dp * PI * x) * sin(2.0_dp * PI * y) * cos(2.0_dp * PI * z)
          end do
       end do
    end do
    fields%w = 0.0_dp
    call exchange_halos_velocity_3d(fields, mesh)

    cfg%turbulence%model = "WALE"
    call update_turbulence_viscosity_3d(fields, mesh, cfg)
    v_wale = global_max(maxval(fields%mu_t(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)

    cfg%turbulence%model = "VREMAN"
    call update_turbulence_viscosity_3d(fields, mesh, cfg)
    v_vrem = global_max(maxval(fields%mu_t(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)

    ! 3. Loi de paroi Nikuradse
    cfg%turbulence%wall_stress_model = "VISCOUS"
    tau_v = nikuradse_wall_stress_3d(1000.0_dp, 1.0e-3_dp, 0.5_dp, 0.01_dp, cfg)
    cfg%turbulence%wall_stress_model = "QUADRATIC_CD"; cfg%turbulence%bed_Cd = 0.0025_dp
    tau_cd = nikuradse_wall_stress_3d(1000.0_dp, 1.0e-3_dp, 0.5_dp, 0.01_dp, cfg)
    cfg%turbulence%wall_stress_model = "LOG_LAW"; cfg%turbulence%roughness_ks = 1.0e-3_dp
    tau_log = nikuradse_wall_stress_3d(1000.0_dp, 1.0e-3_dp, 0.5_dp, 0.01_dp, cfg)

    if (rank == 0) then
       write(output_unit, '(A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3)') &
            "  T1 LES3D: Poiseuille WALE=", r_wale, " VREMAN=", r_vrem, " SMAG=", r_smag, &
            " | TG3D WALE=", v_wale, " VREMAN=", v_vrem
    end if

    if (r_wale > 1.0e-12_dp .or. r_vrem > 1.0e-12_dp .or. r_smag < 1.0e-2_dp .or. &
        v_wale < 1.0e-2_dp .or. v_vrem < 1.0e-2_dp .or. &
        tau_v <= 0.0_dp .or. tau_cd <= 0.0_dp .or. tau_log <= tau_v) then
       ok = .false.
    end if

    call fields%free()
    call destroy_mesh_3d(mesh)
  end subroutine test_les_laminar_and_vortex

  subroutine test_biofilm_thiele_3d(ok)
    logical, intent(inout) :: ok
    type(config_t)         :: cfg
    type(mesh_3d_t)        :: mesh
    type(flow_fields_3d_t) :: fields
    type(scalar_vsm_3d_t)  :: phi_solver
    integer(ip) :: i, j, k, step, nx, ny, nz
    real(dp)    :: dvol, y, k_rxn, phi_thiele, phi_ref, num_e, den_e, rel_l2

    cfg%nx = 8_ip; cfg%ny = 24_ip; cfg%nz = 8_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1000.0_dp; cfg%mu1 = 1.0e-3_dp
    cfg%bc_top%phi_type = BC_DIRICHLET
    cfg%bc_top%phi_val  = 1.0_dp

    cfg%scalar_transport%enabled        = .true.
    cfg%scalar_transport%scheme         = "EULERIAN_UPWIND"
    cfg%scalar_transport%diffusivity    = 0.05_dp
    cfg%scalar_transport%phase_confined = .false.
    cfg%scalar_transport%mask_obstacles = .false.

    cfg%biofilm%enabled           = .true.
    cfg%biofilm%ic_type           = "UNIFORM"
    cfg%biofilm%ic_eps0           = 0.5_dp
    cfg%biofilm%eps_min           = 0.1_dp
    cfg%biofilm%diffusivity_model = "CONSTANT_RATIO"
    cfg%biofilm%diffusivity_ratio = 1.0_dp
    cfg%biofilm%reaction_enabled  = .true.
    cfg%biofilm%kinetics_model    = "FIRST_ORDER"
    cfg%biofilm%mu_max            = 0.1_dp
    cfg%biofilm%yield_Y           = 0.5_dp
    cfg%biofilm%Ks                = 1.0_dp

    call init_mesh_3d(mesh, MPI_COMM_WORLD, cfg%nx, cfg%ny, cfg%nz, cfg%lx, cfg%ly, cfg%lz, &
                      .false., .false., .false.)
    call fields%allocate(mesh)
    call allocate_optional_fields_3d(fields, scalar_phi=.true., biofilm=.true.)
    fields%rho = cfg%rho1; fields%mu = cfg%mu1; fields%phi = 1.0_dp
    call biofilm3d_init_fields(fields, mesh, cfg)

    do step = 1_ip, 60_ip
       call vsm3d_step_scalar(phi_solver, mesh, cfg, fields, real(step-1_ip, dp)*0.5_dp, 0.5_dp)
    end do

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dvol       = cell_volume(mesh)
    k_rxn      = (cfg%biofilm%mu_max * 0.5_dp / cfg%biofilm%yield_Y) / cfg%biofilm%Ks
    phi_thiele = cfg%ly * sqrt(k_rxn / cfg%scalar_transport%diffusivity)

    num_e = 0.0_dp; den_e = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          y       = y_center(mesh, j)
          phi_ref = cosh(phi_thiele * y) / cosh(phi_thiele * cfg%ly)
          do i = 1_ip, nx
             num_e = num_e + (fields%phi(i, j, k) - phi_ref)**2 * dvol
             den_e = den_e + (phi_ref**2) * dvol
          end do
       end do
    end do
    rel_l2 = sqrt(global_sum(num_e, MPI_COMM_WORLD) / max(1.0e-15_dp, global_sum(den_e, MPI_COMM_WORLD)))

    if (rank == 0) then
       write(output_unit, '(A,F7.4,A,ES10.3)') "  T2 Biofilm Thiele 3D: phi_T=", phi_thiele, " rel_L2=", rel_l2
    end if
    if (rel_l2 > 2.0e-2_dp) ok = .false.

    call vsm3d_free(phi_solver)
    call fields%free()
    call destroy_mesh_3d(mesh)
  end subroutine test_biofilm_thiele_3d

  subroutine test_biofilm_fct_rheology_sloughing(ok)
    logical, intent(inout) :: ok
    type(config_t)         :: cfg
    type(mesh_3d_t)        :: mesh
    type(flow_fields_3d_t) :: fields
    integer(ip) :: j, k, nx, ny, nz
    real(dp)    :: y, dvol, inv_k_max, les_damp, b0_tot, b1_tot, b_max, mu_max_v

    cfg%nx = 12_ip; cfg%ny = 12_ip; cfg%nz = 12_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%rho1 = 1000.0_dp; cfg%mu1 = 1.0e-3_dp

    cfg%biofilm%enabled            = .true.
    cfg%biofilm%ic_type            = "LAYER"
    cfg%biofilm%ic_layer_thickness = 0.35_dp
    cfg%biofilm%ic_smooth_delta    = 0.0_dp
    cfg%biofilm%ic_eps0            = 0.70_dp
    cfg%biofilm%eps_min            = 0.10_dp
    cfg%biofilm%K0_bio             = 1.0e-6_dp
    cfg%biofilm%reaction_enabled   = .true.
    cfg%biofilm%growth_enabled     = .true.
    cfg%biofilm%mu_max             = 0.5_dp
    cfg%biofilm%Ks                 = 0.05_dp
    cfg%biofilm%kd                 = 0.0_dp
    cfg%biofilm%time_accel         = 1.0_dp
    cfg%biofilm%rheology_model     = "HERSCHEL_BULKLEY"
    cfg%biofilm%eps_hb_K           = 0.5_dp
    cfg%biofilm%eps_hb_n           = 0.6_dp
    cfg%biofilm%eps_hb_tau_y       = 0.2_dp
    cfg%biofilm%sigma_vm_crit      = 0.5_dp
    cfg%biofilm%k_slough           = 0.5_dp

    call init_mesh_3d(mesh, MPI_COMM_WORLD, cfg%nx, cfg%ny, cfg%nz, cfg%lx, cfg%ly, cfg%lz, &
                      .false., .false., .false.)
    call fields%allocate(mesh)
    call allocate_optional_fields_3d(fields, scalar_phi=.true., biofilm=.true.)
    fields%rho = cfg%rho1; fields%mu = cfg%mu1; fields%phi = 1.0_dp
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dvol = cell_volume(mesh)

    call biofilm3d_init_fields(fields, mesh, cfg)
    inv_k_max = global_max(maxval(fields%inv_K(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)
    les_damp  = biofilm_les_factor(0.30_dp, cfg%biofilm)
    b0_tot    = global_sum(sum(fields%B(1:nx, 1:ny, 1:nz)) * dvol, MPI_COMM_WORLD)

    ! Palier B3 : Croissance + redistribution FCT 3D (plafond 1 - eps_min = 0.90)
    call biofilm3d_step_growth(fields, mesh, cfg, 1.0_dp)
    b1_tot = global_sum(sum(fields%B(1:nx, 1:ny, 1:nz)) * dvol, MPI_COMM_WORLD)
    b_max  = global_max(maxval(fields%B(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)

    ! Palier B4 : Cisaillement -> Herschel-Bulkley + von Mises 3D -> sloughing
    do k = 0_ip, nz + 1_ip
       do j = 0_ip, ny + 1_ip
          y = y_center(mesh, j)
          fields%u(:, j, k) = 2.0_dp * y
       end do
    end do
    call exchange_halos_velocity_3d(fields, mesh)
    call biofilm3d_apply_rheology_and_sloughing(fields, mesh, cfg, 0.1_dp)
    mu_max_v = global_max(maxval(fields%mu(1:nx, 1:ny, 1:nz)), MPI_COMM_WORLD)

    if (rank == 0) then
       write(output_unit, '(A,ES10.3,A,F6.3,A,F6.4,A,F6.4,A,ES10.3,A,ES10.3)') &
            "  T3 Biofilm B1-B4: invK=", inv_k_max, " maxB=", b_max, " B0=", b0_tot, &
            " B1=", b1_tot, " sig_vM=", fields%biofilm_max_sigma_vm, " slough=", fields%biofilm_sloughed_mass
    end if

    if (inv_k_max <= 1.0e5_dp .or. les_damp >= 0.5_dp .or. b_max > 0.9000001_dp .or. &
        b1_tot <= b0_tot .or. mu_max_v <= 0.1_dp .or. &
        fields%biofilm_max_sigma_vm <= cfg%biofilm%sigma_vm_crit .or. &
        fields%biofilm_sloughed_mass <= 0.0_dp) then
       ok = .false.
    end if

    call fields%free()
    call destroy_mesh_3d(mesh)
  end subroutine test_biofilm_fct_rheology_sloughing

end program test_les_biofilm_3d
