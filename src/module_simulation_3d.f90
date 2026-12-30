!===============================================================================
! Module      : module_simulation_3d
! Description : Moteur d'orchestration principal de COVOF-3D en Fortran 2018 :
!               - Cycle de vie (init, step, run, destroy)
!               - Couplages MONOLITHIC, AL, AAL et STANDARD_PROJECTION (PCG+GMG)
!               - Intégration temporelle EULER / GEAR (BDF2) et dt adaptatif CFL
!               - Mode de vérification analytique du Laplacien 3D
!               - Énergie thermique Boussinesq & exports VTK binaire / CSV
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_simulation_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,        only: dp, ip
  use module_constants
  use module_config,           only: config_t, load_config_from_json
  use module_mesh_3d
  use module_fields_3d
  use module_mpi_comm_3d
  use module_navier_stokes_3d
  use module_linear_solvers_3d
  use module_interface_vof_3d, only: set_initial_conditions_vof_3d, advect_vof_3d, &
                                     update_physical_properties_3d, compute_curvature_and_csf_3d, &
                                     write_vof_markers_vtk_3d, free_vof_markers_3d, &
                                     reinit_vof_markers_on_restart_3d
  use module_compressible_3d,  only: comp3d_init_fields, comp3d_update_thermo_properties, &
                                     comp3d_step_ssp_rk3_inertial, comp3d_update_total_energy, &
                                     comp3d_update_density_from_eos
  use module_scalar_vsm_3d,    only: scalar_vsm_3d_t, vsm3d_init_scalar_ic, vsm3d_init_sediment_ic, &
                                     vsm3d_step_scalar, vsm3d_step_sediment, vsm3d_free
  use module_turbulence_3d,    only: update_turbulence_viscosity_3d
  use module_biofilm_3d,       only: biofilm3d_init_fields, biofilm3d_update_porous_fields, &
                                     biofilm3d_apply_rheology_and_sloughing, biofilm3d_step_growth
  use module_vtk_writer_3d,    only: vtk_writer_3d_t
  use module_checkpoint_3d,    only: checkpoint_write_3d, checkpoint_read_3d
  implicit none
  private

  public :: simulation_3d_t

  type :: simulation_3d_t
     type(config_t)           :: config
     type(mesh_3d_t)          :: mesh
     type(flow_fields_3d_t)   :: fields
     type(navier_stokes_3d_t) :: ns_solver
     type(scalar_vsm_3d_t)    :: scalar_vsm
     type(scalar_vsm_3d_t)    :: sediment_vsm
     type(vtk_writer_3d_t)    :: vtk_writer
     real(dp), allocatable    :: x_vec_buf(:), rhs_vec_buf(:)
     real(dp)                 :: current_time = 0.0_dp
     integer(ip)              :: current_step = 0_ip
     logical                  :: is_init = .false.
  contains
     procedure :: init                     => sim3d_init
     procedure :: init_from_config         => sim3d_init_from_config
     procedure :: destroy                  => sim3d_destroy
     procedure :: compute_time_step        => sim3d_compute_time_step
     procedure :: solve_standard_projection => sim3d_solve_standard_projection
     procedure :: step_navier_stokes       => sim3d_step_navier_stokes
     procedure :: run                      => sim3d_run
  end type simulation_3d_t

contains

  logical function sim3d_init(this, comm, config_file) result(ok)
    class(simulation_3d_t), intent(inout) :: this
    type(MPI_Comm),         intent(in)    :: comm
    character(len=*),       intent(in)    :: config_file
    type(config_t) :: cfg
    integer(ip)    :: io_err

    ok = .false.
    call load_config_from_json(config_file, cfg, io_err)
    if (io_err /= 0_ip) return
    ok = this%init_from_config(comm, cfg)
  end function sim3d_init

  logical function sim3d_init_from_config(this, comm, cfg) result(ok)
    class(simulation_3d_t), intent(inout) :: this
    type(MPI_Comm),         intent(in)    :: comm
    type(config_t),         intent(in)    :: cfg

    logical     :: per_x, per_y, per_z, need_phi
    integer(ip) :: ck_step, ck_err
    real(dp)    :: ck_time, ck_dt

    call this%destroy()
    this%config       = cfg
    this%current_time = 0.0_dp
    this%current_step = 0_ip

    per_x = (cfg%bc_left%btype   == BC_PERIODIC .or. cfg%bc_right%btype == BC_PERIODIC)
    per_y = (cfg%bc_bottom%btype == BC_PERIODIC .or. cfg%bc_top%btype   == BC_PERIODIC)
    per_z = (cfg%bc_back%btype   == BC_PERIODIC .or. cfg%bc_front%btype == BC_PERIODIC)

    call init_mesh_3d(this%mesh, comm, cfg%nx, cfg%ny, cfg%nz, cfg%lx, cfg%ly, cfg%lz, &
                      per_x, per_y, per_z, cfg%px, cfg%py, cfg%pz)
    call this%fields%allocate(this%mesh)
    need_phi = cfg%scalar_transport%enabled .or. &
               trim(adjustl(cfg%mode)) == "SCALAR_ROTATION" .or. &
               trim(adjustl(cfg%mode)) == "SCALAR_ROTATION_3D"
    call allocate_optional_fields_3d(this%fields, &
                                     compressible=cfg%compressible, &
                                     markers=cfg%use_markers, &
                                     scalar_phi=need_phi, &
                                     sediment=cfg%sediment%enabled, &
                                     turbulence=cfg%turbulence%enabled, &
                                     biofilm=cfg%biofilm%enabled, &
                                     tensorial=(cfg%viscous_model == VISCOUS_TENSORIAL))

    this%fields%u   = cfg%ic_u
    this%fields%v   = cfg%ic_v
    this%fields%w   = cfg%ic_w
    this%fields%p   = cfg%ic_p0
    this%fields%T   = cfg%T_ref
    this%fields%rho = cfg%rho1
    this%fields%mu  = cfg%mu1

    call update_solid_mask_3d(this%fields, this%mesh, this%config)
    if (cfg%biofilm%enabled) call biofilm3d_init_fields(this%fields, this%mesh, this%config)
    if (cfg%enable_two_phase .or. trim(adjustl(cfg%mode)) == "VORTEX_ADVECTION") then
       call set_initial_conditions_vof_3d(this%fields, this%mesh, this%config)
       call update_physical_properties_3d(this%fields, this%mesh, this%config)
       call compute_curvature_and_csf_3d(this%fields, this%mesh, this%config)
    else
       if (cfg%turbulence%enabled) call update_turbulence_viscosity_3d(this%fields, this%mesh, this%config)
       call compute_face_densities_3d(this%fields, this%mesh)
       call compute_edge_viscosities_3d(this%fields, this%mesh)
    end if
    if (cfg%viscous_model == VISCOUS_TENSORIAL) then
       call compute_tensorial_viscosities_3d(this%fields, this%mesh, this%config)
    end if
    if (cfg%compressible) then
       call comp3d_init_fields(this%fields, this%mesh, this%config)
       call compute_face_densities_3d(this%fields, this%mesh)
    end if
    if (len_trim(cfg%restart_file) > 0) then
       call checkpoint_read_3d(trim(cfg%restart_file), this%mesh, this%fields, &
                               ck_step, ck_time, ck_dt, ck_err)
       if (ck_err /= 0_ip) then
          if (this%mesh%rank == 0_ip) then
             write(error_unit, '(A,A)') "ERREUR: échec lecture checkpoint MPI-IO : ", trim(cfg%restart_file)
          end if
          call this%destroy()
          ok = .false.
          return
       end if
       this%current_step = ck_step
       this%current_time = ck_time
       if (cfg%biofilm%enabled) call biofilm3d_update_porous_fields(this%fields, this%mesh, this%config)
       if (cfg%enable_two_phase) then
          call reinit_vof_markers_on_restart_3d(this%fields, this%mesh, this%config)
          call update_physical_properties_3d(this%fields, this%mesh, this%config)
          call compute_curvature_and_csf_3d(this%fields, this%mesh, this%config)
       else
          if (cfg%turbulence%enabled) call update_turbulence_viscosity_3d(this%fields, this%mesh, this%config)
          call compute_face_densities_3d(this%fields, this%mesh)
          call compute_edge_viscosities_3d(this%fields, this%mesh)
       end if
       if (cfg%viscous_model == VISCOUS_TENSORIAL) then
          call compute_tensorial_viscosities_3d(this%fields, this%mesh, this%config)
       end if
       if (cfg%compressible) then
          call comp3d_update_thermo_properties(this%fields, this%mesh, this%config)
       end if
       if (this%fields%has_nm1) then
          this%fields%rho_u_old = this%fields%rho_u
          this%fields%rho_v_old = this%fields%rho_v
          this%fields%rho_w_old = this%fields%rho_w
       end if
    end if
    call apply_velocity_bc_3d(this%fields, this%mesh, this%config)
    call apply_thermal_bc_3d(this%fields, this%mesh, this%config)
    call exchange_halos_velocity_3d(this%fields, this%mesh)

    if (cfg%scalar_transport%enabled) then
       call vsm3d_init_scalar_ic(this%scalar_vsm, this%mesh, this%config, this%fields)
    end if
    if (cfg%sediment%enabled) then
       call vsm3d_init_sediment_ic(this%sediment_vsm, this%mesh, this%config, this%fields)
    end if

    call this%ns_solver%init(this%mesh, this%config)
    allocate(this%x_vec_buf(this%ns_solver%n_owned_total),   source=0.0_dp)
    allocate(this%rhs_vec_buf(this%ns_solver%n_owned_total), source=0.0_dp)
    this%is_init = .true.
    ok = .true.
  end function sim3d_init_from_config

  subroutine sim3d_destroy(this)
    class(simulation_3d_t), intent(inout) :: this
    if (.not. this%is_init) return
    call vsm3d_free(this%scalar_vsm)
    call vsm3d_free(this%sediment_vsm)
    call free_vof_markers_3d()
    call this%vtk_writer%finalize()
    call this%ns_solver%destroy()
    if (allocated(this%x_vec_buf))   deallocate(this%x_vec_buf)
    if (allocated(this%rhs_vec_buf)) deallocate(this%rhs_vec_buf)
    call this%fields%free()
    call destroy_mesh_3d(this%mesh)
    this%is_init = .false.
  end subroutine sim3d_destroy

  real(dp) function sim3d_compute_time_step(this)
    class(simulation_3d_t), intent(in) :: this
    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: u_max_loc, u_max, spd, h_min, dt_cfl, dt_sig

    sim3d_compute_time_step = this%config%dt
    if (.not. this%config%adaptive_dt) return

    nx = this%mesh%nx_local; ny = this%mesh%ny_local; nz = this%mesh%nz_local
    u_max_loc = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             spd = max(abs(this%fields%u(i,j,k)), max(abs(this%fields%v(i,j,k)), abs(this%fields%w(i,j,k))))
             u_max_loc = max(u_max_loc, spd)
          end do
       end do
    end do
    u_max = global_max(u_max_loc, this%mesh%comm)
    h_min = min(this%mesh%dx, min(this%mesh%dy, this%mesh%dz))
    if (u_max > 1.0e-12_dp) then
       dt_cfl = this%config%cfl_max * h_min / u_max
       sim3d_compute_time_step = min(sim3d_compute_time_step, dt_cfl)
    end if
    if (this%config%enable_two_phase .and. this%config%enable_surface_tension .and. &
        this%config%sigma > 0.0_dp) then
       dt_sig = 0.5_dp * sqrt((this%config%rho1 + this%config%rho2) * (h_min ** 3) / &
                              (2.0_dp * PI * this%config%sigma))
       sim3d_compute_time_step = min(sim3d_compute_time_step, dt_sig)
    end if
  end function sim3d_compute_time_step

  !=============================================================================
  ! Projection standard incrémentale 3D (Poisson pression PCG + Multigrille GMG)
  !=============================================================================
  subroutine sim3d_solve_standard_projection(this, dt, iters_p, max_div)
    class(simulation_3d_t), intent(inout) :: this
    real(dp),               intent(in)    :: dt
    integer(ip),            intent(out)   :: iters_p
    real(dp),               intent(out)   :: max_div

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: dx, dy, dz, ax, ay, az, dvol, dt_safe, c_time, div_v, max_loc
    real(dp), allocatable :: aW(:,:,:), aE(:,:,:), aS(:,:,:), aN(:,:,:), aB(:,:,:), aF(:,:,:), aP(:,:,:)
    real(dp), allocatable :: rhs_p(:,:,:), dp_3d(:,:,:)
    logical :: is_wall

    nx = this%mesh%nx_local; ny = this%mesh%ny_local; nz = this%mesh%nz_local
    dx = this%mesh%dx; dy = this%mesh%dy; dz = this%mesh%dz
    ax = dy * dz; ay = dx * dz; az = dx * dy
    dvol    = dx * dy * dz
    dt_safe = max(1.0e-15_dp, dt)
    c_time  = merge(1.5_dp, 1.0_dp, this%config%time_scheme == TIME_SCHEME_GEAR .and. this%fields%has_nm1)

    allocate(aW(nx,ny,nz), aE(nx,ny,nz), aS(nx,ny,nz), aN(nx,ny,nz), aB(nx,ny,nz), aF(nx,ny,nz), aP(nx,ny,nz))
    allocate(rhs_p(nx,ny,nz), dp_3d(0:nx+1, 0:ny+1, 0:nz+1))
    aW = 0.0_dp; aE = 0.0_dp; aS = 0.0_dp; aN = 0.0_dp; aB = 0.0_dp; aF = 0.0_dp; dp_3d = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             is_wall = (i == 1_ip .and. this%mesh%is_boundary_left .and. &
                        (this%config%bc_left%btype == BC_DIRICHLET .or. this%config%bc_left%btype == BC_FREESLIP)) .or. &
                       (is_u_face_in_obstacle_3d(this%mesh, this%config, i, j, k) .and. &
                        get_u_obstacle_perm_3d(this%mesh, this%config, i, j, k) <= 1.0e-12_dp)
             if (.not. is_wall) aW(i,j,k) = (ax / dx) / max(1.0e-12_dp, this%fields%rho_u(i,j,k))

             is_wall = (i == nx .and. this%mesh%is_boundary_right .and. &
                        (this%config%bc_right%btype == BC_DIRICHLET .or. this%config%bc_right%btype == BC_FREESLIP)) .or. &
                       (is_u_face_in_obstacle_3d(this%mesh, this%config, i+1, j, k) .and. &
                        get_u_obstacle_perm_3d(this%mesh, this%config, i+1, j, k) <= 1.0e-12_dp)
             if (.not. is_wall) aE(i,j,k) = (ax / dx) / max(1.0e-12_dp, this%fields%rho_u(i+1,j,k))

             is_wall = (j == 1_ip .and. this%mesh%is_boundary_bottom .and. &
                        (this%config%bc_bottom%btype == BC_DIRICHLET .or. this%config%bc_bottom%btype == BC_FREESLIP)) .or. &
                       (is_v_face_in_obstacle_3d(this%mesh, this%config, i, j, k) .and. &
                        get_v_obstacle_perm_3d(this%mesh, this%config, i, j, k) <= 1.0e-12_dp)
             if (.not. is_wall) aS(i,j,k) = (ay / dy) / max(1.0e-12_dp, this%fields%rho_v(i,j,k))

             is_wall = (j == ny .and. this%mesh%is_boundary_top .and. &
                        (this%config%bc_top%btype == BC_DIRICHLET .or. this%config%bc_top%btype == BC_FREESLIP)) .or. &
                       (is_v_face_in_obstacle_3d(this%mesh, this%config, i, j+1, k) .and. &
                        get_v_obstacle_perm_3d(this%mesh, this%config, i, j+1, k) <= 1.0e-12_dp)
             if (.not. is_wall) aN(i,j,k) = (ay / dy) / max(1.0e-12_dp, this%fields%rho_v(i,j+1,k))

             is_wall = (k == 1_ip .and. this%mesh%is_boundary_back .and. &
                        (this%config%bc_back%btype == BC_DIRICHLET .or. this%config%bc_back%btype == BC_FREESLIP)) .or. &
                       (is_w_face_in_obstacle_3d(this%mesh, this%config, i, j, k) .and. &
                        get_w_obstacle_perm_3d(this%mesh, this%config, i, j, k) <= 1.0e-12_dp)
             if (.not. is_wall) aB(i,j,k) = (az / dz) / max(1.0e-12_dp, this%fields%rho_w(i,j,k))

             is_wall = (k == nz .and. this%mesh%is_boundary_front .and. &
                        (this%config%bc_front%btype == BC_DIRICHLET .or. this%config%bc_front%btype == BC_FREESLIP)) .or. &
                       (is_w_face_in_obstacle_3d(this%mesh, this%config, i, j, k+1) .and. &
                        get_w_obstacle_perm_3d(this%mesh, this%config, i, j, k+1) <= 1.0e-12_dp)
             if (.not. is_wall) aF(i,j,k) = (az / dz) / max(1.0e-12_dp, this%fields%rho_w(i,j,k+1))

             aP(i,j,k) = aW(i,j,k) + aE(i,j,k) + aS(i,j,k) + aN(i,j,k) + aB(i,j,k) + aF(i,j,k)
             if (aP(i,j,k) <= 1.0e-30_dp) aP(i,j,k) = 1.0_dp

             div_v = (this%fields%u(i+1,j,k) - this%fields%u(i,j,k)) / dx + &
                     (this%fields%v(i,j+1,k) - this%fields%v(i,j,k)) / dy + &
                     (this%fields%w(i,j,k+1) - this%fields%w(i,j,k)) / dz
             rhs_p(i,j,k) = -(c_time / dt_safe) * div_v * dvol
          end do
       end do
    end do

    call solve_poisson_3d(this%mesh, aW, aE, aS, aN, aB, aF, aP, rhs_p, dp_3d, &
                          this%config%tol, this%config%max_iter, iters_p, .true., &
                          use_mg=(this%config%multigrid%enabled .or. this%config%precond_type == PRECOND_BT_SBP_GMG))

    this%fields%p(1:nx, 1:ny, 1:nz) = this%fields%p(1:nx, 1:ny, 1:nz) + dp_3d(1:nx, 1:ny, 1:nz)
    call sync_cell_scalar_3d(this%mesh, this%fields%p, this%fields%halos)

    ! Correction de vitesse
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, this%ns_solver%u_nx
             is_wall = (i == 1_ip .and. this%mesh%is_boundary_left .and. &
                        (this%config%bc_left%btype == BC_DIRICHLET .or. this%config%bc_left%btype == BC_FREESLIP)) .or. &
                       (i == this%ns_solver%u_nx .and. this%mesh%is_boundary_right .and. &
                        (this%config%bc_right%btype == BC_DIRICHLET .or. this%config%bc_right%btype == BC_FREESLIP)) .or. &
                       (is_u_face_in_obstacle_3d(this%mesh, this%config, i, j, k) .and. &
                        get_u_obstacle_perm_3d(this%mesh, this%config, i, j, k) <= 1.0e-12_dp)
             if (.not. is_wall) then
                this%fields%u(i,j,k) = this%fields%u(i,j,k) - (dt_safe / c_time) * &
                                       (dp_3d(i,j,k) - dp_3d(i-1,j,k)) / (dx * max(1.0e-12_dp, this%fields%rho_u(i,j,k)))
             end if
          end do
       end do
    end do
    do k = 1_ip, nz
       do j = 1_ip, this%ns_solver%v_ny
          do i = 1_ip, nx
             is_wall = (j == 1_ip .and. this%mesh%is_boundary_bottom .and. &
                        (this%config%bc_bottom%btype == BC_DIRICHLET .or. this%config%bc_bottom%btype == BC_FREESLIP)) .or. &
                       (j == this%ns_solver%v_ny .and. this%mesh%is_boundary_top .and. &
                        (this%config%bc_top%btype == BC_DIRICHLET .or. this%config%bc_top%btype == BC_FREESLIP)) .or. &
                       (is_v_face_in_obstacle_3d(this%mesh, this%config, i, j, k) .and. &
                        get_v_obstacle_perm_3d(this%mesh, this%config, i, j, k) <= 1.0e-12_dp)
             if (.not. is_wall) then
                this%fields%v(i,j,k) = this%fields%v(i,j,k) - (dt_safe / c_time) * &
                                       (dp_3d(i,j,k) - dp_3d(i,j-1,k)) / (dy * max(1.0e-12_dp, this%fields%rho_v(i,j,k)))
             end if
          end do
       end do
    end do
    do k = 1_ip, this%ns_solver%w_nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             is_wall = (k == 1_ip .and. this%mesh%is_boundary_back .and. &
                        (this%config%bc_back%btype == BC_DIRICHLET .or. this%config%bc_back%btype == BC_FREESLIP)) .or. &
                       (k == this%ns_solver%w_nz .and. this%mesh%is_boundary_front .and. &
                        (this%config%bc_front%btype == BC_DIRICHLET .or. this%config%bc_front%btype == BC_FREESLIP)) .or. &
                       (is_w_face_in_obstacle_3d(this%mesh, this%config, i, j, k) .and. &
                        get_w_obstacle_perm_3d(this%mesh, this%config, i, j, k) <= 1.0e-12_dp)
             if (.not. is_wall) then
                this%fields%w(i,j,k) = this%fields%w(i,j,k) - (dt_safe / c_time) * &
                                       (dp_3d(i,j,k) - dp_3d(i,j,k-1)) / (dz * max(1.0e-12_dp, this%fields%rho_w(i,j,k)))
             end if
          end do
       end do
    end do
    call exchange_halos_velocity_3d(this%fields, this%mesh)
    call apply_velocity_bc_3d(this%fields, this%mesh, this%config)

    max_loc = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             div_v = (this%fields%u(i+1,j,k) - this%fields%u(i,j,k)) / dx + &
                     (this%fields%v(i,j+1,k) - this%fields%v(i,j,k)) / dy + &
                     (this%fields%w(i,j,k+1) - this%fields%w(i,j,k)) / dz
             this%fields%div(i,j,k) = div_v
             max_loc = max(max_loc, abs(div_v))
          end do
       end do
    end do
    max_div = global_max(max_loc, this%mesh%comm)
  end subroutine sim3d_solve_standard_projection

  !=============================================================================
  ! Avancement d'un pas de temps Navier-Stokes 3D
  !=============================================================================
  subroutine sim3d_step_navier_stokes(this, dt, lin_iters, max_div)
    class(simulation_3d_t), intent(inout) :: this
    real(dp),               intent(in)    :: dt
    integer(ip),            intent(out)   :: lin_iters
    real(dp),               intent(out)   :: max_div

    integer(ip) :: n, uz, it_k, it_p, i, j, k, nx, ny, nz
    real(dp)    :: div_v, max_loc, s_eff, kd_fac

    nx = this%mesh%nx_local; ny = this%mesh%ny_local; nz = this%mesh%nz_local
    n  = this%ns_solver%n_owned_total

    ! Décalage états temporels n-1 <- n
    this%fields%u_nm1 = this%fields%u_old; this%fields%v_nm1 = this%fields%v_old; this%fields%w_nm1 = this%fields%w_old
    this%fields%rho_u_nm1 = this%fields%rho_u_old; this%fields%rho_v_nm1 = this%fields%rho_v_old
    this%fields%rho_w_nm1 = this%fields%rho_w_old
    this%fields%u_old = this%fields%u; this%fields%v_old = this%fields%v; this%fields%w_old = this%fields%w
    this%fields%p_old = this%fields%p; this%fields%T_old = this%fields%T; this%fields%rho_old = this%fields%rho
    this%fields%rho_u_old = this%fields%rho_u; this%fields%rho_v_old = this%fields%rho_v; this%fields%rho_w_old = this%fields%rho_w

    ! Étape 1 (El Ouafa Fluids 2024 Éq. 7) : Advection inertielle SSP-RK3 (rho, rho*v, rho*e)
    if (this%config%compressible .and. this%config%enable_ssp_rk3_momentum) then
       call comp3d_step_ssp_rk3_inertial(this%fields, this%mesh, this%config, dt)
    end if

    if (this%config%enable_two_phase) then
       call advect_vof_3d(this%fields, this%mesh, this%config, dt)
       if (this%config%compressible .and. this%config%enable_ssp_rk3_momentum) then
          ! En compressible SSP-RK3 (Fluids 2024 Étape 3) : rho = rho^star, on met à jour mu & chi_T
          this%fields%mu = this%fields%C * this%config%mu1 + (1.0_dp - this%fields%C) * this%config%mu2
       else
          call update_physical_properties_3d(this%fields, this%mesh, this%config)
       end if
       call compute_curvature_and_csf_3d(this%fields, this%mesh, this%config)
    else
       if (.not. this%config%compressible) then
          this%fields%rho = this%config%rho1
       end if
       this%fields%mu = this%config%mu1
    end if

    if (this%config%compressible) then
       call comp3d_update_thermo_properties(this%fields, this%mesh, this%config)
    end if

    ! Couplage sédiments (densité complète / viscosité Krieger-Dougherty)
    if (this%config%sediment%enabled .and. allocated(this%fields%S)) then
       if (trim(adjustl(this%config%sediment%buoyancy_mode)) == "FULL_DENSITY") then
          do k = 1_ip, nz
             do j = 1_ip, ny
                do i = 1_ip, nx
                   s_eff = max(0.0_dp, min(this%config%sediment%S_max, this%fields%S(i,j,k)))
                   this%fields%rho(i,j,k) = (1.0_dp - s_eff) * this%fields%rho(i,j,k) + &
                                            s_eff * this%config%sediment%rho_s
                end do
             end do
          end do
       end if
       if (trim(adjustl(this%config%sediment%viscosity_model)) == "KRIEGER_DOUGHERTY") then
          do k = 1_ip, nz
             do j = 1_ip, ny
                do i = 1_ip, nx
                   s_eff  = max(0.0_dp, min(0.95_dp * this%config%sediment%S_max, this%fields%S(i,j,k)))
                   kd_fac = (1.0_dp - s_eff / max(1.0e-6_dp, this%config%sediment%S_max)) ** &
                            (-2.5_dp * this%config%sediment%S_max)
                   this%fields%mu(i,j,k) = this%fields%mu(i,j,k) * kd_fac
                end do
             end do
          end do
       end if
    end if

    ! Rhéologie EPS 3D & sloughing von Mises + LES 3D avant assemblage des matrices
    if (this%config%biofilm%enabled) then
       call biofilm3d_apply_rheology_and_sloughing(this%fields, this%mesh, this%config, dt)
    end if
    if (this%config%turbulence%enabled) then
       call update_turbulence_viscosity_3d(this%fields, this%mesh, this%config)
    end if
    call compute_face_densities_3d(this%fields, this%mesh)
    call compute_edge_viscosities_3d(this%fields, this%mesh)
    if (this%config%viscous_model == VISCOUS_TENSORIAL) then
       call compute_tensorial_viscosities_3d(this%fields, this%mesh, this%config)
    end if

    if (this%config%adaptative_al .or. this%config%solver_type == SOLVER_AAL .or. &
        this%config%solver_type == SOLVER_CAAL) then
       call this%ns_solver%compute_adaptative_r_al(this%mesh, this%config, this%fields, dt)
    end if

    call this%ns_solver%assemble_preconditioner_blocks(this%mesh, this%config, this%fields, dt)

    if (.not. allocated(this%x_vec_buf) .or. size(this%x_vec_buf) /= n) then
       if (allocated(this%x_vec_buf))   deallocate(this%x_vec_buf)
       if (allocated(this%rhs_vec_buf)) deallocate(this%rhs_vec_buf)
       allocate(this%x_vec_buf(n), this%rhs_vec_buf(n))
    end if
    lin_iters = 0_ip
    max_div   = 0.0_dp

    select case (this%config%solver_type)
    case (SOLVER_MONOLITHIC)
       call this%ns_solver%pack_vector(this%mesh, this%config, this%fields, this%x_vec_buf)
       call this%ns_solver%assemble_rhs(this%mesh, this%config, this%fields, dt, this%rhs_vec_buf)
       call solve_linear_system_3d(this%ns_solver, this%mesh, this%config, this%fields, dt, &
                                   this%rhs_vec_buf, this%x_vec_buf, it_k)
       lin_iters = it_k
       call this%ns_solver%unpack_vector(this%mesh, this%config, this%x_vec_buf, this%fields)
       max_loc = 0.0_dp
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                div_v = (this%fields%u(i+1,j,k) - this%fields%u(i,j,k)) / this%mesh%dx + &
                        (this%fields%v(i,j+1,k) - this%fields%v(i,j,k)) / this%mesh%dy + &
                        (this%fields%w(i,j,k+1) - this%fields%w(i,j,k)) / this%mesh%dz
                this%fields%div(i,j,k) = div_v
                max_loc = max(max_loc, abs(div_v))
             end do
          end do
       end do
       max_div = global_max(max_loc, this%mesh%comm)

    case (SOLVER_STANDARD_PROJECTION)
       call this%ns_solver%pack_vector(this%mesh, this%config, this%fields, this%x_vec_buf)
       call this%ns_solver%assemble_rhs(this%mesh, this%config, this%fields, dt, this%rhs_vec_buf)
       call solve_linear_system_3d(this%ns_solver, this%mesh, this%config, this%fields, dt, &
                                   this%rhs_vec_buf, this%x_vec_buf, it_k)
       call this%ns_solver%unpack_vector(this%mesh, this%config, this%x_vec_buf, this%fields)
       call this%solve_standard_projection(dt, it_p, max_div)
       lin_iters = it_k + it_p

    case default
       ! AL / AAL / C-AAL avec boucle d'Uzawa (Vincent et al. C&F 2004 Éq. 10 & JCP 2014 Éq. 8)
       do uz = 1_ip, max(1_ip, this%config%uzawa_iter)
          call this%ns_solver%pack_vector(this%mesh, this%config, this%fields, this%x_vec_buf)
          call this%ns_solver%assemble_rhs(this%mesh, this%config, this%fields, dt, this%rhs_vec_buf)
          call solve_linear_system_3d(this%ns_solver, this%mesh, this%config, this%fields, dt, &
                                      this%rhs_vec_buf, this%x_vec_buf, it_k)
          lin_iters = lin_iters + it_k
          call this%ns_solver%unpack_vector(this%mesh, this%config, this%x_vec_buf, this%fields)
          call this%ns_solver%update_pressure_al(this%mesh, this%config, this%fields, dt, max_div)
          if (max_div <= this%config%uzawa_tol) exit
       end do
       ! Étape 3 optionnelle (Vincent et al. 2004 §2.2) : projection correctrice sur sous-espace à div nulle
       if (this%config%aal_projection_corrector .and. (.not. this%config%compressible)) then
          call this%solve_standard_projection(dt, it_p, max_div)
          lin_iters = lin_iters + it_p
       end if
    end select

    ! Étape 7 Compressible (El Ouafa Fluids 2024 Éq. 13) ou Énergie Boussinesq Incompressible
    if (this%config%compressible) then
       if (this%config%enable_ssp_rk3_momentum .and. this%config%enable_energy) then
          call comp3d_update_total_energy(this%fields, this%mesh, this%config, dt)
       else if (.not. this%config%enable_ssp_rk3_momentum) then
          call comp3d_update_density_from_eos(this%fields, this%mesh, this%config)
       end if
       call comp3d_update_thermo_properties(this%fields, this%mesh, this%config)
    else if (this%config%enable_energy) then
       call this%ns_solver%solve_energy(this%mesh, this%config, this%fields, dt)
       this%fields%mean_nusselt = this%ns_solver%compute_mean_nusselt_hot_wall(this%mesh, this%config, this%fields)
    end if

    if (this%config%scalar_transport%enabled) then
       call vsm3d_step_scalar(this%scalar_vsm, this%mesh, this%config, this%fields, this%current_time, dt)
    end if
    if (this%config%sediment%enabled) then
       call vsm3d_step_sediment(this%sediment_vsm, this%mesh, this%config, this%fields, this%current_time, dt)
    end if
    if (this%config%biofilm%enabled) then
       call biofilm3d_step_growth(this%fields, this%mesh, this%config, dt)
    end if

    this%current_time   = this%current_time + dt
    this%fields%has_nm1 = .true.
  end subroutine sim3d_step_navier_stokes

  !=============================================================================
  ! Mode cinématique VOF 3D : Vortex cisaillé de LeVeque (1996) & Sphère Zalesak
  !=============================================================================
  subroutine sim3d_set_kinematic_velocity(this, t_mid)
    type(simulation_3d_t), intent(inout) :: this
    real(dp),              intent(in)    :: t_mid

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: x, y, z, cf, omega, t_per

    nx = this%mesh%nx_local; ny = this%mesh%ny_local; nz = this%mesh%nz_local
    t_per = max(1.0e-12_dp, this%config%t_final)

    if (this%config%ic_type == IC_ZALESAK_SPHERE) then
       omega = 2.0_dp * PI / t_per
       do k = 1_ip, nz
          do j = 1_ip, ny
             y = y_center(this%mesh, j)
             do i = 1_ip, nx + 1_ip
                this%fields%u(i, j, k) = -omega * (y - 0.5_dp * this%config%ly)
             end do
          end do
       end do
       do k = 1_ip, nz
          do j = 1_ip, ny + 1_ip
             do i = 1_ip, nx
                x = x_center(this%mesh, i)
                this%fields%v(i, j, k) =  omega * (x - 0.5_dp * this%config%lx)
             end do
          end do
       end do
       this%fields%w = 0.0_dp
    else
       ! Vortex cisaillé 3D solénoïdal de LeVeque (1996) sur [0,1]^3
       cf = cos(PI * t_mid / t_per)
       do k = 1_ip, nz
          z = z_center(this%mesh, k)
          do j = 1_ip, ny
             y = y_center(this%mesh, j)
             do i = 1_ip, nx + 1_ip
                x = x_face(this%mesh, i)
                this%fields%u(i, j, k) = 2.0_dp * (sin(PI * x) ** 2) * sin(2.0_dp * PI * y) * &
                                         sin(2.0_dp * PI * z) * cf
             end do
          end do
       end do
       do k = 1_ip, nz
          z = z_center(this%mesh, k)
          do j = 1_ip, ny + 1_ip
             y = y_face(this%mesh, j)
             do i = 1_ip, nx
                x = x_center(this%mesh, i)
                this%fields%v(i, j, k) = -sin(2.0_dp * PI * x) * (sin(PI * y) ** 2) * &
                                         sin(2.0_dp * PI * z) * cf
             end do
          end do
       end do
       do k = 1_ip, nz + 1_ip
          z = z_face(this%mesh, k)
          do j = 1_ip, ny
             y = y_center(this%mesh, j)
             do i = 1_ip, nx
                x = x_center(this%mesh, i)
                this%fields%w(i, j, k) = -sin(2.0_dp * PI * x) * sin(2.0_dp * PI * y) * &
                                         (sin(PI * z) ** 2) * cf
             end do
          end do
       end do
    end if
    call exchange_halos_velocity_3d(this%fields, this%mesh)
  end subroutine sim3d_set_kinematic_velocity

  subroutine sim3d_run_vortex_advection(this)
    type(simulation_3d_t), intent(inout) :: this
    integer(ip) :: step
    real(dp)    :: t, dt

    if (this%config%write_csv .or. this%config%vtk_interval > 0_ip) then
       call this%vtk_writer%init(this%mesh, this%config%output_dir, this%config%case_name, this%config%vtk_binary)
    end if
    if (this%config%vtk_interval > 0_ip) then
       call this%vtk_writer%write_step(this%mesh, this%fields, 0_ip, 0.0_dp)
       call write_vof_markers_vtk_3d(this%mesh, this%config, 0_ip)
    end if
    if (this%config%write_csv) then
       call this%vtk_writer%write_diagnostics(this%mesh, this%fields, 0_ip, 0.0_dp, this%config%dt)
    end if

    t    = 0.0_dp
    step = 0_ip
    do while (t < this%config%t_final - 1.0e-12_dp)
       dt = this%config%dt
       if (t + dt > this%config%t_final) dt = this%config%t_final - t
       call sim3d_set_kinematic_velocity(this, t + 0.5_dp * dt)
       call advect_vof_3d(this%fields, this%mesh, this%config, dt)
       step = step + 1_ip
       t    = t + dt

       if (this%config%vtk_interval > 0_ip) then
          if (mod(step, this%config%vtk_interval) == 0_ip) then
             call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
             call write_vof_markers_vtk_3d(this%mesh, this%config, step)
          end if
       end if
       if (this%config%write_csv) then
          call this%vtk_writer%write_diagnostics(this%mesh, this%fields, step, t, dt)
       end if
       if (this%mesh%rank == 0_ip .and. this%config%log_interval > 0_ip) then
          if (mod(step, this%config%log_interval) == 0_ip) then
             write(output_unit, '(A,I6,A,ES12.4)') "Vortex3D Step=", step, " t=", t
          end if
       end if
    end do

    if (this%config%vtk_interval > 0_ip .and. step > 0_ip) then
       if (mod(step, this%config%vtk_interval) /= 0_ip) then
          call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
          call write_vof_markers_vtk_3d(this%mesh, this%config, step)
       end if
    end if
  end subroutine sim3d_run_vortex_advection

  !=============================================================================
  ! Mode vérification cinématique scalaire 3D : Rotation rigide pic gaussien
  !=============================================================================
  subroutine sim3d_run_scalar_rotation(this)
    type(simulation_3d_t), intent(inout) :: this
    integer(ip) :: step, i, j, k, nx, ny, nz
    real(dp)    :: t, dt, om, xc, yc, zc, x0, y0, z0, r0, diff, sig2, amp
    real(dp)    :: x, y, z, xr, yr, dx0, dy0, ct, st, r2

    nx = this%mesh%nx_local; ny = this%mesh%ny_local; nz = this%mesh%nz_local
    om   = this%config%scalar_rotation%omega
    xc   = this%config%scalar_rotation%rot_center_x
    yc   = this%config%scalar_rotation%rot_center_y
    zc   = this%config%scalar_rotation%rot_center_z
    x0   = this%config%scalar_rotation%peak_center_x
    y0   = this%config%scalar_rotation%peak_center_y
    z0   = this%config%scalar_rotation%peak_center_z
    r0   = max(1.0e-6_dp, this%config%scalar_rotation%peak_radius)
    diff = max(0.0_dp, this%config%scalar_rotation%diffusivity)

    this%config%scalar_transport%enabled        = .true.
    this%config%scalar_transport%scheme         = this%config%scalar_rotation%scheme
    this%config%scalar_transport%diffusivity    = diff
    this%config%scalar_transport%phase_confined = .false.
    this%config%scalar_transport%mask_obstacles = .false.

    ! Champ de vitesse rigide stationnaire solénoïdal en 3D
    do k = 1_ip, nz
       do j = 1_ip, ny
          y = y_center(this%mesh, j)
          do i = 1_ip, nx + 1_ip
             this%fields%u(i, j, k) = -om * (y - yc)
          end do
       end do
    end do
    do k = 1_ip, nz
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx
             x = x_center(this%mesh, i)
             this%fields%v(i, j, k) = om * (x - xc)
          end do
       end do
    end do
    this%fields%w = 0.0_dp
    call exchange_halos_velocity_3d(this%fields, this%mesh)

    ! Pic gaussien 3D initial
    do k = 1_ip, nz
       z = z_center(this%mesh, k)
       do j = 1_ip, ny
          y = y_center(this%mesh, j)
          do i = 1_ip, nx
             x  = x_center(this%mesh, i)
             r2 = (x - x0)**2 + (y - y0)**2 + (z - z0)**2
             this%fields%phi(i, j, k)       = exp(-0.5_dp * r2 / (r0 * r0))
             this%fields%phi_exact(i, j, k) = this%fields%phi(i, j, k)
             this%fields%phi_err(i, j, k)   = 0.0_dp
          end do
       end do
    end do
    call sync_cell_scalar_3d(this%mesh, this%fields%phi, this%fields%halos)

    if (this%config%write_csv .or. this%config%vtk_interval > 0_ip) then
       call this%vtk_writer%init(this%mesh, this%config%output_dir, this%config%case_name, this%config%vtk_binary)
    end if
    if (this%config%vtk_interval > 0_ip) call this%vtk_writer%write_step(this%mesh, this%fields, 0_ip, 0.0_dp)
    if (this%config%write_csv) call this%vtk_writer%write_diagnostics(this%mesh, this%fields, 0_ip, 0.0_dp, this%config%dt)

    t    = 0.0_dp
    step = 0_ip
    dx0  = x0 - xc; dy0 = y0 - yc
    do while (t < this%config%t_final - 1.0e-12_dp)
       dt = this%config%dt
       if (t + dt > this%config%t_final) dt = this%config%t_final - t
       call vsm3d_step_scalar(this%scalar_vsm, this%mesh, this%config, this%fields, t, dt)
       step = step + 1_ip
       t    = t + dt

       ! Solution analytique 3D à l'instant t
       ct   = cos(om * t); st = sin(om * t)
       xr   = xc + dx0 * ct - dy0 * st
       yr   = yc + dx0 * st + dy0 * ct
       sig2 = r0 * r0 + 2.0_dp * diff * t
       amp  = ((r0 * r0) / sig2) ** 1.5_dp
       do k = 1_ip, nz
          z = z_center(this%mesh, k)
          do j = 1_ip, ny
             y = y_center(this%mesh, j)
             do i = 1_ip, nx
                x  = x_center(this%mesh, i)
                r2 = (x - xr)**2 + (y - yr)**2 + (z - zc)**2
                this%fields%phi_exact(i, j, k) = amp * exp(-0.5_dp * r2 / sig2)
                this%fields%phi_err(i, j, k)   = this%fields%phi(i, j, k) - this%fields%phi_exact(i, j, k)
             end do
          end do
       end do

       if (this%config%vtk_interval > 0_ip) then
          if (mod(step, this%config%vtk_interval) == 0_ip) call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
       end if
       if (this%config%write_csv) call this%vtk_writer%write_diagnostics(this%mesh, this%fields, step, t, dt)
    end do

    if (this%config%vtk_interval > 0_ip .and. step > 0_ip) then
       if (mod(step, this%config%vtk_interval) /= 0_ip) call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
    end if
  end subroutine sim3d_run_scalar_rotation

  !=============================================================================
  ! Boucle temporelle principale COVOF-3D
  !=============================================================================
  subroutine sim3d_run(this)
    class(simulation_3d_t), intent(inout) :: this

    integer(ip) :: step, lin_iters, ck_err
    real(dp)    :: t, dt, max_div, diff_u, diff_loc
    character(len=512) :: ck_path

    if (.not. this%is_init) return

    if (trim(adjustl(this%config%mode)) == "VORTEX_ADVECTION") then
       call sim3d_run_vortex_advection(this)
       return
    end if
    if (trim(adjustl(this%config%mode)) == "SCALAR_ROTATION" .or. &
        trim(adjustl(this%config%mode)) == "SCALAR_ROTATION_3D") then
       call sim3d_run_scalar_rotation(this)
       return
    end if

    if (this%config%write_csv .or. this%config%vtk_interval > 0_ip .or. &
        this%config%checkpoint_interval > 0_ip) then
       call this%vtk_writer%init(this%mesh, this%config%output_dir, this%config%case_name, this%config%vtk_binary)
    end if

    t    = this%current_time
    step = this%current_step
    dt   = this%config%dt
    do while (t < this%config%t_final - 1.0e-12_dp)
       dt = this%compute_time_step()
       if (t + dt > this%config%t_final) dt = this%config%t_final - t

       step = step + 1_ip
       t    = t + dt
       this%current_step = step
       this%current_time = t

       call this%step_navier_stokes(dt, lin_iters, max_div)

       if (this%config%vtk_interval > 0_ip) then
          if (mod(step, this%config%vtk_interval) == 0_ip) then
             call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
             call write_vof_markers_vtk_3d(this%mesh, this%config, step)
          end if
       end if
       if (this%config%checkpoint_interval > 0_ip) then
          if (mod(step, this%config%checkpoint_interval) == 0_ip) then
             write(ck_path, '(A,"/",A,"_ckpt_",I6.6,".bin")') &
                  trim(this%config%output_dir), trim(this%config%case_name), step
             call checkpoint_write_3d(trim(ck_path), this%mesh, this%fields, step, t, dt, ck_err)
          end if
       end if
       if (this%config%write_csv) then
          call this%vtk_writer%write_diagnostics(this%mesh, this%fields, step, t, dt)
       end if
       if (this%mesh%rank == 0_ip .and. this%config%log_interval > 0_ip) then
          if (mod(step, this%config%log_interval) == 0_ip) then
             write(output_unit, '(A,I6,A,ES12.4,A,I4,A,ES10.3)') &
                  "Step=", step, " t=", t, " it=", lin_iters, " max_div=", max_div
          end if
       end if

       if (this%config%steady_state_tol > 0.0_dp) then
          diff_loc = maxval(abs(this%fields%u(1:this%mesh%nx_local, 1:this%mesh%ny_local, 1:this%mesh%nz_local) - &
                                this%fields%u_old(1:this%mesh%nx_local, 1:this%mesh%ny_local, 1:this%mesh%nz_local)))
          diff_u   = global_max(diff_loc, this%mesh%comm)
          if (diff_u < this%config%steady_state_tol) exit
       end if
    end do

    ! Export VTK final garanti si le dernier pas n'était pas un multiple de vtk_interval
    if (this%config%vtk_interval > 0_ip .and. step > 0_ip) then
       if (mod(step, this%config%vtk_interval) /= 0_ip) then
          call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
          call write_vof_markers_vtk_3d(this%mesh, this%config, step)
       end if
    end if
    if (this%config%checkpoint_interval > 0_ip .and. step > 0_ip) then
       if (mod(step, this%config%checkpoint_interval) /= 0_ip) then
          write(ck_path, '(A,"/",A,"_ckpt_",I6.6,".bin")') &
               trim(this%config%output_dir), trim(this%config%case_name), step
          call checkpoint_write_3d(trim(ck_path), this%mesh, this%fields, step, t, dt, ck_err)
       end if
    end if
  end subroutine sim3d_run

end module module_simulation_3d
