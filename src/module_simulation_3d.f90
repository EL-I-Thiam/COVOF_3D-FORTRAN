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
                                     write_vof_markers_vtk_3d, free_vof_markers_3d
  use module_vtk_writer_3d,    only: vtk_writer_3d_t
  implicit none
  private

  public :: simulation_3d_t

  type :: simulation_3d_t
     type(config_t)           :: config
     type(mesh_3d_t)          :: mesh
     type(flow_fields_3d_t)   :: fields
     type(navier_stokes_3d_t) :: ns_solver
     type(vtk_writer_3d_t)    :: vtk_writer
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

    logical :: per_x, per_y, per_z

    call this%destroy()
    this%config = cfg

    per_x = (cfg%bc_left%btype   == BC_PERIODIC .or. cfg%bc_right%btype == BC_PERIODIC)
    per_y = (cfg%bc_bottom%btype == BC_PERIODIC .or. cfg%bc_top%btype   == BC_PERIODIC)
    per_z = (cfg%bc_back%btype   == BC_PERIODIC .or. cfg%bc_front%btype == BC_PERIODIC)

    call init_mesh_3d(this%mesh, comm, cfg%nx, cfg%ny, cfg%nz, cfg%lx, cfg%ly, cfg%lz, &
                      per_x, per_y, per_z, cfg%px, cfg%py, cfg%pz)
    call this%fields%allocate(this%mesh)
    call allocate_optional_fields_3d(this%fields, &
                                     compressible=cfg%compressible, &
                                     markers=cfg%use_markers, &
                                     scalar_phi=cfg%scalar_transport%enabled, &
                                     sediment=cfg%sediment%enabled, &
                                     turbulence=cfg%turbulence%enabled, &
                                     biofilm=cfg%biofilm%enabled)

    this%fields%u   = cfg%ic_u
    this%fields%v   = cfg%ic_v
    this%fields%w   = cfg%ic_w
    this%fields%p   = cfg%ic_p0
    this%fields%T   = cfg%T_ref
    this%fields%rho = cfg%rho1
    this%fields%mu  = cfg%mu1

    call update_solid_mask_3d(this%fields, this%mesh, this%config)
    if (cfg%enable_two_phase .or. trim(adjustl(cfg%mode)) == "VORTEX_ADVECTION") then
       call set_initial_conditions_vof_3d(this%fields, this%mesh, this%config)
       call update_physical_properties_3d(this%fields, this%mesh, this%config)
       call compute_curvature_and_csf_3d(this%fields, this%mesh, this%config)
    else
       call compute_face_densities_3d(this%fields, this%mesh)
       call compute_edge_viscosities_3d(this%fields, this%mesh)
    end if
    call apply_velocity_bc_3d(this%fields, this%mesh, this%config)
    call apply_thermal_bc_3d(this%fields, this%mesh, this%config)
    call exchange_halos_velocity_3d(this%fields, this%mesh)

    call this%ns_solver%init(this%mesh, this%config)
    this%is_init = .true.
    ok = .true.
  end function sim3d_init_from_config

  subroutine sim3d_destroy(this)
    class(simulation_3d_t), intent(inout) :: this
    if (.not. this%is_init) return
    call free_vof_markers_3d()
    call this%vtk_writer%finalize()
    call this%ns_solver%destroy()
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
    real(dp)    :: div_v, max_loc
    real(dp), allocatable :: x_vec(:), rhs_vec(:)

    nx = this%mesh%nx_local; ny = this%mesh%ny_local; nz = this%mesh%nz_local
    n  = this%ns_solver%n_owned_total

    ! Décalage états temporels n-1 <- n
    this%fields%u_nm1 = this%fields%u_old; this%fields%v_nm1 = this%fields%v_old; this%fields%w_nm1 = this%fields%w_old
    this%fields%rho_u_nm1 = this%fields%rho_u_old; this%fields%rho_v_nm1 = this%fields%rho_v_old
    this%fields%rho_w_nm1 = this%fields%rho_w_old
    this%fields%u_old = this%fields%u; this%fields%v_old = this%fields%v; this%fields%w_old = this%fields%w
    this%fields%p_old = this%fields%p; this%fields%T_old = this%fields%T; this%fields%rho_old = this%fields%rho
    this%fields%rho_u_old = this%fields%rho_u; this%fields%rho_v_old = this%fields%rho_v; this%fields%rho_w_old = this%fields%rho_w

    if (this%config%enable_two_phase) then
       call advect_vof_3d(this%fields, this%mesh, this%config, dt)
       call update_physical_properties_3d(this%fields, this%mesh, this%config)
       call compute_curvature_and_csf_3d(this%fields, this%mesh, this%config)
    else
       call compute_face_densities_3d(this%fields, this%mesh)
       call compute_edge_viscosities_3d(this%fields, this%mesh)
    end if

    if (this%config%adaptative_al .or. this%config%solver_type == SOLVER_AAL .or. &
        this%config%solver_type == SOLVER_CAAL) then
       call this%ns_solver%compute_adaptative_r_al(this%mesh, this%config, this%fields, dt)
    end if

    call this%ns_solver%assemble_preconditioner_blocks(this%mesh, this%config, this%fields, dt)

    allocate(x_vec(n), rhs_vec(n))
    lin_iters = 0_ip
    max_div   = 0.0_dp

    select case (this%config%solver_type)
    case (SOLVER_MONOLITHIC)
       call this%ns_solver%pack_vector(this%mesh, this%config, this%fields, x_vec)
       call this%ns_solver%assemble_rhs(this%mesh, this%config, this%fields, dt, rhs_vec)
       call solve_linear_system_3d(this%ns_solver, this%mesh, this%config, this%fields, dt, rhs_vec, x_vec, it_k)
       lin_iters = it_k
       call this%ns_solver%unpack_vector(this%mesh, this%config, x_vec, this%fields)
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
       call this%ns_solver%pack_vector(this%mesh, this%config, this%fields, x_vec)
       call this%ns_solver%assemble_rhs(this%mesh, this%config, this%fields, dt, rhs_vec)
       call solve_linear_system_3d(this%ns_solver, this%mesh, this%config, this%fields, dt, rhs_vec, x_vec, it_k)
       call this%ns_solver%unpack_vector(this%mesh, this%config, x_vec, this%fields)
       call this%solve_standard_projection(dt, it_p, max_div)
       lin_iters = it_k + it_p

    case default
       ! AL / AAL / C-AAL avec boucle d'Uzawa
       do uz = 1_ip, max(1_ip, this%config%uzawa_iter)
          call this%ns_solver%pack_vector(this%mesh, this%config, this%fields, x_vec)
          call this%ns_solver%assemble_rhs(this%mesh, this%config, this%fields, dt, rhs_vec)
          call solve_linear_system_3d(this%ns_solver, this%mesh, this%config, this%fields, dt, rhs_vec, x_vec, it_k)
          lin_iters = lin_iters + it_k
          call this%ns_solver%unpack_vector(this%mesh, this%config, x_vec, this%fields)
          call this%ns_solver%update_pressure_al(this%mesh, this%config, this%fields, dt, max_div)
          if (max_div <= this%config%uzawa_tol) exit
       end do
    end select

    if (this%config%enable_energy) then
       call this%ns_solver%solve_energy(this%mesh, this%config, this%fields, dt)
       this%fields%mean_nusselt = this%ns_solver%compute_mean_nusselt_hot_wall(this%mesh, this%config, this%fields)
    end if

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
  ! Boucle temporelle principale COVOF-3D
  !=============================================================================
  subroutine sim3d_run(this)
    class(simulation_3d_t), intent(inout) :: this

    integer(ip) :: step, lin_iters
    real(dp)    :: t, dt, max_div, diff_u, diff_loc

    if (.not. this%is_init) return

    if (trim(adjustl(this%config%mode)) == "VORTEX_ADVECTION") then
       call sim3d_run_vortex_advection(this)
       return
    end if

    if (this%config%write_csv .or. this%config%vtk_interval > 0_ip) then
       call this%vtk_writer%init(this%mesh, this%config%output_dir, this%config%case_name, this%config%vtk_binary)
    end if

    t    = 0.0_dp
    step = 0_ip
    do while (t < this%config%t_final - 1.0e-12_dp)
       dt = this%compute_time_step()
       if (t + dt > this%config%t_final) dt = this%config%t_final - t

       step = step + 1_ip
       t    = t + dt

       call this%step_navier_stokes(dt, lin_iters, max_div)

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
  end subroutine sim3d_run

end module module_simulation_3d
