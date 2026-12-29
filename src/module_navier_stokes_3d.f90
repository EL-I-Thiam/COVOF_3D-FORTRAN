!===============================================================================
! Module      : module_navier_stokes_3d
! Description : Solveur Navier-Stokes 3D sur grille décalée MAC (Harlow-Welch) :
!               - Viscosités harmoniques aux 3 familles d'arêtes (mu_xy, mu_xz,
!                 mu_yz) et tenseur visqueux 3D complet div[mu(grad u + grad u^T)]
!               - Couplages vitesse-pression : MONOLITHIC (FC), AL, AAL, C-AAL,
!                 STANDARD_PROJECTION
!               - Schémas temporels EULER et GEAR/BDF2, linéarisations PICARD,
!                 ADAMS_BASHFORTH (AB2) et NEWTON
!               - Pénalisation volumique Darcy-Brinkman 3D (obstacles + biofilm)
!               - Équation d'énergie thermique 3D couplée (Boussinesq)
!               - Assemblage des blocs de préconditionnement 7-points (Fu, Fv,
!                 Fw, complément de Schur) et couplage Multigrille GMG 3D
!               - Politique Zero-Allocation dans apply_system_matrix
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_navier_stokes_3d
  use mpi_f08
  use module_precision,   only: dp, ip
  use module_constants
  use module_config,      only: config_t
  use module_mesh_3d,     only: mesh_3d_t, x_face, y_face, z_face, x_center, y_center, z_center, &
                                cell_volume, is_in_obstacle_3d
  use module_fields_3d,   only: flow_fields_3d_t, halo_buffers_3d_t
  use module_mpi_comm_3d, only: sync_cell_scalar_3d, sync_u_3d, sync_v_3d, sync_w_3d, &
                                apply_velocity_bc_3d, apply_thermal_bc_3d, &
                                global_sum, global_max, global_dot_product, global_norm2
  use module_multigrid_3d, only: mg_3d_t, mg_init_3d, mg_update_operator_3d, mg_destroy_3d
  implicit none
  private

  public :: navier_stokes_3d_t
  public :: compute_edge_viscosities_3d
  public :: compute_face_densities_3d
  public :: update_solid_mask_3d
  public :: is_u_face_in_obstacle_3d, is_v_face_in_obstacle_3d, is_w_face_in_obstacle_3d
  public :: get_u_obstacle_perm_3d, get_v_obstacle_perm_3d, get_w_obstacle_perm_3d
  public :: get_u_brinkman_coeff_3d, get_v_brinkman_coeff_3d, get_w_brinkman_coeff_3d

  type :: navier_stokes_3d_t
     integer(ip) :: u_nx = 0_ip, v_ny = 0_ip, w_nz = 0_ip
     integer(ip) :: n_owned_u = 0_ip, n_owned_v = 0_ip, n_owned_w = 0_ip
     integer(ip) :: n_owned_p = 0_ip, n_owned_total = 0_ip

     ! Diagonales Jacobi
     real(dp), allocatable :: diag_u(:), diag_v(:), diag_w(:), diag_p(:)

     ! Stencil 7-points du complément de Schur (nx, ny, nz)
     real(dp), allocatable :: schur_aW(:, :, :), schur_aE(:, :, :)
     real(dp), allocatable :: schur_aS(:, :, :), schur_aN(:, :, :)
     real(dp), allocatable :: schur_aB(:, :, :), schur_aF(:, :, :)
     real(dp), allocatable :: schur_aP(:, :, :)

     ! Stencils 7-points des blocs vitesse Fu, Fv, Fw
     real(dp), allocatable :: u_aW(:, :, :), u_aE(:, :, :), u_aS(:, :, :), u_aN(:, :, :)
     real(dp), allocatable :: u_aB(:, :, :), u_aF(:, :, :), u_aP(:, :, :)
     real(dp), allocatable :: v_aW(:, :, :), v_aE(:, :, :), v_aS(:, :, :), v_aN(:, :, :)
     real(dp), allocatable :: v_aB(:, :, :), v_aF(:, :, :), v_aP(:, :, :)
     real(dp), allocatable :: w_aW(:, :, :), w_aE(:, :, :), w_aS(:, :, :), w_aN(:, :, :)
     real(dp), allocatable :: w_aB(:, :, :), w_aF(:, :, :), w_aP(:, :, :)

     ! Tableaux temporaires pré-alloués pour apply_system_matrix (Zero-Allocation)
     real(dp), allocatable   :: u_tmp(:, :, :), v_tmp(:, :, :), w_tmp(:, :, :), p_tmp(:, :, :)
     type(halo_buffers_3d_t) :: halos

     ! Hiérarchie Multigrille GMG 3D dédiée au complément de Schur
     type(mg_3d_t) :: schur_mg
  contains
     procedure :: init                         => ns_init_3d
     procedure :: destroy                      => ns_destroy_3d
     procedure :: pack_vector                  => ns_pack_vector_3d
     procedure :: unpack_vector                => ns_unpack_vector_3d
     procedure :: apply_system_matrix          => ns_apply_system_matrix_3d
     procedure :: assemble_rhs                 => ns_assemble_rhs_3d
     procedure :: assemble_preconditioner_blocks => ns_assemble_precond_blocks_3d
     procedure :: compute_adaptative_r_al      => ns_compute_adaptative_r_al_3d
     procedure :: update_pressure_al           => ns_update_pressure_al_3d
     procedure :: solve_energy                 => ns_solve_energy_3d
     procedure :: compute_mean_nusselt_hot_wall => ns_compute_mean_nusselt_3d
  end type navier_stokes_3d_t

contains

  !=============================================================================
  ! Moyenne harmonique sécurisée de 4 viscosités cellulaires autour d'une arête
  !=============================================================================
  pure real(dp) function harmonic4(m1, m2, m3, m4)
    real(dp), intent(in) :: m1, m2, m3, m4
    real(dp) :: denom
    denom = 1.0_dp / max(EPS_SMALL, m1) + 1.0_dp / max(EPS_SMALL, m2) + &
            1.0_dp / max(EPS_SMALL, m3) + 1.0_dp / max(EPS_SMALL, m4)
    harmonic4 = 4.0_dp / denom
  end function harmonic4

  !=============================================================================
  ! Routine : compute_edge_viscosities_3d
  ! Rôle    : Calcule les viscosités harmoniques aux 3 familles d'arêtes :
  !           mu_xy(i,j,k) en (i-1/2, j-1/2, k)
  !           mu_xz(i,j,k) en (i-1/2, j, k-1/2)
  !           mu_yz(i,j,k) en (i, j-1/2, k-1/2)
  !=============================================================================
  subroutine compute_edge_viscosities_3d(fields, mesh)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    integer(ip) :: i, j, k, nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    call sync_cell_scalar_3d(mesh, fields%mu, fields%halos)

    ! Extrapolation bord physique pour mu avant calcul aux arêtes
    if (mesh%is_boundary_left)   fields%mu(0,    :, :) = fields%mu(1,  :, :)
    if (mesh%is_boundary_right)  fields%mu(nx+1, :, :) = fields%mu(nx, :, :)
    if (mesh%is_boundary_bottom) fields%mu(:, 0,    :) = fields%mu(:, 1,  :)
    if (mesh%is_boundary_top)    fields%mu(:, ny+1, :) = fields%mu(:, ny, :)
    if (mesh%is_boundary_back)   fields%mu(:, :, 0)    = fields%mu(:, :, 1)
    if (mesh%is_boundary_front)  fields%mu(:, :, nz+1) = fields%mu(:, :, nz)

    do k = 1_ip, nz
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx + 1_ip
             fields%mu_xy(i, j, k) = harmonic4(fields%mu(i-1, j-1, k), fields%mu(i, j-1, k), &
                                               fields%mu(i-1, j,   k), fields%mu(i, j,   k))
          end do
       end do
    end do

    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny
          do i = 1_ip, nx + 1_ip
             fields%mu_xz(i, j, k) = harmonic4(fields%mu(i-1, j, k-1), fields%mu(i, j, k-1), &
                                               fields%mu(i-1, j, k),   fields%mu(i, j, k))
          end do
       end do
    end do

    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx
             fields%mu_yz(i, j, k) = harmonic4(fields%mu(i, j-1, k-1), fields%mu(i, j, k-1), &
                                               fields%mu(i, j-1, k),   fields%mu(i, j, k))
          end do
       end do
    end do

    ! Ajout de la viscosité turbulente LES 3D aux centres et aux 3 familles d'arêtes
    if (allocated(fields%mu_t)) then
       fields%mu    = fields%mu    + fields%mu_t
       fields%mu_xy = fields%mu_xy + fields%mu_t_xy
       fields%mu_xz = fields%mu_xz + fields%mu_t_xz
       fields%mu_yz = fields%mu_yz + fields%mu_t_yz
    end if
  end subroutine compute_edge_viscosities_3d

  !=============================================================================
  ! Routine : compute_face_densities_3d
  !=============================================================================
  subroutine compute_face_densities_3d(fields, mesh)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    integer(ip) :: i, j, k, nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    call sync_cell_scalar_3d(mesh, fields%rho, fields%halos)

    if (mesh%is_boundary_left)   fields%rho(0,    :, :) = fields%rho(1,  :, :)
    if (mesh%is_boundary_right)  fields%rho(nx+1, :, :) = fields%rho(nx, :, :)
    if (mesh%is_boundary_bottom) fields%rho(:, 0,    :) = fields%rho(:, 1,  :)
    if (mesh%is_boundary_top)    fields%rho(:, ny+1, :) = fields%rho(:, ny, :)
    if (mesh%is_boundary_back)   fields%rho(:, :, 0)    = fields%rho(:, :, 1)
    if (mesh%is_boundary_front)  fields%rho(:, :, nz+1) = fields%rho(:, :, nz)

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx + 1_ip
             fields%rho_u(i, j, k) = 0.5_dp * (fields%rho(i-1, j, k) + fields%rho(i, j, k))
          end do
       end do
    end do
    do k = 1_ip, nz
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx
             fields%rho_v(i, j, k) = 0.5_dp * (fields%rho(i, j-1, k) + fields%rho(i, j, k))
          end do
       end do
    end do
    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny
          do i = 1_ip, nx
             fields%rho_w(i, j, k) = 0.5_dp * (fields%rho(i, j, k-1) + fields%rho(i, j, k))
          end do
       end do
    end do
  end subroutine compute_face_densities_3d

  !=============================================================================
  ! Interrogation uniforme des obstacles Brinkman 3D
  !=============================================================================
  pure subroutine query_obstacle_at_point_3d(cfg, x, y, z, in_obs, perm)
    type(config_t), intent(in)  :: cfg
    real(dp),       intent(in)  :: x, y, z
    logical,        intent(out) :: in_obs
    real(dp),       intent(out) :: perm
    integer(ip) :: ko

    in_obs = .false.
    perm   = 0.0_dp
    if (.not. cfg%obs_enabled .or. .not. allocated(cfg%obstacles)) return
    do ko = 1_ip, size(cfg%obstacles)
       if (is_in_obstacle_3d(x, y, z, cfg%obstacles(ko))) then
          in_obs = .true.
          perm   = cfg%obstacles(ko)%permeability
          return
       end if
    end do
  end subroutine query_obstacle_at_point_3d

  subroutine update_solid_mask_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    integer(ip) :: i, j, k
    logical     :: in_obs
    real(dp)    :: perm

    fields%solid_mask = 0_ip
    if (.not. cfg%obs_enabled) return
    do k = 1_ip, mesh%nz_local
       do j = 1_ip, mesh%ny_local
          do i = 1_ip, mesh%nx_local
             call query_obstacle_at_point_3d(cfg, x_center(mesh, i), y_center(mesh, j), z_center(mesh, k), &
                                             in_obs, perm)
             if (in_obs) fields%solid_mask(i, j, k) = 1_ip
          end do
       end do
    end do
  end subroutine update_solid_mask_3d

  pure logical function is_u_face_in_obstacle_3d(mesh, cfg, i, j, k)
    type(mesh_3d_t), intent(in) :: mesh
    type(config_t),  intent(in) :: cfg
    integer(ip),     intent(in) :: i, j, k
    real(dp) :: perm
    call query_obstacle_at_point_3d(cfg, x_face(mesh, i), y_center(mesh, j), z_center(mesh, k), &
                                    is_u_face_in_obstacle_3d, perm)
  end function is_u_face_in_obstacle_3d

  pure logical function is_v_face_in_obstacle_3d(mesh, cfg, i, j, k)
    type(mesh_3d_t), intent(in) :: mesh
    type(config_t),  intent(in) :: cfg
    integer(ip),     intent(in) :: i, j, k
    real(dp) :: perm
    call query_obstacle_at_point_3d(cfg, x_center(mesh, i), y_face(mesh, j), z_center(mesh, k), &
                                    is_v_face_in_obstacle_3d, perm)
  end function is_v_face_in_obstacle_3d

  pure logical function is_w_face_in_obstacle_3d(mesh, cfg, i, j, k)
    type(mesh_3d_t), intent(in) :: mesh
    type(config_t),  intent(in) :: cfg
    integer(ip),     intent(in) :: i, j, k
    real(dp) :: perm
    call query_obstacle_at_point_3d(cfg, x_center(mesh, i), y_center(mesh, j), z_face(mesh, k), &
                                    is_w_face_in_obstacle_3d, perm)
  end function is_w_face_in_obstacle_3d

  pure real(dp) function get_u_obstacle_perm_3d(mesh, cfg, i, j, k)
    type(mesh_3d_t), intent(in) :: mesh
    type(config_t),  intent(in) :: cfg
    integer(ip),     intent(in) :: i, j, k
    logical :: in_obs
    call query_obstacle_at_point_3d(cfg, x_face(mesh, i), y_center(mesh, j), z_center(mesh, k), &
                                    in_obs, get_u_obstacle_perm_3d)
  end function get_u_obstacle_perm_3d

  pure real(dp) function get_v_obstacle_perm_3d(mesh, cfg, i, j, k)
    type(mesh_3d_t), intent(in) :: mesh
    type(config_t),  intent(in) :: cfg
    integer(ip),     intent(in) :: i, j, k
    logical :: in_obs
    call query_obstacle_at_point_3d(cfg, x_center(mesh, i), y_face(mesh, j), z_center(mesh, k), &
                                    in_obs, get_v_obstacle_perm_3d)
  end function get_v_obstacle_perm_3d

  pure real(dp) function get_w_obstacle_perm_3d(mesh, cfg, i, j, k)
    type(mesh_3d_t), intent(in) :: mesh
    type(config_t),  intent(in) :: cfg
    integer(ip),     intent(in) :: i, j, k
    logical :: in_obs
    call query_obstacle_at_point_3d(cfg, x_center(mesh, i), y_center(mesh, j), z_face(mesh, k), &
                                    in_obs, get_w_obstacle_perm_3d)
  end function get_w_obstacle_perm_3d

  pure real(dp) function get_u_brinkman_coeff_3d(mesh, cfg, fields, i, j, k, dvol)
    type(mesh_3d_t),        intent(in) :: mesh
    type(config_t),         intent(in) :: cfg
    type(flow_fields_3d_t), intent(in) :: fields
    integer(ip),            intent(in) :: i, j, k
    real(dp),               intent(in) :: dvol
    real(dp) :: inv_k, perm_obs, mu_f

    inv_k = 0.0_dp
    if (is_u_face_in_obstacle_3d(mesh, cfg, i, j, k)) then
       perm_obs = get_u_obstacle_perm_3d(mesh, cfg, i, j, k)
       if (perm_obs > 1.0e-12_dp) inv_k = 1.0_dp / perm_obs
    end if
    if (cfg%biofilm%enabled .and. allocated(fields%inv_K)) then
       inv_k = inv_k + 0.5_dp * (fields%inv_K(i-1, j, k) + fields%inv_K(i, j, k))
    end if
    if (inv_k > 0.0_dp) then
       mu_f = 0.5_dp * (fields%mu(i-1, j, k) + fields%mu(i, j, k))
       get_u_brinkman_coeff_3d = mu_f * inv_k * dvol
    else
       get_u_brinkman_coeff_3d = 0.0_dp
    end if
  end function get_u_brinkman_coeff_3d

  pure real(dp) function get_v_brinkman_coeff_3d(mesh, cfg, fields, i, j, k, dvol)
    type(mesh_3d_t),        intent(in) :: mesh
    type(config_t),         intent(in) :: cfg
    type(flow_fields_3d_t), intent(in) :: fields
    integer(ip),            intent(in) :: i, j, k
    real(dp),               intent(in) :: dvol
    real(dp) :: inv_k, perm_obs, mu_f

    inv_k = 0.0_dp
    if (is_v_face_in_obstacle_3d(mesh, cfg, i, j, k)) then
       perm_obs = get_v_obstacle_perm_3d(mesh, cfg, i, j, k)
       if (perm_obs > 1.0e-12_dp) inv_k = 1.0_dp / perm_obs
    end if
    if (cfg%biofilm%enabled .and. allocated(fields%inv_K)) then
       inv_k = inv_k + 0.5_dp * (fields%inv_K(i, j-1, k) + fields%inv_K(i, j, k))
    end if
    if (inv_k > 0.0_dp) then
       mu_f = 0.5_dp * (fields%mu(i, j-1, k) + fields%mu(i, j, k))
       get_v_brinkman_coeff_3d = mu_f * inv_k * dvol
    else
       get_v_brinkman_coeff_3d = 0.0_dp
    end if
  end function get_v_brinkman_coeff_3d

  pure real(dp) function get_w_brinkman_coeff_3d(mesh, cfg, fields, i, j, k, dvol)
    type(mesh_3d_t),        intent(in) :: mesh
    type(config_t),         intent(in) :: cfg
    type(flow_fields_3d_t), intent(in) :: fields
    integer(ip),            intent(in) :: i, j, k
    real(dp),               intent(in) :: dvol
    real(dp) :: inv_k, perm_obs, mu_f

    inv_k = 0.0_dp
    if (is_w_face_in_obstacle_3d(mesh, cfg, i, j, k)) then
       perm_obs = get_w_obstacle_perm_3d(mesh, cfg, i, j, k)
       if (perm_obs > 1.0e-12_dp) inv_k = 1.0_dp / perm_obs
    end if
    if (cfg%biofilm%enabled .and. allocated(fields%inv_K)) then
       inv_k = inv_k + 0.5_dp * (fields%inv_K(i, j, k-1) + fields%inv_K(i, j, k))
    end if
    if (inv_k > 0.0_dp) then
       mu_f = 0.5_dp * (fields%mu(i, j, k-1) + fields%mu(i, j, k))
       get_w_brinkman_coeff_3d = mu_f * inv_k * dvol
    else
       get_w_brinkman_coeff_3d = 0.0_dp
    end if
  end function get_w_brinkman_coeff_3d

  !=============================================================================
  ! Initialisation / Libération de navier_stokes_3d_t
  !=============================================================================
  subroutine ns_init_3d(this, mesh, cfg)
    class(navier_stokes_3d_t), intent(inout) :: this
    type(mesh_3d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg

    integer(ip) :: nx, ny, nz

    call this%destroy()

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    this%u_nx = merge(nx + 1_ip, nx, mesh%is_boundary_right)
    this%v_ny = merge(ny + 1_ip, ny, mesh%is_boundary_top)
    this%w_nz = merge(nz + 1_ip, nz, mesh%is_boundary_front)

    this%n_owned_u = this%u_nx * ny * nz
    this%n_owned_v = nx * this%v_ny * nz
    this%n_owned_w = nx * ny * this%w_nz
    this%n_owned_p = nx * ny * nz

    if (cfg%solver_type == SOLVER_MONOLITHIC) then
       this%n_owned_total = this%n_owned_u + this%n_owned_v + this%n_owned_w + this%n_owned_p
    else
       this%n_owned_total = this%n_owned_u + this%n_owned_v + this%n_owned_w
    end if

    allocate(this%diag_u(this%n_owned_u), source=1.0_dp)
    allocate(this%diag_v(this%n_owned_v), source=1.0_dp)
    allocate(this%diag_w(this%n_owned_w), source=1.0_dp)
    allocate(this%diag_p(this%n_owned_p), source=1.0_dp)

    allocate(this%schur_aW(nx, ny, nz), source=0.0_dp)
    allocate(this%schur_aE(nx, ny, nz), source=0.0_dp)
    allocate(this%schur_aS(nx, ny, nz), source=0.0_dp)
    allocate(this%schur_aN(nx, ny, nz), source=0.0_dp)
    allocate(this%schur_aB(nx, ny, nz), source=0.0_dp)
    allocate(this%schur_aF(nx, ny, nz), source=0.0_dp)
    allocate(this%schur_aP(nx, ny, nz), source=1.0_dp)

    allocate(this%u_aW(this%u_nx, ny, nz), source=0.0_dp)
    allocate(this%u_aE(this%u_nx, ny, nz), source=0.0_dp)
    allocate(this%u_aS(this%u_nx, ny, nz), source=0.0_dp)
    allocate(this%u_aN(this%u_nx, ny, nz), source=0.0_dp)
    allocate(this%u_aB(this%u_nx, ny, nz), source=0.0_dp)
    allocate(this%u_aF(this%u_nx, ny, nz), source=0.0_dp)
    allocate(this%u_aP(this%u_nx, ny, nz), source=1.0_dp)

    allocate(this%v_aW(nx, this%v_ny, nz), source=0.0_dp)
    allocate(this%v_aE(nx, this%v_ny, nz), source=0.0_dp)
    allocate(this%v_aS(nx, this%v_ny, nz), source=0.0_dp)
    allocate(this%v_aN(nx, this%v_ny, nz), source=0.0_dp)
    allocate(this%v_aB(nx, this%v_ny, nz), source=0.0_dp)
    allocate(this%v_aF(nx, this%v_ny, nz), source=0.0_dp)
    allocate(this%v_aP(nx, this%v_ny, nz), source=1.0_dp)

    allocate(this%w_aW(nx, ny, this%w_nz), source=0.0_dp)
    allocate(this%w_aE(nx, ny, this%w_nz), source=0.0_dp)
    allocate(this%w_aS(nx, ny, this%w_nz), source=0.0_dp)
    allocate(this%w_aN(nx, ny, this%w_nz), source=0.0_dp)
    allocate(this%w_aB(nx, ny, this%w_nz), source=0.0_dp)
    allocate(this%w_aF(nx, ny, this%w_nz), source=0.0_dp)
    allocate(this%w_aP(nx, ny, this%w_nz), source=1.0_dp)

    allocate(this%u_tmp(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(this%v_tmp(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(this%w_tmp(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(this%p_tmp(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)

    allocate(this%halos%send_w(0:ny+1, 0:nz+1), this%halos%recv_w(0:ny+1, 0:nz+1))
    allocate(this%halos%send_e(0:ny+1, 0:nz+1), this%halos%recv_e(0:ny+1, 0:nz+1))
    allocate(this%halos%send_s(0:nx+1, 0:nz+1), this%halos%recv_s(0:nx+1, 0:nz+1))
    allocate(this%halos%send_n(0:nx+1, 0:nz+1), this%halos%recv_n(0:nx+1, 0:nz+1))
    allocate(this%halos%send_b(0:nx+1, 0:ny+1), this%halos%recv_b(0:nx+1, 0:ny+1))
    allocate(this%halos%send_f(0:nx+1, 0:ny+1), this%halos%recv_f(0:nx+1, 0:ny+1))

    if (cfg%solver_type == SOLVER_MONOLITHIC .and. &
        (cfg%precond_type == PRECOND_BT_SBP_GMG .or. cfg%multigrid%enabled)) then
       call mg_init_3d(this%schur_mg, mesh, cfg%multigrid%max_levels, &
                       cfg%multigrid%nu_pre, cfg%multigrid%nu_post, &
                       cfg%multigrid%coarse_sweeps, cfg%multigrid%omega_smooth, &
                       (.not. cfg%compressible))
    end if
  end subroutine ns_init_3d

  subroutine ns_destroy_3d(this)
    class(navier_stokes_3d_t), intent(inout) :: this

    call mg_destroy_3d(this%schur_mg)
    if (allocated(this%diag_u))   deallocate(this%diag_u)
    if (allocated(this%diag_v))   deallocate(this%diag_v)
    if (allocated(this%diag_w))   deallocate(this%diag_w)
    if (allocated(this%diag_p))   deallocate(this%diag_p)
    if (allocated(this%schur_aW)) deallocate(this%schur_aW, this%schur_aE, this%schur_aS, &
                                             this%schur_aN, this%schur_aB, this%schur_aF, this%schur_aP)
    if (allocated(this%u_aW))     deallocate(this%u_aW, this%u_aE, this%u_aS, this%u_aN, &
                                             this%u_aB, this%u_aF, this%u_aP)
    if (allocated(this%v_aW))     deallocate(this%v_aW, this%v_aE, this%v_aS, this%v_aN, &
                                             this%v_aB, this%v_aF, this%v_aP)
    if (allocated(this%w_aW))     deallocate(this%w_aW, this%w_aE, this%w_aS, this%w_aN, &
                                             this%w_aB, this%w_aF, this%w_aP)
    if (allocated(this%u_tmp))    deallocate(this%u_tmp, this%v_tmp, this%w_tmp, this%p_tmp)
    if (allocated(this%halos%send_w)) deallocate(this%halos%send_w, this%halos%recv_w, &
                                                 this%halos%send_e, this%halos%recv_e, &
                                                 this%halos%send_s, this%halos%recv_s, &
                                                 this%halos%send_n, this%halos%recv_n, &
                                                 this%halos%send_b, this%halos%recv_b, &
                                                 this%halos%send_f, this%halos%recv_f)
    this%n_owned_total = 0_ip
  end subroutine ns_destroy_3d

  !=============================================================================
  ! Empaquetage / Dépaquetage des champs 3D <-> vecteur linéaire 1D
  !=============================================================================
  subroutine ns_pack_vector_3d(this, mesh, cfg, fields, vec)
    class(navier_stokes_3d_t), intent(in)  :: this
    type(mesh_3d_t),           intent(in)  :: mesh
    type(config_t),            intent(in)  :: cfg
    type(flow_fields_3d_t),    intent(in)  :: fields
    real(dp),                  intent(out) :: vec(:)

    integer(ip) :: i, j, k, dof, nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, this%u_nx
             dof = dof + 1_ip
             vec(dof) = fields%u(i, j, k)
          end do
       end do
    end do
    do k = 1_ip, nz
       do j = 1_ip, this%v_ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             vec(dof) = fields%v(i, j, k)
          end do
       end do
    end do
    do k = 1_ip, this%w_nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             vec(dof) = fields%w(i, j, k)
          end do
       end do
    end do
    if (cfg%solver_type == SOLVER_MONOLITHIC) then
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                dof = dof + 1_ip
                vec(dof) = fields%p(i, j, k)
             end do
          end do
       end do
    end if
  end subroutine ns_pack_vector_3d

  subroutine ns_unpack_vector_3d(this, mesh, cfg, vec, fields)
    class(navier_stokes_3d_t), intent(in)    :: this
    type(mesh_3d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    real(dp),                  intent(in)    :: vec(:)
    type(flow_fields_3d_t),    intent(inout) :: fields

    integer(ip) :: i, j, k, dof, nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, this%u_nx
             dof = dof + 1_ip
             fields%u(i, j, k) = vec(dof)
          end do
       end do
    end do
    do k = 1_ip, nz
       do j = 1_ip, this%v_ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             fields%v(i, j, k) = vec(dof)
          end do
       end do
    end do
    do k = 1_ip, this%w_nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             fields%w(i, j, k) = vec(dof)
          end do
       end do
    end do
    call sync_u_3d(mesh, fields%u, fields%halos)
    call sync_v_3d(mesh, fields%v, fields%halos)
    call sync_w_3d(mesh, fields%w, fields%halos)
    call apply_velocity_bc_3d(fields, mesh, cfg)

    if (cfg%solver_type == SOLVER_MONOLITHIC) then
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                dof = dof + 1_ip
                fields%p(i, j, k) = vec(dof)
             end do
          end do
       end do
       call sync_cell_scalar_3d(mesh, fields%p, fields%halos)
    end if
  end subroutine ns_unpack_vector_3d

  !-----------------------------------------------------------------------------
  ! Dépaquetage homogène pour l'action linéaire A * x (CL homogènes sur x_vec)
  !-----------------------------------------------------------------------------
  subroutine unpack_homogeneous_3d(this, mesh, cfg, x_vec)
    type(navier_stokes_3d_t), intent(inout) :: this
    type(mesh_3d_t),          intent(in)    :: mesh
    type(config_t),           intent(in)    :: cfg
    real(dp),                 intent(in)    :: x_vec(:)

    integer(ip) :: i, j, k, dof, nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    this%u_tmp = 0.0_dp; this%v_tmp = 0.0_dp; this%w_tmp = 0.0_dp; this%p_tmp = 0.0_dp

    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, this%u_nx
             dof = dof + 1_ip
             this%u_tmp(i, j, k) = x_vec(dof)
          end do
       end do
    end do
    do k = 1_ip, nz
       do j = 1_ip, this%v_ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             this%v_tmp(i, j, k) = x_vec(dof)
          end do
       end do
    end do
    do k = 1_ip, this%w_nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             this%w_tmp(i, j, k) = x_vec(dof)
          end do
       end do
    end do

    call sync_u_3d(mesh, this%u_tmp, this%halos)
    call sync_v_3d(mesh, this%v_tmp, this%halos)
    call sync_w_3d(mesh, this%w_tmp, this%halos)

    ! Conditions aux limites homogènes (tangentielles fantômes)
    if (mesh%is_boundary_left) then
       if (cfg%bc_left%btype == BC_DIRICHLET) then
          this%v_tmp(0, :, :) = -this%v_tmp(1, :, :)
          this%w_tmp(0, :, :) = -this%w_tmp(1, :, :)
       else
          this%v_tmp(0, :, :) =  this%v_tmp(1, :, :)
          this%w_tmp(0, :, :) =  this%w_tmp(1, :, :)
       end if
       if (cfg%bc_left%btype == BC_NEUMANN) this%u_tmp(0, :, :) = this%u_tmp(1, :, :)
    end if
    if (mesh%is_boundary_right) then
       if (cfg%bc_right%btype == BC_DIRICHLET) then
          this%v_tmp(nx+1, :, :) = -this%v_tmp(nx, :, :)
          this%w_tmp(nx+1, :, :) = -this%w_tmp(nx, :, :)
       else
          this%v_tmp(nx+1, :, :) =  this%v_tmp(nx, :, :)
          this%w_tmp(nx+1, :, :) =  this%w_tmp(nx, :, :)
       end if
    end if
    if (mesh%is_boundary_bottom) then
       if (cfg%bc_bottom%btype == BC_DIRICHLET) then
          this%u_tmp(:, 0, :) = -this%u_tmp(:, 1, :)
          this%w_tmp(:, 0, :) = -this%w_tmp(:, 1, :)
       else
          this%u_tmp(:, 0, :) =  this%u_tmp(:, 1, :)
          this%w_tmp(:, 0, :) =  this%w_tmp(:, 1, :)
       end if
       if (cfg%bc_bottom%btype == BC_NEUMANN) this%v_tmp(:, 0, :) = this%v_tmp(:, 1, :)
    end if
    if (mesh%is_boundary_top) then
       if (cfg%bc_top%btype == BC_DIRICHLET) then
          this%u_tmp(:, ny+1, :) = -this%u_tmp(:, ny, :)
          this%w_tmp(:, ny+1, :) = -this%w_tmp(:, ny, :)
       else
          this%u_tmp(:, ny+1, :) =  this%u_tmp(:, ny, :)
          this%w_tmp(:, ny+1, :) =  this%w_tmp(:, ny, :)
       end if
    end if
    if (mesh%is_boundary_back) then
       if (cfg%bc_back%btype == BC_DIRICHLET) then
          this%u_tmp(:, :, 0) = -this%u_tmp(:, :, 1)
          this%v_tmp(:, :, 0) = -this%v_tmp(:, :, 1)
       else
          this%u_tmp(:, :, 0) =  this%u_tmp(:, :, 1)
          this%v_tmp(:, :, 0) =  this%v_tmp(:, :, 1)
       end if
       if (cfg%bc_back%btype == BC_NEUMANN) this%w_tmp(:, :, 0) = this%w_tmp(:, :, 1)
    end if
    if (mesh%is_boundary_front) then
       if (cfg%bc_front%btype == BC_DIRICHLET) then
          this%u_tmp(:, :, nz+1) = -this%u_tmp(:, :, nz)
          this%v_tmp(:, :, nz+1) = -this%v_tmp(:, :, nz)
       else
          this%u_tmp(:, :, nz+1) =  this%u_tmp(:, :, nz)
          this%v_tmp(:, :, nz+1) =  this%v_tmp(:, :, nz)
       end if
    end if

    if (cfg%solver_type == SOLVER_MONOLITHIC) then
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                dof = dof + 1_ip
                this%p_tmp(i, j, k) = x_vec(dof)
             end do
          end do
       end do
       call sync_cell_scalar_3d(mesh, this%p_tmp, this%halos)
    end if
  end subroutine unpack_homogeneous_3d

  !-----------------------------------------------------------------------------
  ! Flux convectifs de face (6 faces) pour volumes de contrôle décalés u, v, w
  !-----------------------------------------------------------------------------
  pure subroutine compute_u_conv_fluxes_3d(f, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
    type(flow_fields_3d_t), intent(in)  :: f
    integer(ip),            intent(in)  :: i, j, k
    real(dp),               intent(in)  :: ax, ay, az
    real(dp),               intent(out) :: FE, FW, FN, FS, FF, FB
    FE = 0.5_dp * (f%u(i, j, k) + f%u(i+1, j, k)) * ax
    FW = 0.5_dp * (f%u(i-1, j, k) + f%u(i, j, k)) * ax
    FN = 0.5_dp * (f%v(i-1, j+1, k) + f%v(i, j+1, k)) * ay
    FS = 0.5_dp * (f%v(i-1, j,   k) + f%v(i, j,   k)) * ay
    FF = 0.5_dp * (f%w(i-1, j, k+1) + f%w(i, j, k+1)) * az
    FB = 0.5_dp * (f%w(i-1, j, k)   + f%w(i, j, k))   * az
  end subroutine compute_u_conv_fluxes_3d

  pure subroutine compute_v_conv_fluxes_3d(f, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
    type(flow_fields_3d_t), intent(in)  :: f
    integer(ip),            intent(in)  :: i, j, k
    real(dp),               intent(in)  :: ax, ay, az
    real(dp),               intent(out) :: FE, FW, FN, FS, FF, FB
    FE = 0.5_dp * (f%u(i+1, j-1, k) + f%u(i+1, j, k)) * ax
    FW = 0.5_dp * (f%u(i,   j-1, k) + f%u(i,   j, k)) * ax
    FN = 0.5_dp * (f%v(i, j, k) + f%v(i, j+1, k)) * ay
    FS = 0.5_dp * (f%v(i, j-1, k) + f%v(i, j, k)) * ay
    FF = 0.5_dp * (f%w(i, j-1, k+1) + f%w(i, j, k+1)) * az
    FB = 0.5_dp * (f%w(i, j-1, k)   + f%w(i, j, k))   * az
  end subroutine compute_v_conv_fluxes_3d

  pure subroutine compute_w_conv_fluxes_3d(f, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
    type(flow_fields_3d_t), intent(in)  :: f
    integer(ip),            intent(in)  :: i, j, k
    real(dp),               intent(in)  :: ax, ay, az
    real(dp),               intent(out) :: FE, FW, FN, FS, FF, FB
    FE = 0.5_dp * (f%u(i+1, j, k-1) + f%u(i+1, j, k)) * ax
    FW = 0.5_dp * (f%u(i,   j, k-1) + f%u(i,   j, k)) * ax
    FN = 0.5_dp * (f%v(i, j+1, k-1) + f%v(i, j+1, k)) * ay
    FS = 0.5_dp * (f%v(i, j,   k-1) + f%v(i, j,   k)) * ay
    FF = 0.5_dp * (f%w(i, j, k) + f%w(i, j, k+1)) * az
    FB = 0.5_dp * (f%w(i, j, k-1) + f%w(i, j, k)) * az
  end subroutine compute_w_conv_fluxes_3d

  pure real(dp) function conv_face_val(F_flux, phi_L, phi_R, scheme)
    real(dp),    intent(in) :: F_flux, phi_L, phi_R
    integer(ip), intent(in) :: scheme
    if (scheme == CONV_CENTERED) then
       conv_face_val = 0.5_dp * F_flux * (phi_L + phi_R)
    else
       conv_face_val = max(F_flux, 0.0_dp) * phi_L + min(F_flux, 0.0_dp) * phi_R
    end if
  end function conv_face_val

  !=============================================================================
  ! Routine : ns_apply_system_matrix_3d (Zero-Allocation Matrix-Free 3D)
  !=============================================================================
  subroutine ns_apply_system_matrix_3d(this, mesh, cfg, fields_ref, dt, x_vec, y_vec)
    class(navier_stokes_3d_t), intent(inout) :: this
    type(mesh_3d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    type(flow_fields_3d_t),    intent(in)    :: fields_ref
    real(dp),                  intent(in)    :: dt
    real(dp),                  intent(in)    :: x_vec(:)
    real(dp),                  intent(out)   :: y_vec(:)

    integer(ip) :: i, j, k, dof, nx, ny, nz
    real(dp)    :: dx, dy, dz, ax, ay, az, dvol, dt_safe, c_time
    real(dp)    :: rho_f, val, visc, conv, brink, grad_p, al_term
    real(dp)    :: FE, FW, FN, FS, FF, FB
    real(dp)    :: tau_e, tau_w, tau_n, tau_s, tau_f, tau_b
    real(dp)    :: div_p, div_m, r_p, r_m, chi_loc, reg_p
    logical     :: is_al, use_conv, is_wall, is_solid

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    ax = dy * dz; ay = dx * dz; az = dx * dy
    dvol    = dx * dy * dz
    dt_safe = max(1.0e-15_dp, dt)
    c_time  = merge(1.5_dp, 1.0_dp, cfg%time_scheme == TIME_SCHEME_GEAR .and. fields_ref%has_nm1)
    is_al   = (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
               cfg%solver_type == SOLVER_AAL .or. cfg%solver_type == SOLVER_CAAL)
    use_conv = (cfg%enable_convection .and. cfg%convective_linearization /= CONV_LIN_ADAMS_BASHFORTH)

    call unpack_homogeneous_3d(this, mesh, cfg, x_vec)

    !---------------------------------------------------------------------------
    ! 1. Équation de quantité de mouvement selon X (u)
    !---------------------------------------------------------------------------
    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, this%u_nx
             dof = dof + 1_ip
             rho_f = fields_ref%rho_u(i, j, k)
             is_solid = is_u_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_u_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (i == 1_ip .and. mesh%is_boundary_left .and. &
                         (cfg%bc_left%btype == BC_DIRICHLET .or. cfg%bc_left%btype == BC_FREESLIP)) .or. &
                        (i == this%u_nx .and. mesh%is_boundary_right .and. &
                         (cfg%bc_right%btype == BC_DIRICHLET .or. cfg%bc_right%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * this%u_tmp(i, j, k)
                cycle
             end if
             if (i == 1_ip .and. mesh%is_boundary_left .and. cfg%bc_left%btype == BC_NEUMANN) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * &
                             (this%u_tmp(1, j, k) - this%u_tmp(2, j, k))
                cycle
             end if
             if (i == this%u_nx .and. mesh%is_boundary_right .and. cfg%bc_right%btype == BC_NEUMANN) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * &
                             (this%u_tmp(this%u_nx, j, k) - this%u_tmp(this%u_nx - 1_ip, j, k))
                cycle
             end if

             ! Instationnaire
             val = (c_time * rho_f * dvol / dt_safe) * this%u_tmp(i, j, k)

             ! Tenseur visqueux 3D complet : -div[mu(grad u + grad u^T)]
             tau_e = 2.0_dp * fields_ref%mu(i,   j, k) * (this%u_tmp(i+1, j, k) - this%u_tmp(i,   j, k)) / dx
             tau_w = 2.0_dp * fields_ref%mu(i-1, j, k) * (this%u_tmp(i,   j, k) - this%u_tmp(i-1, j, k)) / dx
             tau_n = fields_ref%mu_xy(i, j+1, k) * ( (this%u_tmp(i, j+1, k) - this%u_tmp(i, j, k)) / dy + &
                                                     (this%v_tmp(i, j+1, k) - this%v_tmp(i-1, j+1, k)) / dx )
             tau_s = fields_ref%mu_xy(i, j,   k) * ( (this%u_tmp(i, j,   k) - this%u_tmp(i, j-1, k)) / dy + &
                                                     (this%v_tmp(i, j,   k) - this%v_tmp(i-1, j,   k)) / dx )
             tau_f = fields_ref%mu_xz(i, j, k+1) * ( (this%u_tmp(i, j, k+1) - this%u_tmp(i, j, k)) / dz + &
                                                     (this%w_tmp(i, j, k+1) - this%w_tmp(i-1, j, k+1)) / dx )
             tau_b = fields_ref%mu_xz(i, j, k)   * ( (this%u_tmp(i, j, k)   - this%u_tmp(i, j, k-1)) / dz + &
                                                     (this%w_tmp(i, j, k)   - this%w_tmp(i-1, j, k)) / dx )
             visc = -( (tau_e - tau_w) * ax + (tau_n - tau_s) * ay + (tau_f - tau_b) * az )

             ! Convection 3D
             conv = 0.0_dp
             if (use_conv) then
                call compute_u_conv_fluxes_3d(fields_ref, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
                conv = rho_f * ( &
                     conv_face_val(FE, this%u_tmp(i,   j, k), this%u_tmp(i+1, j, k), cfg%convective_scheme) - &
                     conv_face_val(FW, this%u_tmp(i-1, j, k), this%u_tmp(i,   j, k), cfg%convective_scheme) + &
                     conv_face_val(FN, this%u_tmp(i, j,   k), this%u_tmp(i, j+1, k), cfg%convective_scheme) - &
                     conv_face_val(FS, this%u_tmp(i, j-1, k), this%u_tmp(i, j,   k), cfg%convective_scheme) + &
                     conv_face_val(FF, this%u_tmp(i, j, k),   this%u_tmp(i, j, k+1), cfg%convective_scheme) - &
                     conv_face_val(FB, this%u_tmp(i, j, k-1), this%u_tmp(i, j, k),   cfg%convective_scheme) )
             end if

             ! Darcy-Brinkman 3D
             brink = get_u_brinkman_coeff_3d(mesh, cfg, fields_ref, i, j, k, dvol) * this%u_tmp(i, j, k)

             ! Lagrangien augmenté : -r_eff * d/dx(div u) * dvol
             al_term = 0.0_dp
             if (is_al) then
                div_p = (this%u_tmp(i+1, j, k) - this%u_tmp(i, j, k)) / dx + &
                        (this%v_tmp(i, j+1, k) - this%v_tmp(i, j, k)) / dy + &
                        (this%w_tmp(i, j, k+1) - this%w_tmp(i, j, k)) / dz
                div_m = (this%u_tmp(i, j, k)     - this%u_tmp(i-1, j, k)) / dx + &
                        (this%v_tmp(i-1, j+1, k) - this%v_tmp(i-1, j, k)) / dy + &
                        (this%w_tmp(i-1, j, k+1) - this%w_tmp(i-1, j, k)) / dz
                r_p = merge(fields_ref%r_aal(i,   j, k), cfg%r_al, cfg%adaptative_al)
                r_m = merge(fields_ref%r_aal(i-1, j, k), cfg%r_al, cfg%adaptative_al)
                al_term = -(r_p * div_p - r_m * div_m) * ax
             end if

             ! Gradient de pression (si monolithique)
             grad_p = 0.0_dp
             if (cfg%solver_type == SOLVER_MONOLITHIC) then
                grad_p = (this%p_tmp(i, j, k) - this%p_tmp(i-1, j, k)) * ax
             end if

             y_vec(dof) = val + visc + conv + brink + al_term + grad_p
          end do
       end do
    end do

    !---------------------------------------------------------------------------
    ! 2. Équation de quantité de mouvement selon Y (v)
    !---------------------------------------------------------------------------
    do k = 1_ip, nz
       do j = 1_ip, this%v_ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             rho_f = fields_ref%rho_v(i, j, k)
             is_solid = is_v_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_v_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (j == 1_ip .and. mesh%is_boundary_bottom .and. &
                         (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP)) .or. &
                        (j == this%v_ny .and. mesh%is_boundary_top .and. &
                         (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * this%v_tmp(i, j, k)
                cycle
             end if
             if (j == 1_ip .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_NEUMANN) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * &
                             (this%v_tmp(i, 1, k) - this%v_tmp(i, 2, k))
                cycle
             end if
             if (j == this%v_ny .and. mesh%is_boundary_top .and. cfg%bc_top%btype == BC_NEUMANN) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * &
                             (this%v_tmp(i, this%v_ny, k) - this%v_tmp(i, this%v_ny - 1_ip, k))
                cycle
             end if

             val = (c_time * rho_f * dvol / dt_safe) * this%v_tmp(i, j, k)

             tau_e = fields_ref%mu_xy(i+1, j, k) * ( (this%v_tmp(i+1, j, k) - this%v_tmp(i, j, k)) / dx + &
                                                     (this%u_tmp(i+1, j, k) - this%u_tmp(i+1, j-1, k)) / dy )
             tau_w = fields_ref%mu_xy(i,   j, k) * ( (this%v_tmp(i,   j, k) - this%v_tmp(i-1, j, k)) / dx + &
                                                     (this%u_tmp(i,   j, k) - this%u_tmp(i,   j-1, k)) / dy )
             tau_n = 2.0_dp * fields_ref%mu(i, j,   k) * (this%v_tmp(i, j+1, k) - this%v_tmp(i, j,   k)) / dy
             tau_s = 2.0_dp * fields_ref%mu(i, j-1, k) * (this%v_tmp(i, j,   k) - this%v_tmp(i, j-1, k)) / dy
             tau_f = fields_ref%mu_yz(i, j, k+1) * ( (this%v_tmp(i, j, k+1) - this%v_tmp(i, j, k)) / dz + &
                                                     (this%w_tmp(i, j, k+1) - this%w_tmp(i, j-1, k+1)) / dy )
             tau_b = fields_ref%mu_yz(i, j, k)   * ( (this%v_tmp(i, j, k)   - this%v_tmp(i, j, k-1)) / dz + &
                                                     (this%w_tmp(i, j, k)   - this%w_tmp(i, j-1, k)) / dy )
             visc = -( (tau_e - tau_w) * ax + (tau_n - tau_s) * ay + (tau_f - tau_b) * az )

             conv = 0.0_dp
             if (use_conv) then
                call compute_v_conv_fluxes_3d(fields_ref, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
                conv = rho_f * ( &
                     conv_face_val(FE, this%v_tmp(i,   j, k), this%v_tmp(i+1, j, k), cfg%convective_scheme) - &
                     conv_face_val(FW, this%v_tmp(i-1, j, k), this%v_tmp(i,   j, k), cfg%convective_scheme) + &
                     conv_face_val(FN, this%v_tmp(i, j,   k), this%v_tmp(i, j+1, k), cfg%convective_scheme) - &
                     conv_face_val(FS, this%v_tmp(i, j-1, k), this%v_tmp(i, j,   k), cfg%convective_scheme) + &
                     conv_face_val(FF, this%v_tmp(i, j, k),   this%v_tmp(i, j, k+1), cfg%convective_scheme) - &
                     conv_face_val(FB, this%v_tmp(i, j, k-1), this%v_tmp(i, j, k),   cfg%convective_scheme) )
             end if

             brink = get_v_brinkman_coeff_3d(mesh, cfg, fields_ref, i, j, k, dvol) * this%v_tmp(i, j, k)

             al_term = 0.0_dp
             if (is_al) then
                div_p = (this%u_tmp(i+1, j, k) - this%u_tmp(i, j, k)) / dx + &
                        (this%v_tmp(i, j+1, k) - this%v_tmp(i, j, k)) / dy + &
                        (this%w_tmp(i, j, k+1) - this%w_tmp(i, j, k)) / dz
                div_m = (this%u_tmp(i+1, j-1, k) - this%u_tmp(i, j-1, k)) / dx + &
                        (this%v_tmp(i, j,     k) - this%v_tmp(i, j-1, k)) / dy + &
                        (this%w_tmp(i, j-1, k+1) - this%w_tmp(i, j-1, k)) / dz
                r_p = merge(fields_ref%r_aal(i, j,   k), cfg%r_al, cfg%adaptative_al)
                r_m = merge(fields_ref%r_aal(i, j-1, k), cfg%r_al, cfg%adaptative_al)
                al_term = -(r_p * div_p - r_m * div_m) * ay
             end if

             grad_p = 0.0_dp
             if (cfg%solver_type == SOLVER_MONOLITHIC) then
                grad_p = (this%p_tmp(i, j, k) - this%p_tmp(i, j-1, k)) * ay
             end if

             y_vec(dof) = val + visc + conv + brink + al_term + grad_p
          end do
       end do
    end do

    !---------------------------------------------------------------------------
    ! 3. Équation de quantité de mouvement selon Z (w)
    !---------------------------------------------------------------------------
    do k = 1_ip, this%w_nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             rho_f = fields_ref%rho_w(i, j, k)
             is_solid = is_w_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_w_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (k == 1_ip .and. mesh%is_boundary_back .and. &
                         (cfg%bc_back%btype == BC_DIRICHLET .or. cfg%bc_back%btype == BC_FREESLIP)) .or. &
                        (k == this%w_nz .and. mesh%is_boundary_front .and. &
                         (cfg%bc_front%btype == BC_DIRICHLET .or. cfg%bc_front%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * this%w_tmp(i, j, k)
                cycle
             end if
             if (k == 1_ip .and. mesh%is_boundary_back .and. cfg%bc_back%btype == BC_NEUMANN) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * &
                             (this%w_tmp(i, j, 1) - this%w_tmp(i, j, 2))
                cycle
             end if
             if (k == this%w_nz .and. mesh%is_boundary_front .and. cfg%bc_front%btype == BC_NEUMANN) then
                y_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * &
                             (this%w_tmp(i, j, this%w_nz) - this%w_tmp(i, j, this%w_nz - 1_ip))
                cycle
             end if

             val = (c_time * rho_f * dvol / dt_safe) * this%w_tmp(i, j, k)

             tau_e = fields_ref%mu_xz(i+1, j, k) * ( (this%w_tmp(i+1, j, k) - this%w_tmp(i, j, k)) / dx + &
                                                     (this%u_tmp(i+1, j, k) - this%u_tmp(i+1, j, k-1)) / dz )
             tau_w = fields_ref%mu_xz(i,   j, k) * ( (this%w_tmp(i,   j, k) - this%w_tmp(i-1, j, k)) / dx + &
                                                     (this%u_tmp(i,   j, k) - this%u_tmp(i,   j, k-1)) / dz )
             tau_n = fields_ref%mu_yz(i, j+1, k) * ( (this%w_tmp(i, j+1, k) - this%w_tmp(i, j, k)) / dy + &
                                                     (this%v_tmp(i, j+1, k) - this%v_tmp(i, j+1, k-1)) / dz )
             tau_s = fields_ref%mu_yz(i, j,   k) * ( (this%w_tmp(i, j,   k) - this%w_tmp(i, j-1, k)) / dy + &
                                                     (this%v_tmp(i, j,   k) - this%v_tmp(i, j,   k-1)) / dz )
             tau_f = 2.0_dp * fields_ref%mu(i, j, k)   * (this%w_tmp(i, j, k+1) - this%w_tmp(i, j, k))   / dz
             tau_b = 2.0_dp * fields_ref%mu(i, j, k-1) * (this%w_tmp(i, j, k)   - this%w_tmp(i, j, k-1)) / dz
             visc = -( (tau_e - tau_w) * ax + (tau_n - tau_s) * ay + (tau_f - tau_b) * az )

             conv = 0.0_dp
             if (use_conv) then
                call compute_w_conv_fluxes_3d(fields_ref, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
                conv = rho_f * ( &
                     conv_face_val(FE, this%w_tmp(i,   j, k), this%w_tmp(i+1, j, k), cfg%convective_scheme) - &
                     conv_face_val(FW, this%w_tmp(i-1, j, k), this%w_tmp(i,   j, k), cfg%convective_scheme) + &
                     conv_face_val(FN, this%w_tmp(i, j,   k), this%w_tmp(i, j+1, k), cfg%convective_scheme) - &
                     conv_face_val(FS, this%w_tmp(i, j-1, k), this%w_tmp(i, j,   k), cfg%convective_scheme) + &
                     conv_face_val(FF, this%w_tmp(i, j, k),   this%w_tmp(i, j, k+1), cfg%convective_scheme) - &
                     conv_face_val(FB, this%w_tmp(i, j, k-1), this%w_tmp(i, j, k),   cfg%convective_scheme) )
             end if

             brink = get_w_brinkman_coeff_3d(mesh, cfg, fields_ref, i, j, k, dvol) * this%w_tmp(i, j, k)

             al_term = 0.0_dp
             if (is_al) then
                div_p = (this%u_tmp(i+1, j, k) - this%u_tmp(i, j, k)) / dx + &
                        (this%v_tmp(i, j+1, k) - this%v_tmp(i, j, k)) / dy + &
                        (this%w_tmp(i, j, k+1) - this%w_tmp(i, j, k)) / dz
                div_m = (this%u_tmp(i+1, j, k-1) - this%u_tmp(i, j, k-1)) / dx + &
                        (this%v_tmp(i, j+1, k-1) - this%v_tmp(i, j, k-1)) / dy + &
                        (this%w_tmp(i, j, k)     - this%w_tmp(i, j, k-1)) / dz
                r_p = merge(fields_ref%r_aal(i, j, k),   cfg%r_al, cfg%adaptative_al)
                r_m = merge(fields_ref%r_aal(i, j, k-1), cfg%r_al, cfg%adaptative_al)
                al_term = -(r_p * div_p - r_m * div_m) * az
             end if

             grad_p = 0.0_dp
             if (cfg%solver_type == SOLVER_MONOLITHIC) then
                grad_p = (this%p_tmp(i, j, k) - this%p_tmp(i, j, k-1)) * az
             end if

             y_vec(dof) = val + visc + conv + brink + al_term + grad_p
          end do
       end do
    end do

    !---------------------------------------------------------------------------
    ! 4. Équation de continuité (si MONOLITHIC) : +div(u)*dvol + (chi_T/dt)*p*dvol
    !---------------------------------------------------------------------------
    if (cfg%solver_type == SOLVER_MONOLITHIC) then
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                dof = dof + 1_ip
                div_p = (this%u_tmp(i+1, j, k) - this%u_tmp(i, j, k)) * ax + &
                        (this%v_tmp(i, j+1, k) - this%v_tmp(i, j, k)) * ay + &
                        (this%w_tmp(i, j, k+1) - this%w_tmp(i, j, k)) * az
                chi_loc = 0.0_dp
                if (cfg%compressible .and. allocated(fields_ref%chi_T)) then
                   chi_loc = (fields_ref%chi_T(i, j, k) / dt_safe) * dvol
                end if
                reg_p = 0.0_dp
                if (.not. cfg%compressible .and. mesh%rank == 0_ip .and. i == 1_ip .and. j == 1_ip .and. k == 1_ip) then
                   reg_p = 1.0e-10_dp * dvol
                end if
                y_vec(dof) = div_p + (chi_loc + reg_p) * this%p_tmp(i, j, k)
             end do
          end do
       end do
    end if
  end subroutine ns_apply_system_matrix_3d

  !=============================================================================
  ! Routine : ns_assemble_rhs_3d
  !=============================================================================
  subroutine ns_assemble_rhs_3d(this, mesh, cfg, fields, dt, rhs_vec)
    class(navier_stokes_3d_t), intent(in)  :: this
    type(mesh_3d_t),           intent(in)  :: mesh
    type(config_t),            intent(in)  :: cfg
    type(flow_fields_3d_t),    intent(in)  :: fields
    real(dp),                  intent(in)  :: dt
    real(dp),                  intent(out) :: rhs_vec(:)

    integer(ip) :: i, j, k, dof, nx, ny, nz
    real(dp)    :: dx, dy, dz, ax, ay, az, dvol, dt_safe, c_time
    real(dp)    :: rho_f, val, bouss, T_f, wall_visc, drho_s, s_f
    logical     :: is_wall, is_solid, use_bdf2, sed_bouss

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    ax = dy * dz; ay = dx * dz; az = dx * dy
    dvol      = dx * dy * dz
    dt_safe   = max(1.0e-15_dp, dt)
    use_bdf2  = (cfg%time_scheme == TIME_SCHEME_GEAR .and. fields%has_nm1)
    c_time    = merge(1.5_dp, 1.0_dp, use_bdf2)
    sed_bouss = (cfg%sediment%enabled .and. allocated(fields%S) .and. &
                 trim(adjustl(cfg%sediment%buoyancy_mode)) == "BOUSSINESQ")

    ! 1. RHS u
    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, this%u_nx
             dof = dof + 1_ip
             rho_f = fields%rho_u(i, j, k)
             is_solid = is_u_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_u_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (i == 1_ip .and. mesh%is_boundary_left .and. &
                         (cfg%bc_left%btype == BC_DIRICHLET .or. cfg%bc_left%btype == BC_FREESLIP)) .or. &
                        (i == this%u_nx .and. mesh%is_boundary_right .and. &
                         (cfg%bc_right%btype == BC_DIRICHLET .or. cfg%bc_right%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                if (is_solid) then
                   rhs_vec(dof) = 0.0_dp
                else
                   rhs_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * fields%u(i, j, k)
                end if
                cycle
             end if
             if ((i == 1_ip .and. mesh%is_boundary_left .and. cfg%bc_left%btype == BC_NEUMANN) .or. &
                 (i == this%u_nx .and. mesh%is_boundary_right .and. cfg%bc_right%btype == BC_NEUMANN)) then
                rhs_vec(dof) = 0.0_dp
                cycle
             end if

             if (use_bdf2) then
                val = (2.0_dp * fields%rho_u_old(i, j, k) * fields%u_old(i, j, k) - &
                       0.5_dp * fields%rho_u_nm1(i, j, k) * fields%u_nm1(i, j, k)) * dvol / dt_safe
             else
                val = (fields%rho_u_old(i, j, k) * fields%u_old(i, j, k)) * dvol / dt_safe
             end if

             ! Gravité & Boussinesq (thermique + sédiments) + Tension de surface
             bouss = 1.0_dp
             if (cfg%enable_energy) then
                T_f   = 0.5_dp * (fields%T(i-1, j, k) + fields%T(i, j, k))
                bouss = 1.0_dp - cfg%beta * (T_f - cfg%T_ref)
             end if
             drho_s = 0.0_dp
             if (sed_bouss) then
                s_f    = 0.5_dp * (fields%S(i-1, j, k) + fields%S(i, j, k))
                drho_s = (cfg%sediment%rho_s - cfg%rho1) * (s_f - cfg%sediment%S_ref)
             end if
             val = val + ((rho_f * bouss + drho_s) * cfg%gx + fields%fx_sigma(i, j, k)) * dvol

             ! Terme de pression explicite si non-monolithique
             if (cfg%solver_type /= SOLVER_MONOLITHIC) then
                val = val - (fields%p(i, j, k) - fields%p(i-1, j, k)) * ax
             end if

             ! Contributions visqueuses non-homogènes des parois tangentielles Dirichlet
             wall_visc = 0.0_dp
             if (j == 1_ip .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_xy(i, 1, k) * cfg%bc_bottom%u * (ay / dy)
             end if
             if (j == ny .and. mesh%is_boundary_top .and. cfg%bc_top%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_xy(i, ny+1, k) * cfg%bc_top%u * (ay / dy)
             end if
             if (k == 1_ip .and. mesh%is_boundary_back .and. cfg%bc_back%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_xz(i, j, 1) * cfg%bc_back%u * (az / dz)
             end if
             if (k == nz .and. mesh%is_boundary_front .and. cfg%bc_front%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_xz(i, j, nz+1) * cfg%bc_front%u * (az / dz)
             end if

             rhs_vec(dof) = val + wall_visc
          end do
       end do
    end do

    ! 2. RHS v
    do k = 1_ip, nz
       do j = 1_ip, this%v_ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             rho_f = fields%rho_v(i, j, k)
             is_solid = is_v_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_v_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (j == 1_ip .and. mesh%is_boundary_bottom .and. &
                         (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP)) .or. &
                        (j == this%v_ny .and. mesh%is_boundary_top .and. &
                         (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                if (is_solid) then
                   rhs_vec(dof) = 0.0_dp
                else
                   rhs_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * fields%v(i, j, k)
                end if
                cycle
             end if
             if ((j == 1_ip .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_NEUMANN) .or. &
                 (j == this%v_ny .and. mesh%is_boundary_top .and. cfg%bc_top%btype == BC_NEUMANN)) then
                rhs_vec(dof) = 0.0_dp
                cycle
             end if

             if (use_bdf2) then
                val = (2.0_dp * fields%rho_v_old(i, j, k) * fields%v_old(i, j, k) - &
                       0.5_dp * fields%rho_v_nm1(i, j, k) * fields%v_nm1(i, j, k)) * dvol / dt_safe
             else
                val = (fields%rho_v_old(i, j, k) * fields%v_old(i, j, k)) * dvol / dt_safe
             end if

             bouss = 1.0_dp
             if (cfg%enable_energy) then
                T_f   = 0.5_dp * (fields%T(i, j-1, k) + fields%T(i, j, k))
                bouss = 1.0_dp - cfg%beta * (T_f - cfg%T_ref)
             end if
             drho_s = 0.0_dp
             if (sed_bouss) then
                s_f    = 0.5_dp * (fields%S(i, j-1, k) + fields%S(i, j, k))
                drho_s = (cfg%sediment%rho_s - cfg%rho1) * (s_f - cfg%sediment%S_ref)
             end if
             val = val + ((rho_f * bouss + drho_s) * cfg%gy + fields%fy_sigma(i, j, k)) * dvol

             if (cfg%solver_type /= SOLVER_MONOLITHIC) then
                val = val - (fields%p(i, j, k) - fields%p(i, j-1, k)) * ay
             end if

             wall_visc = 0.0_dp
             if (i == 1_ip .and. mesh%is_boundary_left .and. cfg%bc_left%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_xy(1, j, k) * cfg%bc_left%v * (ax / dx)
             end if
             if (i == nx .and. mesh%is_boundary_right .and. cfg%bc_right%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_xy(nx+1, j, k) * cfg%bc_right%v * (ax / dx)
             end if
             if (k == 1_ip .and. mesh%is_boundary_back .and. cfg%bc_back%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_yz(i, j, 1) * cfg%bc_back%v * (az / dz)
             end if
             if (k == nz .and. mesh%is_boundary_front .and. cfg%bc_front%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_yz(i, j, nz+1) * cfg%bc_front%v * (az / dz)
             end if

             rhs_vec(dof) = val + wall_visc
          end do
       end do
    end do

    ! 3. RHS w
    do k = 1_ip, this%w_nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             rho_f = fields%rho_w(i, j, k)
             is_solid = is_w_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_w_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (k == 1_ip .and. mesh%is_boundary_back .and. &
                         (cfg%bc_back%btype == BC_DIRICHLET .or. cfg%bc_back%btype == BC_FREESLIP)) .or. &
                        (k == this%w_nz .and. mesh%is_boundary_front .and. &
                         (cfg%bc_front%btype == BC_DIRICHLET .or. cfg%bc_front%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                if (is_solid) then
                   rhs_vec(dof) = 0.0_dp
                else
                   rhs_vec(dof) = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe) * fields%w(i, j, k)
                end if
                cycle
             end if
             if ((k == 1_ip .and. mesh%is_boundary_back .and. cfg%bc_back%btype == BC_NEUMANN) .or. &
                 (k == this%w_nz .and. mesh%is_boundary_front .and. cfg%bc_front%btype == BC_NEUMANN)) then
                rhs_vec(dof) = 0.0_dp
                cycle
             end if

             if (use_bdf2) then
                val = (2.0_dp * fields%rho_w_old(i, j, k) * fields%w_old(i, j, k) - &
                       0.5_dp * fields%rho_w_nm1(i, j, k) * fields%w_nm1(i, j, k)) * dvol / dt_safe
             else
                val = (fields%rho_w_old(i, j, k) * fields%w_old(i, j, k)) * dvol / dt_safe
             end if

             bouss = 1.0_dp
             if (cfg%enable_energy) then
                T_f   = 0.5_dp * (fields%T(i, j, k-1) + fields%T(i, j, k))
                bouss = 1.0_dp - cfg%beta * (T_f - cfg%T_ref)
             end if
             drho_s = 0.0_dp
             if (sed_bouss) then
                s_f    = 0.5_dp * (fields%S(i, j, k-1) + fields%S(i, j, k))
                drho_s = (cfg%sediment%rho_s - cfg%rho1) * (s_f - cfg%sediment%S_ref)
             end if
             val = val + ((rho_f * bouss + drho_s) * cfg%gz + fields%fz_sigma(i, j, k)) * dvol

             if (cfg%solver_type /= SOLVER_MONOLITHIC) then
                val = val - (fields%p(i, j, k) - fields%p(i, j, k-1)) * az
             end if

             wall_visc = 0.0_dp
             if (i == 1_ip .and. mesh%is_boundary_left .and. cfg%bc_left%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_xz(1, j, k) * cfg%bc_left%w * (ax / dx)
             end if
             if (i == nx .and. mesh%is_boundary_right .and. cfg%bc_right%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_xz(nx+1, j, k) * cfg%bc_right%w * (ax / dx)
             end if
             if (j == 1_ip .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_yz(i, 1, k) * cfg%bc_bottom%w * (ay / dy)
             end if
             if (j == ny .and. mesh%is_boundary_top .and. cfg%bc_top%btype == BC_DIRICHLET) then
                wall_visc = wall_visc + 2.0_dp * fields%mu_yz(i, ny+1, k) * cfg%bc_top%w * (ay / dy)
             end if

             rhs_vec(dof) = val + wall_visc
          end do
       end do
    end do

    ! 4. RHS p (si MONOLITHIC)
    if (cfg%solver_type == SOLVER_MONOLITHIC) then
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                dof = dof + 1_ip
                if (cfg%compressible .and. allocated(fields%chi_T)) then
                   rhs_vec(dof) = (fields%chi_T(i, j, k) / dt_safe) * dvol * fields%p_old(i, j, k)
                else
                   rhs_vec(dof) = 0.0_dp
                end if
             end do
          end do
       end do
    end if
  end subroutine ns_assemble_rhs_3d

  !=============================================================================
  ! Routine : ns_assemble_precond_blocks_3d
  ! Rôle    : Assemble les stencils 7-points Fu, Fv, Fw, le complément de Schur
  !           7-points et met à jour la hiérarchie Multigrille GMG 3D.
  !=============================================================================
  subroutine ns_assemble_precond_blocks_3d(this, mesh, cfg, fields, dt)
    class(navier_stokes_3d_t), intent(inout) :: this
    type(mesh_3d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    type(flow_fields_3d_t),    intent(in)    :: fields
    real(dp),                  intent(in)    :: dt

    integer(ip) :: i, j, k, dof, nx, ny, nz
    real(dp)    :: dx, dy, dz, ax, ay, az, dvol, dt_safe, c_time
    real(dp)    :: rho_f, D_t, cW, cE, cS, cN, cB, cF, dw_extra, conv_d, brink, al_m, al_p, aP
    real(dp)    :: FE, FW, FN, FS, FF, FB, diag_comp, reg_p
    logical     :: is_al, use_conv, is_wall, is_solid

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    ax = dy * dz; ay = dx * dz; az = dx * dy
    dvol     = dx * dy * dz
    dt_safe  = max(1.0e-15_dp, dt)
    c_time   = merge(1.5_dp, 1.0_dp, cfg%time_scheme == TIME_SCHEME_GEAR .and. fields%has_nm1)
    is_al    = (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
                cfg%solver_type == SOLVER_AAL .or. cfg%solver_type == SOLVER_CAAL)
    use_conv = (cfg%enable_convection .and. cfg%convective_linearization /= CONV_LIN_ADAMS_BASHFORTH)

    this%u_tmp = 1.0_dp; this%v_tmp = 1.0_dp; this%w_tmp = 1.0_dp

    ! 1. Bloc u
    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, this%u_nx
             dof = dof + 1_ip
             rho_f = fields%rho_u(i, j, k)
             D_t   = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe)
             is_solid = is_u_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_u_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (i == 1_ip .and. mesh%is_boundary_left .and. &
                         (cfg%bc_left%btype == BC_DIRICHLET .or. cfg%bc_left%btype == BC_FREESLIP)) .or. &
                        (i == this%u_nx .and. mesh%is_boundary_right .and. &
                         (cfg%bc_right%btype == BC_DIRICHLET .or. cfg%bc_right%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                this%u_aW(i,j,k) = 0.0_dp; this%u_aE(i,j,k) = 0.0_dp
                this%u_aS(i,j,k) = 0.0_dp; this%u_aN(i,j,k) = 0.0_dp
                this%u_aB(i,j,k) = 0.0_dp; this%u_aF(i,j,k) = 0.0_dp
                this%u_aP(i,j,k) = D_t; this%diag_u(dof) = D_t; this%u_tmp(i,j,k) = D_t
                cycle
             end if
             if (i == 1_ip .and. mesh%is_boundary_left .and. cfg%bc_left%btype == BC_NEUMANN) then
                this%u_aW(i,j,k) = 0.0_dp; this%u_aE(i,j,k) = D_t
                this%u_aS(i,j,k) = 0.0_dp; this%u_aN(i,j,k) = 0.0_dp
                this%u_aB(i,j,k) = 0.0_dp; this%u_aF(i,j,k) = 0.0_dp
                this%u_aP(i,j,k) = D_t; this%diag_u(dof) = D_t; this%u_tmp(i,j,k) = D_t
                cycle
             end if
             if (i == this%u_nx .and. mesh%is_boundary_right .and. cfg%bc_right%btype == BC_NEUMANN) then
                this%u_aW(i,j,k) = D_t;    this%u_aE(i,j,k) = 0.0_dp
                this%u_aS(i,j,k) = 0.0_dp; this%u_aN(i,j,k) = 0.0_dp
                this%u_aB(i,j,k) = 0.0_dp; this%u_aF(i,j,k) = 0.0_dp
                this%u_aP(i,j,k) = D_t; this%diag_u(dof) = D_t; this%u_tmp(i,j,k) = D_t
                cycle
             end if

             cE = 2.0_dp * fields%mu(i,   j, k) * (ax / dx)
             cW = 2.0_dp * fields%mu(i-1, j, k) * (ax / dx)
             cN = fields%mu_xy(i, j+1, k) * (ay / dy)
             cS = fields%mu_xy(i, j,   k) * (ay / dy)
             cF = fields%mu_xz(i, j, k+1) * (az / dz)
             cB = fields%mu_xz(i, j, k)   * (az / dz)

             dw_extra = 0.0_dp
             if (j == 1_ip .and. mesh%is_boundary_bottom) then
                if (cfg%bc_bottom%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cS
                cS = 0.0_dp
             end if
             if (j == ny .and. mesh%is_boundary_top) then
                if (cfg%bc_top%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cN
                cN = 0.0_dp
             end if
             if (k == 1_ip .and. mesh%is_boundary_back) then
                if (cfg%bc_back%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cB
                cB = 0.0_dp
             end if
             if (k == nz .and. mesh%is_boundary_front) then
                if (cfg%bc_front%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cF
                cF = 0.0_dp
             end if

             conv_d = 0.0_dp
             if (use_conv) then
                call compute_u_conv_fluxes_3d(fields, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
                conv_d = rho_f * (max(FE, 0.0_dp) + max(-FW, 0.0_dp) + max(FN, 0.0_dp) + &
                                  max(-FS, 0.0_dp) + max(FF, 0.0_dp) + max(-FB, 0.0_dp))
             end if
             brink = get_u_brinkman_coeff_3d(mesh, cfg, fields, i, j, k, dvol)
             al_p  = merge(merge(fields%r_aal(i,   j, k), cfg%r_al, cfg%adaptative_al) * (ax / dx), 0.0_dp, is_al)
             al_m  = merge(merge(fields%r_aal(i-1, j, k), cfg%r_al, cfg%adaptative_al) * (ax / dx), 0.0_dp, is_al)

             this%u_aW(i,j,k) = cW + al_m; this%u_aE(i,j,k) = cE + al_p
             this%u_aS(i,j,k) = cS;        this%u_aN(i,j,k) = cN
             this%u_aB(i,j,k) = cB;        this%u_aF(i,j,k) = cF
             aP = D_t + dw_extra + conv_d + brink + cW + cE + cS + cN + cB + cF + al_m + al_p
             this%u_aP(i,j,k) = max(1.0e-15_dp, aP)
             this%diag_u(dof) = this%u_aP(i,j,k)
             this%u_tmp(i,j,k) = this%u_aP(i,j,k)
          end do
       end do
    end do
    call sync_u_3d(mesh, this%u_tmp, this%halos)

    ! 2. Bloc v
    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, this%v_ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             rho_f = fields%rho_v(i, j, k)
             D_t   = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe)
             is_solid = is_v_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_v_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (j == 1_ip .and. mesh%is_boundary_bottom .and. &
                         (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP)) .or. &
                        (j == this%v_ny .and. mesh%is_boundary_top .and. &
                         (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                this%v_aW(i,j,k) = 0.0_dp; this%v_aE(i,j,k) = 0.0_dp
                this%v_aS(i,j,k) = 0.0_dp; this%v_aN(i,j,k) = 0.0_dp
                this%v_aB(i,j,k) = 0.0_dp; this%v_aF(i,j,k) = 0.0_dp
                this%v_aP(i,j,k) = D_t; this%diag_v(dof) = D_t; this%v_tmp(i,j,k) = D_t
                cycle
             end if
             if (j == 1_ip .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_NEUMANN) then
                this%v_aW(i,j,k) = 0.0_dp; this%v_aE(i,j,k) = 0.0_dp
                this%v_aS(i,j,k) = 0.0_dp; this%v_aN(i,j,k) = D_t
                this%v_aB(i,j,k) = 0.0_dp; this%v_aF(i,j,k) = 0.0_dp
                this%v_aP(i,j,k) = D_t; this%diag_v(dof) = D_t; this%v_tmp(i,j,k) = D_t
                cycle
             end if
             if (j == this%v_ny .and. mesh%is_boundary_top .and. cfg%bc_top%btype == BC_NEUMANN) then
                this%v_aW(i,j,k) = 0.0_dp; this%v_aE(i,j,k) = 0.0_dp
                this%v_aS(i,j,k) = D_t;    this%v_aN(i,j,k) = 0.0_dp
                this%v_aB(i,j,k) = 0.0_dp; this%v_aF(i,j,k) = 0.0_dp
                this%v_aP(i,j,k) = D_t; this%diag_v(dof) = D_t; this%v_tmp(i,j,k) = D_t
                cycle
             end if

             cE = fields%mu_xy(i+1, j, k) * (ax / dx)
             cW = fields%mu_xy(i,   j, k) * (ax / dx)
             cN = 2.0_dp * fields%mu(i, j,   k) * (ay / dy)
             cS = 2.0_dp * fields%mu(i, j-1, k) * (ay / dy)
             cF = fields%mu_yz(i, j, k+1) * (az / dz)
             cB = fields%mu_yz(i, j, k)   * (az / dz)

             dw_extra = 0.0_dp
             if (i == 1_ip .and. mesh%is_boundary_left) then
                if (cfg%bc_left%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cW
                cW = 0.0_dp
             end if
             if (i == nx .and. mesh%is_boundary_right) then
                if (cfg%bc_right%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cE
                cE = 0.0_dp
             end if
             if (k == 1_ip .and. mesh%is_boundary_back) then
                if (cfg%bc_back%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cB
                cB = 0.0_dp
             end if
             if (k == nz .and. mesh%is_boundary_front) then
                if (cfg%bc_front%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cF
                cF = 0.0_dp
             end if

             conv_d = 0.0_dp
             if (use_conv) then
                call compute_v_conv_fluxes_3d(fields, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
                conv_d = rho_f * (max(FE, 0.0_dp) + max(-FW, 0.0_dp) + max(FN, 0.0_dp) + &
                                  max(-FS, 0.0_dp) + max(FF, 0.0_dp) + max(-FB, 0.0_dp))
             end if
             brink = get_v_brinkman_coeff_3d(mesh, cfg, fields, i, j, k, dvol)
             al_p  = merge(merge(fields%r_aal(i, j,   k), cfg%r_al, cfg%adaptative_al) * (ay / dy), 0.0_dp, is_al)
             al_m  = merge(merge(fields%r_aal(i, j-1, k), cfg%r_al, cfg%adaptative_al) * (ay / dy), 0.0_dp, is_al)

             this%v_aW(i,j,k) = cW;        this%v_aE(i,j,k) = cE
             this%v_aS(i,j,k) = cS + al_m; this%v_aN(i,j,k) = cN + al_p
             this%v_aB(i,j,k) = cB;        this%v_aF(i,j,k) = cF
             aP = D_t + dw_extra + conv_d + brink + cW + cE + cS + cN + cB + cF + al_m + al_p
             this%v_aP(i,j,k) = max(1.0e-15_dp, aP)
             this%diag_v(dof) = this%v_aP(i,j,k)
             this%v_tmp(i,j,k) = this%v_aP(i,j,k)
          end do
       end do
    end do
    call sync_v_3d(mesh, this%v_tmp, this%halos)

    ! 3. Bloc w
    dof = 0_ip
    do k = 1_ip, this%w_nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             rho_f = fields%rho_w(i, j, k)
             D_t   = max(1.0e-30_dp, c_time * rho_f * dvol / dt_safe)
             is_solid = is_w_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                        (get_w_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
             is_wall  = (k == 1_ip .and. mesh%is_boundary_back .and. &
                         (cfg%bc_back%btype == BC_DIRICHLET .or. cfg%bc_back%btype == BC_FREESLIP)) .or. &
                        (k == this%w_nz .and. mesh%is_boundary_front .and. &
                         (cfg%bc_front%btype == BC_DIRICHLET .or. cfg%bc_front%btype == BC_FREESLIP)) .or. &
                        is_solid
             if (is_wall) then
                this%w_aW(i,j,k) = 0.0_dp; this%w_aE(i,j,k) = 0.0_dp
                this%w_aS(i,j,k) = 0.0_dp; this%w_aN(i,j,k) = 0.0_dp
                this%w_aB(i,j,k) = 0.0_dp; this%w_aF(i,j,k) = 0.0_dp
                this%w_aP(i,j,k) = D_t; this%diag_w(dof) = D_t; this%w_tmp(i,j,k) = D_t
                cycle
             end if
             if (k == 1_ip .and. mesh%is_boundary_back .and. cfg%bc_back%btype == BC_NEUMANN) then
                this%w_aW(i,j,k) = 0.0_dp; this%w_aE(i,j,k) = 0.0_dp
                this%w_aS(i,j,k) = 0.0_dp; this%w_aN(i,j,k) = 0.0_dp
                this%w_aB(i,j,k) = 0.0_dp; this%w_aF(i,j,k) = D_t
                this%w_aP(i,j,k) = D_t; this%diag_w(dof) = D_t; this%w_tmp(i,j,k) = D_t
                cycle
             end if
             if (k == this%w_nz .and. mesh%is_boundary_front .and. cfg%bc_front%btype == BC_NEUMANN) then
                this%w_aW(i,j,k) = 0.0_dp; this%w_aE(i,j,k) = 0.0_dp
                this%w_aS(i,j,k) = 0.0_dp; this%w_aN(i,j,k) = 0.0_dp
                this%w_aB(i,j,k) = D_t;    this%w_aF(i,j,k) = 0.0_dp
                this%w_aP(i,j,k) = D_t; this%diag_w(dof) = D_t; this%w_tmp(i,j,k) = D_t
                cycle
             end if

             cE = fields%mu_xz(i+1, j, k) * (ax / dx)
             cW = fields%mu_xz(i,   j, k) * (ax / dx)
             cN = fields%mu_yz(i, j+1, k) * (ay / dy)
             cS = fields%mu_yz(i, j,   k) * (ay / dy)
             cF = 2.0_dp * fields%mu(i, j, k)   * (az / dz)
             cB = 2.0_dp * fields%mu(i, j, k-1) * (az / dz)

             dw_extra = 0.0_dp
             if (i == 1_ip .and. mesh%is_boundary_left) then
                if (cfg%bc_left%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cW
                cW = 0.0_dp
             end if
             if (i == nx .and. mesh%is_boundary_right) then
                if (cfg%bc_right%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cE
                cE = 0.0_dp
             end if
             if (j == 1_ip .and. mesh%is_boundary_bottom) then
                if (cfg%bc_bottom%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cS
                cS = 0.0_dp
             end if
             if (j == ny .and. mesh%is_boundary_top) then
                if (cfg%bc_top%btype == BC_DIRICHLET) dw_extra = dw_extra + 2.0_dp * cN
                cN = 0.0_dp
             end if

             conv_d = 0.0_dp
             if (use_conv) then
                call compute_w_conv_fluxes_3d(fields, i, j, k, ax, ay, az, FE, FW, FN, FS, FF, FB)
                conv_d = rho_f * (max(FE, 0.0_dp) + max(-FW, 0.0_dp) + max(FN, 0.0_dp) + &
                                  max(-FS, 0.0_dp) + max(FF, 0.0_dp) + max(-FB, 0.0_dp))
             end if
             brink = get_w_brinkman_coeff_3d(mesh, cfg, fields, i, j, k, dvol)
             al_p  = merge(merge(fields%r_aal(i, j, k),   cfg%r_al, cfg%adaptative_al) * (az / dz), 0.0_dp, is_al)
             al_m  = merge(merge(fields%r_aal(i, j, k-1), cfg%r_al, cfg%adaptative_al) * (az / dz), 0.0_dp, is_al)

             this%w_aW(i,j,k) = cW;        this%w_aE(i,j,k) = cE
             this%w_aS(i,j,k) = cS;        this%w_aN(i,j,k) = cN
             this%w_aB(i,j,k) = cB + al_m; this%w_aF(i,j,k) = cF + al_p
             aP = D_t + dw_extra + conv_d + brink + cW + cE + cS + cN + cB + cF + al_m + al_p
             this%w_aP(i,j,k) = max(1.0e-15_dp, aP)
             this%diag_w(dof) = this%w_aP(i,j,k)
             this%w_tmp(i,j,k) = this%w_aP(i,j,k)
          end do
       end do
    end do
    call sync_w_3d(mesh, this%w_tmp, this%halos)

    ! 4. Complément de Schur 7-points (MONOLITHIC) + mise à jour GMG 3D
    if (cfg%solver_type == SOLVER_MONOLITHIC) then
       this%schur_aW = 0.0_dp; this%schur_aE = 0.0_dp
       this%schur_aS = 0.0_dp; this%schur_aN = 0.0_dp
       this%schur_aB = 0.0_dp; this%schur_aF = 0.0_dp

       dof = 0_ip
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                dof = dof + 1_ip

                is_wall = (i == 1_ip .and. mesh%is_boundary_left .and. &
                           (cfg%bc_left%btype == BC_DIRICHLET .or. cfg%bc_left%btype == BC_FREESLIP)) .or. &
                          (is_u_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                           get_u_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
                if (.not. is_wall) this%schur_aW(i, j, k) = (ax * ax) / max(1.0e-30_dp, this%u_tmp(i, j, k))

                is_wall = (i == nx .and. mesh%is_boundary_right .and. &
                           (cfg%bc_right%btype == BC_DIRICHLET .or. cfg%bc_right%btype == BC_FREESLIP)) .or. &
                          (is_u_face_in_obstacle_3d(mesh, cfg, i+1, j, k) .and. &
                           get_u_obstacle_perm_3d(mesh, cfg, i+1, j, k) <= 1.0e-12_dp)
                if (.not. is_wall) this%schur_aE(i, j, k) = (ax * ax) / max(1.0e-30_dp, this%u_tmp(i+1, j, k))

                is_wall = (j == 1_ip .and. mesh%is_boundary_bottom .and. &
                           (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP)) .or. &
                          (is_v_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                           get_v_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
                if (.not. is_wall) this%schur_aS(i, j, k) = (ay * ay) / max(1.0e-30_dp, this%v_tmp(i, j, k))

                is_wall = (j == ny .and. mesh%is_boundary_top .and. &
                           (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP)) .or. &
                          (is_v_face_in_obstacle_3d(mesh, cfg, i, j+1, k) .and. &
                           get_v_obstacle_perm_3d(mesh, cfg, i, j+1, k) <= 1.0e-12_dp)
                if (.not. is_wall) this%schur_aN(i, j, k) = (ay * ay) / max(1.0e-30_dp, this%v_tmp(i, j+1, k))

                is_wall = (k == 1_ip .and. mesh%is_boundary_back .and. &
                           (cfg%bc_back%btype == BC_DIRICHLET .or. cfg%bc_back%btype == BC_FREESLIP)) .or. &
                          (is_w_face_in_obstacle_3d(mesh, cfg, i, j, k) .and. &
                           get_w_obstacle_perm_3d(mesh, cfg, i, j, k) <= 1.0e-12_dp)
                if (.not. is_wall) this%schur_aB(i, j, k) = (az * az) / max(1.0e-30_dp, this%w_tmp(i, j, k))

                is_wall = (k == nz .and. mesh%is_boundary_front .and. &
                           (cfg%bc_front%btype == BC_DIRICHLET .or. cfg%bc_front%btype == BC_FREESLIP)) .or. &
                          (is_w_face_in_obstacle_3d(mesh, cfg, i, j, k+1) .and. &
                           get_w_obstacle_perm_3d(mesh, cfg, i, j, k+1) <= 1.0e-12_dp)
                if (.not. is_wall) this%schur_aF(i, j, k) = (az * az) / max(1.0e-30_dp, this%w_tmp(i, j, k+1))

                diag_comp = 0.0_dp
                if (cfg%compressible .and. allocated(fields%chi_T)) then
                   diag_comp = (fields%chi_T(i, j, k) / dt_safe) * dvol
                end if
                reg_p = merge(1.0e-10_dp * dvol, 1.0e-12_dp * dvol, &
                              mesh%rank == 0_ip .and. i == 1_ip .and. j == 1_ip .and. k == 1_ip .and. .not. cfg%compressible)

                this%schur_aP(i, j, k) = this%schur_aW(i, j, k) + this%schur_aE(i, j, k) + &
                                         this%schur_aS(i, j, k) + this%schur_aN(i, j, k) + &
                                         this%schur_aB(i, j, k) + this%schur_aF(i, j, k) + diag_comp + reg_p
                this%diag_p(dof) = this%schur_aP(i, j, k)
             end do
          end do
       end do

       if (this%schur_mg%is_init) then
          call mg_update_operator_3d(this%schur_mg, this%schur_aW, this%schur_aE, &
                                     this%schur_aS, this%schur_aN, this%schur_aB, this%schur_aF, this%schur_aP)
       end if
    end if
  end subroutine ns_assemble_precond_blocks_3d

  !=============================================================================
  ! Lagrangien Augmenté Adaptatif 3D (Vincent et al. 2004 / El Ouafa et al. 2024)
  !=============================================================================
  subroutine ns_compute_adaptative_r_al_3d(this, mesh, cfg, fields, dt)
    class(navier_stokes_3d_t), intent(in)    :: this
    type(mesh_3d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    type(flow_fields_3d_t),    intent(inout) :: fields
    real(dp),                  intent(in)    :: dt

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: h_min, dt_safe, u_loc, r_in, r_visc, r_conv, r_val

    ! Évite avertissement d'argument muet inutilisé
    if (this%n_owned_total < 0_ip) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    h_min   = min(mesh%dx, min(mesh%dy, mesh%dz))
    dt_safe = max(1.0e-15_dp, dt)

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             u_loc  = sqrt((0.5_dp*(fields%u(i,j,k)+fields%u(i+1,j,k)))**2 + &
                           (0.5_dp*(fields%v(i,j,k)+fields%v(i,j+1,k)))**2 + &
                           (0.5_dp*(fields%w(i,j,k)+fields%w(i,j,k+1)))**2)
             r_in   = fields%rho(i, j, k) * h_min * h_min / dt_safe
             r_visc = fields%mu(i, j, k)
             r_conv = fields%rho(i, j, k) * u_loc * h_min
             r_val  = cfg%k_aal * max(r_in, max(r_visc, r_conv))
             fields%r_aal(i, j, k) = max(cfg%r_al, r_val)
          end do
       end do
    end do
    call sync_cell_scalar_3d(mesh, fields%r_aal, fields%halos)
  end subroutine ns_compute_adaptative_r_al_3d

  subroutine ns_update_pressure_al_3d(this, mesh, cfg, fields, dt, max_div)
    class(navier_stokes_3d_t), intent(in)    :: this
    type(mesh_3d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    type(flow_fields_3d_t),    intent(inout) :: fields
    real(dp),                  intent(in)    :: dt
    real(dp),                  intent(out)   :: max_div

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: dx, dy, dz, div_v, r_loc, max_loc

    if (this%n_owned_total < 0_ip .or. dt < 0.0_dp) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    max_loc = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             div_v = (fields%u(i+1, j, k) - fields%u(i, j, k)) / dx + &
                     (fields%v(i, j+1, k) - fields%v(i, j, k)) / dy + &
                     (fields%w(i, j, k+1) - fields%w(i, j, k)) / dz
             fields%div(i, j, k) = div_v
             r_loc = merge(fields%r_aal(i, j, k), cfg%r_al, cfg%adaptative_al)
             fields%p(i, j, k) = fields%p(i, j, k) - r_loc * div_v
             max_loc = max(max_loc, abs(div_v))
          end do
       end do
    end do
    call sync_cell_scalar_3d(mesh, fields%p, fields%halos)
    max_div = global_max(max_loc, mesh%comm)
  end subroutine ns_update_pressure_al_3d

  !=============================================================================
  ! Routine : ns_solve_energy_3d (Advection-Diffusion 3D implicite par BiCGSTAB)
  !=============================================================================
  subroutine ns_solve_energy_3d(this, mesh, cfg, fields, dt)
    class(navier_stokes_3d_t), intent(inout) :: this
    type(mesh_3d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    type(flow_fields_3d_t),    intent(inout) :: fields
    real(dp),                  intent(in)    :: dt

    integer(ip) :: i, j, k, nx, ny, nz, n, dof, iter
    real(dp)    :: dx, dy, dz, ax, ay, az, dvol, dt_safe, rc, d_x, d_y, d_z, k_eff
    real(dp)    :: ue, uw, vn, vs, wf, wb, aW, aE, aS, aN, aB, aF, aP, rhs_v
    real(dp)    :: rho_k, rho_new, alpha, omega, beta, r0v, tt, ts, nrm0, nrm
    real(dp), allocatable :: a_W(:), a_E(:), a_S(:), a_N(:), a_B(:), a_F(:), a_P(:)
    real(dp), allocatable :: x(:), b(:), r(:), r0(:), p(:), v(:), s(:), t(:), y(:), z(:)

    if (.not. cfg%enable_energy) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    n  = nx * ny * nz
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    ax = dy * dz; ay = dx * dz; az = dx * dy
    dvol    = dx * dy * dz
    dt_safe = max(1.0e-15_dp, dt)

    allocate(a_W(n), a_E(n), a_S(n), a_N(n), a_B(n), a_F(n), a_P(n))
    allocate(x(n), b(n), r(n), r0(n), p(n), v(n), s(n), t(n), y(n), z(n))

    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             rc  = fields%rho(i, j, k) * cfg%Cp
             k_eff = cfg%k_thermal
             if (cfg%turbulence%enabled .and. allocated(fields%mu_t)) then
                k_eff = k_eff + fields%mu_t(i, j, k) * cfg%Cp / max(0.1_dp, cfg%turbulence%Pr_t)
             end if
             d_x = k_eff * ax / dx
             d_y = k_eff * ay / dy
             d_z = k_eff * az / dz
             ue  = fields%u(i+1, j, k) * ax; uw = fields%u(i, j, k) * ax
             vn  = fields%v(i, j+1, k) * ay; vs = fields%v(i, j, k) * ay
             wf  = fields%w(i, j, k+1) * az; wb = fields%w(i, j, k) * az

             aW = d_x + rc * max(uw,  0.0_dp)
             aE = d_x + rc * max(-ue, 0.0_dp)
             aS = d_y + rc * max(vs,  0.0_dp)
             aN = d_y + rc * max(-vn, 0.0_dp)
             aB = d_z + rc * max(wb,  0.0_dp)
             aF = d_z + rc * max(-wf, 0.0_dp)
             aP = rc * dvol / dt_safe + rc * (max(ue,0.0_dp) + max(-uw,0.0_dp) + &
                  max(vn,0.0_dp) + max(-vs,0.0_dp) + max(wf,0.0_dp) + max(-wb,0.0_dp))
             rhs_v = (rc * dvol / dt_safe) * fields%T(i, j, k)

             ! CL 6 faces
             if (i == 1_ip .and. mesh%is_boundary_left) then
                if (cfg%bc_left%thermal_type == THERMAL_DIRICHLET) then
                   aP = aP + 2.0_dp * d_x; rhs_v = rhs_v + 2.0_dp * d_x * cfg%bc_left%T
                end if
                aW = 0.0_dp
             else
                aP = aP + d_x
             end if
             if (i == nx .and. mesh%is_boundary_right) then
                if (cfg%bc_right%thermal_type == THERMAL_DIRICHLET) then
                   aP = aP + 2.0_dp * d_x; rhs_v = rhs_v + 2.0_dp * d_x * cfg%bc_right%T
                end if
                aE = 0.0_dp
             else
                aP = aP + d_x
             end if
             if (j == 1_ip .and. mesh%is_boundary_bottom) then
                if (cfg%bc_bottom%thermal_type == THERMAL_DIRICHLET) then
                   aP = aP + 2.0_dp * d_y; rhs_v = rhs_v + 2.0_dp * d_y * cfg%bc_bottom%T
                end if
                aS = 0.0_dp
             else
                aP = aP + d_y
             end if
             if (j == ny .and. mesh%is_boundary_top) then
                if (cfg%bc_top%thermal_type == THERMAL_DIRICHLET) then
                   aP = aP + 2.0_dp * d_y; rhs_v = rhs_v + 2.0_dp * d_y * cfg%bc_top%T
                end if
                aN = 0.0_dp
             else
                aP = aP + d_y
             end if
             if (k == 1_ip .and. mesh%is_boundary_back) then
                if (cfg%bc_back%thermal_type == THERMAL_DIRICHLET) then
                   aP = aP + 2.0_dp * d_z; rhs_v = rhs_v + 2.0_dp * d_z * cfg%bc_back%T
                end if
                aB = 0.0_dp
             else
                aP = aP + d_z
             end if
             if (k == nz .and. mesh%is_boundary_front) then
                if (cfg%bc_front%thermal_type == THERMAL_DIRICHLET) then
                   aP = aP + 2.0_dp * d_z; rhs_v = rhs_v + 2.0_dp * d_z * cfg%bc_front%T
                end if
                aF = 0.0_dp
             else
                aP = aP + d_z
             end if

             a_W(dof) = aW; a_E(dof) = aE; a_S(dof) = aS; a_N(dof) = aN
             a_B(dof) = aB; a_F(dof) = aF; a_P(dof) = max(1.0e-30_dp, aP)
             b(dof)   = rhs_v
             x(dof)   = fields%T(i, j, k)
          end do
       end do
    end do

    call apply_scalar_7pt(x, v)
    r  = b - v
    r0 = r
    nrm0 = max(1.0e-30_dp, global_norm2(r, n, mesh%comm))
    rho_k = 1.0_dp; alpha = 1.0_dp; omega = 1.0_dp
    p = 0.0_dp; v = 0.0_dp

    do iter = 1_ip, max(100_ip, cfg%max_iter)
       rho_new = global_dot_product(r0, r, n, mesh%comm)
       if (abs(rho_new) < 1.0e-30_dp) exit
       beta  = (rho_new / rho_k) * (alpha / max(1.0e-30_dp, omega))
       p     = r + beta * (p - omega * v)
       y     = p / a_P
       call apply_scalar_7pt(y, v)
       r0v   = global_dot_product(r0, v, n, mesh%comm)
       if (abs(r0v) < 1.0e-30_dp) exit
       alpha = rho_new / r0v
       s     = r - alpha * v
       if (global_norm2(s, n, mesh%comm) <= cfg%tol * nrm0) then
          x = x + alpha * y
          exit
       end if
       z = s / a_P
       call apply_scalar_7pt(z, t)
       tt = global_dot_product(t, t, n, mesh%comm)
       ts = global_dot_product(t, s, n, mesh%comm)
       omega = merge(ts / tt, 0.0_dp, abs(tt) > 1.0e-30_dp)
       x = x + alpha * y + omega * z
       r = s - omega * t
       nrm = global_norm2(r, n, mesh%comm)
       if (nrm <= cfg%tol * nrm0) exit
       rho_k = rho_new
    end do

    dof = 0_ip
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             dof = dof + 1_ip
             fields%T(i, j, k) = x(dof)
          end do
       end do
    end do
    call sync_cell_scalar_3d(mesh, fields%T, fields%halos)
    call apply_thermal_bc_3d(fields, mesh, cfg)

  contains

    subroutine apply_scalar_7pt(src_v, dst_v)
      real(dp), intent(in)  :: src_v(n)
      real(dp), intent(out) :: dst_v(n)
      integer(ip) :: ii, jj, kk, dd

      this%p_tmp = 0.0_dp
      dd = 0_ip
      do kk = 1_ip, nz
         do jj = 1_ip, ny
            do ii = 1_ip, nx
               dd = dd + 1_ip
               this%p_tmp(ii, jj, kk) = src_v(dd)
            end do
         end do
      end do
      call sync_cell_scalar_3d(mesh, this%p_tmp, this%halos)

      dd = 0_ip
      do kk = 1_ip, nz
         do jj = 1_ip, ny
            do ii = 1_ip, nx
               dd = dd + 1_ip
               dst_v(dd) = a_P(dd) * this%p_tmp(ii, jj, kk) &
                         - a_W(dd) * this%p_tmp(ii-1, jj, kk) - a_E(dd) * this%p_tmp(ii+1, jj, kk) &
                         - a_S(dd) * this%p_tmp(ii, jj-1, kk) - a_N(dd) * this%p_tmp(ii, jj+1, kk) &
                         - a_B(dd) * this%p_tmp(ii, jj, kk-1) - a_F(dd) * this%p_tmp(ii, jj, kk+1)
            end do
         end do
      end do
    end subroutine apply_scalar_7pt
  end subroutine ns_solve_energy_3d

  !=============================================================================
  ! Nombre de Nusselt moyen à la paroi chaude x = 0 (3D)
  !=============================================================================
  real(dp) function ns_compute_mean_nusselt_3d(this, mesh, cfg, fields)
    class(navier_stokes_3d_t), intent(in) :: this
    type(mesh_3d_t),           intent(in) :: mesh
    type(config_t),            intent(in) :: cfg
    type(flow_fields_3d_t),    intent(in) :: fields

    integer(ip) :: j, k
    real(dp)    :: dT_ref, loc_int, glob_int, dT_dx

    if (this%n_owned_total < 0_ip) then
       ns_compute_mean_nusselt_3d = 0.0_dp
       return
    end if

    dT_ref  = max(1.0e-12_dp, abs(cfg%bc_left%T - cfg%bc_right%T))
    loc_int = 0.0_dp
    if (mesh%is_boundary_left) then
       do k = 1_ip, mesh%nz_local
          do j = 1_ip, mesh%ny_local
             dT_dx   = -(fields%T(1, j, k) - cfg%bc_left%T) / (0.5_dp * mesh%dx)
             loc_int = loc_int + (dT_dx * mesh%lx / dT_ref) * mesh%dy * mesh%dz
          end do
       end do
    end if
    glob_int = global_sum(loc_int, mesh%comm)
    ns_compute_mean_nusselt_3d = glob_int / max(1.0e-15_dp, mesh%ly * mesh%lz)
  end function ns_compute_mean_nusselt_3d

end module module_navier_stokes_3d
