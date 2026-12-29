!===============================================================================
! Module      : module_fields_3d
! Description : Conteneur contigu (column-major i,j,k) des champs 3D sur grille
!               décalée MAC (Harlow-Welch) avec 1 couche fantôme (0:n+1),
!               viscosités harmoniques aux 3 familles d'arêtes (mu_xy, mu_xz,
!               mu_yz) et tampons de halos pré-alloués (politique Zero-Allocation
!               dans la boucle temporelle).
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018
!===============================================================================
module module_fields_3d
  use module_precision, only: dp, ip
  use module_mesh_3d,   only: mesh_3d_t
  implicit none
  private

  public :: halo_buffers_3d_t, flow_fields_3d_t
  public :: allocate_fields_3d, deallocate_fields_3d, reset_fields_3d
  public :: allocate_optional_fields_3d

  !-----------------------------------------------------------------------------
  ! Tampons pré-alloués pour échanges MPI 3 passes (X -> Y -> Z) sans allocation
  !-----------------------------------------------------------------------------
  type :: halo_buffers_3d_t
     real(dp), allocatable :: send_w(:, :), recv_w(:, :)
     real(dp), allocatable :: send_e(:, :), recv_e(:, :)
     real(dp), allocatable :: send_s(:, :), recv_s(:, :)
     real(dp), allocatable :: send_n(:, :), recv_n(:, :)
     real(dp), allocatable :: send_b(:, :), recv_b(:, :)
     real(dp), allocatable :: send_f(:, :), recv_f(:, :)
  end type halo_buffers_3d_t

  !-----------------------------------------------------------------------------
  ! Conteneur de tous les champs physiques 3D du sous-domaine MPI local
  !-----------------------------------------------------------------------------
  type :: flow_fields_3d_t
     integer(ip) :: nx = 0_ip, ny = 0_ip, nz = 0_ip

     ! --- Hydrodynamique MAC 3D (0:nx+1, 0:ny+1, 0:nz+1) ---
     real(dp), allocatable :: u(:, :, :)        ! Face (i-1/2, j, k) [m/s]
     real(dp), allocatable :: v(:, :, :)        ! Face (i, j-1/2, k) [m/s]
     real(dp), allocatable :: w(:, :, :)        ! Face (i, j, k-1/2) [m/s]
     real(dp), allocatable :: p(:, :, :)        ! Centre (i, j, k)   [Pa]
     real(dp), allocatable :: div(:, :, :)      ! Divergence discrète [1/s]
     real(dp), allocatable :: r_aal(:, :, :)    ! Pénalité adaptative AAL/C-AAL [Pa.s]

     ! --- VOF, Thermodynamique & Propriétés Fluides ---
     real(dp), allocatable :: C(:, :, :)        ! Fraction volumique VOF [0, 1]
     real(dp), allocatable :: C_s(:, :, :)      ! Fraction volumique lissée sVOF
     real(dp), allocatable :: C_tilde(:, :, :)  ! Fraction lissée par diffusion (CSF)
     real(dp), allocatable :: T(:, :, :)        ! Température [K]
     real(dp), allocatable :: rho(:, :, :)      ! Masse volumique au centre [kg/m^3]
     real(dp), allocatable :: rho_u(:, :, :)    ! Masse volumique face u
     real(dp), allocatable :: rho_v(:, :, :)    ! Masse volumique face v
     real(dp), allocatable :: rho_w(:, :, :)    ! Masse volumique face w
     real(dp), allocatable :: mu(:, :, :)       ! Viscosité dynamique au centre [Pa.s]

     ! --- Viscosités Harmoniques aux 3 Familles d'Arêtes 3D ---
     real(dp), allocatable :: mu_xy(:, :, :)    ! Arête (i+1/2, j+1/2, k)
     real(dp), allocatable :: mu_xz(:, :, :)    ! Arête (i+1/2, j, k+1/2)
     real(dp), allocatable :: mu_yz(:, :, :)    ! Arête (i, j+1/2, k+1/2)

     ! --- Champs Optionnels Décomposition Tensorielle (Vincent JCP 2014) ---
     real(dp), allocatable :: lambda_v(:, :, :) ! Viscosité de compression (centre)
     real(dp), allocatable :: kappa_v(:, :, :)  ! Viscosité élongationnelle (centre)
     real(dp), allocatable :: zeta_xy(:, :, :), zeta_xz(:, :, :), zeta_yz(:, :, :) ! Cisaillement pur (arêtes)
     real(dp), allocatable :: eta_xy(:, :, :),  eta_xz(:, :, :),  eta_yz(:, :, :)  ! Rotation (arêtes)

     ! --- Tension Superficielle (CSF 3D / Height-Function / Marqueurs) ---
     real(dp), allocatable :: fx_sigma(:, :, :) ! Force capillaire face u [N/m^3]
     real(dp), allocatable :: fy_sigma(:, :, :) ! Force capillaire face v [N/m^3]
     real(dp), allocatable :: fz_sigma(:, :, :) ! Force capillaire face w [N/m^3]
     real(dp), allocatable :: curvature(:, :, :)! Courbure moyenne kappa = -div(n) [1/m]

     ! --- Masque Obstacle Darcy-Brinkman ---
     integer(ip), allocatable :: solid_mask(:, :, :)

     ! --- États Temporels Précédents (Gear/BDF2, AB2, Compressible) ---
     real(dp), allocatable :: p_old(:, :, :)
     real(dp), allocatable :: T_old(:, :, :), T_nm1(:, :, :)
     real(dp), allocatable :: u_old(:, :, :), v_old(:, :, :), w_old(:, :, :)
     real(dp), allocatable :: u_nm1(:, :, :), v_nm1(:, :, :), w_nm1(:, :, :)
     real(dp), allocatable :: rho_old(:, :, :)
     real(dp), allocatable :: rho_u_old(:, :, :), rho_v_old(:, :, :), rho_w_old(:, :, :)
     real(dp), allocatable :: rho_u_nm1(:, :, :), rho_v_nm1(:, :, :), rho_w_nm1(:, :, :)
     logical               :: has_nm1 = .false.

     ! --- Champs Optionnels Compressible All-Mach ---
     real(dp), allocatable :: chi_T(:, :, :)
     real(dp), allocatable :: energy(:, :, :), rho_e(:, :, :)
     real(dp), allocatable :: rhou_star(:, :, :), rhov_star(:, :, :), rhow_star(:, :, :)
     real(dp), allocatable :: rhoe_star(:, :, :)

     ! --- Champs Optionnels Marqueurs Lagrangiens CVI 3D ---
     real(dp), allocatable :: marker_nx(:, :, :), marker_ny(:, :, :), marker_nz(:, :, :)
     real(dp), allocatable :: marker_kappa(:, :, :)
     logical,  allocatable :: has_marker_normal(:, :, :), has_marker_kappa(:, :, :)

     ! --- Champs Optionnels Scalaire VSM-CVI 3D (P1/P2) ---
     real(dp), allocatable :: phi(:, :, :), phi_exact(:, :, :), phi_err(:, :, :)

     ! --- Champs Optionnels Sédiments & Dépôt sur Lit 2D (x,z) (P3) ---
     real(dp), allocatable :: S(:, :, :)
     real(dp), allocatable :: bed_mass(:, :)
     real(dp), allocatable :: obstacle_bed_mass(:, :, :)

     ! --- Champs Optionnels Turbulence LES 3D (P4) ---
     real(dp), allocatable :: mu_t(:, :, :)
     real(dp), allocatable :: mu_t_xy(:, :, :), mu_t_xz(:, :, :), mu_t_yz(:, :, :)

     ! --- Champs Optionnels Biofilm Poreux 3D (B0-B4) ---
     real(dp), allocatable :: B(:, :, :), eps_f(:, :, :), inv_K(:, :, :)
     real(dp) :: biofilm_substrate_rate = 0.0_dp
     real(dp) :: biofilm_detached_mass  = 0.0_dp
     real(dp) :: biofilm_sloughed_mass  = 0.0_dp
     real(dp) :: biofilm_max_sigma_vm   = 0.0_dp

     ! --- Diagnostics Globaux ---
     real(dp) :: mean_nusselt = 0.0_dp

     ! --- Tampons de Halos MPI Pré-alloués ---
     type(halo_buffers_3d_t) :: halos
  contains
     procedure :: allocate => fields_allocate_mesh_3d
     procedure :: free     => fields_free_3d
  end type flow_fields_3d_t

contains

  subroutine fields_allocate_mesh_3d(this, mesh)
    class(flow_fields_3d_t), intent(inout) :: this
    type(mesh_3d_t),         intent(in)    :: mesh
    call allocate_fields_3d(this, mesh%nx_local, mesh%ny_local, mesh%nz_local)
  end subroutine fields_allocate_mesh_3d

  subroutine fields_free_3d(this)
    class(flow_fields_3d_t), intent(inout) :: this
    call deallocate_fields_3d(this)
  end subroutine fields_free_3d

  !=============================================================================
  ! Routine : allocate_fields_3d
  ! Rôle    : Alloue le socle hydrodynamique/VOF/thermique et les tampons MPI.
  !           Les modules optionnels (compressible, marqueurs, VSM, LES,
  !           biofilm) sont alloués à la demande via allocate_optional_fields_3d
  !           pour préserver l'empreinte mémoire 3D.
  !=============================================================================
  subroutine allocate_fields_3d(fields, nx, ny, nz)
    type(flow_fields_3d_t), intent(inout) :: fields
    integer(ip),            intent(in)    :: nx, ny, nz

    call deallocate_fields_3d(fields)

    fields%nx = nx
    fields%ny = ny
    fields%nz = nz

    allocate(fields%u(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%v(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%w(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%p(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%div(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%r_aal(0:nx+1, 0:ny+1, 0:nz+1))

    allocate(fields%C(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%C_s(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%C_tilde(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%T(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_u(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_v(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_w(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%mu(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%mu_xy(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%mu_xz(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%mu_yz(0:nx+1, 0:ny+1, 0:nz+1))

    allocate(fields%fx_sigma(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%fy_sigma(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%fz_sigma(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%curvature(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%solid_mask(0:nx+1, 0:ny+1, 0:nz+1))

    allocate(fields%p_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%T_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%T_nm1(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%u_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%v_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%w_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%u_nm1(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%v_nm1(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%w_nm1(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_u_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_v_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_w_old(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_u_nm1(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_v_nm1(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(fields%rho_w_nm1(0:nx+1, 0:ny+1, 0:nz+1))

    ! Pré-allocation des tampons de halos 3D (incluant arêtes & coins)
    allocate(fields%halos%send_w(0:ny+1, 0:nz+1), fields%halos%recv_w(0:ny+1, 0:nz+1))
    allocate(fields%halos%send_e(0:ny+1, 0:nz+1), fields%halos%recv_e(0:ny+1, 0:nz+1))
    allocate(fields%halos%send_s(0:nx+1, 0:nz+1), fields%halos%recv_s(0:nx+1, 0:nz+1))
    allocate(fields%halos%send_n(0:nx+1, 0:nz+1), fields%halos%recv_n(0:nx+1, 0:nz+1))
    allocate(fields%halos%send_b(0:nx+1, 0:ny+1), fields%halos%recv_b(0:nx+1, 0:ny+1))
    allocate(fields%halos%send_f(0:nx+1, 0:ny+1), fields%halos%recv_f(0:nx+1, 0:ny+1))

    call reset_fields_3d(fields)
  end subroutine allocate_fields_3d

  !=============================================================================
  ! Routine : allocate_optional_fields_3d
  ! Rôle    : Alloue sélectivement les champs optionnels pour optimiser la RAM 3D.
  !=============================================================================
  subroutine allocate_optional_fields_3d(fields, compressible, markers, scalar_phi, &
                                         sediment, turbulence, biofilm, tensorial)
    type(flow_fields_3d_t), intent(inout) :: fields
    logical, intent(in), optional :: compressible, markers, scalar_phi, sediment, turbulence, biofilm, tensorial
    integer(ip) :: nx, ny, nz

    nx = fields%nx; ny = fields%ny; nz = fields%nz

    if (present(compressible)) then
       if (compressible .and. .not. allocated(fields%chi_T)) then
          allocate(fields%chi_T(0:nx+1, 0:ny+1, 0:nz+1),     source=0.0_dp)
          allocate(fields%energy(0:nx+1, 0:ny+1, 0:nz+1),    source=0.0_dp)
          allocate(fields%rho_e(0:nx+1, 0:ny+1, 0:nz+1),     source=0.0_dp)
          allocate(fields%rhou_star(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
          allocate(fields%rhov_star(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
          allocate(fields%rhow_star(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
          allocate(fields%rhoe_star(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
       end if
    end if

    if (present(markers)) then
       if (markers .and. .not. allocated(fields%marker_nx)) then
          allocate(fields%marker_nx(0:nx+1, 0:ny+1, 0:nz+1),         source=0.0_dp)
          allocate(fields%marker_ny(0:nx+1, 0:ny+1, 0:nz+1),         source=0.0_dp)
          allocate(fields%marker_nz(0:nx+1, 0:ny+1, 0:nz+1),         source=0.0_dp)
          allocate(fields%marker_kappa(0:nx+1, 0:ny+1, 0:nz+1),      source=0.0_dp)
          allocate(fields%has_marker_normal(0:nx+1, 0:ny+1, 0:nz+1), source=.false.)
          allocate(fields%has_marker_kappa(0:nx+1, 0:ny+1, 0:nz+1),  source=.false.)
       end if
    end if

    if (present(scalar_phi)) then
       if (scalar_phi .and. .not. allocated(fields%phi)) then
          allocate(fields%phi(0:nx+1, 0:ny+1, 0:nz+1),       source=0.0_dp)
          allocate(fields%phi_exact(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
          allocate(fields%phi_err(0:nx+1, 0:ny+1, 0:nz+1),   source=0.0_dp)
       end if
    end if

    if (present(sediment)) then
       if (sediment .and. .not. allocated(fields%S)) then
          allocate(fields%S(0:nx+1, 0:ny+1, 0:nz+1),                 source=0.0_dp)
          allocate(fields%bed_mass(0:nx+1, 0:nz+1),                  source=0.0_dp)
          allocate(fields%obstacle_bed_mass(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
       end if
    end if

    if (present(turbulence)) then
       if (turbulence .and. .not. allocated(fields%mu_t)) then
          allocate(fields%mu_t(0:nx+1, 0:ny+1, 0:nz+1),    source=0.0_dp)
          allocate(fields%mu_t_xy(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
          allocate(fields%mu_t_xz(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
          allocate(fields%mu_t_yz(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
       end if
    end if

    if (present(biofilm)) then
       if (biofilm .and. .not. allocated(fields%B)) then
          allocate(fields%B(0:nx+1, 0:ny+1, 0:nz+1),     source=0.0_dp)
          allocate(fields%eps_f(0:nx+1, 0:ny+1, 0:nz+1), source=1.0_dp)
          allocate(fields%inv_K(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
       end if
    end if

    if (present(tensorial)) then
       if (tensorial .and. .not. allocated(fields%kappa_v)) then
          allocate(fields%lambda_v(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
          allocate(fields%kappa_v(0:nx+1, 0:ny+1, 0:nz+1),  source=0.0_dp)
          allocate(fields%zeta_xy(0:nx+1, 0:ny+1, 0:nz+1),  source=0.0_dp)
          allocate(fields%zeta_xz(0:nx+1, 0:ny+1, 0:nz+1),  source=0.0_dp)
          allocate(fields%zeta_yz(0:nx+1, 0:ny+1, 0:nz+1),  source=0.0_dp)
          allocate(fields%eta_xy(0:nx+1, 0:ny+1, 0:nz+1),   source=0.0_dp)
          allocate(fields%eta_xz(0:nx+1, 0:ny+1, 0:nz+1),   source=0.0_dp)
          allocate(fields%eta_yz(0:nx+1, 0:ny+1, 0:nz+1),   source=0.0_dp)
       end if
    end if
  end subroutine allocate_optional_fields_3d

  !=============================================================================
  ! Routine : deallocate_fields_3d
  !=============================================================================
  subroutine deallocate_fields_3d(fields)
    type(flow_fields_3d_t), intent(inout) :: fields

    if (allocated(fields%u))                 deallocate(fields%u)
    if (allocated(fields%v))                 deallocate(fields%v)
    if (allocated(fields%w))                 deallocate(fields%w)
    if (allocated(fields%p))                 deallocate(fields%p)
    if (allocated(fields%div))               deallocate(fields%div)
    if (allocated(fields%r_aal))             deallocate(fields%r_aal)
    if (allocated(fields%C))                 deallocate(fields%C)
    if (allocated(fields%C_s))               deallocate(fields%C_s)
    if (allocated(fields%C_tilde))           deallocate(fields%C_tilde)
    if (allocated(fields%T))                 deallocate(fields%T)
    if (allocated(fields%rho))               deallocate(fields%rho)
    if (allocated(fields%rho_u))             deallocate(fields%rho_u)
    if (allocated(fields%rho_v))             deallocate(fields%rho_v)
    if (allocated(fields%rho_w))             deallocate(fields%rho_w)
    if (allocated(fields%mu))                deallocate(fields%mu)
    if (allocated(fields%mu_xy))             deallocate(fields%mu_xy)
    if (allocated(fields%mu_xz))             deallocate(fields%mu_xz)
    if (allocated(fields%mu_yz))             deallocate(fields%mu_yz)
    if (allocated(fields%lambda_v))          deallocate(fields%lambda_v)
    if (allocated(fields%kappa_v))           deallocate(fields%kappa_v)
    if (allocated(fields%zeta_xy))           deallocate(fields%zeta_xy)
    if (allocated(fields%zeta_xz))           deallocate(fields%zeta_xz)
    if (allocated(fields%zeta_yz))           deallocate(fields%zeta_yz)
    if (allocated(fields%eta_xy))            deallocate(fields%eta_xy)
    if (allocated(fields%eta_xz))            deallocate(fields%eta_xz)
    if (allocated(fields%eta_yz))            deallocate(fields%eta_yz)
    if (allocated(fields%fx_sigma))          deallocate(fields%fx_sigma)
    if (allocated(fields%fy_sigma))          deallocate(fields%fy_sigma)
    if (allocated(fields%fz_sigma))          deallocate(fields%fz_sigma)
    if (allocated(fields%curvature))         deallocate(fields%curvature)
    if (allocated(fields%solid_mask))        deallocate(fields%solid_mask)
    if (allocated(fields%p_old))             deallocate(fields%p_old)
    if (allocated(fields%T_old))             deallocate(fields%T_old)
    if (allocated(fields%T_nm1))             deallocate(fields%T_nm1)
    if (allocated(fields%u_old))             deallocate(fields%u_old)
    if (allocated(fields%v_old))             deallocate(fields%v_old)
    if (allocated(fields%w_old))             deallocate(fields%w_old)
    if (allocated(fields%u_nm1))             deallocate(fields%u_nm1)
    if (allocated(fields%v_nm1))             deallocate(fields%v_nm1)
    if (allocated(fields%w_nm1))             deallocate(fields%w_nm1)
    if (allocated(fields%rho_old))           deallocate(fields%rho_old)
    if (allocated(fields%rho_u_old))         deallocate(fields%rho_u_old)
    if (allocated(fields%rho_v_old))         deallocate(fields%rho_v_old)
    if (allocated(fields%rho_w_old))         deallocate(fields%rho_w_old)
    if (allocated(fields%rho_u_nm1))         deallocate(fields%rho_u_nm1)
    if (allocated(fields%rho_v_nm1))         deallocate(fields%rho_v_nm1)
    if (allocated(fields%rho_w_nm1))         deallocate(fields%rho_w_nm1)
    if (allocated(fields%chi_T))             deallocate(fields%chi_T)
    if (allocated(fields%energy))            deallocate(fields%energy)
    if (allocated(fields%rho_e))             deallocate(fields%rho_e)
    if (allocated(fields%rhou_star))         deallocate(fields%rhou_star)
    if (allocated(fields%rhov_star))         deallocate(fields%rhov_star)
    if (allocated(fields%rhow_star))         deallocate(fields%rhow_star)
    if (allocated(fields%rhoe_star))         deallocate(fields%rhoe_star)
    if (allocated(fields%marker_nx))         deallocate(fields%marker_nx)
    if (allocated(fields%marker_ny))         deallocate(fields%marker_ny)
    if (allocated(fields%marker_nz))         deallocate(fields%marker_nz)
    if (allocated(fields%marker_kappa))      deallocate(fields%marker_kappa)
    if (allocated(fields%has_marker_normal)) deallocate(fields%has_marker_normal)
    if (allocated(fields%has_marker_kappa))  deallocate(fields%has_marker_kappa)
    if (allocated(fields%phi))               deallocate(fields%phi)
    if (allocated(fields%phi_exact))         deallocate(fields%phi_exact)
    if (allocated(fields%phi_err))           deallocate(fields%phi_err)
    if (allocated(fields%S))                 deallocate(fields%S)
    if (allocated(fields%bed_mass))          deallocate(fields%bed_mass)
    if (allocated(fields%obstacle_bed_mass)) deallocate(fields%obstacle_bed_mass)
    if (allocated(fields%mu_t))              deallocate(fields%mu_t)
    if (allocated(fields%mu_t_xy))           deallocate(fields%mu_t_xy)
    if (allocated(fields%mu_t_xz))           deallocate(fields%mu_t_xz)
    if (allocated(fields%mu_t_yz))           deallocate(fields%mu_t_yz)
    if (allocated(fields%B))                 deallocate(fields%B)
    if (allocated(fields%eps_f))             deallocate(fields%eps_f)
    if (allocated(fields%inv_K))             deallocate(fields%inv_K)

    if (allocated(fields%halos%send_w)) deallocate(fields%halos%send_w)
    if (allocated(fields%halos%recv_w)) deallocate(fields%halos%recv_w)
    if (allocated(fields%halos%send_e)) deallocate(fields%halos%send_e)
    if (allocated(fields%halos%recv_e)) deallocate(fields%halos%recv_e)
    if (allocated(fields%halos%send_s)) deallocate(fields%halos%send_s)
    if (allocated(fields%halos%recv_s)) deallocate(fields%halos%recv_s)
    if (allocated(fields%halos%send_n)) deallocate(fields%halos%send_n)
    if (allocated(fields%halos%recv_n)) deallocate(fields%halos%recv_n)
    if (allocated(fields%halos%send_b)) deallocate(fields%halos%send_b)
    if (allocated(fields%halos%recv_b)) deallocate(fields%halos%recv_b)
    if (allocated(fields%halos%send_f)) deallocate(fields%halos%send_f)
    if (allocated(fields%halos%recv_f)) deallocate(fields%halos%recv_f)

    fields%has_nm1 = .false.
    fields%nx = 0_ip; fields%ny = 0_ip; fields%nz = 0_ip
  end subroutine deallocate_fields_3d

  !=============================================================================
  ! Routine : reset_fields_3d
  !=============================================================================
  subroutine reset_fields_3d(fields)
    type(flow_fields_3d_t), intent(inout) :: fields

    fields%u          = 0.0_dp
    fields%v          = 0.0_dp
    fields%w          = 0.0_dp
    fields%p          = 0.0_dp
    fields%div        = 0.0_dp
    fields%r_aal      = 500.0_dp
    fields%C          = 1.0_dp
    fields%C_s        = 1.0_dp
    fields%C_tilde    = 1.0_dp
    fields%T          = 300.0_dp
    fields%rho        = 1.0_dp
    fields%rho_u      = 1.0_dp
    fields%rho_v      = 1.0_dp
    fields%rho_w      = 1.0_dp
    fields%mu         = 1.0e-3_dp
    fields%mu_xy      = 1.0e-3_dp
    fields%mu_xz      = 1.0e-3_dp
    fields%mu_yz      = 1.0e-3_dp
    fields%fx_sigma   = 0.0_dp
    fields%fy_sigma   = 0.0_dp
    fields%fz_sigma   = 0.0_dp
    fields%curvature  = 0.0_dp
    fields%solid_mask = 0_ip

    fields%p_old      = 0.0_dp
    fields%T_old      = 300.0_dp
    fields%T_nm1      = 300.0_dp
    fields%u_old      = 0.0_dp
    fields%v_old      = 0.0_dp
    fields%w_old      = 0.0_dp
    fields%u_nm1      = 0.0_dp
    fields%v_nm1      = 0.0_dp
    fields%w_nm1      = 0.0_dp
    fields%rho_old    = 1.0_dp
    fields%rho_u_old  = 1.0_dp
    fields%rho_v_old  = 1.0_dp
    fields%rho_w_old  = 1.0_dp
    fields%rho_u_nm1  = 1.0_dp
    fields%rho_v_nm1  = 1.0_dp
    fields%rho_w_nm1  = 1.0_dp
    fields%has_nm1    = .false.

    fields%halos%send_w = 0.0_dp; fields%halos%recv_w = 0.0_dp
    fields%halos%send_e = 0.0_dp; fields%halos%recv_e = 0.0_dp
    fields%halos%send_s = 0.0_dp; fields%halos%recv_s = 0.0_dp
    fields%halos%send_n = 0.0_dp; fields%halos%recv_n = 0.0_dp
    fields%halos%send_b = 0.0_dp; fields%halos%recv_b = 0.0_dp
    fields%halos%send_f = 0.0_dp; fields%halos%recv_f = 0.0_dp

    fields%mean_nusselt           = 0.0_dp
    fields%biofilm_substrate_rate = 0.0_dp
    fields%biofilm_detached_mass  = 0.0_dp
    fields%biofilm_sloughed_mass  = 0.0_dp
    fields%biofilm_max_sigma_vm   = 0.0_dp
  end subroutine reset_fields_3d

end module module_fields_3d
