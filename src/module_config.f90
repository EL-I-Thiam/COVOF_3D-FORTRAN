!===============================================================================
! Module      : module_config
! Description : Structures de configuration complètes 3D, chargement JSON
!               natif et lois constitutives pures (biofilm, rhéologie 3D,
!               contrainte équivalente de von Mises 3D) pour COVOF-3D.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018
!===============================================================================
module module_config
  use module_precision, only: dp, ip
  use module_constants
  use module_json
  use module_eos, only: eos_parse_type
  implicit none
  private

  public :: bc_t, obstacle_3d_t, scalar_source_3d_t, scalar_transport_config_t
  public :: sediment_config_t, turbulence_config_t, biofilm_config_t
  public :: vsm_config_t, scalar_rotation_config_t, multigrid_config_t, config_t
  public :: load_config_from_json
  public :: kozeny_carman_inv_k, biofilm_les_factor, biofilm_diffusivity_factor
  public :: monod_consumption_coeff, eval_herschel_bulkley_mu, eval_carreau_yasuda_mu
  public :: eval_von_mises_stress_3d

  !-----------------------------------------------------------------------------
  ! Condition aux limites sur une face 3D (W/E/S/N/B/F)
  !-----------------------------------------------------------------------------
  type :: bc_t
     integer(ip)       :: btype        = BC_DIRICHLET
     real(dp)          :: u            = 0.0_dp
     real(dp)          :: v            = 0.0_dp
     real(dp)          :: w            = 0.0_dp
     character(len=32) :: profile      = "UNIFORM"
     real(dp)          :: jet_width    = 0.08_dp
     real(dp)          :: jet_center_1 = 0.5_dp
     real(dp)          :: jet_center_2 = 0.5_dp
     real(dp)          :: jet_radius   = 0.04_dp
     integer(ip)       :: thermal_type = THERMAL_NEUMANN
     real(dp)          :: T            = 0.0_dp
     integer(ip)       :: phi_type     = BC_NEUMANN
     real(dp)          :: phi_val      = 0.0_dp
     character(len=32) :: phi_profile  = "UNIFORM"
     real(dp)          :: phi_center_1 = 0.5_dp
     real(dp)          :: phi_center_2 = 0.5_dp
     real(dp)          :: phi_width    = 0.08_dp
     real(dp)          :: water_height = -1.0_dp
     integer(ip)       :: S_type       = BC_NEUMANN
     real(dp)          :: S_val        = 0.0_dp
     character(len=32) :: S_profile    = "UNIFORM"
     real(dp)          :: S_center_1   = 0.5_dp
     real(dp)          :: S_center_2   = 0.5_dp
     real(dp)          :: S_width      = 0.08_dp
  end type bc_t

  !-----------------------------------------------------------------------------
  ! Obstacle immergé 3D (Darcy-Brinkman)
  !-----------------------------------------------------------------------------
  type :: obstacle_3d_t
     integer(ip) :: obs_type     = OBS_NONE
     real(dp)    :: x0 = 0.0_dp, y0 = 0.0_dp, z0 = 0.0_dp
     real(dp)    :: x1 = 0.0_dp, y1 = 0.0_dp, z1 = 0.0_dp
     real(dp)    :: xc = 0.0_dp, yc = 0.0_dp, zc = 0.0_dp
     real(dp)    :: radius       = 0.0_dp
     real(dp)    :: rx = 0.0_dp, ry = 0.0_dp, rz = 0.0_dp
     real(dp)    :: amplitude    = 0.0_dp
     real(dp)    :: wavelength_x = 0.2_dp
     real(dp)    :: wavelength_z = 0.2_dp
     real(dp)    :: phase_x      = 0.0_dp
     real(dp)    :: phase_z      = 0.0_dp
     real(dp)    :: permeability = PERMEABILITY_SOLID_DEFAULT
  end type obstacle_3d_t

  !-----------------------------------------------------------------------------
  ! Source volumique scalaire 3D
  !-----------------------------------------------------------------------------
  type :: scalar_source_3d_t
     character(len=32) :: stype = "BOX"
     real(dp) :: x0 = 0.0_dp, y0 = 0.0_dp, z0 = 0.0_dp
     real(dp) :: x1 = 0.0_dp, y1 = 0.0_dp, z1 = 0.0_dp
     real(dp) :: xc = 0.0_dp, yc = 0.0_dp, zc = 0.0_dp
     real(dp) :: radius  = 0.05_dp
     real(dp) :: rate    = 0.0_dp
     real(dp) :: t_start = 0.0_dp
     real(dp) :: t_end   = 1.0e30_dp
  end type scalar_source_3d_t

  type :: scalar_transport_config_t
     logical           :: enabled                = .false.
     character(len=32) :: field_name             = "Scalar_Phi"
     character(len=32) :: scheme                 = "VSM_CVI"
     real(dp)          :: diffusivity            = 1.0e-5_dp
     logical           :: phase_confined         = .true.
     real(dp)          :: water_threshold        = 0.5_dp
     logical           :: mask_obstacles         = .true.
     logical           :: drop_outflow_particles = .true.
     logical           :: write_diagnostics      = .true.
     real(dp)          :: ic_value               = 0.0_dp
     character(len=32) :: ic_type                = "ZERO"
     real(dp)          :: ic_x0 = 0.0_dp, ic_y0 = 0.0_dp, ic_z0 = 0.0_dp
     real(dp)          :: ic_x1 = 0.0_dp, ic_y1 = 0.0_dp, ic_z1 = 0.0_dp
     real(dp)          :: ic_xc = 0.0_dp, ic_yc = 0.0_dp, ic_zc = 0.0_dp
     real(dp)          :: ic_radius              = 0.1_dp
     type(scalar_source_3d_t), allocatable :: sources(:)
     real(dp), allocatable                 :: station_x(:)
     logical           :: clear_settling_top     = .false.
     logical           :: combined_sediment_mode = .false.
     logical           :: combined_bed_out       = .false.
  end type scalar_transport_config_t

  type :: sediment_config_t
     logical           :: enabled                = .false.
     character(len=32) :: field_name             = "Scalar_S"
     character(len=32) :: scheme                 = "VSM_CVI"
     character(len=32) :: buoyancy_mode          = "BOUSSINESQ"
     character(len=32) :: settling_model         = "CONSTANT"
     character(len=32) :: settling_splitting     = "STRANG_VERTICAL"
     character(len=32) :: viscosity_model        = "CONSTANT"
     real(dp)          :: rho_s                  = 2650.0_dp
     real(dp)          :: beta_s                 = -1.0_dp
     real(dp)          :: S_ref                  = 0.0_dp
     real(dp)          :: S_max                  = 0.65_dp
     real(dp)          :: rz_exponent            = 4.65_dp
     real(dp)          :: w_s0                   = 0.0_dp
     real(dp)          :: diffusivity            = 1.0e-5_dp
     logical           :: bed_flux_enabled       = .true.
     logical           :: deposit_on_obstacles   = .true.
     real(dp)          :: tau_cd                 = -1.0_dp
     real(dp)          :: tau_ce                 = 0.2_dp
     real(dp)          :: M_e                    = 0.0_dp
     logical           :: erodible_infinite_bed  = .false.
     real(dp)          :: initial_bed_mass       = 0.0_dp
     logical           :: phase_confined         = .true.
     real(dp)          :: water_threshold        = 0.5_dp
     logical           :: mask_obstacles         = .true.
     logical           :: drop_outflow_particles = .true.
     logical           :: write_diagnostics      = .true.
     real(dp)          :: ic_value               = 0.0_dp
     character(len=32) :: ic_type                = "ZERO"
     real(dp)          :: ic_x0 = 0.0_dp, ic_y0 = 0.0_dp, ic_z0 = 0.0_dp
     real(dp)          :: ic_x1 = 0.0_dp, ic_y1 = 0.0_dp, ic_z1 = 0.0_dp
     real(dp)          :: ic_xc = 0.0_dp, ic_yc = 0.0_dp, ic_zc = 0.0_dp
     real(dp)          :: ic_radius              = 0.1_dp
     type(scalar_source_3d_t), allocatable :: sources(:)
     real(dp), allocatable                 :: station_x(:)
  end type sediment_config_t

  type :: turbulence_config_t
     logical           :: enabled                    = .false.
     character(len=32) :: model                      = "WALE"
     real(dp)          :: C_s                        = 0.17_dp
     real(dp)          :: C_w                        = 0.325_dp
     real(dp)          :: C_v                        = 0.07_dp
     real(dp)          :: Pr_t                       = 0.9_dp
     real(dp)          :: Sc_t_phi                   = 0.7_dp
     real(dp)          :: Sc_t_S                     = 0.7_dp
     character(len=32) :: wall_damping               = "NONE"
     logical           :: two_phase_water_only       = .true.
     logical           :: buoyancy_damping           = .false.
     real(dp)          :: u_star                     = 0.0_dp
     real(dp)          :: channel_height             = 0.0_dp
     character(len=32) :: wall_stress_model          = "VISCOUS"
     real(dp)          :: bed_Cd                     = 0.0025_dp
     real(dp)          :: roughness_ks               = 0.0_dp
     logical           :: fix_thermal_boussinesq_sign = .false.
  end type turbulence_config_t

  type :: biofilm_config_t
     logical           :: enabled                       = .false.
     character(len=32) :: perm_model                    = "KOZENY_CARMAN"
     real(dp)          :: K0_bio                        = 1.0e-6_dp
     real(dp)          :: rho_bio                       = 1040.0_dp
     real(dp)          :: eps_min                       = 0.10_dp
     character(len=32) :: les_damping_mode              = "POROSITY_POWER"
     real(dp)          :: les_damping_exp               = 2.0_dp
     real(dp)          :: eps_turb_thresh               = 0.99_dp
     character(len=32) :: diffusivity_model             = "MILLINGTON_QUIRK"
     real(dp)          :: diffusivity_ratio             = 0.25_dp
     logical           :: allow_scalar_inside           = .true.
     logical           :: write_diagnostics             = .true.
     character(len=32) :: ic_type                       = "ZERO"
     real(dp)          :: ic_eps0                       = 0.25_dp
     real(dp)          :: ic_x0 = 0.0_dp, ic_y0 = 0.0_dp, ic_z0 = 0.0_dp
     real(dp)          :: ic_x1 = 1.0_dp, ic_y1 = 0.2_dp, ic_z1 = 1.0_dp
     real(dp)          :: ic_xc = 0.5_dp, ic_yc = 0.0_dp, ic_zc = 0.5_dp
     real(dp)          :: ic_radius                     = 0.1_dp
     real(dp)          :: ic_smooth_delta               = 0.02_dp
     real(dp)          :: ic_layer_thickness            = 0.04_dp
     logical           :: reaction_enabled              = .false.
     logical           :: growth_enabled                = .false.
     character(len=32) :: kinetics_model                = "MONOD"
     real(dp)          :: mu_max                        = 1.5e-4_dp
     real(dp)          :: yield_Y                       = 0.45_dp
     real(dp)          :: Ks                            = 0.05_dp
     real(dp)          :: kd                            = 1.0e-5_dp
     real(dp)          :: tau_in                        = 0.0_dp
     real(dp)          :: k_det                         = 0.0_dp
     real(dp)          :: tau_ce_bio                    = 0.5_dp
     real(dp)          :: k_att                         = 0.0_dp
     logical           :: couple_detachment_to_sediment = .false.
     real(dp)          :: time_accel                    = 1.0_dp
     integer(ip)       :: update_interval               = 1_ip
     integer(ip)       :: fct_max_passes                = 256_ip
     character(len=32) :: rheology_model                = "NONE"
     real(dp)          :: eps_hb_K                      = 1.0_dp
     real(dp)          :: eps_hb_n                      = 1.0_dp
     real(dp)          :: eps_hb_tau_y                  = 0.0_dp
     real(dp)          :: eps_hb_m_reg                  = 200.0_dp
     real(dp)          :: eps_hb_gamma_min              = 1.0e-6_dp
     real(dp)          :: eps_hb_mu_max                 = 50.0_dp
     real(dp)          :: eps_cy_mu0                    = 10.0_dp
     real(dp)          :: eps_cy_mu_inf                 = 1.0e-3_dp
     real(dp)          :: eps_cy_lambda                 = 1.0_dp
     real(dp)          :: eps_cy_n                      = 0.5_dp
     real(dp)          :: eps_cy_a                      = 2.0_dp
     real(dp)          :: sigma_vm_crit                 = 0.0_dp
     real(dp)          :: k_slough                      = 0.0_dp
  end type biofilm_config_t

  type :: vsm_config_t
     logical           :: enabled             = .false.
     integer(ip)       :: ppdpc               = 2_ip
     character(len=32) :: advection_scheme    = "CVI_RK2"
     character(len=32) :: time_splitting      = "SOS"
     character(len=32) :: diffusion_time      = "CRANK_NICOLSON"
     character(len=32) :: reseeding_mode      = "SUBOCTANT_2X2X2"
     integer(ip)       :: max_per_octant      = 4_ip
     logical           :: write_particles_vtk = .false.
  end type vsm_config_t

  type :: scalar_rotation_config_t
     real(dp)          :: omega         = 0.5_dp * PI
     real(dp)          :: rot_center_x  = 0.5_dp
     real(dp)          :: rot_center_y  = 0.5_dp
     real(dp)          :: rot_center_z  = 0.5_dp
     real(dp)          :: peak_center_x = 0.5_dp
     real(dp)          :: peak_center_y = 0.75_dp
     real(dp)          :: peak_center_z = 0.5_dp
     real(dp)          :: peak_radius   = 0.1_dp
     real(dp)          :: diffusivity   = 1.0e-6_dp
     real(dp)          :: dom_radius    = 0.5_dp
     character(len=32) :: scheme        = "VSM_CVI"
  end type scalar_rotation_config_t

  !-----------------------------------------------------------------------------
  ! Paramètres du Multigrille Géométrique 3D (GMG V-cycle)
  !-----------------------------------------------------------------------------
  type :: multigrid_config_t
     logical     :: enabled        = .false.
     integer(ip) :: max_levels     = 6_ip
     integer(ip) :: nu_pre         = 2_ip
     integer(ip) :: nu_post        = 2_ip
     integer(ip) :: coarse_sweeps  = 16_ip
     real(dp)    :: omega_smooth   = 1.0_dp
  end type multigrid_config_t

  !-----------------------------------------------------------------------------
  ! Configuration globale COVOF-3D
  !-----------------------------------------------------------------------------
  type :: config_t
     character(len=128) :: case_name = "covof3d_case"
     character(len=64)  :: test_case = "CAS_3D_LAPLACIAN"
     character(len=32)  :: mode      = "NAVIER_STOKES"

     ! Maillage 3D
     integer(ip) :: nx = 32_ip, ny = 32_ip, nz = 32_ip
     real(dp)    :: lx = 1.0_dp, ly = 1.0_dp, lz = 1.0_dp
     integer(ip) :: px = 0_ip, py = 0_ip, pz = 0_ip

     ! Modèles physiques
     logical     :: enable_two_phase         = .false.
     logical     :: enable_surface_tension   = .false.
     logical     :: enable_convection        = .true.
     integer(ip) :: convective_scheme        = CONV_UPWIND
     integer(ip) :: convective_linearization = CONV_LIN_PICARD
     logical     :: enable_svof_smoothing    = .false.
     real(dp)    :: svof_filter_width        = 1.0_dp
     integer(ip) :: viscosity_model          = VISC_CONSTANT
     real(dp)    :: visc_mu0 = 1.0e-3_dp, visc_a = 2.0_dp, visc_e = 0.01_dp
     real(dp)    :: hb_K = 1.0e-3_dp, hb_n = 1.0_dp, hb_tau_y = 0.0_dp
     real(dp)    :: hb_m_reg = 200.0_dp, hb_gamma_min = 1.0e-6_dp, hb_mu_max = 100.0_dp
     real(dp)    :: cy_mu0 = 1.0_dp, cy_mu_inf = 1.0e-3_dp, cy_lambda = 1.0_dp, cy_n = 0.5_dp, cy_a = 2.0_dp
     real(dp)    :: sigma = 0.0_dp
     real(dp)    :: gx = 0.0_dp, gy = 0.0_dp, gz = 0.0_dp
     real(dp)    :: rho1 = 1.0_dp, mu1 = 1.0e-3_dp
     real(dp)    :: rho2 = 1.0_dp, mu2 = 1.0e-3_dp

     ! Décomposition tensorielle du tenseur visqueux (Vincent JCP 2014 / Caltagirone & Vincent 2001)
     ! Option par défaut : VISCOUS_NEWTONIAN (forme newtonienne classique mu*(grad u + grad u^T))
     integer(ip) :: viscous_model    = VISCOUS_NEWTONIAN
     integer(ip) :: tensorial_nvl    = NVL_HARMONIC
     real(dp)    :: kappa_ratio      = 2.0_dp
     real(dp)    :: zeta_ratio       = 2.0_dp
     real(dp)    :: eta_ratio        = 1.0_dp
     real(dp)    :: lambda_ratio     = 0.0_dp
     logical     :: has_lambda_ratio = .false.

     ! Compressible / All-Mach
     logical           :: compressible               = .false.
     character(len=32) :: flow_regime                = "INCOMPRESSIBLE"
     logical           :: enable_ssp_rk3_momentum    = .false.
     logical           :: enable_diffusion_smoothing = .false.
     integer(ip)       :: diffusion_smoothing_steps  = 3_ip

     ! EOS Fluide 1
     integer(ip) :: eos1_type = EOS_INCOMPRESSIBLE
     real(dp)    :: chi_T1 = 0.0_dp, gamma1 = 1.4_dp, r_gas1 = 287.05_dp, cv1 = 717.5_dp
     real(dp)    :: p_inf1 = 0.0_dp, b_nasg1 = 0.0_dp, q_nasg1 = 0.0_dp

     ! EOS Fluide 2
     integer(ip) :: eos2_type = EOS_INCOMPRESSIBLE
     real(dp)    :: chi_T2 = 0.0_dp, gamma2 = 1.4_dp, r_gas2 = 287.05_dp, cv2 = 717.5_dp
     real(dp)    :: p_inf2 = 0.0_dp, b_nasg2 = 0.0_dp, q_nasg2 = 0.0_dp

     ! VOF & Interface 3D
     character(len=32) :: reconstruction_method = "PLIC"
     character(len=32) :: advection_method      = "WEYMOUTH_YUE"
     character(len=32) :: tvd_limiter           = "SUPERBEE"
     real(dp)          :: cfl_vof               = 0.3_dp

     ! Marqueurs lagrangiens CVI 3D
     logical           :: use_markers             = .false.
     integer(ip)       :: markers_per_cell        = 6_ip
     character(len=32) :: marker_advection_scheme = "CVI_RK2"
     logical           :: marker_curvature        = .false.
     logical           :: marker_normals_plic     = .false.
     integer(ip)       :: marker_max_per_cell     = 16_ip
     logical           :: write_markers_vtk       = .false.

     ! Thermique
     logical  :: enable_energy = .false.
     real(dp) :: Ra = 1.0e4_dp, Pr = 0.71_dp, T_ref = 0.0_dp, beta = 3.41e-3_dp
     real(dp) :: Cp = 1.0_dp, k_thermal = 0.014_dp

     ! Temps
     integer(ip) :: time_scheme = TIME_SCHEME_EULER
     real(dp)    :: dt = 0.01_dp, t_final = 1.0_dp
     logical     :: adaptive_dt = .false.
     real(dp)    :: cfl_max     = 0.5_dp

     ! Conditions aux limites (6 faces 3D)
     type(bc_t) :: bc_left, bc_right, bc_bottom, bc_top, bc_back, bc_front

     ! Obstacles immergés 3D
     logical                       :: obs_enabled = .false.
     type(obstacle_3d_t), allocatable :: obstacles(:)

     ! Conditions initiales 3D
     integer(ip) :: ic_type = IC_UNIFORM
     real(dp)    :: ic_u = 0.0_dp, ic_v = 0.0_dp, ic_w = 0.0_dp
     real(dp)    :: ic_center_x = 0.5_dp, ic_center_y = 0.5_dp, ic_center_z = 0.5_dp
     real(dp)    :: ic_radius   = 0.25_dp
     real(dp)    :: ic_axis_a   = 0.0_dp, ic_axis_b = 0.0_dp, ic_axis_c = 0.0_dp
     real(dp)    :: ic_box_x0 = 0.0_dp, ic_box_y0 = 0.0_dp, ic_box_z0 = 0.0_dp
     real(dp)    :: ic_box_x1 = 0.5_dp, ic_box_y1 = 0.5_dp, ic_box_z1 = 0.5_dp
     real(dp)    :: ic_pert_amp  = 0.0_dp, ic_pert_k = 1.0_dp
     real(dp)    :: ic_thickness = 0.0003_dp
     real(dp)    :: ic_jet_width = 0.08_dp
     real(dp)    :: ic_p0        = 0.0_dp

     ! Solveurs & Préconditionneurs 3D
     integer(ip) :: solver_type   = SOLVER_AUGMENTED_LAGRANGIAN
     integer(ip) :: linear_solver = LINEAR_BICGSTAB2
     integer(ip) :: precond_type  = PRECOND_JACOBI
     real(dp)    :: tol           = 1.0e-6_dp
     integer(ip) :: max_iter      = 300_ip
     real(dp)    :: r_al          = 100.0_dp
     logical     :: adaptative_al = .false.
     integer(ip) :: aal_mode      = AAL_PHYSICAL
     logical     :: aal_projection_corrector = .false.
     real(dp)    :: k_aal         = 100.0_dp
     real(dp)    :: uzawa_tol     = 1.0e-12_dp
     real(dp)    :: l0_ref = 0.0_dp, t0_ref = 0.0_dp, u0_ref = 0.0_dp, p0_ref = 0.0_dp
     integer(ip) :: uzawa_iter    = 1_ip
     logical     :: use_precond   = .true.
     real(dp)    :: steady_state_tol = 0.0_dp
     real(dp)    :: source_term   = 1.0_dp

     ! Sorties & Checkpoint/Restart MPI-IO
     character(len=512) :: output_dir          = "output"
     integer(ip)        :: vtk_interval        = 50_ip
     integer(ip)        :: log_interval        = 10_ip
     logical            :: write_csv           = .true.
     logical            :: vtk_binary          = .true.
     integer(ip)        :: checkpoint_interval = 0_ip
     character(len=512) :: restart_file        = ""

     ! Sous-configurations avancées
     type(multigrid_config_t)        :: multigrid
     type(vsm_config_t)              :: vsm
     type(scalar_rotation_config_t)  :: scalar_rotation
     type(scalar_transport_config_t) :: scalar_transport
     type(sediment_config_t)         :: sediment
     type(turbulence_config_t)       :: turbulence
     type(biofilm_config_t)          :: biofilm
  end type config_t

contains

  !-----------------------------------------------------------------------------
  ! Lecture d'une condition aux limites 3D depuis un préfixe JSON
  !-----------------------------------------------------------------------------
  subroutine parse_bc_3d(buf, prefix, bc, default_btype)
    character(len=*), intent(in)  :: buf, prefix
    type(bc_t),       intent(out) :: bc
    character(len=*), intent(in), optional :: default_btype

    real(dp) :: def_r
    character(len=32) :: btype_str, ttype_str, stype_str, def_str

    def_str = "DIRICHLET"
    if (present(default_btype)) def_str = trim(default_btype)

    call json_get_string(buf, trim(prefix) // ".type", btype_str, trim(def_str))
    select case (trim(btype_str))
    case ("DIRICHLET")
       bc%btype = BC_DIRICHLET
    case ("NEUMANN")
       bc%btype = BC_NEUMANN
    case ("PERIODIC")
       bc%btype = BC_PERIODIC
    case ("FREE_SLIP", "SYMMETRY")
       bc%btype = BC_FREESLIP
    case default
       bc%btype = BC_DIRICHLET
    end select

    call json_get_real(buf, trim(prefix) // ".u", bc%u, 0.0_dp)
    def_r = bc%u; call json_get_real(buf, trim(prefix) // ".u_mean", bc%u, def_r)
    def_r = bc%u; call json_get_real(buf, trim(prefix) // ".u_val",  bc%u, def_r)
    call json_get_real(buf, trim(prefix) // ".v", bc%v, 0.0_dp)
    def_r = bc%v; call json_get_real(buf, trim(prefix) // ".v_val",  bc%v, def_r)
    call json_get_real(buf, trim(prefix) // ".w", bc%w, 0.0_dp)
    def_r = bc%w; call json_get_real(buf, trim(prefix) // ".w_val",  bc%w, def_r)

    call json_get_string(buf, trim(prefix) // ".profile", bc%profile, "UNIFORM")
    call json_get_real(buf, trim(prefix) // ".jet_width", bc%jet_width, 0.08_dp)
    call json_get_real(buf, trim(prefix) // ".jet_radius", bc%jet_radius, 0.5_dp * bc%jet_width)
    call json_get_real(buf, trim(prefix) // ".jet_center", bc%jet_center_1, 0.5_dp)
    def_r = bc%jet_center_1; call json_get_real(buf, trim(prefix) // ".jet_center_1", bc%jet_center_1, def_r)
    call json_get_real(buf, trim(prefix) // ".jet_center_2", bc%jet_center_2, 0.5_dp)

    call json_get_string(buf, trim(prefix) // ".T_type", ttype_str, "NEUMANN")
    select case (trim(ttype_str))
    case ("DIRICHLET")
       bc%thermal_type = THERMAL_DIRICHLET
    case ("PERIODIC")
       bc%thermal_type = THERMAL_PERIODIC
    case default
       bc%thermal_type = THERMAL_NEUMANN
    end select
    call json_get_real(buf, trim(prefix) // ".T", bc%T, 0.0_dp)
    def_r = bc%T; call json_get_real(buf, trim(prefix) // ".T_val", bc%T, def_r)

    call json_get_string(buf, trim(prefix) // ".phi_type", stype_str, "NEUMANN")
    bc%phi_type = parse_scalar_bc_code(stype_str)
    call json_get_real(buf, trim(prefix) // ".phi", bc%phi_val, 0.0_dp)
    call json_get_string(buf, trim(prefix) // ".phi_profile", bc%phi_profile, "UNIFORM")
    call json_get_real(buf, trim(prefix) // ".phi_center", bc%phi_center_1, 0.5_dp)
    call json_get_real(buf, trim(prefix) // ".phi_center_2", bc%phi_center_2, 0.5_dp)
    call json_get_real(buf, trim(prefix) // ".phi_width", bc%phi_width, 0.08_dp)
    call json_get_real(buf, trim(prefix) // ".water_height", bc%water_height, -1.0_dp)

    call json_get_string(buf, trim(prefix) // ".S_type", stype_str, "NEUMANN")
    bc%S_type = parse_scalar_bc_code(stype_str)
    call json_get_real(buf, trim(prefix) // ".S", bc%S_val, 0.0_dp)
    call json_get_string(buf, trim(prefix) // ".S_profile", bc%S_profile, "UNIFORM")
    call json_get_real(buf, trim(prefix) // ".S_center", bc%S_center_1, 0.5_dp)
    call json_get_real(buf, trim(prefix) // ".S_center_2", bc%S_center_2, 0.5_dp)
    call json_get_real(buf, trim(prefix) // ".S_width", bc%S_width, 0.08_dp)
  end subroutine parse_bc_3d

  pure function parse_scalar_bc_code(str) result(code)
    character(len=*), intent(in) :: str
    integer(ip) :: code

    select case (trim(adjustl(str)))
    case ("DIRICHLET")
       code = BC_DIRICHLET
    case ("PERIODIC")
       code = BC_PERIODIC
    case default
       code = BC_NEUMANN
    end select
  end function parse_scalar_bc_code

  !-----------------------------------------------------------------------------
  ! Parse un tableau de sources scalaires 3D JSON
  !-----------------------------------------------------------------------------
  subroutine parse_scalar_sources_3d(buf, path, sources)
    character(len=*),                      intent(in)  :: buf, path
    type(scalar_source_3d_t), allocatable, intent(out) :: sources(:)

    character(len=:), allocatable :: arr_str
    character(len=:), allocatable :: objs(:)
    logical     :: found
    integer(ip) :: n_objs, k

    call json_find_array_slice(buf, path, arr_str, found)
    if (.not. found) then
       allocate(sources(0))
       return
    end if
    call json_extract_objects(arr_str, objs, n_objs)
    allocate(sources(n_objs))
    do k = 1_ip, n_objs
       call json_get_string(objs(k), "type",    sources(k)%stype,   "BOX")
       call json_get_real(objs(k),   "x0",      sources(k)%x0,      0.0_dp)
       call json_get_real(objs(k),   "y0",      sources(k)%y0,      0.0_dp)
       call json_get_real(objs(k),   "z0",      sources(k)%z0,      0.0_dp)
       call json_get_real(objs(k),   "x1",      sources(k)%x1,      0.0_dp)
       call json_get_real(objs(k),   "y1",      sources(k)%y1,      0.0_dp)
       call json_get_real(objs(k),   "z1",      sources(k)%z1,      0.0_dp)
       call json_get_real(objs(k),   "xc",      sources(k)%xc,      0.0_dp)
       call json_get_real(objs(k),   "yc",      sources(k)%yc,      0.0_dp)
       call json_get_real(objs(k),   "zc",      sources(k)%zc,      0.0_dp)
       call json_get_real(objs(k),   "radius",  sources(k)%radius,  0.05_dp)
       call json_get_real(objs(k),   "rate",    sources(k)%rate,    0.0_dp)
       call json_get_real(objs(k),   "t_start", sources(k)%t_start, 0.0_dp)
       call json_get_real(objs(k),   "t_end",   sources(k)%t_end,   1.0e30_dp)
    end do
  end subroutine parse_scalar_sources_3d

  !-----------------------------------------------------------------------------
  ! Chargement complet d'une configuration COVOF-3D depuis un fichier JSON
  !-----------------------------------------------------------------------------
  subroutine load_config_from_json(filename, cfg, ierr)
    character(len=*), intent(in)            :: filename
    type(config_t),   intent(out)           :: cfg
    integer(ip),      intent(out), optional :: ierr

    character(len=:), allocatable :: buf, arr_str
    character(len=:), allocatable :: objs(:)
    character(len=64)  :: tmp_str, eos1_str, eos2_str
    character(len=512) :: def_str
    integer(ip) :: io_err, n_objs, k, n_vals
    real(dp)    :: def_r
    logical     :: found

    call json_read_file(filename, buf, io_err)
    if (present(ierr)) ierr = io_err
    if (io_err /= 0_ip) return

    ! Général
    call json_get_string(buf, "case_name", cfg%case_name, "covof3d_case")
    call json_get_string(buf, "test_case", cfg%test_case, "CAS_3D_LAPLACIAN")
    call json_get_string(buf, "mode",      cfg%mode,      "NAVIER_STOKES")

    ! Maillage 3D
    call json_get_int(buf,  "mesh.nx", cfg%nx, 32_ip)
    call json_get_int(buf,  "mesh.ny", cfg%ny, 32_ip)
    call json_get_int(buf,  "mesh.nz", cfg%nz, 32_ip)
    call json_get_real(buf, "mesh.lx", cfg%lx, 1.0_dp)
    call json_get_real(buf, "mesh.ly", cfg%ly, 1.0_dp)
    call json_get_real(buf, "mesh.lz", cfg%lz, 1.0_dp)
    call json_get_int(buf,  "mesh.px", cfg%px, 0_ip)
    call json_get_int(buf,  "mesh.py", cfg%py, 0_ip)
    call json_get_int(buf,  "mesh.pz", cfg%pz, 0_ip)

    ! Physique
    call json_get_bool(buf,   "physics.enable_two_phase",         cfg%enable_two_phase,         .false.)
    call json_get_bool(buf,   "physics.enable_surface_tension",   cfg%enable_surface_tension,   .false.)
    call json_get_bool(buf,   "physics.enable_convection",        cfg%enable_convection,        .true.)
    call json_get_bool(buf,   "physics.enable_svof_smoothing",    cfg%enable_svof_smoothing,    .false.)
    call json_get_real(buf,   "physics.svof_filter_width",        cfg%svof_filter_width,        1.0_dp)
    call json_get_bool(buf,   "physics.enable_diffusion_smoothing", cfg%enable_diffusion_smoothing, .false.)
    call json_get_int(buf,    "physics.diffusion_smoothing_steps",  cfg%diffusion_smoothing_steps,  3_ip)
    call json_get_bool(buf,   "physics.compressible",             cfg%compressible,             .false.)
    call json_get_string(buf, "physics.flow_regime",              cfg%flow_regime,              "INCOMPRESSIBLE")
    call json_get_bool(buf,   "physics.enable_ssp_rk3_momentum",  cfg%enable_ssp_rk3_momentum,  .false.)

    call json_get_string(buf, "physics.convective_scheme", tmp_str, "UPWIND")
    select case (trim(tmp_str))
    case ("CENTERED")
       cfg%convective_scheme = CONV_CENTERED
    case ("TVD_SUPERBEE", "SUPERBEE")
       cfg%convective_scheme = CONV_TVD_SUPERBEE
    case default
       cfg%convective_scheme = CONV_UPWIND
    end select

    call json_get_string(buf, "physics.convective_linearization", tmp_str, "PICARD")
    select case (trim(tmp_str))
    case ("ADAMS_BASHFORTH", "AB2")
       cfg%convective_linearization = CONV_LIN_ADAMS_BASHFORTH
    case ("NEWTON")
       cfg%convective_linearization = CONV_LIN_NEWTON
    case default
       cfg%convective_linearization = CONV_LIN_PICARD
    end select

    call json_get_string(buf, "physics.viscosity_model", tmp_str, "CONSTANT")
    select case (trim(tmp_str))
    case ("EXPONENTIAL")
       cfg%viscosity_model = VISC_EXPONENTIAL
    case ("HERSCHEL_BULKLEY")
       cfg%viscosity_model = VISC_HERSCHEL_BULKLEY
    case ("CARREAU_YASUDA")
       cfg%viscosity_model = VISC_CARREAU_YASUDA
    case default
       cfg%viscosity_model = VISC_CONSTANT
    end select

    call json_get_real(buf, "physics.visc_mu0",     cfg%visc_mu0,     1.0e-3_dp)
    call json_get_real(buf, "physics.visc_a",       cfg%visc_a,       2.0_dp)
    call json_get_real(buf, "physics.visc_e",       cfg%visc_e,       0.01_dp)
    call json_get_real(buf, "physics.hb_K",         cfg%hb_K,         1.0e-3_dp)
    call json_get_real(buf, "physics.hb_n",         cfg%hb_n,         1.0_dp)
    call json_get_real(buf, "physics.hb_tau_y",     cfg%hb_tau_y,     0.0_dp)
    call json_get_real(buf, "physics.hb_m_reg",     cfg%hb_m_reg,     200.0_dp)
    call json_get_real(buf, "physics.hb_gamma_min", cfg%hb_gamma_min, 1.0e-6_dp)
    call json_get_real(buf, "physics.hb_mu_max",    cfg%hb_mu_max,    100.0_dp)
    call json_get_real(buf, "physics.cy_mu0",       cfg%cy_mu0,       1.0_dp)
    call json_get_real(buf, "physics.cy_mu_inf",    cfg%cy_mu_inf,    1.0e-3_dp)
    call json_get_real(buf, "physics.cy_lambda",    cfg%cy_lambda,    1.0_dp)
    call json_get_real(buf, "physics.cy_n",         cfg%cy_n,         0.5_dp)
    call json_get_real(buf, "physics.cy_a",         cfg%cy_a,         2.0_dp)

    call json_get_real(buf, "physics.sigma", cfg%sigma, 0.0_dp)
    call json_get_real(buf, "physics.gx",    cfg%gx,    0.0_dp)
    call json_get_real(buf, "physics.gy",    cfg%gy,    0.0_dp)
    call json_get_real(buf, "physics.gz",    cfg%gz,    0.0_dp)

    ! Option décomposition tensorielle (défaut = NEWTONIAN)
    call json_get_string(buf, "physics.viscous_model", tmp_str, "NEWTONIAN")
    select case (trim(tmp_str))
    case ("TENSORIAL", "SVP", "ITPM", "SPLIT_VISCOUS", "CALTAGIRONE_VINCENT")
       cfg%viscous_model = VISCOUS_TENSORIAL
    case default
       cfg%viscous_model = VISCOUS_NEWTONIAN
    end select
    call json_get_string(buf, "physics.tensorial_nvl", tmp_str, "NVL3")
    select case (trim(tmp_str))
    case ("NVL1", "DISCONTINUOUS", "HEAVISIDE")
       cfg%tensorial_nvl = NVL_DISCONTINUOUS
    case ("NVL2", "ARITHMETIC")
       cfg%tensorial_nvl = NVL_ARITHMETIC
    case ("NVL4", "MIXED", "BENKENIDA_MAGNAUDET")
       cfg%tensorial_nvl = NVL_MIXED
    case default
       cfg%tensorial_nvl = NVL_HARMONIC
    end select
    call json_get_real(buf, "physics.kappa_ratio", cfg%kappa_ratio, 2.0_dp)
    call json_get_real(buf, "physics.zeta_ratio",  cfg%zeta_ratio,  2.0_dp)
    call json_get_real(buf, "physics.eta_ratio",   cfg%eta_ratio,   1.0_dp)
    call json_get_real(buf, "physics.lambda_ratio", cfg%lambda_ratio, -9999.0_dp)
    if (cfg%lambda_ratio > -9000.0_dp) then
       cfg%has_lambda_ratio = .true.
    else
       cfg%has_lambda_ratio = .false.
       cfg%lambda_ratio     = 0.0_dp
    end if

    ! Fluides 1 & 2 + EOS
    call json_get_real(buf,   "physics.fluid1.rho",    cfg%rho1,    1.0_dp)
    call json_get_real(buf,   "physics.fluid1.mu",     cfg%mu1,     1.0e-3_dp)
    call json_get_string(buf, "physics.fluid1.eos",    eos1_str,    "INCOMPRESSIBLE")
    cfg%eos1_type = eos_parse_type(eos1_str)
    call json_get_real(buf,   "physics.fluid1.chi_T",  cfg%chi_T1,  0.0_dp)
    call json_get_real(buf,   "physics.fluid1.gamma",  cfg%gamma1,  1.4_dp)
    call json_get_real(buf,   "physics.fluid1.r_gas",  cfg%r_gas1,  287.05_dp)
    call json_get_real(buf,   "physics.fluid1.cv",     cfg%cv1,     717.5_dp)
    call json_get_real(buf,   "physics.fluid1.p_inf",  cfg%p_inf1,  0.0_dp)
    call json_get_real(buf,   "physics.fluid1.b_nasg", cfg%b_nasg1, 0.0_dp)
    call json_get_real(buf,   "physics.fluid1.q_nasg", cfg%q_nasg1, 0.0_dp)

    call json_get_real(buf,   "physics.fluid2.rho",    cfg%rho2,    1.0_dp)
    call json_get_real(buf,   "physics.fluid2.mu",     cfg%mu2,     1.0e-3_dp)
    call json_get_string(buf, "physics.fluid2.eos",    eos2_str,    "INCOMPRESSIBLE")
    cfg%eos2_type = eos_parse_type(eos2_str)
    call json_get_real(buf,   "physics.fluid2.chi_T",  cfg%chi_T2,  0.0_dp)
    call json_get_real(buf,   "physics.fluid2.gamma",  cfg%gamma2,  1.4_dp)
    call json_get_real(buf,   "physics.fluid2.r_gas",  cfg%r_gas2,  287.05_dp)
    call json_get_real(buf,   "physics.fluid2.cv",     cfg%cv2,     717.5_dp)
    call json_get_real(buf,   "physics.fluid2.p_inf",  cfg%p_inf2,  0.0_dp)
    call json_get_real(buf,   "physics.fluid2.b_nasg", cfg%b_nasg2, 0.0_dp)
    call json_get_real(buf,   "physics.fluid2.q_nasg", cfg%q_nasg2, 0.0_dp)

    ! Thermique
    call json_get_bool(buf, "physics.enable_energy", cfg%enable_energy, .false.)
    call json_get_real(buf, "physics.Ra",            cfg%Ra,            1.0e4_dp)
    call json_get_real(buf, "physics.Pr",            cfg%Pr,            0.71_dp)
    call json_get_real(buf, "physics.T_ref",         cfg%T_ref,         0.0_dp)
    call json_get_real(buf, "physics.beta",          cfg%beta,          3.41e-3_dp)
    call json_get_real(buf, "physics.Cp",            cfg%Cp,            1.0_dp)
    call json_get_real(buf, "physics.k_thermal",     cfg%k_thermal,     0.014_dp)

    ! VOF & Marqueurs CVI 3D
    call json_get_string(buf, "vof.reconstruction_method",   cfg%reconstruction_method,   "PLIC")
    call json_get_string(buf, "vof.advection_method",        cfg%advection_method,        "WEYMOUTH_YUE")
    call json_get_string(buf, "vof.tvd_limiter",             cfg%tvd_limiter,             "SUPERBEE")
    call json_get_real(buf,   "vof.cfl_vof",                 cfg%cfl_vof,                 0.3_dp)
    call json_get_bool(buf,   "vof.use_markers",             cfg%use_markers,             .false.)
    call json_get_int(buf,    "vof.markers_per_cell",        cfg%markers_per_cell,        6_ip)
    call json_get_string(buf, "vof.marker_advection_scheme", cfg%marker_advection_scheme, "CVI_RK2")
    call json_get_bool(buf,   "vof.marker_curvature",        cfg%marker_curvature,        .false.)
    call json_get_bool(buf,   "vof.marker_normals_plic",     cfg%marker_normals_plic,     .false.)
    call json_get_int(buf,    "vof.marker_max_per_cell",     cfg%marker_max_per_cell,     16_ip)
    call json_get_bool(buf,   "vof.write_markers_vtk",       cfg%write_markers_vtk,       .false.)

    ! Intégration temporelle
    call json_get_real(buf,   "time.dt",          cfg%dt,          0.01_dp)
    call json_get_real(buf,   "time.t_final",     cfg%t_final,     1.0_dp)
    call json_get_bool(buf,   "time.adaptive_dt", cfg%adaptive_dt, .false.)
    call json_get_real(buf,   "time.cfl_max",     cfg%cfl_max,     0.5_dp)
    call json_get_string(buf, "time.time_scheme", tmp_str,         "EULER")
    if (trim(tmp_str) == "GEAR" .or. trim(tmp_str) == "BDF2") then
       cfg%time_scheme = TIME_SCHEME_GEAR
    else
       cfg%time_scheme = TIME_SCHEME_EULER
    end if

    ! Conditions aux limites (6 faces)
    call parse_bc_3d(buf, "boundary_conditions.left",   cfg%bc_left,   "DIRICHLET")
    call parse_bc_3d(buf, "boundary_conditions.right",  cfg%bc_right,  "DIRICHLET")
    call parse_bc_3d(buf, "boundary_conditions.bottom", cfg%bc_bottom, "DIRICHLET")
    call parse_bc_3d(buf, "boundary_conditions.top",    cfg%bc_top,    "DIRICHLET")
    call parse_bc_3d(buf, "boundary_conditions.back",   cfg%bc_back,   "FREE_SLIP")
    call parse_bc_3d(buf, "boundary_conditions.front",  cfg%bc_front,  "FREE_SLIP")

    ! Obstacles immergés 3D
    call json_find_array_slice(buf, "obstacles", arr_str, found)
    if (found) then
       call json_extract_objects(arr_str, objs, n_objs)
       allocate(cfg%obstacles(n_objs))
       cfg%obs_enabled = (n_objs > 0_ip)
       do k = 1_ip, n_objs
          call json_get_string(objs(k), "type", tmp_str, "NONE")
          select case (trim(tmp_str))
          case ("BOX")
             cfg%obstacles(k)%obs_type = OBS_BOX
          case ("SPHERE")
             cfg%obstacles(k)%obs_type = OBS_SPHERE
          case ("CYLINDER", "CYLINDER_Z")
             cfg%obstacles(k)%obs_type = OBS_CYLINDER_Z
          case ("CYLINDER_Y")
             cfg%obstacles(k)%obs_type = OBS_CYLINDER_Y
          case ("CYLINDER_X")
             cfg%obstacles(k)%obs_type = OBS_CYLINDER_X
          case ("SINUS", "ROUGH_BED_SINUS", "ROUGH_BED_SINUS_3D")
             cfg%obstacles(k)%obs_type = OBS_SINUS_3D
          case ("ELLIPSOID")
             cfg%obstacles(k)%obs_type = OBS_ELLIPSOID
          case default
             cfg%obstacles(k)%obs_type = OBS_NONE
          end select
          call json_get_real(objs(k), "x0",           cfg%obstacles(k)%x0,           0.0_dp)
          call json_get_real(objs(k), "y0",           cfg%obstacles(k)%y0,           0.0_dp)
          call json_get_real(objs(k), "z0",           cfg%obstacles(k)%z0,           0.0_dp)
          call json_get_real(objs(k), "x1",           cfg%obstacles(k)%x1,           cfg%lx)
          call json_get_real(objs(k), "y1",           cfg%obstacles(k)%y1,           cfg%ly)
          call json_get_real(objs(k), "z1",           cfg%obstacles(k)%z1,           cfg%lz)
          call json_get_real(objs(k), "xc",           cfg%obstacles(k)%xc,           0.5_dp * cfg%lx)
          call json_get_real(objs(k), "yc",           cfg%obstacles(k)%yc,           0.5_dp * cfg%ly)
          call json_get_real(objs(k), "zc",           cfg%obstacles(k)%zc,           0.5_dp * cfg%lz)
          call json_get_real(objs(k), "radius",       cfg%obstacles(k)%radius,       0.0_dp)
          call json_get_real(objs(k), "rx",           cfg%obstacles(k)%rx,           cfg%obstacles(k)%radius)
          call json_get_real(objs(k), "ry",           cfg%obstacles(k)%ry,           cfg%obstacles(k)%radius)
          call json_get_real(objs(k), "rz",           cfg%obstacles(k)%rz,           cfg%obstacles(k)%radius)
          call json_get_real(objs(k), "amplitude",    cfg%obstacles(k)%amplitude,    0.0_dp)
          call json_get_real(objs(k), "wavelength",   cfg%obstacles(k)%wavelength_x, 0.2_dp)
          def_r = cfg%obstacles(k)%wavelength_x
          call json_get_real(objs(k), "wavelength_x", cfg%obstacles(k)%wavelength_x, def_r)
          def_r = cfg%obstacles(k)%wavelength_x
          call json_get_real(objs(k), "wavelength_z", cfg%obstacles(k)%wavelength_z, def_r)
          call json_get_real(objs(k), "phase",        cfg%obstacles(k)%phase_x,      0.0_dp)
          def_r = cfg%obstacles(k)%phase_x
          call json_get_real(objs(k), "phase_x",      cfg%obstacles(k)%phase_x,      def_r)
          call json_get_real(objs(k), "phase_z",      cfg%obstacles(k)%phase_z,      0.0_dp)
          call json_get_real(objs(k), "permeability", cfg%obstacles(k)%permeability, PERMEABILITY_SOLID_DEFAULT)
       end do
    else
       allocate(cfg%obstacles(0))
       cfg%obs_enabled = .false.
    end if

    ! Condition initiale 3D
    call json_get_string(buf, "initial_condition.type", tmp_str, "UNIFORM")
    select case (trim(tmp_str))
    case ("POISEUILLE")
       cfg%ic_type = IC_POISEUILLE
    case ("VORTEX_SHEAR")
       cfg%ic_type = IC_VORTEX_SHEAR
    case ("RAYLEIGH_TAYLOR")
       cfg%ic_type = IC_RAYLEIGH_TAYLOR
    case ("DROPLET")
       cfg%ic_type = IC_DROPLET
    case ("BUBBLE")
       cfg%ic_type = IC_BUBBLE
    case ("DAM_BREAK")
       cfg%ic_type = IC_DAM_BREAK
    case ("LAPLACIAN_TEST")
       cfg%ic_type = IC_LAPLACIAN_TEST
    case ("LIQUID_SHEET")
       cfg%ic_type = IC_LIQUID_SHEET
    case ("VISCOUS_JET")
       cfg%ic_type = IC_VISCOUS_JET
    case ("CYLINDER")
       cfg%ic_type = IC_CYLINDER
    case ("ZALESAK_SPHERE")
       cfg%ic_type = IC_ZALESAK_SPHERE
    case ("LEVEQUE_VORTEX")
       cfg%ic_type = IC_LEVEQUE_VORTEX
    case ("SOD_SHOCK", "SOD")
       cfg%ic_type = IC_SOD_SHOCK
    case ("CAVITY_COMPRESSION", "CAVITY_COMP")
       cfg%ic_type = IC_CAVITY_COMP
    case ("ACOUSTIC_PULSE", "ACOUSTIC")
       cfg%ic_type = IC_ACOUSTIC_PULSE
    case default
       cfg%ic_type = IC_UNIFORM
    end select

    call json_get_real(buf, "initial_condition.u0",        cfg%ic_u,         0.0_dp)
    call json_get_real(buf, "initial_condition.v0",        cfg%ic_v,         0.0_dp)
    call json_get_real(buf, "initial_condition.w0",        cfg%ic_w,         0.0_dp)
    call json_get_real(buf, "initial_condition.xc",        cfg%ic_center_x,  0.5_dp * cfg%lx)
    call json_get_real(buf, "initial_condition.yc",        cfg%ic_center_y,  0.5_dp * cfg%ly)
    call json_get_real(buf, "initial_condition.zc",        cfg%ic_center_z,  0.5_dp * cfg%lz)
    call json_get_real(buf, "initial_condition.r0",        cfg%ic_radius,    0.25_dp)
    def_r = cfg%ic_radius
    call json_get_real(buf, "initial_condition.radius",    cfg%ic_radius,    def_r)
    call json_get_real(buf, "initial_condition.axis_a",    cfg%ic_axis_a,    0.0_dp)
    call json_get_real(buf, "initial_condition.axis_b",    cfg%ic_axis_b,    0.0_dp)
    call json_get_real(buf, "initial_condition.axis_c",    cfg%ic_axis_c,    0.0_dp)
    call json_get_real(buf, "initial_condition.box_x0",    cfg%ic_box_x0,    0.0_dp)
    call json_get_real(buf, "initial_condition.box_y0",    cfg%ic_box_y0,    0.0_dp)
    call json_get_real(buf, "initial_condition.box_z0",    cfg%ic_box_z0,    0.0_dp)
    call json_get_real(buf, "initial_condition.box_x1",    cfg%ic_box_x1,    0.5_dp * cfg%lx)
    call json_get_real(buf, "initial_condition.box_y1",    cfg%ic_box_y1,    0.5_dp * cfg%ly)
    call json_get_real(buf, "initial_condition.box_z1",    cfg%ic_box_z1,    0.5_dp * cfg%lz)
    call json_get_real(buf, "initial_condition.pert_amp",  cfg%ic_pert_amp,  0.0_dp)
    call json_get_real(buf, "initial_condition.pert_k",    cfg%ic_pert_k,    1.0_dp)
    call json_get_real(buf, "initial_condition.thickness", cfg%ic_thickness, 0.0003_dp)
    call json_get_real(buf, "initial_condition.jet_width", cfg%ic_jet_width, 0.08_dp)
    call json_get_real(buf, "initial_condition.p_init",    cfg%ic_p0,        0.0_dp)

    ! Solveurs & Préconditionneurs 3D
    call json_get_string(buf, "solver.type", tmp_str, "AUGMENTED_LAGRANGIAN")
    select case (trim(tmp_str))
    case ("MONOLITHIC", "FC", "FULLY_COUPLED")
       cfg%solver_type = SOLVER_MONOLITHIC
    case ("STANDARD_PROJECTION", "SP")
       cfg%solver_type = SOLVER_STANDARD_PROJECTION
    case ("AAL", "ADAPTATIVE_AUGMENTED_LAGRANGIAN")
       cfg%solver_type = SOLVER_AAL
    case ("CAAL", "C-AAL")
       cfg%solver_type = SOLVER_CAAL
    case default
       cfg%solver_type = SOLVER_AUGMENTED_LAGRANGIAN
    end select

    call json_get_string(buf, "solver.linear_solver", tmp_str, "BICGSTAB2")
    select case (trim(tmp_str))
    case ("BICGSTAB")
       cfg%linear_solver = LINEAR_BICGSTAB
    case ("CG", "PCG")
       cfg%linear_solver = LINEAR_CG
    case ("GMRES")
       cfg%linear_solver = LINEAR_GMRES
    case ("DIRECT", "DIRECT_LU")
       cfg%linear_solver = LINEAR_DIRECT
    case ("MINRES")
       cfg%linear_solver = LINEAR_MINRES
    case default
       cfg%linear_solver = LINEAR_BICGSTAB2
    end select

    call json_get_string(buf, "solver.precond_type", tmp_str, "JACOBI")
    select case (trim(tmp_str))
    case ("NONE")
       cfg%precond_type = PRECOND_NONE
    case ("SSOR")
       cfg%precond_type = PRECOND_SSOR
    case ("RB_SSOR", "RB_GS")
       cfg%precond_type = PRECOND_RB_SSOR
    case ("ILU0")
       cfg%precond_type = PRECOND_ILU0
    case ("BLOCK_TRIANGULAR", "BT_SBP")
       cfg%precond_type = PRECOND_BLOCK_TRIANGULAR
    case ("BT_SBP_GMG", "GMG")
       cfg%precond_type = PRECOND_BT_SBP_GMG
    case ("BT_PCD_GMG", "BT_PCD", "PCD")
       cfg%precond_type = PRECOND_BT_PCD_GMG
    case ("CUSTOM")
       cfg%precond_type = PRECOND_CUSTOM
    case default
       cfg%precond_type = PRECOND_JACOBI
    end select

    call json_get_real(buf, "solver.tol",              cfg%tol,              1.0e-6_dp)
    call json_get_int(buf,  "solver.max_iter",         cfg%max_iter,         300_ip)
    call json_get_real(buf, "solver.r_al",             cfg%r_al,             100.0_dp)
    call json_get_bool(buf, "solver.adaptative_al",    cfg%adaptative_al,    &
                       (cfg%solver_type == SOLVER_AAL .or. cfg%solver_type == SOLVER_CAAL))
    call json_get_string(buf, "solver.aal_mode", tmp_str, "PHYSICAL")
    select case (trim(tmp_str))
    case ("ALGEBRAIC", "3AL", "VINCENT_JCP")
       cfg%aal_mode = AAL_ALGEBRAIC
    case default
       cfg%aal_mode = AAL_PHYSICAL
    end select
    call json_get_bool(buf, "solver.aal_projection_corrector", cfg%aal_projection_corrector, .false.)
    call json_get_real(buf, "solver.k_aal",            cfg%k_aal,            100.0_dp)
    call json_get_real(buf, "solver.l0_ref",           cfg%l0_ref,           0.0_dp)
    call json_get_real(buf, "solver.t0_ref",           cfg%t0_ref,           0.0_dp)
    call json_get_real(buf, "solver.u0_ref",           cfg%u0_ref,           0.0_dp)
    call json_get_real(buf, "solver.p0_ref",           cfg%p0_ref,           0.0_dp)
    call json_get_real(buf, "solver.uzawa_tol",        cfg%uzawa_tol,        1.0e-12_dp)
    call json_get_int(buf,  "solver.uzawa_iter",       cfg%uzawa_iter,       1_ip)
    call json_get_bool(buf, "solver.use_precond",      cfg%use_precond,      .true.)
    call json_get_real(buf, "solver.steady_state_tol", cfg%steady_state_tol, 0.0_dp)
    call json_get_real(buf, "solver.source_term",      cfg%source_term,      1.0_dp)

    ! Multigrille GMG 3D
    call json_get_bool(buf, "solver.multigrid.enabled", cfg%multigrid%enabled, &
                       (cfg%precond_type == PRECOND_BT_SBP_GMG .or. cfg%precond_type == PRECOND_BT_PCD_GMG))
    call json_get_int(buf,  "solver.multigrid.max_levels",    cfg%multigrid%max_levels,    6_ip)
    call json_get_int(buf,  "solver.multigrid.nu_pre",        cfg%multigrid%nu_pre,        2_ip)
    call json_get_int(buf,  "solver.multigrid.nu_post",       cfg%multigrid%nu_post,       2_ip)
    call json_get_int(buf,  "solver.multigrid.coarse_sweeps", cfg%multigrid%coarse_sweeps, 16_ip)
    call json_get_real(buf, "solver.multigrid.omega_smooth",  cfg%multigrid%omega_smooth,  1.0_dp)

    ! Sorties (compatibilité COVOF-2D : output.directory ou output.output_dir)
    call json_get_string(buf, "output.directory",         cfg%output_dir,   "output")
    def_str = trim(cfg%output_dir)
    call json_get_string(buf, "output.output_dir",        cfg%output_dir,   trim(def_str))
    def_str = trim(cfg%case_name)
    call json_get_string(buf, "output.case_name",         cfg%case_name,    trim(def_str))
    call json_get_int(buf,    "output.vtk_interval",      cfg%vtk_interval, 50_ip)
    call json_get_int(buf,    "output.log_interval",      cfg%log_interval, 10_ip)
    call json_get_bool(buf,   "output.write_csv_history",    cfg%write_csv,           .true.)
    call json_get_bool(buf,   "output.vtk_binary",           cfg%vtk_binary,          .true.)
    call json_get_int(buf,    "output.checkpoint_interval",  cfg%checkpoint_interval, 0_ip)
    call json_get_string(buf, "output.restart_file",         cfg%restart_file,        "")

    ! VSM-CVI 3D & Rotation Scalaire 3D
    call json_get_bool(buf,   "vsm.enabled",             cfg%vsm%enabled,             .false.)
    call json_get_int(buf,    "vsm.ppdpc",               cfg%vsm%ppdpc,               2_ip)
    call json_get_string(buf, "vsm.advection_scheme",    cfg%vsm%advection_scheme,    "CVI_RK2")
    call json_get_string(buf, "vsm.time_splitting",      cfg%vsm%time_splitting,      "SOS")
    call json_get_string(buf, "vsm.diffusion_time",      cfg%vsm%diffusion_time,      "CRANK_NICOLSON")
    call json_get_string(buf, "vsm.reseeding_mode",      cfg%vsm%reseeding_mode,      "SUBOCTANT_2X2X2")
    call json_get_int(buf,    "vsm.max_per_octant",      cfg%vsm%max_per_octant,      4_ip)
    call json_get_bool(buf,   "vsm.write_particles_vtk", cfg%vsm%write_particles_vtk, .false.)

    call json_get_real(buf,   "scalar_rotation.omega",         cfg%scalar_rotation%omega,         0.5_dp * PI)
    call json_get_real(buf,   "scalar_rotation.rot_center_x",  cfg%scalar_rotation%rot_center_x,  0.5_dp * cfg%lx)
    call json_get_real(buf,   "scalar_rotation.rot_center_y",  cfg%scalar_rotation%rot_center_y,  0.5_dp * cfg%ly)
    call json_get_real(buf,   "scalar_rotation.rot_center_z",  cfg%scalar_rotation%rot_center_z,  0.5_dp * cfg%lz)
    call json_get_real(buf,   "scalar_rotation.peak_center_x", cfg%scalar_rotation%peak_center_x, 0.5_dp * cfg%lx)
    call json_get_real(buf,   "scalar_rotation.peak_center_y", cfg%scalar_rotation%peak_center_y, 0.75_dp * cfg%ly)
    call json_get_real(buf,   "scalar_rotation.peak_center_z", cfg%scalar_rotation%peak_center_z, 0.5_dp * cfg%lz)
    call json_get_real(buf,   "scalar_rotation.peak_radius",   cfg%scalar_rotation%peak_radius,   0.1_dp)
    call json_get_real(buf,   "scalar_rotation.diffusivity",   cfg%scalar_rotation%diffusivity,   1.0e-6_dp)
    call json_get_real(buf,   "scalar_rotation.dom_radius",    cfg%scalar_rotation%dom_radius,    0.5_dp * cfg%lx)
    call json_get_string(buf, "scalar_rotation.scheme",        cfg%scalar_rotation%scheme,        "VSM_CVI")

    ! Transport scalaire 3D
    call json_get_bool(buf,   "scalar_transport.enabled",        cfg%scalar_transport%enabled,        .false.)
    call json_get_string(buf, "scalar_transport.field_name",     cfg%scalar_transport%field_name,     "Scalar_Phi")
    call json_get_string(buf, "scalar_transport.scheme",         cfg%scalar_transport%scheme,         "VSM_CVI")
    call json_get_real(buf,   "scalar_transport.diffusivity",    cfg%scalar_transport%diffusivity,    1.0e-5_dp)
    call json_get_bool(buf,   "scalar_transport.phase_confined", cfg%scalar_transport%phase_confined, .true.)
    call json_get_real(buf,   "scalar_transport.water_threshold",cfg%scalar_transport%water_threshold,0.5_dp)
    call json_get_bool(buf,   "scalar_transport.mask_obstacles", cfg%scalar_transport%mask_obstacles, .true.)
    call json_get_string(buf, "scalar_transport.ic_type",        cfg%scalar_transport%ic_type,        "ZERO")
    call json_get_real(buf,   "scalar_transport.ic_value",       cfg%scalar_transport%ic_value,       0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_x0",          cfg%scalar_transport%ic_x0,          0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_y0",          cfg%scalar_transport%ic_y0,          0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_z0",          cfg%scalar_transport%ic_z0,          0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_x1",          cfg%scalar_transport%ic_x1,          0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_y1",          cfg%scalar_transport%ic_y1,          0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_z1",          cfg%scalar_transport%ic_z1,          0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_xc",          cfg%scalar_transport%ic_xc,          0.5_dp * cfg%lx)
    call json_get_real(buf,   "scalar_transport.ic_yc",          cfg%scalar_transport%ic_yc,          0.5_dp * cfg%ly)
    call json_get_real(buf,   "scalar_transport.ic_zc",          cfg%scalar_transport%ic_zc,          0.5_dp * cfg%lz)
    call json_get_real(buf,   "scalar_transport.ic_radius",      cfg%scalar_transport%ic_radius,      0.1_dp)
    call parse_scalar_sources_3d(buf, "scalar_transport.sources", cfg%scalar_transport%sources)
    call json_find_array_slice(buf, "scalar_transport.station_x", arr_str, found)
    if (found) then
       call json_extract_real_array(arr_str, cfg%scalar_transport%station_x, n_vals)
    else
       allocate(cfg%scalar_transport%station_x(0))
    end if

    ! Sédiments 3D
    call json_get_bool(buf,   "sediment.enabled",         cfg%sediment%enabled,         .false.)
    call json_get_string(buf, "sediment.field_name",      cfg%sediment%field_name,      "Scalar_S")
    call json_get_string(buf, "sediment.scheme",          cfg%sediment%scheme,          "VSM_CVI")
    call json_get_string(buf, "sediment.buoyancy_mode",   cfg%sediment%buoyancy_mode,   "BOUSSINESQ")
    call json_get_string(buf, "sediment.settling_model",  cfg%sediment%settling_model,  "CONSTANT")
    call json_get_string(buf, "sediment.viscosity_model", cfg%sediment%viscosity_model, "CONSTANT")
    call json_get_real(buf,   "sediment.rho_s",           cfg%sediment%rho_s,           2650.0_dp)
    call json_get_real(buf,   "sediment.S_max",           cfg%sediment%S_max,           0.65_dp)
    call json_get_real(buf,   "sediment.rz_exponent",     cfg%sediment%rz_exponent,     4.65_dp)
    call json_get_real(buf,   "sediment.w_s0",            cfg%sediment%w_s0,            0.0_dp)
    call json_get_real(buf,   "sediment.diffusivity",     cfg%sediment%diffusivity,     1.0e-5_dp)
    call json_get_bool(buf,   "sediment.bed_flux_enabled",cfg%sediment%bed_flux_enabled,.true.)
    call json_get_real(buf,   "sediment.tau_cd",          cfg%sediment%tau_cd,          -1.0_dp)
    call json_get_real(buf,   "sediment.tau_ce",          cfg%sediment%tau_ce,          0.2_dp)
    call json_get_real(buf,   "sediment.M_e",             cfg%sediment%M_e,             0.0_dp)
    call json_get_bool(buf,   "sediment.erodible_infinite_bed", cfg%sediment%erodible_infinite_bed, .false.)
    call json_get_real(buf,   "sediment.initial_bed_mass",cfg%sediment%initial_bed_mass,0.0_dp)
    call json_get_bool(buf,   "sediment.phase_confined",  cfg%sediment%phase_confined,  .true.)
    call json_get_bool(buf,   "sediment.mask_obstacles",  cfg%sediment%mask_obstacles,  .true.)
    call json_get_string(buf, "sediment.ic_type",         cfg%sediment%ic_type,         "ZERO")
    call json_get_real(buf,   "sediment.ic_value",        cfg%sediment%ic_value,        0.0_dp)
    call json_get_real(buf,   "sediment.ic_x0",           cfg%sediment%ic_x0,           0.0_dp)
    call json_get_real(buf,   "sediment.ic_y0",           cfg%sediment%ic_y0,           0.0_dp)
    call json_get_real(buf,   "sediment.ic_z0",           cfg%sediment%ic_z0,           0.0_dp)
    call json_get_real(buf,   "sediment.ic_x1",           cfg%sediment%ic_x1,           0.0_dp)
    call json_get_real(buf,   "sediment.ic_y1",           cfg%sediment%ic_y1,           0.0_dp)
    call json_get_real(buf,   "sediment.ic_z1",           cfg%sediment%ic_z1,           0.0_dp)
    call json_get_real(buf,   "sediment.ic_xc",           cfg%sediment%ic_xc,           0.5_dp * cfg%lx)
    call json_get_real(buf,   "sediment.ic_yc",           cfg%sediment%ic_yc,           0.5_dp * cfg%ly)
    call json_get_real(buf,   "sediment.ic_zc",           cfg%sediment%ic_zc,           0.5_dp * cfg%lz)
    call json_get_real(buf,   "sediment.ic_radius",       cfg%sediment%ic_radius,       0.1_dp)
    call parse_scalar_sources_3d(buf, "sediment.sources", cfg%sediment%sources)
    call json_find_array_slice(buf, "sediment.station_x", arr_str, found)
    if (found) then
       call json_extract_real_array(arr_str, cfg%sediment%station_x, n_vals)
    else
       allocate(cfg%sediment%station_x(0))
    end if

    ! Turbulence LES 3D
    call json_get_bool(buf,   "turbulence.enabled",             cfg%turbulence%enabled,             .false.)
    call json_get_string(buf, "turbulence.model",               cfg%turbulence%model,               "WALE")
    call json_get_real(buf,   "turbulence.C_s",                 cfg%turbulence%C_s,                 0.17_dp)
    call json_get_real(buf,   "turbulence.C_w",                 cfg%turbulence%C_w,                 0.325_dp)
    call json_get_real(buf,   "turbulence.C_v",                 cfg%turbulence%C_v,                 0.07_dp)
    call json_get_real(buf,   "turbulence.Pr_t",                cfg%turbulence%Pr_t,                0.9_dp)
    call json_get_real(buf,   "turbulence.Sc_t_phi",            cfg%turbulence%Sc_t_phi,            0.7_dp)
    call json_get_real(buf,   "turbulence.Sc_t_S",              cfg%turbulence%Sc_t_S,              0.7_dp)
    call json_get_string(buf, "turbulence.wall_damping",        cfg%turbulence%wall_damping,        "NONE")
    call json_get_bool(buf,   "turbulence.two_phase_water_only",cfg%turbulence%two_phase_water_only,.true.)
    call json_get_bool(buf,   "turbulence.buoyancy_damping",    cfg%turbulence%buoyancy_damping,    .false.)
    call json_get_real(buf,   "turbulence.u_star",              cfg%turbulence%u_star,              0.0_dp)
    call json_get_string(buf, "turbulence.wall_stress_model",   cfg%turbulence%wall_stress_model,   "VISCOUS")
    call json_get_real(buf,   "turbulence.bed_Cd",              cfg%turbulence%bed_Cd,              0.0025_dp)
    call json_get_real(buf,   "turbulence.roughness_ks",        cfg%turbulence%roughness_ks,        0.0_dp)

    ! Biofilm 3D (Paliers B0-B4)
    call json_get_bool(buf,   "biofilm.enabled",          cfg%biofilm%enabled,          .false.)
    call json_get_string(buf, "biofilm.perm_model",       cfg%biofilm%perm_model,       "KOZENY_CARMAN")
    call json_get_real(buf,   "biofilm.K0_bio",           cfg%biofilm%K0_bio,           1.0e-6_dp)
    call json_get_real(buf,   "biofilm.rho_bio",          cfg%biofilm%rho_bio,          1040.0_dp)
    call json_get_real(buf,   "biofilm.eps_min",          cfg%biofilm%eps_min,          0.10_dp)
    call json_get_string(buf, "biofilm.les_damping_mode", cfg%biofilm%les_damping_mode, "POROSITY_POWER")
    call json_get_real(buf,   "biofilm.les_damping_exp",  cfg%biofilm%les_damping_exp,  2.0_dp)
    call json_get_string(buf, "biofilm.diffusivity_model",cfg%biofilm%diffusivity_model,"MILLINGTON_QUIRK")
    call json_get_real(buf,   "biofilm.diffusivity_ratio",cfg%biofilm%diffusivity_ratio,0.25_dp)
    call json_get_string(buf, "biofilm.ic_type",          cfg%biofilm%ic_type,          "ZERO")
    call json_get_real(buf,   "biofilm.ic_eps0",          cfg%biofilm%ic_eps0,          0.25_dp)
    call json_get_real(buf,   "biofilm.ic_x0",            cfg%biofilm%ic_x0,            0.0_dp)
    call json_get_real(buf,   "biofilm.ic_y0",            cfg%biofilm%ic_y0,            0.0_dp)
    call json_get_real(buf,   "biofilm.ic_z0",            cfg%biofilm%ic_z0,            0.0_dp)
    call json_get_real(buf,   "biofilm.ic_x1",            cfg%biofilm%ic_x1,            cfg%lx)
    call json_get_real(buf,   "biofilm.ic_y1",            cfg%biofilm%ic_y1,            0.2_dp * cfg%ly)
    call json_get_real(buf,   "biofilm.ic_z1",            cfg%biofilm%ic_z1,            cfg%lz)
    call json_get_real(buf,   "biofilm.ic_xc",            cfg%biofilm%ic_xc,            0.5_dp * cfg%lx)
    call json_get_real(buf,   "biofilm.ic_yc",            cfg%biofilm%ic_yc,            0.0_dp)
    call json_get_real(buf,   "biofilm.ic_zc",            cfg%biofilm%ic_zc,            0.5_dp * cfg%lz)
    call json_get_real(buf,   "biofilm.ic_radius",        cfg%biofilm%ic_radius,        0.1_dp)
    call json_get_real(buf,   "biofilm.ic_smooth_delta",  cfg%biofilm%ic_smooth_delta,  0.02_dp)
    call json_get_real(buf,   "biofilm.ic_layer_thickness",cfg%biofilm%ic_layer_thickness, 0.04_dp)
    call json_get_bool(buf,   "biofilm.reaction_enabled", cfg%biofilm%reaction_enabled, .false.)
    call json_get_bool(buf,   "biofilm.growth_enabled",   cfg%biofilm%growth_enabled,   .false.)
    call json_get_string(buf, "biofilm.kinetics_model",   cfg%biofilm%kinetics_model,   "MONOD")
    call json_get_real(buf,   "biofilm.mu_max",           cfg%biofilm%mu_max,           1.5e-4_dp)
    call json_get_real(buf,   "biofilm.yield_Y",          cfg%biofilm%yield_Y,          0.45_dp)
    call json_get_real(buf,   "biofilm.Ks",               cfg%biofilm%Ks,               0.05_dp)
    call json_get_real(buf,   "biofilm.kd",               cfg%biofilm%kd,               1.0e-5_dp)
    call json_get_real(buf,   "biofilm.k_det",            cfg%biofilm%k_det,            0.0_dp)
    call json_get_real(buf,   "biofilm.tau_ce_bio",       cfg%biofilm%tau_ce_bio,       0.5_dp)
    call json_get_bool(buf,   "biofilm.couple_detachment_to_sediment", cfg%biofilm%couple_detachment_to_sediment, .false.)
    call json_get_real(buf,   "biofilm.time_accel",       cfg%biofilm%time_accel,       1.0_dp)
    call json_get_int(buf,    "biofilm.fct_max_passes",   cfg%biofilm%fct_max_passes,   256_ip)
    call json_get_string(buf, "biofilm.rheology_model",   cfg%biofilm%rheology_model,   "NONE")
    call json_get_real(buf,   "biofilm.eps_hb_K",         cfg%biofilm%eps_hb_K,         1.0_dp)
    call json_get_real(buf,   "biofilm.eps_hb_n",         cfg%biofilm%eps_hb_n,         1.0_dp)
    call json_get_real(buf,   "biofilm.eps_hb_tau_y",     cfg%biofilm%eps_hb_tau_y,     0.0_dp)
    call json_get_real(buf,   "biofilm.eps_hb_m_reg",     cfg%biofilm%eps_hb_m_reg,     200.0_dp)
    call json_get_real(buf,   "biofilm.eps_hb_gamma_min", cfg%biofilm%eps_hb_gamma_min, 1.0e-6_dp)
    call json_get_real(buf,   "biofilm.eps_hb_mu_max",    cfg%biofilm%eps_hb_mu_max,    50.0_dp)
    call json_get_real(buf,   "biofilm.eps_cy_mu0",       cfg%biofilm%eps_cy_mu0,       10.0_dp)
    call json_get_real(buf,   "biofilm.eps_cy_mu_inf",    cfg%biofilm%eps_cy_mu_inf,    1.0e-3_dp)
    call json_get_real(buf,   "biofilm.eps_cy_lambda",    cfg%biofilm%eps_cy_lambda,    1.0_dp)
    call json_get_real(buf,   "biofilm.eps_cy_n",         cfg%biofilm%eps_cy_n,         0.5_dp)
    call json_get_real(buf,   "biofilm.eps_cy_a",         cfg%biofilm%eps_cy_a,         2.0_dp)
    call json_get_real(buf,   "biofilm.sigma_vm_crit",    cfg%biofilm%sigma_vm_crit,    0.0_dp)
    call json_get_real(buf,   "biofilm.k_slough",         cfg%biofilm%k_slough,         0.0_dp)
  end subroutine load_config_from_json

  !=============================================================================
  ! Fonctions pures de fermeture biofilm et rhéologie 3D
  !=============================================================================
  pure real(dp) function kozeny_carman_inv_k(b_val, eps_f, cfg)
    real(dp),               intent(in) :: b_val, eps_f
    type(biofilm_config_t), intent(in) :: cfg
    real(dp) :: k0, e_eff, phi_b

    if ((.not. cfg%enabled) .or. b_val <= 1.0e-15_dp) then
       kozeny_carman_inv_k = 0.0_dp
       return
    end if
    k0 = max(1.0e-30_dp, cfg%K0_bio)
    if (trim(cfg%perm_model) == "CONSTANT_POROUS") then
       kozeny_carman_inv_k = 1.0_dp / k0
       return
    end if
    e_eff = max(min(max(eps_f, cfg%eps_min), 1.0_dp), max(1.0e-6_dp, cfg%eps_min))
    phi_b = max(0.0_dp, 1.0_dp - e_eff)
    kozeny_carman_inv_k = (phi_b * phi_b) / (k0 * e_eff * e_eff * e_eff)
  end function kozeny_carman_inv_k

  pure real(dp) function biofilm_les_factor(eps_f, cfg)
    real(dp),               intent(in) :: eps_f
    type(biofilm_config_t), intent(in) :: cfg
    real(dp) :: den, s

    if ((.not. cfg%enabled) .or. eps_f >= 1.0_dp - 1.0e-12_dp) then
       biofilm_les_factor = 1.0_dp
       return
    end if
    if (trim(cfg%les_damping_mode) == "NONE") then
       biofilm_les_factor = 1.0_dp
       return
    end if
    if (trim(cfg%les_damping_mode) == "HARD_THRESHOLD") then
       biofilm_les_factor = merge(0.0_dp, 1.0_dp, eps_f < cfg%eps_turb_thresh)
       return
    end if
    den = max(1.0e-12_dp, 1.0_dp - cfg%eps_min)
    s   = min(1.0_dp, max(0.0_dp, (eps_f - cfg%eps_min) / den))
    biofilm_les_factor = s ** max(0.0_dp, cfg%les_damping_exp)
  end function biofilm_les_factor

  pure real(dp) function biofilm_diffusivity_factor(b_val, eps_f, cfg)
    real(dp),               intent(in) :: b_val, eps_f
    type(biofilm_config_t), intent(in) :: cfg
    real(dp) :: e_eff

    if ((.not. cfg%enabled) .or. b_val <= 1.0e-15_dp) then
       biofilm_diffusivity_factor = 1.0_dp
       return
    end if
    if (trim(cfg%diffusivity_model) == "CONSTANT_RATIO") then
       biofilm_diffusivity_factor = min(1.0_dp, max(0.0_dp, cfg%diffusivity_ratio))
       return
    end if
    e_eff = min(1.0_dp, max(cfg%eps_min, eps_f))
    biofilm_diffusivity_factor = e_eff ** (4.0_dp / 3.0_dp)
  end function biofilm_diffusivity_factor

  pure real(dp) function monod_consumption_coeff(phi_val, b_val, cfg)
    real(dp),               intent(in) :: phi_val, b_val
    type(biofilm_config_t), intent(in) :: cfg
    real(dp) :: mu_b, denom

    if ((.not. cfg%enabled) .or. (.not. cfg%reaction_enabled) .or. b_val <= 1.0e-15_dp) then
       monod_consumption_coeff = 0.0_dp
       return
    end if
    mu_b = max(0.0_dp, cfg%mu_max) * b_val / max(1.0e-12_dp, cfg%yield_Y)
    if (trim(cfg%kinetics_model) == "FIRST_ORDER") then
       monod_consumption_coeff = mu_b / max(1.0e-12_dp, cfg%Ks)
       return
    end if
    denom = cfg%Ks + max(0.0_dp, phi_val)
    monod_consumption_coeff = merge(mu_b / denom, 0.0_dp, denom > 1.0e-30_dp)
  end function monod_consumption_coeff

  pure elemental real(dp) function eval_herschel_bulkley_mu(gamma_dot, k_cons, n_idx, tau_y, &
                                                            m_reg, gamma_min, mu_max)
    real(dp), intent(in) :: gamma_dot, k_cons, n_idx, tau_y, m_reg, gamma_min, mu_max
    real(dp) :: gd, gd_eff, visc_pl, visc_yield, m, mg, reg_factor, cap

    gd      = max(0.0_dp, gamma_dot)
    gd_eff  = max(gd, max(1.0e-12_dp, gamma_min))
    visc_pl = max(0.0_dp, k_cons) * (gd_eff ** (n_idx - 1.0_dp))
    visc_yield = 0.0_dp
    if (tau_y > 0.0_dp) then
       m  = max(0.0_dp, m_reg)
       mg = m * gd
       if (mg < 1.0e-6_dp) then
          reg_factor = m * (1.0_dp - 0.5_dp * mg)
       else
          reg_factor = (1.0_dp - exp(-mg)) / gd
       end if
       visc_yield = tau_y * reg_factor
    end if
    cap = merge(mu_max, 1.0e12_dp, mu_max > 0.0_dp)
    eval_herschel_bulkley_mu = min(cap, visc_pl + visc_yield)
  end function eval_herschel_bulkley_mu

  pure elemental real(dp) function eval_carreau_yasuda_mu(gamma_dot, mu0, mu_inf, lambda, n_idx, a_exp)
    real(dp), intent(in) :: gamma_dot, mu0, mu_inf, lambda, n_idx, a_exp
    real(dp) :: gd, a, lg, base

    gd   = max(0.0_dp, gamma_dot)
    a    = max(1.0e-6_dp, a_exp)
    lg   = max(0.0_dp, lambda) * gd
    base = 1.0_dp + (lg ** a)
    eval_carreau_yasuda_mu = mu_inf + (mu0 - mu_inf) * (base ** ((n_idx - 1.0_dp) / a))
  end function eval_carreau_yasuda_mu

  !-----------------------------------------------------------------------------
  ! Contrainte équivalente de von Mises 3D complète :
  ! sigma_vM = sqrt(3/2 * dev(tau) : dev(tau))
  !-----------------------------------------------------------------------------
  pure elemental real(dp) function eval_von_mises_stress_3d(mu_eff, g11, g22, g33, &
                                                            g12, g21, g13, g31, g23, g32)
    real(dp), intent(in) :: mu_eff, g11, g22, g33, g12, g21, g13, g31, g23, g32
    real(dp) :: mu, tau11, tau22, tau33, tau12, tau13, tau23
    real(dp) :: tr_third, d11, d22, d33

    mu    = max(0.0_dp, mu_eff)
    tau11 = 2.0_dp * mu * g11
    tau22 = 2.0_dp * mu * g22
    tau33 = 2.0_dp * mu * g33
    tau12 = mu * (g12 + g21)
    tau13 = mu * (g13 + g31)
    tau23 = mu * (g23 + g32)
    tr_third = (tau11 + tau22 + tau33) / 3.0_dp
    d11 = tau11 - tr_third
    d22 = tau22 - tr_third
    d33 = tau33 - tr_third
    eval_von_mises_stress_3d = sqrt(1.5_dp * (d11*d11 + d22*d22 + d33*d33 + &
                                    2.0_dp * (tau12*tau12 + tau13*tau13 + tau23*tau23)))
  end function eval_von_mises_stress_3d

end module module_config
