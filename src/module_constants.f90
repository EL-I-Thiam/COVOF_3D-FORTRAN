!===============================================================================
! Module      : module_constants
! Description : Constantes physiques fondamentales, seuils numériques et
!               énumérations standardisées pour COVOF-3D (Fortran 2018).
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018
!===============================================================================
module module_constants
  use module_precision, only: dp, ip
  implicit none
  private

  ! --- 1. Constantes Mathématiques et Physiques Fondamentales ---
  real(dp), parameter, public :: PI                       = 3.141592653589793238462643383279502884197_dp
  real(dp), parameter, public :: TWO_PI                   = 2.0_dp * PI
  real(dp), parameter, public :: EPS_SMALL                = 1.0e-30_dp
  real(dp), parameter, public :: PERMEABILITY_SOLID_DEFAULT = 1.0e-40_dp

  ! --- 2. Conditions aux Limites Hydrodynamiques (6 faces : W/E/S/N/B/F) ---
  integer(ip), parameter, public :: BC_DIRICHLET = 1_ip
  integer(ip), parameter, public :: BC_NEUMANN   = 2_ip
  integer(ip), parameter, public :: BC_PERIODIC  = 3_ip
  integer(ip), parameter, public :: BC_FREESLIP  = 4_ip

  ! --- 3. Conditions aux Limites Thermiques (Énergie) ---
  integer(ip), parameter, public :: THERMAL_DIRICHLET = 1_ip
  integer(ip), parameter, public :: THERMAL_NEUMANN   = 2_ip
  integer(ip), parameter, public :: THERMAL_PERIODIC  = 3_ip

  ! --- 4. Formulations du Couplage Vitesse-Pression Navier-Stokes ---
  integer(ip), parameter, public :: SOLVER_AUGMENTED_LAGRANGIAN = 1_ip
  integer(ip), parameter, public :: SOLVER_MONOLITHIC           = 2_ip
  integer(ip), parameter, public :: SOLVER_STANDARD_PROJECTION  = 3_ip
  integer(ip), parameter, public :: SOLVER_AAL                  = 4_ip
  integer(ip), parameter, public :: SOLVER_CAAL                 = 5_ip

  ! --- 5. Algorithmes de Résolution Linéaire de Krylov (Matrix-Free 3D) ---
  integer(ip), parameter, public :: LINEAR_BICGSTAB2 = 1_ip
  integer(ip), parameter, public :: LINEAR_BICGSTAB  = 2_ip
  integer(ip), parameter, public :: LINEAR_CG        = 3_ip
  integer(ip), parameter, public :: LINEAR_GMRES     = 4_ip
  integer(ip), parameter, public :: LINEAR_DIRECT    = 5_ip
  integer(ip), parameter, public :: LINEAR_MINRES    = 6_ip

  ! --- 6. Préconditionneurs Linéaires Parallèles 3D ---
  integer(ip), parameter, public :: PRECOND_NONE             = 0_ip
  integer(ip), parameter, public :: PRECOND_JACOBI           = 1_ip
  integer(ip), parameter, public :: PRECOND_SSOR             = 2_ip
  integer(ip), parameter, public :: PRECOND_ILU0             = 3_ip
  integer(ip), parameter, public :: PRECOND_BLOCK_TRIANGULAR = 4_ip
  integer(ip), parameter, public :: PRECOND_CUSTOM           = 5_ip
  integer(ip), parameter, public :: PRECOND_RB_SSOR          = 6_ip
  integer(ip), parameter, public :: PRECOND_BT_SBP_GMG       = 7_ip
  integer(ip), parameter, public :: PRECOND_BT_PCD_GMG       = 8_ip

  ! --- 7. Schémas de Discrétisation Spatiale des Termes Convectifs ---
  integer(ip), parameter, public :: CONV_UPWIND       = 1_ip
  integer(ip), parameter, public :: CONV_CENTERED     = 2_ip
  integer(ip), parameter, public :: CONV_TVD_SUPERBEE = 3_ip

  ! --- 8. Modèles de Viscosité Dynamique & Décomposition du Tenseur Visqueux ---
  integer(ip), parameter, public :: VISC_CONSTANT         = 1_ip
  integer(ip), parameter, public :: VISC_EXPONENTIAL      = 2_ip
  integer(ip), parameter, public :: VISC_HERSCHEL_BULKLEY = 3_ip
  integer(ip), parameter, public :: VISC_CARREAU_YASUDA   = 4_ip

  ! Formulation du tenseur des contraintes visqueuses (Défaut = NEWTONIAN)
  integer(ip), parameter, public :: VISCOUS_NEWTONIAN     = 0_ip
  integer(ip), parameter, public :: VISCOUS_TENSORIAL     = 1_ip  ! Caltagirone & Vincent (2001) / Vincent JCP 2014

  ! Lois visqueuses numériques SVP (Vincent et al., JCP 256, 2014, §2.3.3)
  integer(ip), parameter, public :: NVL_DISCONTINUOUS     = 1_ip  ! NVL1 : Heaviside sur C et C_mu
  integer(ip), parameter, public :: NVL_ARITHMETIC        = 2_ip  ! NVL2 : Moyenne arithmétique sur C et C_mu
  integer(ip), parameter, public :: NVL_HARMONIC          = 3_ip  ! NVL3 : Moyenne harmonique sur C et C_mu
  integer(ip), parameter, public :: NVL_MIXED             = 4_ip  ! NVL4 : Mixte Benkenida-Magnaudet (arith kappa / harm zeta,eta)

  ! Variantes du Lagrangien Augmenté Adaptatif (Vincent C&F 2004 vs JCP 2014 3AL)
  integer(ip), parameter, public :: AAL_PHYSICAL          = 1_ip  ! Vincent et al. C&F 2004 Éq. (14)
  integer(ip), parameter, public :: AAL_ALGEBRAIC         = 2_ip  ! 3AL : Vincent et al. JCP 2014 Éq. (10)

  ! --- 9. Types de Configurations Initiales et Cas de Vérification 3D ---
  integer(ip), parameter, public :: IC_UNIFORM         = 1_ip
  integer(ip), parameter, public :: IC_POISEUILLE      = 2_ip
  integer(ip), parameter, public :: IC_VORTEX_SHEAR    = 3_ip
  integer(ip), parameter, public :: IC_RAYLEIGH_TAYLOR = 4_ip
  integer(ip), parameter, public :: IC_DROPLET         = 5_ip
  integer(ip), parameter, public :: IC_BUBBLE          = 6_ip
  integer(ip), parameter, public :: IC_DAM_BREAK       = 7_ip
  integer(ip), parameter, public :: IC_LAPLACIAN_TEST  = 8_ip
  integer(ip), parameter, public :: IC_LIQUID_SHEET    = 9_ip
  integer(ip), parameter, public :: IC_VISCOUS_JET     = 10_ip
  integer(ip), parameter, public :: IC_CYLINDER        = 11_ip
  integer(ip), parameter, public :: IC_ZALESAK_SPHERE  = 12_ip
  integer(ip), parameter, public :: IC_LEVEQUE_VORTEX  = 13_ip
  integer(ip), parameter, public :: IC_SOD_SHOCK       = 14_ip
  integer(ip), parameter, public :: IC_CAVITY_COMP     = 15_ip
  integer(ip), parameter, public :: IC_ACOUSTIC_PULSE  = 16_ip

  ! --- 10. Formes Géométriques d'Obstacles Immergés 3D (Brinkman) ---
  integer(ip), parameter, public :: OBS_NONE       = 0_ip
  integer(ip), parameter, public :: OBS_BOX        = 1_ip
  integer(ip), parameter, public :: OBS_SPHERE     = 2_ip
  integer(ip), parameter, public :: OBS_CYLINDER_Z = 3_ip
  integer(ip), parameter, public :: OBS_CYLINDER_Y = 4_ip
  integer(ip), parameter, public :: OBS_CYLINDER_X = 5_ip
  integer(ip), parameter, public :: OBS_SINUS_3D   = 6_ip
  integer(ip), parameter, public :: OBS_ELLIPSOID  = 7_ip

  ! Alias de compatibilité ascendante COVOF-2D
  integer(ip), parameter, public :: OBS_CYLINDER   = OBS_CYLINDER_Z
  integer(ip), parameter, public :: OBS_SINUS      = OBS_SINUS_3D

  ! --- 11. Lois d'État Thermodynamiques (EOS - Fluids 2024) ---
  integer(ip), parameter, public :: EOS_INCOMPRESSIBLE = 0_ip
  integer(ip), parameter, public :: EOS_LINEAR         = 1_ip
  integer(ip), parameter, public :: EOS_IDEAL_GAS      = 2_ip
  integer(ip), parameter, public :: EOS_NASG           = 3_ip

  ! --- 12. Schémas d'Intégration Temporelle ---
  integer(ip), parameter, public :: TIME_SCHEME_EULER = 1_ip
  integer(ip), parameter, public :: TIME_SCHEME_GEAR  = 2_ip
  integer(ip), parameter, public :: TIME_SCHEME_BDF2  = 2_ip

  ! --- 13. Linéarisation Convective ---
  integer(ip), parameter, public :: CONV_LIN_PICARD          = 1_ip
  integer(ip), parameter, public :: CONV_LIN_ADAMS_BASHFORTH = 2_ip
  integer(ip), parameter, public :: CONV_LIN_AB2             = 2_ip
  integer(ip), parameter, public :: CONV_LIN_NEWTON          = 3_ip

  ! --- 14. Biofilm Poreux Darcy-Brinkman-Stokes (Paliers B0-B4) ---
  integer(ip), parameter, public :: BIO_PERM_KC          = 1_ip
  integer(ip), parameter, public :: BIO_PERM_CONST       = 2_ip
  integer(ip), parameter, public :: BIO_IC_ZERO          = 0_ip
  integer(ip), parameter, public :: BIO_IC_BOX           = 1_ip
  integer(ip), parameter, public :: BIO_IC_SMOOTH_BOX    = 2_ip
  integer(ip), parameter, public :: BIO_IC_SPHERE        = 3_ip
  integer(ip), parameter, public :: BIO_IC_CONFORMAL_BED = 4_ip

end module module_constants
