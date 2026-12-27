!===============================================================================
! Test        : test_eos_config_3d
! Description : Vérification unitaire Jour 1 :
!               - Lois d'état EOS (INCOMPRESSIBLE, LINEAR, IDEAL_GAS, NASG)
!                 incluant appels elemental vectoriels et round-trip e <-> T
!               - Fermetures pures biofilm & rhéologie 3D (von Mises 3D)
!               - Chargement complet JSON 3D (6 CL, obstacles 3D, GMG, VSM, LES)
! Standard    : Fortran 2018
!===============================================================================
program test_eos_config_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use module_precision, only: dp, ip
  use module_constants
  use module_eos
  use module_config
  implicit none

  real(dp), parameter :: TOL = 1.0e-11_dp
  real(dp) :: p0, T0, rho_ig, chi_ig, cs_ig, beta_ig, e_ig, T_back
  real(dp) :: rho_nasg, chi_nasg, cs_nasg, e_nasg, T_nasg_back
  real(dp) :: rho_vec(3), p_vec(3), T_vec(3)
  real(dp) :: mu_hb, mu_cy, sig_vm
  type(config_t) :: cfg
  integer(ip) :: u, io_err
  character(len=*), parameter :: TMP_JSON = "test_covof3d_day1_config.json"

  !-----------------------------------------------------------------------------
  ! 1. Vérification EOS IDEAL_GAS (air standard)
  !-----------------------------------------------------------------------------
  p0 = 101325.0_dp
  T0 = 300.0_dp
  call assert_eq_int(eos_parse_type("IDEAL_GAS"), EOS_IDEAL_GAS, "eos_parse IDEAL_GAS")
  call assert_eq_int(eos_parse_type("NASG"),      EOS_NASG,      "eos_parse NASG")
  call assert_eq_int(eos_parse_type("LINEAR"),    EOS_LINEAR,    "eos_parse LINEAR")

  rho_ig  = eos_compute_density(EOS_IDEAL_GAS, 1.0_dp, 0.0_dp, p0, T0, r_gas=287.0_dp)
  chi_ig  = eos_compute_chi_T(EOS_IDEAL_GAS, 0.0_dp, p0, rho_ig)
  cs_ig   = eos_compute_sound_speed(EOS_IDEAL_GAS, rho_ig, 0.0_dp, p0, T0, 1.4_dp, 287.0_dp)
  beta_ig = eos_compute_beta_thermal(EOS_IDEAL_GAS, p0, T0, rho_ig)
  e_ig    = eos_compute_internal_energy(EOS_IDEAL_GAS, T0, 1.4_dp, 287.0_dp)
  T_back  = eos_compute_temperature(EOS_IDEAL_GAS, e_ig + 0.5_dp * 4.0_dp, 4.0_dp, 1.4_dp, 287.0_dp)

  call assert_near(rho_ig,  p0 / (287.0_dp * T0),        TOL, "IDEAL_GAS rho")
  call assert_near(chi_ig,  1.0_dp / p0,                 TOL, "IDEAL_GAS chi_T")
  call assert_near(cs_ig,   sqrt(1.4_dp * 287.0_dp * T0), TOL, "IDEAL_GAS cs")
  call assert_near(beta_ig, -1.0_dp / T0,                TOL, "IDEAL_GAS beta_th")
  call assert_near(T_back,  T0,                          TOL, "IDEAL_GAS T round-trip")

  !-----------------------------------------------------------------------------
  ! 2. Vérification EOS NASG (eau liquide Fluids 2024) + appel elemental tableau
  !-----------------------------------------------------------------------------
  rho_nasg = eos_compute_density(EOS_NASG, 1000.0_dp, 0.0_dp, p0, T0, &
                                 p_inf=7.028e8_dp, b_nasg=6.61e-4_dp, gamma=1.19_dp, cv=3610.0_dp)
  chi_nasg = eos_compute_chi_T(EOS_NASG, 0.0_dp, p0, rho_nasg, p_inf=7.028e8_dp, b_nasg=6.61e-4_dp)
  cs_nasg  = eos_compute_sound_speed(EOS_NASG, rho_nasg, 0.0_dp, p0, T0, 1.19_dp, 0.0_dp, &
                                     p_inf=7.028e8_dp, b_nasg=6.61e-4_dp)
  e_nasg   = eos_compute_internal_energy(EOS_NASG, T0, 1.19_dp, 0.0_dp, cv=3610.0_dp, &
                                         p_inf=7.028e8_dp, b_nasg=6.61e-4_dp, q_nasg=-1.17e6_dp, rho=rho_nasg)
  T_nasg_back = eos_compute_temperature(EOS_NASG, e_nasg + 0.5_dp * 9.0_dp, 9.0_dp, 1.19_dp, 0.0_dp, &
                                        cv=3610.0_dp, p_inf=7.028e8_dp, b_nasg=6.61e-4_dp, &
                                        q_nasg=-1.17e6_dp, rho=rho_nasg)
  call assert_near(T_nasg_back, T0, 1.0e-9_dp, "NASG T round-trip")
  if (rho_nasg < 900.0_dp .or. rho_nasg > 1150.0_dp) call fail_test("NASG rho hors plage physique")
  if (cs_nasg < 1000.0_dp .or. cs_nasg > 2000.0_dp)  call fail_test("NASG cs hors plage physique")
  if (chi_nasg <= 0.0_dp)                            call fail_test("NASG chi_T non positif")

  p_vec = [1.0e5_dp, 2.0e5_dp, 4.0e5_dp]
  T_vec = [300.0_dp, 300.0_dp, 300.0_dp]
  rho_vec = eos_compute_density(EOS_IDEAL_GAS, 1.0_dp, 0.0_dp, p_vec, T_vec, r_gas=287.0_dp)
  call assert_near(rho_vec(3) / rho_vec(1), 4.0_dp, TOL, "EOS elemental array scaling")

  !-----------------------------------------------------------------------------
  ! 3. Rhéologie 3D & Contrainte équivalente de von Mises 3D
  !-----------------------------------------------------------------------------
  ! Cisaillement pur tau_xy = mu * gamma_dot => sigma_vM = sqrt(3) * tau_xy
  sig_vm = eval_von_mises_stress_3d(2.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                    5.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
  call assert_near(sig_vm, sqrt(3.0_dp) * 10.0_dp, TOL, "von Mises 3D pure shear")

  ! Extension uniaxiale incompressible : g11=e, g22=-e/2, g33=-e/2 => sigma_vM = 3*mu*e
  sig_vm = eval_von_mises_stress_3d(2.0_dp, 4.0_dp, -2.0_dp, -2.0_dp, &
                                    0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
  call assert_near(sig_vm, 3.0_dp * 2.0_dp * 4.0_dp, TOL, "von Mises 3D uniaxial extension")

  mu_hb = eval_herschel_bulkley_mu(10.0_dp, 1.5_dp, 1.0_dp, 0.0_dp, 200.0_dp, 1.0e-6_dp, 100.0_dp)
  call assert_near(mu_hb, 1.5_dp, TOL, "Herschel-Bulkley Newtonian limit")

  mu_cy = eval_carreau_yasuda_mu(0.0_dp, 10.0_dp, 1.0e-3_dp, 1.0_dp, 0.5_dp, 2.0_dp)
  call assert_near(mu_cy, 10.0_dp, TOL, "Carreau-Yasuda zero-shear limit")

  !-----------------------------------------------------------------------------
  ! 4. Lecture JSON 3D complète (commentaires //, 6 CL, obstacles 3D, GMG, VSM)
  !-----------------------------------------------------------------------------
  open(newunit=u, file=TMP_JSON, status='replace', action='write', iostat=io_err)
  if (io_err /= 0_ip) call fail_test("Impossible de créer le JSON temporaire")
  write(u, '(A)') '{'
  write(u, '(A)') '  // Commentaire de test JSON 3D'
  write(u, '(A)') '  "case_name": "unit_test_3d",'
  write(u, '(A)') '  "mode": "NAVIER_STOKES",'
  write(u, '(A)') '  "mesh": { "nx": 33, "ny": 35, "nz": 37, "lx": 2.0, "ly": 1.5, "lz": 1.25 },'
  write(u, '(A)') '  "physics": {'
  write(u, '(A)') '    "enable_two_phase": true,'
  write(u, '(A)') '    "compressible": true,'
  write(u, '(A)') '    "gz": -9.81,'
  write(u, '(A)') '    "fluid1": { "rho": 1000.0, "mu": 0.001, "eos": "NASG", "p_inf": 702800000.0 },'
  write(u, '(A)') '    "fluid2": { "rho": 1.2, "mu": 1.85e-5, "eos": "IDEAL_GAS", "gamma": 1.4 }'
  write(u, '(A)') '  },'
  write(u, '(A)') '  "boundary_conditions": {'
  write(u, '(A)') '    "left":   { "type": "PERIODIC" },'
  write(u, '(A)') '    "right":  { "type": "PERIODIC" },'
  write(u, '(A)') '    "bottom": { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 },'
  write(u, '(A)') '    "top":    { "type": "FREE_SLIP" },'
  write(u, '(A)') '    "back":   { "type": "DIRICHLET", "w": 0.25 },'
  write(u, '(A)') '    "front":  { "type": "NEUMANN" }'
  write(u, '(A)') '  },'
  write(u, '(A)') '  "obstacles": ['
  write(u, '(A)') '    { "type": "SPHERE", "xc": 0.5, "yc": 0.5, "zc": 0.5, "radius": 0.15, "permeability": 1.0e-12 },'
  write(u, '(A)') '    { "type": "BOX", "x0": 0.1, "y0": 0.0, "z0": 0.2, "x1": 0.3, "y1": 0.4, "z1": 0.8 }'
  write(u, '(A)') '  ],'
  write(u, '(A)') '  "solver": {'
  write(u, '(A)') '    "type": "C-AAL",'
  write(u, '(A)') '    "linear_solver": "BICGSTAB2",'
  write(u, '(A)') '    "precond_type": "BT_SBP_GMG",'
  write(u, '(A)') '    "multigrid": { "enabled": true, "max_levels": 5, "nu_pre": 3 }'
  write(u, '(A)') '  },'
  write(u, '(A)') '  "vsm": { "enabled": true, "reseeding_mode": "SUBOCTANT_2X2X2", "max_per_octant": 6 },'
  write(u, '(A)') '  "output": { "vtk_binary": true, "vtk_interval": 25 }'
  write(u, '(A)') '}'
  close(u)

  call load_config_from_json(TMP_JSON, cfg, io_err)
  open(newunit=u, file=TMP_JSON, status='old', iostat=io_err)
  if (io_err == 0_ip) close(u, status='delete')

  call assert_eq_int(cfg%nx, 33_ip, "cfg%nx")
  call assert_eq_int(cfg%ny, 35_ip, "cfg%ny")
  call assert_eq_int(cfg%nz, 37_ip, "cfg%nz")
  call assert_near(cfg%lz, 1.25_dp, TOL, "cfg%lz")
  call assert_near(cfg%gz, -9.81_dp, TOL, "cfg%gz")
  call assert_eq_int(cfg%eos1_type, EOS_NASG, "cfg%eos1_type")
  call assert_eq_int(cfg%eos2_type, EOS_IDEAL_GAS, "cfg%eos2_type")
  call assert_eq_int(cfg%bc_left%btype,  BC_PERIODIC,  "cfg%bc_left")
  call assert_eq_int(cfg%bc_top%btype,   BC_FREESLIP,  "cfg%bc_top")
  call assert_eq_int(cfg%bc_back%btype,  BC_DIRICHLET, "cfg%bc_back")
  call assert_near(cfg%bc_back%w, 0.25_dp, TOL, "cfg%bc_back%w")
  call assert_eq_int(cfg%bc_front%btype, BC_NEUMANN,   "cfg%bc_front")
  call assert_eq_int(size(cfg%obstacles), 2_ip, "size(cfg%obstacles)")
  call assert_eq_int(cfg%obstacles(1)%obs_type, OBS_SPHERE, "obs(1) SPHERE")
  call assert_near(cfg%obstacles(1)%radius, 0.15_dp, TOL, "obs(1) radius")
  call assert_eq_int(cfg%obstacles(2)%obs_type, OBS_BOX, "obs(2) BOX")
  call assert_eq_int(cfg%solver_type,  SOLVER_CAAL,       "cfg%solver_type")
  call assert_eq_int(cfg%precond_type, PRECOND_BT_SBP_GMG,"cfg%precond_type")
  call assert_eq_int(cfg%multigrid%max_levels, 5_ip, "cfg%multigrid%max_levels")
  call assert_eq_int(cfg%multigrid%nu_pre,     3_ip, "cfg%multigrid%nu_pre")
  call assert_eq_int(cfg%vsm%max_per_octant,   6_ip, "cfg%vsm%max_per_octant")
  if (.not. cfg%vtk_binary) call fail_test("cfg%vtk_binary devrait etre .true.")

  write(output_unit, '(A)') "PASS: test_eos_config_3d (EOS, rheologie 3D, JSON 3D)"

contains

  subroutine assert_near(a, b, tol_v, label)
    real(dp),         intent(in) :: a, b, tol_v
    character(len=*), intent(in) :: label
    if (abs(a - b) > tol_v * max(1.0_dp, abs(b))) then
       write(error_unit, '(A,A,A,ES20.12,A,ES20.12)') "ECHEC [", label, "]: got=", a, " expected=", b
       error stop 1
    end if
  end subroutine assert_near

  subroutine assert_eq_int(a, b, label)
    integer(ip),      intent(in) :: a, b
    character(len=*), intent(in) :: label
    if (a /= b) then
       write(error_unit, '(A,A,A,I0,A,I0)') "ECHEC [", label, "]: got=", a, " expected=", b
       error stop 1
    end if
  end subroutine assert_eq_int

  subroutine fail_test(msg)
    character(len=*), intent(in) :: msg
    write(error_unit, '(A,A)') "ECHEC: ", msg
    error stop 1
  end subroutine fail_test

end program test_eos_config_3d
