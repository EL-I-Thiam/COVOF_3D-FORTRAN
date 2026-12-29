!===============================================================================
! Module      : module_turbulence_3d
! Description : Modélisation de la turbulence LES 3D sur grille décalée MAC :
!               - Tenseur complet des gradients de vitesse 3x3 (grad u)
!               - Modèle WALE 3D (Nicoud & Ducros 1999) : annulation exacte
!                 en cisaillement laminaire pur et comportement O(y^3) en paroi
!               - Modèle Vreman 3D (2004) : annulation exacte en écoulement
!                 laminaire plan sans amortissement artificiel
!               - Modèle Smagorinsky 3D (1963) + amortissement Van Driest
!               - Amortissement par stratification (flottabilité), confinement
!                 en phase liquide (VOF), amortissement poreux biofilm (B1)
!               - Viscosités turbulentes aux 3 familles d'arêtes (xy, xz, yz)
!               - Loi de paroi rugueuse de Nikuradse (VISCOUS, QUADRATIC_CD,
!                 LOG_LAW) pour le cisaillement de fond 3D
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_turbulence_3d
  use module_precision,   only: dp, ip
  use module_constants
  use module_config,      only: config_t, biofilm_les_factor
  use module_mesh_3d,     only: mesh_3d_t, y_center
  use module_fields_3d,   only: flow_fields_3d_t
  use module_mpi_comm_3d, only: sync_cell_scalar_3d
  implicit none
  private

  public :: compute_velocity_gradient_3d
  public :: update_turbulence_viscosity_3d
  public :: nikuradse_wall_stress_3d

contains

  !=============================================================================
  ! Tenseur complet des gradients de vitesse 3x3 au centre de cellule (i, j, k)
  ! g(a, b) = du_a / dx_b avec (1,2,3) <-> (x,y,z)
  !=============================================================================
  pure subroutine compute_velocity_gradient_3d(fields, mesh, i, j, k, g)
    type(flow_fields_3d_t), intent(in)  :: fields
    type(mesh_3d_t),        intent(in)  :: mesh
    integer(ip),            intent(in)  :: i, j, k
    real(dp),               intent(out) :: g(3, 3)

    real(dp) :: u_n, u_s, u_f, u_b
    real(dp) :: v_e, v_w, v_f, v_b
    real(dp) :: w_e, w_w, w_n, w_s

    ! Dérivées diagonales exactes sur faces MAC
    g(1, 1) = (fields%u(i+1, j, k) - fields%u(i, j, k)) / mesh%dx
    g(2, 2) = (fields%v(i, j+1, k) - fields%v(i, j, k)) / mesh%dy
    g(3, 3) = (fields%w(i, j, k+1) - fields%w(i, j, k)) / mesh%dz

    ! du/dy et du/dz par interpolation aux arêtes (i+1/2, j+-1/2, k) et (i+1/2, j, k+-1/2)
    u_n = 0.25_dp * (fields%u(i, j, k) + fields%u(i+1, j, k) + fields%u(i, j+1, k) + fields%u(i+1, j+1, k))
    u_s = 0.25_dp * (fields%u(i, j, k) + fields%u(i+1, j, k) + fields%u(i, j-1, k) + fields%u(i+1, j-1, k))
    u_f = 0.25_dp * (fields%u(i, j, k) + fields%u(i+1, j, k) + fields%u(i, j, k+1) + fields%u(i+1, j, k+1))
    u_b = 0.25_dp * (fields%u(i, j, k) + fields%u(i+1, j, k) + fields%u(i, j, k-1) + fields%u(i+1, j, k-1))
    g(1, 2) = (u_n - u_s) / mesh%dy
    g(1, 3) = (u_f - u_b) / mesh%dz

    ! dv/dx et dv/dz
    v_e = 0.25_dp * (fields%v(i, j, k) + fields%v(i, j+1, k) + fields%v(i+1, j, k) + fields%v(i+1, j+1, k))
    v_w = 0.25_dp * (fields%v(i, j, k) + fields%v(i, j+1, k) + fields%v(i-1, j, k) + fields%v(i-1, j+1, k))
    v_f = 0.25_dp * (fields%v(i, j, k) + fields%v(i, j+1, k) + fields%v(i, j, k+1) + fields%v(i, j+1, k+1))
    v_b = 0.25_dp * (fields%v(i, j, k) + fields%v(i, j+1, k) + fields%v(i, j, k-1) + fields%v(i, j+1, k-1))
    g(2, 1) = (v_e - v_w) / mesh%dx
    g(2, 3) = (v_f - v_b) / mesh%dz

    ! dw/dx et dw/dy
    w_e = 0.25_dp * (fields%w(i, j, k) + fields%w(i, j, k+1) + fields%w(i+1, j, k) + fields%w(i+1, j, k+1))
    w_w = 0.25_dp * (fields%w(i, j, k) + fields%w(i, j, k+1) + fields%w(i-1, j, k) + fields%w(i-1, j, k+1))
    w_n = 0.25_dp * (fields%w(i, j, k) + fields%w(i, j, k+1) + fields%w(i, j+1, k) + fields%w(i, j+1, k+1))
    w_s = 0.25_dp * (fields%w(i, j, k) + fields%w(i, j, k+1) + fields%w(i, j-1, k) + fields%w(i, j-1, k+1))
    g(3, 1) = (w_e - w_w) / mesh%dx
    g(3, 2) = (w_n - w_s) / mesh%dy
  end subroutine compute_velocity_gradient_3d

  !=============================================================================
  ! Calcul de la viscosité turbulente 3D (mu_t + arêtes xy, xz, yz)
  !=============================================================================
  subroutine update_turbulence_viscosity_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, a, b, c, nx, ny, nz
    real(dp)    :: dx, dy, dz, delta, g(3, 3), s_t(3, 3), g2(3, 3), sd(3, 3)
    real(dp)    :: tr_g2, ss, sdsd, num, den, nu_t, s_mag
    real(dp)    :: alp(3, 3), bet(3, 3), d2(3), b_bet, alp_sq
    real(dp)    :: y_w, nu_mol, u_tau, y_plus, damp, n2_bv, ri_g, drho_dy
    character(len=32) :: mdl

    if (.not. cfg%turbulence%enabled .or. .not. allocated(fields%mu_t)) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    delta = (dx * dy * dz) ** (1.0_dp / 3.0_dp)
    d2(1) = dx * dx; d2(2) = dy * dy; d2(3) = dz * dz
    mdl   = trim(adjustl(cfg%turbulence%model))

    fields%mu_t = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (fields%solid_mask(i, j, k) /= 0_ip) cycle
             if (cfg%enable_two_phase .and. cfg%turbulence%two_phase_water_only) then
                if (fields%C(i, j, k) < 0.5_dp) cycle
             end if

             call compute_velocity_gradient_3d(fields, mesh, i, j, k, g)

             do b = 1_ip, 3_ip
                do a = 1_ip, 3_ip
                   s_t(a, b) = 0.5_dp * (g(a, b) + g(b, a))
                end do
             end do
             ss = sum(s_t * s_t)
             s_mag = sqrt(2.0_dp * max(0.0_dp, ss))

             nu_t = 0.0_dp
             select case (mdl)
             case ("WALE")
                ! g^2 = g * g
                do b = 1_ip, 3_ip
                   do a = 1_ip, 3_ip
                      g2(a, b) = 0.0_dp
                      do c = 1_ip, 3_ip
                         g2(a, b) = g2(a, b) + g(a, c) * g(c, b)
                      end do
                   end do
                end do
                tr_g2 = g2(1, 1) + g2(2, 2) + g2(3, 3)
                do b = 1_ip, 3_ip
                   do a = 1_ip, 3_ip
                      sd(a, b) = 0.5_dp * (g2(a, b) + g2(b, a))
                   end do
                   sd(b, b) = sd(b, b) - tr_g2 / 3.0_dp
                end do
                sdsd = sum(sd * sd)
                if (sdsd > 1.0e-30_dp) then
                   num  = sdsd ** 1.5_dp
                   den  = (max(0.0_dp, ss) ** 2.5_dp) + (sdsd ** 1.25_dp)
                   if (den > 1.0e-30_dp) nu_t = ((cfg%turbulence%C_w * delta) ** 2) * (num / den)
                end if

             case ("VREMAN")
                ! alpha(m, i) = du_i / dx_m = g(i, m)
                do b = 1_ip, 3_ip
                   do a = 1_ip, 3_ip
                      alp(a, b) = g(b, a)
                   end do
                end do
                alp_sq = sum(alp * alp)
                if (alp_sq > 1.0e-30_dp) then
                   do b = 1_ip, 3_ip
                      do a = 1_ip, 3_ip
                         bet(a, b) = d2(1) * alp(1, a) * alp(1, b) + &
                                     d2(2) * alp(2, a) * alp(2, b) + &
                                     d2(3) * alp(3, a) * alp(3, b)
                      end do
                   end do
                   b_bet = bet(1,1)*bet(2,2) - bet(1,2)*bet(1,2) + &
                           bet(1,1)*bet(3,3) - bet(1,3)*bet(1,3) + &
                           bet(2,2)*bet(3,3) - bet(2,3)*bet(2,3)
                   if (b_bet > 1.0e-30_dp) nu_t = cfg%turbulence%C_v * sqrt(b_bet / alp_sq)
                end if

             case default
                ! SMAGORINSKY (+ amortissement Van Driest optionnel)
                damp = 1.0_dp
                if (trim(adjustl(cfg%turbulence%wall_damping)) == "VAN_DRIEST") then
                   y_w    = min(y_center(mesh, j), max(0.0_dp, mesh%ly - y_center(mesh, j)))
                   nu_mol = fields%mu(i, j, k) / max(1.0e-12_dp, fields%rho(i, j, k))
                   u_tau  = cfg%turbulence%u_star
                   if (u_tau <= 1.0e-12_dp) u_tau = sqrt(nu_mol * s_mag)
                   y_plus = y_w * u_tau / max(1.0e-15_dp, nu_mol)
                   damp   = 1.0_dp - exp(-y_plus / 25.0_dp)
                end if
                nu_t = ((cfg%turbulence%C_s * damp * delta) ** 2) * s_mag
             end select

             ! Amortissement par stratification stable (flottabilité)
             if (cfg%turbulence%buoyancy_damping .and. abs(cfg%gy) > 1.0e-12_dp) then
                drho_dy = 0.0_dp
                if (cfg%sediment%enabled .and. allocated(fields%S)) then
                   drho_dy = (cfg%sediment%rho_s - fields%rho(i,j,k)) * &
                             (fields%S(i, j+1, k) - fields%S(i, j-1, k)) / (2.0_dp * dy)
                else if (cfg%enable_energy) then
                   drho_dy = -fields%rho(i,j,k) * cfg%beta * &
                             (fields%T(i, j+1, k) - fields%T(i, j-1, k)) / (2.0_dp * dy)
                end if
                n2_bv = (cfg%gy / max(1.0e-12_dp, fields%rho(i,j,k))) * drho_dy
                if (n2_bv > 0.0_dp) then
                   ri_g = n2_bv / max(1.0e-12_dp, s_mag * s_mag)
                   nu_t = nu_t * sqrt(max(0.0_dp, 1.0_dp - ri_g / max(0.1_dp, cfg%turbulence%Pr_t)))
                end if
             end if

             ! Amortissement poreux dans le biofilm (Palier B1)
             if (cfg%biofilm%enabled .and. allocated(fields%eps_f)) then
                nu_t = nu_t * biofilm_les_factor(fields%eps_f(i, j, k), cfg%biofilm)
             end if

             fields%mu_t(i, j, k) = max(0.0_dp, fields%rho(i, j, k) * nu_t)
          end do
       end do
    end do

    call sync_cell_scalar_3d(mesh, fields%mu_t, fields%halos)

    ! Extrapolation bord physique pour mu_t avant moyenne aux 3 familles d'arêtes
    if (mesh%is_boundary_left)   fields%mu_t(0,    :, :) = fields%mu_t(1,  :, :)
    if (mesh%is_boundary_right)  fields%mu_t(nx+1, :, :) = fields%mu_t(nx, :, :)
    if (mesh%is_boundary_bottom) fields%mu_t(:, 0,    :) = fields%mu_t(:, 1,  :)
    if (mesh%is_boundary_top)    fields%mu_t(:, ny+1, :) = fields%mu_t(:, ny, :)
    if (mesh%is_boundary_back)   fields%mu_t(:, :, 0)    = fields%mu_t(:, :, 1)
    if (mesh%is_boundary_front)  fields%mu_t(:, :, nz+1) = fields%mu_t(:, :, nz)

    do k = 1_ip, nz
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx + 1_ip
             fields%mu_t_xy(i, j, k) = 0.25_dp * (fields%mu_t(i-1, j-1, k) + fields%mu_t(i, j-1, k) + &
                                                  fields%mu_t(i-1, j,   k) + fields%mu_t(i, j,   k))
          end do
       end do
    end do
    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny
          do i = 1_ip, nx + 1_ip
             fields%mu_t_xz(i, j, k) = 0.25_dp * (fields%mu_t(i-1, j, k-1) + fields%mu_t(i, j, k-1) + &
                                                  fields%mu_t(i-1, j, k)   + fields%mu_t(i, j, k))
          end do
       end do
    end do
    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx
             fields%mu_t_yz(i, j, k) = 0.25_dp * (fields%mu_t(i, j-1, k-1) + fields%mu_t(i, j, k-1) + &
                                                  fields%mu_t(i, j-1, k)   + fields%mu_t(i, j, k))
          end do
       end do
    end do
  end subroutine update_turbulence_viscosity_3d

  !=============================================================================
  ! Loi de contrainte pariétale 3D (VISCOUS, QUADRATIC_CD, Nikuradse LOG_LAW)
  !=============================================================================
  pure real(dp) function nikuradse_wall_stress_3d(rho, mu_lam, u_tan, y_wall, cfg) result(tau_w)
    real(dp),       intent(in) :: rho, mu_lam, u_tan, y_wall
    type(config_t), intent(in) :: cfg

    real(dp), parameter :: KAPPA_VK = 0.41_dp
    real(dp) :: u_abs, y_safe, nu, u_star, z0, arg
    integer(ip) :: it

    u_abs  = abs(u_tan)
    y_safe = max(1.0e-12_dp, y_wall)
    if (u_abs <= 1.0e-15_dp) then
       tau_w = 0.0_dp
       return
    end if

    select case (trim(adjustl(cfg%turbulence%wall_stress_model)))
    case ("QUADRATIC_CD")
       tau_w = rho * max(0.0_dp, cfg%turbulence%bed_Cd) * u_abs * u_abs
    case ("LOG_LAW")
       nu     = mu_lam / max(1.0e-12_dp, rho)
       u_star = max(1.0e-6_dp, sqrt(nu * u_abs / y_safe))
       do it = 1_ip, 8_ip
          z0  = max(cfg%turbulence%roughness_ks / 30.0_dp, 0.11_dp * nu / max(1.0e-12_dp, u_star))
          arg = max(1.5_dp, y_safe / max(1.0e-15_dp, z0))
          u_star = max(1.0e-8_dp, KAPPA_VK * u_abs / log(arg))
       end do
       tau_w = rho * u_star * u_star
    case default
       tau_w = mu_lam * u_abs / y_safe
    end select
  end function nikuradse_wall_stress_3d

end module module_turbulence_3d
