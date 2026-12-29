!===============================================================================
! Module      : module_compressible_3d
! Description : Formulation compressible All-Mach du modèle One-Fluid 3D
!               strictement conforme à El Ouafa, Vincent, Le Chenadec, Trouette,
!               Fereka & Chadil (Fluids 2024, 9(4), 90) :
!               - Étape 1 (Éq. 7a-7c) : Intégration inertielle conservatrice
!                 SSP-RK3 pour (rho, rho*v, rho*e) avec schémas TVD bornés
!                 (2e anneau MPI) et vitesses extrapolées v^(1)=2v^n-v^{n-1},
!                 v^(2)=(3v^n-v^{n-1})/2
!               - Étape 3 (Éq. 9) : Propriétés thermodynamiques de mélange
!                 (chi_T, beta_EOS) via EOS Gaz Parfait / Linéaire / NASG
!               - Étape 5 (Éq. 11) : Reconstruction T(e, |v|^2, rho) par EOS
!               - Étape 7 (Éq. 13) : Mise à jour conservative de l'énergie
!                 totale (rho*e)^{n+1} (travail de pression, visqueux, gravité,
!                 capillarité)
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_compressible_3d
  use module_precision,   only: dp, ip
  use module_constants
  use module_eos,         only: eos_compute_chi_T, eos_compute_density, eos_compute_beta_thermal, &
                                eos_compute_temperature, eos_compute_internal_energy, eos_compute_sound_speed
  use module_config,      only: config_t
  use module_mesh_3d,     only: mesh_3d_t, x_center, y_center, z_center
  use module_fields_3d,   only: flow_fields_3d_t
  use module_mpi_comm_3d, only: sync_cell_scalar_3d, sync_u_3d, sync_v_3d, sync_w_3d, &
                                exchange_tvd_second_ring_3d
  use module_interface_reconstruction_3d, only: evaluate_limiter_3d
  implicit none
  private

  public :: comp3d_init_fields
  public :: comp3d_update_thermo_properties
  public :: comp3d_mix_beta_thermal
  public :: comp3d_step_ssp_rk3_inertial
  public :: comp3d_update_total_energy
  public :: comp3d_update_density_from_eos

contains

  !=============================================================================
  ! Coefficient de dilatabilité thermique mélangé beta_EOS = (1/rho)(drho/dT)_p
  !=============================================================================
  pure real(dp) function comp3d_mix_beta_thermal(cfg, c_val, p_val, t_val, rho_val) result(beta_th)
    type(config_t), intent(in) :: cfg
    real(dp),       intent(in) :: c_val, p_val, t_val, rho_val
    real(dp) :: cf, b1, b2

    cf = merge(min(1.0_dp, max(0.0_dp, c_val)), 1.0_dp, cfg%enable_two_phase)
    b1 = eos_compute_beta_thermal(cfg%eos1_type, p_val, t_val, rho_val, &
                                  cfg%gamma1, cfg%cv1, cfg%r_gas1, cfg%p_inf1)
    if (cfg%enable_two_phase) then
       b2 = eos_compute_beta_thermal(cfg%eos2_type, p_val, t_val, rho_val, &
                                     cfg%gamma2, cfg%cv2, cfg%r_gas2, cfg%p_inf2)
    else
       b2 = b1
    end if
    beta_th = cf * b1 + (1.0_dp - cf) * b2
  end function comp3d_mix_beta_thermal

  !=============================================================================
  ! Initialisation des champs thermodynamiques compressibles 3D (Sod, bulle, etc.)
  !=============================================================================
  subroutine comp3d_init_fields(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: x, y, z, r2, sig2, dp_val, p0_bg, c_snd, rho0_bg, t0_bg
    real(dp)    :: uc, vc, wc, v_sq, e_int, r_eff, gam_eff, cf

    if (.not. cfg%compressible .or. .not. allocated(fields%chi_T)) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    if (cfg%ic_type == IC_SOD_SHOCK) then
       ! Tube à choc de Sod 3D (El Ouafa et al., Fluids 2024, §4.1 Éq. 14)
       gam_eff = merge(cfg%gamma1, 1.4_dp, cfg%gamma1 > 1.0_dp)
       r_eff   = merge(cfg%r_gas1, 287.05_dp, cfg%r_gas1 > 0.0_dp)
       fields%u = 0.0_dp; fields%v = 0.0_dp; fields%w = 0.0_dp
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                x = x_center(mesh, i)
                if (x <= 0.5_dp * cfg%lx) then
                   fields%rho(i, j, k) = 1.0_dp
                   fields%p(i, j, k)   = 1.0_dp
                else
                   fields%rho(i, j, k) = 0.125_dp
                   fields%p(i, j, k)   = 0.1_dp
                end if
                fields%T(i, j, k)      = fields%p(i, j, k) / (fields%rho(i, j, k) * r_eff)
                fields%energy(i, j, k) = fields%p(i, j, k) / ((gam_eff - 1.0_dp) * fields%rho(i, j, k))
                fields%rho_e(i, j, k)  = fields%rho(i, j, k) * fields%energy(i, j, k)
             end do
          end do
       end do
    else if (cfg%ic_type == IC_ACOUSTIC_PULSE) then
       ! Impulsion acoustique sphérique 3D (onde acoustique en 1/r à célérité c_s)
       p0_bg   = merge(cfg%ic_p0, 1.01325e5_dp, cfg%ic_p0 > 0.0_dp)
       t0_bg   = merge(cfg%T_ref, 300.0_dp,     cfg%T_ref > 0.0_dp)
       rho0_bg = eos_compute_density(cfg%eos1_type, cfg%rho1, cfg%chi_T1, p0_bg, t0_bg, &
                                     cfg%r_gas1, p0_bg, cfg%p_inf1, cfg%b_nasg1, cfg%gamma1, cfg%cv1)
       c_snd   = eos_compute_sound_speed(cfg%eos1_type, rho0_bg, cfg%chi_T1, p0_bg, t0_bg, &
                                         cfg%gamma1, cfg%r_gas1, cfg%p_inf1, cfg%b_nasg1)
       sig2    = max(1.0e-6_dp, cfg%ic_radius * cfg%ic_radius)
       fields%u = 0.0_dp; fields%v = 0.0_dp; fields%w = 0.0_dp
       do k = 1_ip, nz
          z = z_center(mesh, k)
          do j = 1_ip, ny
             y = y_center(mesh, j)
             do i = 1_ip, nx
                x  = x_center(mesh, i)
                r2 = (x - cfg%ic_center_x)**2 + (y - cfg%ic_center_y)**2 + (z - cfg%ic_center_z)**2
                dp_val = cfg%ic_pert_amp * exp(-r2 / sig2)
                fields%p(i, j, k)   = p0_bg + dp_val
                fields%rho(i, j, k) = max(1.0e-6_dp, rho0_bg + dp_val / max(1.0e-12_dp, c_snd * c_snd))
                if (cfg%eos1_type == EOS_IDEAL_GAS) then
                   r_eff = merge(cfg%r_gas1, 287.05_dp, cfg%r_gas1 > 0.0_dp)
                   fields%T(i, j, k) = fields%p(i, j, k) / (fields%rho(i, j, k) * r_eff)
                else
                   fields%T(i, j, k) = t0_bg
                end if
                e_int = eos_compute_internal_energy(cfg%eos1_type, fields%T(i,j,k), cfg%gamma1, &
                             cfg%r_gas1, cfg%cv1, cfg%p_inf1, cfg%b_nasg1, cfg%q_nasg1, fields%rho(i,j,k))
                fields%energy(i, j, k) = e_int
                fields%rho_e(i, j, k)  = fields%rho(i, j, k) * e_int
             end do
          end do
       end do
    else
       ! Initialisation thermodynamique générique à partir de (p, T, C, u, v, w)
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                cf = merge(min(1.0_dp, max(0.0_dp, fields%C(i, j, k))), 1.0_dp, cfg%enable_two_phase)
                uc = 0.5_dp * (fields%u(i, j, k) + fields%u(i+1, j, k))
                vc = 0.5_dp * (fields%v(i, j, k) + fields%v(i, j+1, k))
                wc = 0.5_dp * (fields%w(i, j, k) + fields%w(i, j, k+1))
                v_sq = uc*uc + vc*vc + wc*wc
                if (cfg%enable_two_phase) then
                   e_int = cf * eos_compute_internal_energy(cfg%eos1_type, fields%T(i,j,k), cfg%gamma1, &
                                cfg%r_gas1, cfg%cv1, cfg%p_inf1, cfg%b_nasg1, cfg%q_nasg1, fields%rho(i,j,k)) + &
                           (1.0_dp - cf) * eos_compute_internal_energy(cfg%eos2_type, fields%T(i,j,k), cfg%gamma2, &
                                cfg%r_gas2, cfg%cv2, cfg%p_inf2, cfg%b_nasg2, cfg%q_nasg2, fields%rho(i,j,k))
                else
                   e_int = eos_compute_internal_energy(cfg%eos1_type, fields%T(i,j,k), cfg%gamma1, &
                                cfg%r_gas1, cfg%cv1, cfg%p_inf1, cfg%b_nasg1, cfg%q_nasg1, fields%rho(i,j,k))
                end if
                fields%energy(i, j, k) = e_int + 0.5_dp * v_sq
                fields%rho_e(i, j, k)  = fields%rho(i, j, k) * fields%energy(i, j, k)
             end do
          end do
       end do
    end if

    call sync_cell_scalar_3d(mesh, fields%rho,    fields%halos)
    call sync_cell_scalar_3d(mesh, fields%p,      fields%halos)
    call sync_cell_scalar_3d(mesh, fields%T,      fields%halos)
    call sync_cell_scalar_3d(mesh, fields%energy, fields%halos)
    call sync_cell_scalar_3d(mesh, fields%rho_e,  fields%halos)
    call extrapolate_bc_scalar_3d(mesh, fields%rho)
    call extrapolate_bc_scalar_3d(mesh, fields%p)
    call extrapolate_bc_scalar_3d(mesh, fields%T)
    call extrapolate_bc_scalar_3d(mesh, fields%rho_e)

    fields%rho_old = fields%rho
    fields%p_old   = fields%p
    fields%T_old   = fields%T
    fields%T_nm1   = fields%T

    call comp3d_update_thermo_properties(fields, mesh, cfg)
  end subroutine comp3d_init_fields

  !=============================================================================
  ! Extrapolation Neumann homogène aux 6 frontières physiques (cell-centered)
  !=============================================================================
  subroutine extrapolate_bc_scalar_3d(mesh, f)
    type(mesh_3d_t), intent(in)    :: mesh
    real(dp),        intent(inout) :: f(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    integer(ip) :: nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    if (mesh%is_boundary_left)   f(0,    :, :) = f(1,  :, :)
    if (mesh%is_boundary_right)  f(nx+1, :, :) = f(nx, :, :)
    if (mesh%is_boundary_bottom) f(:, 0,    :) = f(:, 1,  :)
    if (mesh%is_boundary_top)    f(:, ny+1, :) = f(:, ny, :)
    if (mesh%is_boundary_back)   f(:, :, 0)    = f(:, :, 1)
    if (mesh%is_boundary_front)  f(:, :, nz+1) = f(:, :, nz)
  end subroutine extrapolate_bc_scalar_3d

  !=============================================================================
  ! Étape 3 (Éq. 9 Fluids 2024) : Mise à jour de chi_T par loi de mélange EOS
  !=============================================================================
  subroutine comp3d_update_thermo_properties(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: cf, c1, c2, p_pos

    if (.not. cfg%compressible .or. .not. allocated(fields%chi_T)) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             p_pos = fields%p(i, j, k)
             if (cfg%eos1_type == EOS_IDEAL_GAS .and. p_pos <= 1.0e-12_dp) p_pos = 1.0e-12_dp
             if (cfg%eos1_type == EOS_IDEAL_GAS) then
                c1 = 1.0_dp / max(1.0e-12_dp, p_pos)
             else
                c1 = eos_compute_chi_T(cfg%eos1_type, cfg%chi_T1, p_pos, fields%rho(i, j, k), &
                                       cfg%p_inf1, cfg%b_nasg1)
             end if
             if (cfg%enable_two_phase) then
                if (cfg%eos2_type == EOS_IDEAL_GAS) then
                   c2 = 1.0_dp / max(1.0e-12_dp, p_pos)
                else
                   c2 = eos_compute_chi_T(cfg%eos2_type, cfg%chi_T2, p_pos, fields%rho(i, j, k), &
                                          cfg%p_inf2, cfg%b_nasg2)
                end if
                cf = min(1.0_dp, max(0.0_dp, fields%C(i, j, k)))
                fields%chi_T(i, j, k) = cf * c1 + (1.0_dp - cf) * c2
             else
                fields%chi_T(i, j, k) = c1
             end if
          end do
       end do
    end do
    call sync_cell_scalar_3d(mesh, fields%chi_T, fields%halos)
    call extrapolate_bc_scalar_3d(mesh, fields%chi_T)
  end subroutine comp3d_update_thermo_properties

  !=============================================================================
  ! Mise à jour de la densité rho(p, T) depuis l'EOS (mode implicite bas-Mach)
  !=============================================================================
  subroutine comp3d_update_density_from_eos(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: cf, r1, r2, p_ref

    if (.not. cfg%compressible) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    p_ref = merge(cfg%ic_p0, 1.01325e5_dp, cfg%ic_p0 > 0.0_dp)

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             r1 = eos_compute_density(cfg%eos1_type, cfg%rho1, cfg%chi_T1, fields%p(i,j,k), &
                                      fields%T(i,j,k), cfg%r_gas1, p_ref, cfg%p_inf1, &
                                      cfg%b_nasg1, cfg%gamma1, cfg%cv1)
             if (cfg%enable_two_phase) then
                r2 = eos_compute_density(cfg%eos2_type, cfg%rho2, cfg%chi_T2, fields%p(i,j,k), &
                                         fields%T(i,j,k), cfg%r_gas2, p_ref, cfg%p_inf2, &
                                         cfg%b_nasg2, cfg%gamma2, cfg%cv2)
                cf = min(1.0_dp, max(0.0_dp, fields%C(i, j, k)))
                fields%rho(i, j, k) = max(1.0e-6_dp, cf * r1 + (1.0_dp - cf) * r2)
             else
                fields%rho(i, j, k) = max(1.0e-6_dp, r1)
             end if
          end do
       end do
    end do
    call sync_cell_scalar_3d(mesh, fields%rho, fields%halos)
    call extrapolate_bc_scalar_3d(mesh, fields%rho)
  end subroutine comp3d_update_density_from_eos

  !-----------------------------------------------------------------------------
  ! Opérateur divergence conservative TVD 3D pour champ cellulaire phi :
  ! div_out = div(phi * v_adv)
  !-----------------------------------------------------------------------------
  subroutine div_cell_tvd_3d(mesh, phi, ua, va, wa, lim_name, div_out)
    type(mesh_3d_t),  intent(in)    :: mesh
    real(dp),         intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),         intent(in)    :: ua(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),         intent(in)    :: va(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),         intent(in)    :: wa(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    character(len=*), intent(in)    :: lim_name
    real(dp),         intent(out)   :: div_out(1:mesh%nx_local, 1:mesh%ny_local, 1:mesh%nz_local)

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: vel, p_up, p_dn, p_uu, den, r_v, psi
    logical     :: hw, he, hs, hn, hb, hf
    real(dp), allocatable :: w2(:,:), e2(:,:), s2(:,:), n2(:,:), b2(:,:), f2(:,:)
    real(dp), allocatable :: fx(:,:,:), fy(:,:,:), fz(:,:,:)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    call extrapolate_bc_scalar_3d(mesh, phi)

    allocate(w2(0:ny+1,0:nz+1), e2(0:ny+1,0:nz+1), s2(0:nx+1,0:nz+1), n2(0:nx+1,0:nz+1))
    allocate(b2(0:nx+1,0:ny+1), f2(0:nx+1,0:ny+1))
    hw = .false.; he = .false.; hs = .false.; hn = .false.; hb = .false.; hf = .false.
    call exchange_tvd_second_ring_3d(mesh, phi, w2, e2, s2, n2, b2, f2, hw, he, hs, hn, hb, hf)

    allocate(fx(1:nx+1, 1:ny, 1:nz), fy(1:nx, 1:ny+1, 1:nz), fz(1:nx, 1:ny, 1:nz+1))

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx + 1_ip
             vel = ua(i, j, k)
             if (vel >= 0.0_dp) then
                p_up = phi(i-1, j, k); p_dn = phi(i, j, k)
                if (i >= 2_ip) then
                   p_uu = phi(max(0_ip, i-2_ip), j, k)
                else if (hw) then
                   p_uu = w2(j, k)
                else
                   p_uu = p_up
                end if
             else
                p_up = phi(i, j, k); p_dn = phi(i-1, j, k)
                if (i <= nx) then
                   p_uu = phi(min(nx+1_ip, i+1_ip), j, k)
                else if (he) then
                   p_uu = e2(j, k)
                else
                   p_uu = p_up
                end if
             end if
             psi = 0.0_dp; den = p_dn - p_up
             if (abs(den) > 1.0e-14_dp) then
                r_v = (p_up - p_uu) / den
                psi = evaluate_limiter_3d(lim_name, r_v)
             end if
             fx(i, j, k) = vel * (p_up + 0.5_dp * psi * den)
          end do
       end do
    end do

    do k = 1_ip, nz
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx
             vel = va(i, j, k)
             if (vel >= 0.0_dp) then
                p_up = phi(i, j-1, k); p_dn = phi(i, j, k)
                if (j >= 2_ip) then
                   p_uu = phi(i, max(0_ip, j-2_ip), k)
                else if (hs) then
                   p_uu = s2(i, k)
                else
                   p_uu = p_up
                end if
             else
                p_up = phi(i, j, k); p_dn = phi(i, j-1, k)
                if (j <= ny) then
                   p_uu = phi(i, min(ny+1_ip, j+1_ip), k)
                else if (hn) then
                   p_uu = n2(i, k)
                else
                   p_uu = p_up
                end if
             end if
             psi = 0.0_dp; den = p_dn - p_up
             if (abs(den) > 1.0e-14_dp) then
                r_v = (p_up - p_uu) / den
                psi = evaluate_limiter_3d(lim_name, r_v)
             end if
             fy(i, j, k) = vel * (p_up + 0.5_dp * psi * den)
          end do
       end do
    end do

    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny
          do i = 1_ip, nx
             vel = wa(i, j, k)
             if (vel >= 0.0_dp) then
                p_up = phi(i, j, k-1); p_dn = phi(i, j, k)
                if (k >= 2_ip) then
                   p_uu = phi(i, j, max(0_ip, k-2_ip))
                else if (hb) then
                   p_uu = b2(i, j)
                else
                   p_uu = p_up
                end if
             else
                p_up = phi(i, j, k); p_dn = phi(i, j, k-1)
                if (k <= nz) then
                   p_uu = phi(i, j, min(nz+1_ip, k+1_ip))
                else if (hf) then
                   p_uu = f2(i, j)
                else
                   p_uu = p_up
                end if
             end if
             psi = 0.0_dp; den = p_dn - p_up
             if (abs(den) > 1.0e-14_dp) then
                r_v = (p_up - p_uu) / den
                psi = evaluate_limiter_3d(lim_name, r_v)
             end if
             fz(i, j, k) = vel * (p_up + 0.5_dp * psi * den)
          end do
       end do
    end do

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             div_out(i, j, k) = (fx(i+1, j, k) - fx(i, j, k)) / mesh%dx + &
                                (fy(i, j+1, k) - fy(i, j, k)) / mesh%dy + &
                                (fz(i, j, k+1) - fz(i, j, k)) / mesh%dz
          end do
       end do
    end do
  end subroutine div_cell_tvd_3d

  !-----------------------------------------------------------------------------
  ! Opérateurs divergence amont borné pour les quantités de mouvement MAC u,v,w
  !-----------------------------------------------------------------------------
  pure real(dp) function upwind_flux(vel, q_l, q_r)
    real(dp), intent(in) :: vel, q_l, q_r
    upwind_flux = max(vel, 0.0_dp) * q_l + min(vel, 0.0_dp) * q_r
  end function upwind_flux

  subroutine div_mom_u_3d(mesh, qu, ua, va, wa, div_u)
    type(mesh_3d_t), intent(in)  :: mesh
    real(dp),        intent(in)  :: qu(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: ua(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: va(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: wa(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(out) :: div_u(1:mesh%nx_local+1, 1:mesh%ny_local, 1:mesh%nz_local)
    integer(ip) :: i, j, k, nx, ny, nz, u_nx
    real(dp)    :: ue, uw, vn, vs, wf, wb

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    u_nx = merge(nx + 1_ip, nx, mesh%is_boundary_right)
    div_u = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, u_nx
             if ((i == 1_ip .and. mesh%is_boundary_left) .or. &
                 (i == u_nx .and. mesh%is_boundary_right)) cycle
             ue = 0.5_dp * (ua(i, j, k) + ua(i+1, j, k))
             uw = 0.5_dp * (ua(i-1, j, k) + ua(i, j, k))
             vn = 0.5_dp * (va(i-1, j+1, k) + va(i, j+1, k))
             vs = 0.5_dp * (va(i-1, j,   k) + va(i, j,   k))
             wf = 0.5_dp * (wa(i-1, j, k+1) + wa(i, j, k+1))
             wb = 0.5_dp * (wa(i-1, j, k)   + wa(i, j, k))
             div_u(i, j, k) = (upwind_flux(ue, qu(i,j,k), qu(i+1,j,k)) - &
                               upwind_flux(uw, qu(i-1,j,k), qu(i,j,k))) / mesh%dx + &
                              (upwind_flux(vn, qu(i,j,k), qu(i,j+1,k)) - &
                               upwind_flux(vs, qu(i,j-1,k), qu(i,j,k))) / mesh%dy + &
                              (upwind_flux(wf, qu(i,j,k), qu(i,j,k+1)) - &
                               upwind_flux(wb, qu(i,j,k-1), qu(i,j,k))) / mesh%dz
          end do
       end do
    end do
  end subroutine div_mom_u_3d

  subroutine div_mom_v_3d(mesh, qv, ua, va, wa, div_v)
    type(mesh_3d_t), intent(in)  :: mesh
    real(dp),        intent(in)  :: qv(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: ua(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: va(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: wa(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(out) :: div_v(1:mesh%nx_local, 1:mesh%ny_local+1, 1:mesh%nz_local)
    integer(ip) :: i, j, k, nx, ny, nz, v_ny
    real(dp)    :: ue, uw, vn, vs, wf, wb

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    v_ny = merge(ny + 1_ip, ny, mesh%is_boundary_top)
    div_v = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, v_ny
          if ((j == 1_ip .and. mesh%is_boundary_bottom) .or. &
              (j == v_ny .and. mesh%is_boundary_top)) cycle
          do i = 1_ip, nx
             ue = 0.5_dp * (ua(i+1, j-1, k) + ua(i+1, j, k))
             uw = 0.5_dp * (ua(i,   j-1, k) + ua(i,   j, k))
             vn = 0.5_dp * (va(i, j, k) + va(i, j+1, k))
             vs = 0.5_dp * (va(i, j-1, k) + va(i, j, k))
             wf = 0.5_dp * (wa(i, j-1, k+1) + wa(i, j, k+1))
             wb = 0.5_dp * (wa(i, j-1, k)   + wa(i, j, k))
             div_v(i, j, k) = (upwind_flux(ue, qv(i,j,k), qv(i+1,j,k)) - &
                               upwind_flux(uw, qv(i-1,j,k), qv(i,j,k))) / mesh%dx + &
                              (upwind_flux(vn, qv(i,j,k), qv(i,j+1,k)) - &
                               upwind_flux(vs, qv(i,j-1,k), qv(i,j,k))) / mesh%dy + &
                              (upwind_flux(wf, qv(i,j,k), qv(i,j,k+1)) - &
                               upwind_flux(wb, qv(i,j,k-1), qv(i,j,k))) / mesh%dz
          end do
       end do
    end do
  end subroutine div_mom_v_3d

  subroutine div_mom_w_3d(mesh, qw, ua, va, wa, div_w)
    type(mesh_3d_t), intent(in)  :: mesh
    real(dp),        intent(in)  :: qw(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: ua(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: va(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(in)  :: wa(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(out) :: div_w(1:mesh%nx_local, 1:mesh%ny_local, 1:mesh%nz_local+1)
    integer(ip) :: i, j, k, nx, ny, nz, w_nz
    real(dp)    :: ue, uw, vn, vs, wf, wb

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    w_nz = merge(nz + 1_ip, nz, mesh%is_boundary_front)
    div_w = 0.0_dp
    do k = 1_ip, w_nz
       if ((k == 1_ip .and. mesh%is_boundary_back) .or. &
           (k == w_nz .and. mesh%is_boundary_front)) cycle
       do j = 1_ip, ny
          do i = 1_ip, nx
             ue = 0.5_dp * (ua(i+1, j, k-1) + ua(i+1, j, k))
             uw = 0.5_dp * (ua(i,   j, k-1) + ua(i,   j, k))
             vn = 0.5_dp * (va(i, j+1, k-1) + va(i, j+1, k))
             vs = 0.5_dp * (va(i, j,   k-1) + va(i, j,   k))
             wf = 0.5_dp * (wa(i, j, k) + wa(i, j, k+1))
             wb = 0.5_dp * (wa(i, j, k-1) + wa(i, j, k))
             div_w(i, j, k) = (upwind_flux(ue, qw(i,j,k), qw(i+1,j,k)) - &
                               upwind_flux(uw, qw(i-1,j,k), qw(i,j,k))) / mesh%dx + &
                              (upwind_flux(vn, qw(i,j,k), qw(i,j+1,k)) - &
                               upwind_flux(vs, qw(i,j-1,k), qw(i,j,k))) / mesh%dy + &
                              (upwind_flux(wf, qw(i,j,k), qw(i,j,k+1)) - &
                               upwind_flux(wb, qw(i,j,k-1), qw(i,j,k))) / mesh%dz
          end do
       end do
    end do
  end subroutine div_mom_w_3d

  !=============================================================================
  ! Étape 1 (Éq. 7a-7c Fluids 2024) : Advection inertielle SSP-RK3 conservatrice
  ! pour rho -> rho^star (= rho^{n+1}), (rho*v) -> (rho*v)^star, (rho*e) -> (rho*e)^star
  !=============================================================================
  subroutine comp3d_step_ssp_rk3_inertial(fields, mesh, cfg, dt)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    real(dp),               intent(in)    :: dt

    integer(ip) :: nx, ny, nz, u_nx, v_ny, w_nz
    real(dp), allocatable :: u0(:,:,:), v0(:,:,:), w0(:,:,:)
    real(dp), allocatable :: u1(:,:,:), v1(:,:,:), w1(:,:,:)
    real(dp), allocatable :: u2(:,:,:), v2(:,:,:), w2(:,:,:)
    real(dp), allocatable :: q0(:,:,:), q1(:,:,:), q2(:,:,:), dq(:,:,:)
    real(dp), allocatable :: qu0(:,:,:), qu1(:,:,:), qu2(:,:,:), dqu(:,:,:)
    real(dp), allocatable :: qv0(:,:,:), qv1(:,:,:), qv2(:,:,:), dqv(:,:,:)
    real(dp), allocatable :: qw0(:,:,:), qw1(:,:,:), qw2(:,:,:), dqw(:,:,:)
    character(len=16) :: lim

    if (.not. cfg%compressible .or. .not. allocated(fields%rhou_star)) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    u_nx = merge(nx + 1_ip, nx, mesh%is_boundary_right)
    v_ny = merge(ny + 1_ip, ny, mesh%is_boundary_top)
    w_nz = merge(nz + 1_ip, nz, mesh%is_boundary_front)
    lim  = "VANLEER"

    allocate(u0(0:nx+1,0:ny+1,0:nz+1), v0(0:nx+1,0:ny+1,0:nz+1), w0(0:nx+1,0:ny+1,0:nz+1))
    allocate(u1(0:nx+1,0:ny+1,0:nz+1), v1(0:nx+1,0:ny+1,0:nz+1), w1(0:nx+1,0:ny+1,0:nz+1))
    allocate(u2(0:nx+1,0:ny+1,0:nz+1), v2(0:nx+1,0:ny+1,0:nz+1), w2(0:nx+1,0:ny+1,0:nz+1))

    u0 = fields%u_old; v0 = fields%v_old; w0 = fields%w_old
    if (fields%has_nm1) then
       u1 = 2.0_dp * fields%u_old - fields%u_nm1
       v1 = 2.0_dp * fields%v_old - fields%v_nm1
       w1 = 2.0_dp * fields%w_old - fields%w_nm1
       u2 = 1.5_dp * fields%u_old - 0.5_dp * fields%u_nm1
       v2 = 1.5_dp * fields%v_old - 0.5_dp * fields%v_nm1
       w2 = 1.5_dp * fields%w_old - 0.5_dp * fields%w_nm1
    else
       u1 = u0; v1 = v0; w1 = w0
       u2 = u0; v2 = v0; w2 = w0
    end if

    ! 1. Masse volumique rho -> rho^star = rho^{n+1}
    allocate(q0(0:nx+1,0:ny+1,0:nz+1), q1(0:nx+1,0:ny+1,0:nz+1), q2(0:nx+1,0:ny+1,0:nz+1))
    allocate(dq(1:nx, 1:ny, 1:nz))
    q0 = fields%rho_old
    call sync_cell_scalar_3d(mesh, q0, fields%halos)
    call div_cell_tvd_3d(mesh, q0, u0, v0, w0, lim, dq)
    q1 = q0
    q1(1:nx,1:ny,1:nz) = max(1.0e-6_dp, q0(1:nx,1:ny,1:nz) - dt * dq)
    call sync_cell_scalar_3d(mesh, q1, fields%halos)
    call div_cell_tvd_3d(mesh, q1, u1, v1, w1, lim, dq)
    q2 = q1
    q2(1:nx,1:ny,1:nz) = max(1.0e-6_dp, 0.75_dp * q0(1:nx,1:ny,1:nz) + 0.25_dp * q1(1:nx,1:ny,1:nz) - 0.25_dp * dt * dq)
    call sync_cell_scalar_3d(mesh, q2, fields%halos)
    call div_cell_tvd_3d(mesh, q2, u2, v2, w2, lim, dq)
    fields%rho(1:nx,1:ny,1:nz) = max(1.0e-6_dp, &
         (q0(1:nx,1:ny,1:nz) + 2.0_dp * q2(1:nx,1:ny,1:nz) - 2.0_dp * dt * dq) / 3.0_dp)
    call sync_cell_scalar_3d(mesh, fields%rho, fields%halos)
    call extrapolate_bc_scalar_3d(mesh, fields%rho)

    ! 2. Quantité de mouvement (rho*u, rho*v, rho*w) -> (rho*v)^star
    allocate(qu0(0:nx+1,0:ny+1,0:nz+1), qu1(0:nx+1,0:ny+1,0:nz+1), qu2(0:nx+1,0:ny+1,0:nz+1), dqu(1:nx+1,1:ny,1:nz))
    allocate(qv0(0:nx+1,0:ny+1,0:nz+1), qv1(0:nx+1,0:ny+1,0:nz+1), qv2(0:nx+1,0:ny+1,0:nz+1), dqv(1:nx,1:ny+1,1:nz))
    allocate(qw0(0:nx+1,0:ny+1,0:nz+1), qw1(0:nx+1,0:ny+1,0:nz+1), qw2(0:nx+1,0:ny+1,0:nz+1), dqw(1:nx,1:ny,1:nz+1))

    qu0 = fields%rho_u_old * fields%u_old
    qv0 = fields%rho_v_old * fields%v_old
    qw0 = fields%rho_w_old * fields%w_old
    call sync_u_3d(mesh, qu0, fields%halos)
    call sync_v_3d(mesh, qv0, fields%halos)
    call sync_w_3d(mesh, qw0, fields%halos)

    call div_mom_u_3d(mesh, qu0, u0, v0, w0, dqu)
    qu1 = qu0; qu1(1:u_nx,1:ny,1:nz) = qu0(1:u_nx,1:ny,1:nz) - dt * dqu(1:u_nx,1:ny,1:nz)
    call sync_u_3d(mesh, qu1, fields%halos)
    call div_mom_u_3d(mesh, qu1, u1, v1, w1, dqu)
    qu2 = qu1; qu2(1:u_nx,1:ny,1:nz) = 0.75_dp * qu0(1:u_nx,1:ny,1:nz) + 0.25_dp * qu1(1:u_nx,1:ny,1:nz) &
                                     - 0.25_dp * dt * dqu(1:u_nx,1:ny,1:nz)
    call sync_u_3d(mesh, qu2, fields%halos)
    call div_mom_u_3d(mesh, qu2, u2, v2, w2, dqu)
    fields%rhou_star = qu0
    fields%rhou_star(1:u_nx,1:ny,1:nz) = (qu0(1:u_nx,1:ny,1:nz) + 2.0_dp * qu2(1:u_nx,1:ny,1:nz) - &
                                          2.0_dp * dt * dqu(1:u_nx,1:ny,1:nz)) / 3.0_dp

    call div_mom_v_3d(mesh, qv0, u0, v0, w0, dqv)
    qv1 = qv0; qv1(1:nx,1:v_ny,1:nz) = qv0(1:nx,1:v_ny,1:nz) - dt * dqv(1:nx,1:v_ny,1:nz)
    call sync_v_3d(mesh, qv1, fields%halos)
    call div_mom_v_3d(mesh, qv1, u1, v1, w1, dqv)
    qv2 = qv1; qv2(1:nx,1:v_ny,1:nz) = 0.75_dp * qv0(1:nx,1:v_ny,1:nz) + 0.25_dp * qv1(1:nx,1:v_ny,1:nz) &
                                     - 0.25_dp * dt * dqv(1:nx,1:v_ny,1:nz)
    call sync_v_3d(mesh, qv2, fields%halos)
    call div_mom_v_3d(mesh, qv2, u2, v2, w2, dqv)
    fields%rhov_star = qv0
    fields%rhov_star(1:nx,1:v_ny,1:nz) = (qv0(1:nx,1:v_ny,1:nz) + 2.0_dp * qv2(1:nx,1:v_ny,1:nz) - &
                                          2.0_dp * dt * dqv(1:nx,1:v_ny,1:nz)) / 3.0_dp

    call div_mom_w_3d(mesh, qw0, u0, v0, w0, dqw)
    qw1 = qw0; qw1(1:nx,1:ny,1:w_nz) = qw0(1:nx,1:ny,1:w_nz) - dt * dqw(1:nx,1:ny,1:w_nz)
    call sync_w_3d(mesh, qw1, fields%halos)
    call div_mom_w_3d(mesh, qw1, u1, v1, w1, dqw)
    qw2 = qw1; qw2(1:nx,1:ny,1:w_nz) = 0.75_dp * qw0(1:nx,1:ny,1:w_nz) + 0.25_dp * qw1(1:nx,1:ny,1:w_nz) &
                                     - 0.25_dp * dt * dqw(1:nx,1:ny,1:w_nz)
    call sync_w_3d(mesh, qw2, fields%halos)
    call div_mom_w_3d(mesh, qw2, u2, v2, w2, dqw)
    fields%rhow_star = qw0
    fields%rhow_star(1:nx,1:ny,1:w_nz) = (qw0(1:nx,1:ny,1:w_nz) + 2.0_dp * qw2(1:nx,1:ny,1:w_nz) - &
                                          2.0_dp * dt * dqw(1:nx,1:ny,1:w_nz)) / 3.0_dp

    ! 3. Énergie totale (rho*e) -> (rho*e)^star (si adiabatique / énergie activée)
    if (cfg%enable_energy) then
       q0 = fields%rho_e
       call sync_cell_scalar_3d(mesh, q0, fields%halos)
       call div_cell_tvd_3d(mesh, q0, u0, v0, w0, lim, dq)
       q1 = q0; q1(1:nx,1:ny,1:nz) = q0(1:nx,1:ny,1:nz) - dt * dq
       call sync_cell_scalar_3d(mesh, q1, fields%halos)
       call div_cell_tvd_3d(mesh, q1, u1, v1, w1, lim, dq)
       q2 = q1; q2(1:nx,1:ny,1:nz) = 0.75_dp * q0(1:nx,1:ny,1:nz) + 0.25_dp * q1(1:nx,1:ny,1:nz) - 0.25_dp * dt * dq
       call sync_cell_scalar_3d(mesh, q2, fields%halos)
       call div_cell_tvd_3d(mesh, q2, u2, v2, w2, lim, dq)
       fields%rhoe_star = q0
       fields%rhoe_star(1:nx,1:ny,1:nz) = (q0(1:nx,1:ny,1:nz) + 2.0_dp * q2(1:nx,1:ny,1:nz) - 2.0_dp * dt * dq) / 3.0_dp
    end if
  end subroutine comp3d_step_ssp_rk3_inertial

  !=============================================================================
  ! Étape 7 (Éq. 13 & Éq. 11 Fluids 2024) : Mise à jour de l'énergie totale
  ! (rho*e)^{n+1} et reconstruction de la température T^{n+1} via EOS
  !=============================================================================
  subroutine comp3d_update_total_energy(fields, mesh, cfg, dt)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    real(dp),               intent(in)    :: dt

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: pe, pw, pn, ps, pf, pb, div_pv, uc, vc, wc, v_sq, src_body, cf, t1, t2
    real(dp)    :: dx, dy, dz, dudx, dvdy, dwdz, dudy, dvdx, dudz, dwdx, dvdz, dwdy, div_c
    real(dp)    :: txx, tyy, tzz, txy, tyx, txz, tzx, tyz, tzy, phi_visc, lap_T, k_eff
    real(dp)    :: z_xy, e_xy, z_xz, e_xz, z_yz, e_yz, mu_c
    logical     :: use_tens, has_visc, has_cond

    if (.not. cfg%compressible .or. .not. cfg%enable_energy .or. .not. allocated(fields%rho_e)) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    use_tens = (cfg%viscous_model == VISCOUS_TENSORIAL) .and. allocated(fields%kappa_v)
    has_visc = (cfg%mu1 > 0.0_dp .or. cfg%mu2 > 0.0_dp)
    has_cond = (cfg%k_thermal > 0.0_dp)

    call sync_cell_scalar_3d(mesh, fields%p, fields%halos)
    call extrapolate_bc_scalar_3d(mesh, fields%p)
    if (has_cond) then
       call sync_cell_scalar_3d(mesh, fields%T, fields%halos)
       call extrapolate_bc_scalar_3d(mesh, fields%T)
    end if

    fields%T_nm1 = fields%T
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             pe = 0.5_dp * (fields%p(i, j, k) + fields%p(i+1, j, k)) * fields%u(i+1, j, k)
             pw = 0.5_dp * (fields%p(i-1, j, k) + fields%p(i, j, k)) * fields%u(i, j, k)
             pn = 0.5_dp * (fields%p(i, j, k) + fields%p(i, j+1, k)) * fields%v(i, j+1, k)
             ps = 0.5_dp * (fields%p(i, j-1, k) + fields%p(i, j, k)) * fields%v(i, j, k)
             pf = 0.5_dp * (fields%p(i, j, k) + fields%p(i, j, k+1)) * fields%w(i, j, k+1)
             pb = 0.5_dp * (fields%p(i, j, k-1) + fields%p(i, j, k)) * fields%w(i, j, k)
             div_pv = (pe - pw) / dx + (pn - ps) / dy + (pf - pb) / dz

             uc = 0.5_dp * (fields%u(i, j, k) + fields%u(i+1, j, k))
             vc = 0.5_dp * (fields%v(i, j, k) + fields%v(i, j+1, k))
             wc = 0.5_dp * (fields%w(i, j, k) + fields%w(i, j, k+1))
             v_sq = uc*uc + vc*vc + wc*wc

             ! Dissipation visqueuse tau : grad(v) (Newtonien ou Décomposition Tensorielle)
             phi_visc = 0.0_dp
             if (has_visc) then
                dudx  = (fields%u(i+1, j, k) - fields%u(i, j, k)) / dx
                dvdy  = (fields%v(i, j+1, k) - fields%v(i, j, k)) / dy
                dwdz  = (fields%w(i, j, k+1) - fields%w(i, j, k)) / dz
                div_c = dudx + dvdy + dwdz
                dudy  = 0.25_dp * ((fields%u(i,j+1,k) - fields%u(i,j-1,k)) + (fields%u(i+1,j+1,k) - fields%u(i+1,j-1,k))) / dy
                dvdx  = 0.25_dp * ((fields%v(i+1,j,k) - fields%v(i-1,j,k)) + (fields%v(i+1,j+1,k) - fields%v(i-1,j+1,k))) / dx
                dudz  = 0.25_dp * ((fields%u(i,j,k+1) - fields%u(i,j,k-1)) + (fields%u(i+1,j,k+1) - fields%u(i+1,j,k-1))) / dz
                dwdx  = 0.25_dp * ((fields%w(i+1,j,k) - fields%w(i-1,j,k)) + (fields%w(i+1,j,k+1) - fields%w(i-1,j,k+1))) / dx
                dvdz  = 0.25_dp * ((fields%v(i,j,k+1) - fields%v(i,j,k-1)) + (fields%v(i,j+1,k+1) - fields%v(i,j+1,k-1))) / dz
                dwdy  = 0.25_dp * ((fields%w(i,j+1,k) - fields%w(i,j-1,k)) + (fields%w(i,j+1,k+1) - fields%w(i,j-1,k+1))) / dy
                if (use_tens) then
                   txx  = fields%kappa_v(i,j,k) * dudx + fields%lambda_v(i,j,k) * div_c
                   tyy  = fields%kappa_v(i,j,k) * dvdy + fields%lambda_v(i,j,k) * div_c
                   tzz  = fields%kappa_v(i,j,k) * dwdz + fields%lambda_v(i,j,k) * div_c
                   z_xy = 0.25_dp * (fields%zeta_xy(i,j,k) + fields%zeta_xy(i+1,j,k) + &
                                     fields%zeta_xy(i,j+1,k) + fields%zeta_xy(i+1,j+1,k))
                   e_xy = 0.25_dp * (fields%eta_xy(i,j,k) + fields%eta_xy(i+1,j,k) + &
                                     fields%eta_xy(i,j+1,k) + fields%eta_xy(i+1,j+1,k))
                   z_xz = 0.25_dp * (fields%zeta_xz(i,j,k) + fields%zeta_xz(i+1,j,k) + &
                                     fields%zeta_xz(i,j,k+1) + fields%zeta_xz(i+1,j,k+1))
                   e_xz = 0.25_dp * (fields%eta_xz(i,j,k) + fields%eta_xz(i+1,j,k) + &
                                     fields%eta_xz(i,j,k+1) + fields%eta_xz(i+1,j,k+1))
                   z_yz = 0.25_dp * (fields%zeta_yz(i,j,k) + fields%zeta_yz(i,j+1,k) + &
                                     fields%zeta_yz(i,j,k+1) + fields%zeta_yz(i,j+1,k+1))
                   e_yz = 0.25_dp * (fields%eta_yz(i,j,k) + fields%eta_yz(i,j+1,k) + &
                                     fields%eta_yz(i,j,k+1) + fields%eta_yz(i,j+1,k+1))
                   txy  = (z_xy - e_xy) * dudy + e_xy * dvdx
                   tyx  = (z_xy - e_xy) * dvdx + e_xy * dudy
                   txz  = (z_xz - e_xz) * dudz + e_xz * dwdx
                   tzx  = (z_xz - e_xz) * dwdx + e_xz * dudz
                   tyz  = (z_yz - e_yz) * dvdz + e_yz * dwdy
                   tzy  = (z_yz - e_yz) * dwdy + e_yz * dvdz
                   phi_visc = max(0.0_dp, txx*dudx + tyy*dvdy + tzz*dwdz + &
                                          txy*dudy + tyx*dvdx + txz*dudz + tzx*dwdx + tyz*dvdz + tzy*dwdy)
                else
                   mu_c = fields%mu(i, j, k)
                   txx  = mu_c * (2.0_dp * dudx - (2.0_dp / 3.0_dp) * div_c)
                   tyy  = mu_c * (2.0_dp * dvdy - (2.0_dp / 3.0_dp) * div_c)
                   tzz  = mu_c * (2.0_dp * dwdz - (2.0_dp / 3.0_dp) * div_c)
                   txy  = mu_c * (dudy + dvdx)
                   txz  = mu_c * (dudz + dwdx)
                   tyz  = mu_c * (dvdz + dwdy)
                   phi_visc = max(0.0_dp, txx*dudx + tyy*dvdy + tzz*dwdz + &
                                          txy*(dudy + dvdx) + txz*(dudz + dwdx) + tyz*(dvdz + dwdy))
                end if
             end if

             ! Conduction thermique de Fourier div(k_eff grad T)
             lap_T = 0.0_dp
             if (has_cond) then
                k_eff = cfg%k_thermal
                if (allocated(fields%mu_t)) then
                   k_eff = k_eff + fields%mu_t(i, j, k) * cfg%Cp / max(0.1_dp, cfg%turbulence%Pr_t)
                end if
                lap_T = k_eff * ( &
                     (fields%T_nm1(i+1,j,k) - 2.0_dp*fields%T_nm1(i,j,k) + fields%T_nm1(i-1,j,k)) / (dx*dx) + &
                     (fields%T_nm1(i,j+1,k) - 2.0_dp*fields%T_nm1(i,j,k) + fields%T_nm1(i,j-1,k)) / (dy*dy) + &
                     (fields%T_nm1(i,j,k+1) - 2.0_dp*fields%T_nm1(i,j,k) + fields%T_nm1(i,j,k-1)) / (dz*dz) )
             end if

             src_body = fields%rho(i, j, k) * (cfg%gx * uc + cfg%gy * vc + cfg%gz * wc) + &
                        0.5_dp * (fields%fx_sigma(i,j,k) + fields%fx_sigma(i+1,j,k)) * uc + &
                        0.5_dp * (fields%fy_sigma(i,j,k) + fields%fy_sigma(i,j+1,k)) * vc + &
                        0.5_dp * (fields%fz_sigma(i,j,k) + fields%fz_sigma(i,j,k+1)) * wc

             fields%rho_e(i, j, k)  = fields%rhoe_star(i, j, k) + dt * (-div_pv + phi_visc + lap_T + src_body)
             fields%energy(i, j, k) = fields%rho_e(i, j, k) / max(1.0e-6_dp, fields%rho(i, j, k))

             t1 = eos_compute_temperature(cfg%eos1_type, fields%energy(i,j,k), v_sq, cfg%gamma1, &
                                          cfg%r_gas1, cfg%cv1, cfg%p_inf1, cfg%b_nasg1, cfg%q_nasg1, fields%rho(i,j,k))
             if (cfg%enable_two_phase) then
                t2 = eos_compute_temperature(cfg%eos2_type, fields%energy(i,j,k), v_sq, cfg%gamma2, &
                                             cfg%r_gas2, cfg%cv2, cfg%p_inf2, cfg%b_nasg2, cfg%q_nasg2, fields%rho(i,j,k))
                cf = min(1.0_dp, max(0.0_dp, fields%C(i, j, k)))
                fields%T(i, j, k) = cf * t1 + (1.0_dp - cf) * t2
             else
                fields%T(i, j, k) = t1
             end if
          end do
       end do
    end do

    call sync_cell_scalar_3d(mesh, fields%rho_e,  fields%halos)
    call sync_cell_scalar_3d(mesh, fields%energy, fields%halos)
    call sync_cell_scalar_3d(mesh, fields%T,      fields%halos)
    call extrapolate_bc_scalar_3d(mesh, fields%rho_e)
    call extrapolate_bc_scalar_3d(mesh, fields%T)
  end subroutine comp3d_update_total_energy

end module module_compressible_3d
