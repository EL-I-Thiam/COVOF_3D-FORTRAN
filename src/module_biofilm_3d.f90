!===============================================================================
! Module      : module_biofilm_3d
! Description : Modèle complet de biofilm poreux et actif 3D (Paliers B0 à B4) :
!               - B0 : Initialisation 3D (UNIFORM, LAYER, BOX, HEMISPHERE) et
!                      porosité fluide eps_f = max(eps_min, 1 - B)
!               - B1 : Perméabilité de Kozeny-Carman inv_K(B, eps_f) couplée au
!                      terme de Darcy-Brinkman 3D et amortissement LES poreux
!               - B2 : Diagnostic de consommation de substrat (cinétique Monod
!                      ou 1er ordre, module de Thiele 3D)
!               - B3 : Croissance biologique, décroissance, détachement par
!                      cisaillement et redistribution conservative FCT 3D
!                      parallèle (plafond B <= 1 - eps_min)
!               - B4 : Rhéologie non-newtonienne 3D (Herschel-Bulkley,
!                      Carreau-Yasuda) et décrochement en bloc (sloughing)
!                      par critère de von Mises 3D complet + couplage sédiments
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_biofilm_3d
  use module_precision,    only: dp, ip
  use module_constants
  use module_config,       only: config_t, kozeny_carman_inv_k, monod_consumption_coeff, &
                                 eval_herschel_bulkley_mu, eval_carreau_yasuda_mu, &
                                 eval_von_mises_stress_3d
  use module_mesh_3d,      only: mesh_3d_t, x_center, y_center, z_center, cell_volume
  use module_fields_3d,    only: flow_fields_3d_t
  use module_mpi_comm_3d,  only: sync_cell_scalar_3d, accumulate_cell_halo_3d, &
                                 global_sum, global_max
  use module_turbulence_3d, only: compute_velocity_gradient_3d
  implicit none
  private

  public :: biofilm3d_init_fields
  public :: biofilm3d_update_porous_fields
  public :: biofilm3d_apply_rheology_and_sloughing
  public :: biofilm3d_step_growth

contains

  !=============================================================================
  ! Palier B0 : Initialisation 3D du champ de fraction volumique B
  !=============================================================================
  subroutine biofilm3d_init_fields(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: x, y, z, b_max, b0, dist, del, val
    character(len=32) :: ic

    if (.not. cfg%biofilm%enabled .or. .not. allocated(fields%B)) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    b_max = max(0.0_dp, 1.0_dp - cfg%biofilm%eps_min)
    b0    = min(b_max, max(0.0_dp, cfg%biofilm%ic_eps0))
    del   = cfg%biofilm%ic_smooth_delta
    ic    = trim(adjustl(cfg%biofilm%ic_type))

    fields%B = 0.0_dp
    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny
          y = y_center(mesh, j)
          do i = 1_ip, nx
             if (fields%solid_mask(i, j, k) /= 0_ip) cycle
             x   = x_center(mesh, i)
             val = 0.0_dp

             select case (ic)
             case ("UNIFORM")
                val = b0
             case ("LAYER")
                if (del > 1.0e-12_dp) then
                   val = 0.5_dp * b0 * (1.0_dp - tanh((y - cfg%biofilm%ic_layer_thickness) / del))
                else
                   if (y <= cfg%biofilm%ic_layer_thickness) val = b0
                end if
             case ("BOX")
                if (x >= cfg%biofilm%ic_x0 .and. x <= cfg%biofilm%ic_x1 .and. &
                    y >= cfg%biofilm%ic_y0 .and. y <= cfg%biofilm%ic_y1 .and. &
                    z >= cfg%biofilm%ic_z0 .and. z <= cfg%biofilm%ic_z1) val = b0
             case ("HEMISPHERE", "SPHERE")
                dist = sqrt((x - cfg%biofilm%ic_xc)**2 + (y - cfg%biofilm%ic_yc)**2 + &
                            (z - cfg%biofilm%ic_zc)**2)
                if (del > 1.0e-12_dp) then
                   val = 0.5_dp * b0 * (1.0_dp - tanh((dist - cfg%biofilm%ic_radius) / del))
                else
                   if (dist <= cfg%biofilm%ic_radius) val = b0
                end if
             case default
                val = 0.0_dp
             end select

             fields%B(i, j, k) = min(b_max, max(0.0_dp, val))
          end do
       end do
    end do

    fields%biofilm_substrate_rate = 0.0_dp
    fields%biofilm_detached_mass  = 0.0_dp
    fields%biofilm_sloughed_mass  = 0.0_dp
    fields%biofilm_max_sigma_vm   = 0.0_dp

    call biofilm3d_update_porous_fields(fields, mesh, cfg)
  end subroutine biofilm3d_init_fields

  !=============================================================================
  ! Palier B1 : Mise à jour porosité eps_f et perméabilité inverse Kozeny-Carman
  !=============================================================================
  subroutine biofilm3d_update_porous_fields(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: b_max, b_val, e_val

    if (.not. cfg%biofilm%enabled .or. .not. allocated(fields%B)) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    b_max = max(0.0_dp, 1.0_dp - cfg%biofilm%eps_min)

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             b_val = min(b_max, max(0.0_dp, fields%B(i, j, k)))
             fields%B(i, j, k)     = b_val
             e_val                 = max(cfg%biofilm%eps_min, 1.0_dp - b_val)
             fields%eps_f(i, j, k) = e_val
             fields%inv_K(i, j, k) = kozeny_carman_inv_k(b_val, e_val, cfg%biofilm)
          end do
       end do
    end do

    call sync_cell_scalar_3d(mesh, fields%B,     fields%halos)
    call sync_cell_scalar_3d(mesh, fields%eps_f, fields%halos)
    call sync_cell_scalar_3d(mesh, fields%inv_K, fields%halos)

    if (mesh%is_boundary_left) then
       fields%B(0, :, :)     = fields%B(1, :, :)
       fields%eps_f(0, :, :) = fields%eps_f(1, :, :)
       fields%inv_K(0, :, :) = fields%inv_K(1, :, :)
    end if
    if (mesh%is_boundary_right) then
       fields%B(nx+1, :, :)     = fields%B(nx, :, :)
       fields%eps_f(nx+1, :, :) = fields%eps_f(nx, :, :)
       fields%inv_K(nx+1, :, :) = fields%inv_K(nx, :, :)
    end if
    if (mesh%is_boundary_bottom) then
       fields%B(:, 0, :)     = fields%B(:, 1, :)
       fields%eps_f(:, 0, :) = fields%eps_f(:, 1, :)
       fields%inv_K(:, 0, :) = fields%inv_K(:, 1, :)
    end if
    if (mesh%is_boundary_top) then
       fields%B(:, ny+1, :)     = fields%B(:, ny, :)
       fields%eps_f(:, ny+1, :) = fields%eps_f(:, ny, :)
       fields%inv_K(:, ny+1, :) = fields%inv_K(:, ny, :)
    end if
    if (mesh%is_boundary_back) then
       fields%B(:, :, 0)     = fields%B(:, :, 1)
       fields%eps_f(:, :, 0) = fields%eps_f(:, :, 1)
       fields%inv_K(:, :, 0) = fields%inv_K(:, :, 1)
    end if
    if (mesh%is_boundary_front) then
       fields%B(:, :, nz+1)     = fields%B(:, :, nz)
       fields%eps_f(:, :, nz+1) = fields%eps_f(:, :, nz)
       fields%inv_K(:, :, nz+1) = fields%inv_K(:, :, nz)
    end if
  end subroutine biofilm3d_update_porous_fields

  !=============================================================================
  ! Palier B4 : Rhéologie EPS 3D (Herschel-Bulkley / Carreau-Yasuda) et
  !             sloughing mécanique par critère de von Mises 3D complet
  !=============================================================================
  subroutine biofilm3d_apply_rheology_and_sloughing(fields, mesh, cfg, dt)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    real(dp),               intent(in)    :: dt

    integer(ip) :: i, j, k, a, b, nx, ny, nz
    real(dp)    :: g(3, 3), d_t(3, 3), gamma_dot, b_val, b_max, b_w, mu_eps
    real(dp)    :: sig_vm, max_vm_loc, slough_loc, slough_tot, db_sl, dvol, dt_bio
    character(len=32) :: rheo

    if (.not. cfg%biofilm%enabled .or. .not. allocated(fields%B)) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dvol   = cell_volume(mesh)
    b_max  = max(1.0e-6_dp, 1.0_dp - cfg%biofilm%eps_min)
    dt_bio = max(0.0_dp, dt) * max(1.0_dp, cfg%biofilm%time_accel)
    rheo   = trim(adjustl(cfg%biofilm%rheology_model))

    max_vm_loc = 0.0_dp
    slough_loc = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             b_val = fields%B(i, j, k)
             if (b_val <= 1.0e-8_dp .or. fields%solid_mask(i, j, k) /= 0_ip) cycle

             call compute_velocity_gradient_3d(fields, mesh, i, j, k, g)
             do b = 1_ip, 3_ip
                do a = 1_ip, 3_ip
                   d_t(a, b) = 0.5_dp * (g(a, b) + g(b, a))
                end do
             end do
             gamma_dot = sqrt(2.0_dp * max(0.0_dp, sum(d_t * d_t)))
             b_w = min(1.0_dp, b_val / b_max)

             if (rheo == "HERSCHEL_BULKLEY") then
                mu_eps = eval_herschel_bulkley_mu(gamma_dot, cfg%biofilm%eps_hb_K, cfg%biofilm%eps_hb_n, &
                                                  cfg%biofilm%eps_hb_tau_y, cfg%biofilm%eps_hb_m_reg, &
                                                  cfg%biofilm%eps_hb_gamma_min, cfg%biofilm%eps_hb_mu_max)
                fields%mu(i, j, k) = (1.0_dp - b_w) * fields%mu(i, j, k) + b_w * max(fields%mu(i, j, k), mu_eps)
             else if (rheo == "CARREAU_YASUDA") then
                mu_eps = eval_carreau_yasuda_mu(gamma_dot, cfg%biofilm%eps_cy_mu0, cfg%biofilm%eps_cy_mu_inf, &
                                                cfg%biofilm%eps_cy_lambda, cfg%biofilm%eps_cy_n, cfg%biofilm%eps_cy_a)
                fields%mu(i, j, k) = (1.0_dp - b_w) * fields%mu(i, j, k) + b_w * max(fields%mu(i, j, k), mu_eps)
             end if

             sig_vm = eval_von_mises_stress_3d(fields%mu(i, j, k), g(1,1), g(2,2), g(3,3), &
                                               g(1,2), g(2,1), g(1,3), g(3,1), g(2,3), g(3,2))
             max_vm_loc = max(max_vm_loc, sig_vm)

             if (cfg%biofilm%sigma_vm_crit > 0.0_dp .and. cfg%biofilm%k_slough > 0.0_dp .and. &
                 sig_vm > cfg%biofilm%sigma_vm_crit) then
                db_sl = min(b_val, dt_bio * cfg%biofilm%k_slough * &
                            (sig_vm / cfg%biofilm%sigma_vm_crit - 1.0_dp) * b_val)
                fields%B(i, j, k) = max(0.0_dp, b_val - db_sl)
                slough_loc = slough_loc + db_sl * cfg%biofilm%rho_bio * dvol
                if (cfg%biofilm%couple_detachment_to_sediment .and. cfg%sediment%enabled .and. &
                    allocated(fields%S)) then
                   fields%S(i, j, k) = min(cfg%sediment%S_max, fields%S(i, j, k) + &
                                           db_sl * cfg%biofilm%rho_bio / max(1.0_dp, cfg%sediment%rho_s))
                end if
             end if
          end do
       end do
    end do

    fields%biofilm_max_sigma_vm  = global_max(max_vm_loc, mesh%comm)
    slough_tot                   = global_sum(slough_loc, mesh%comm)
    fields%biofilm_sloughed_mass = fields%biofilm_sloughed_mass + slough_tot

    if (slough_tot > 0.0_dp) then
       call biofilm3d_update_porous_fields(fields, mesh, cfg)
    end if
  end subroutine biofilm3d_apply_rheology_and_sloughing

  !=============================================================================
  ! Paliers B2 & B3 : Diagnostic Monod + Croissance / Détachement + FCT 3D
  !=============================================================================
  subroutine biofilm3d_step_growth(fields, mesh, cfg, dt)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    real(dp),               intent(in)    :: dt

    integer(ip) :: i, j, k, a, b, nx, ny, nz, pass, n_nb
    real(dp)    :: dvol, dt_bio, b_max, phi_v, k_m, sub_loc, det_loc
    real(dp)    :: r_grow, r_det, db_det, g(3, 3), d_t(3, 3), gdot, tau_loc
    real(dp)    :: exc, max_exc, share
    logical     :: is_surface, nb_ok(6)
    real(dp), allocatable :: flux_in(:, :, :)

    if (.not. cfg%biofilm%enabled .or. .not. allocated(fields%B)) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dvol   = cell_volume(mesh)
    b_max  = max(1.0e-6_dp, 1.0_dp - cfg%biofilm%eps_min)
    dt_bio = max(0.0_dp, dt) * max(1.0_dp, cfg%biofilm%time_accel)

    ! Palier B2 : Taux global de consommation de substrat
    sub_loc = 0.0_dp
    if (cfg%biofilm%reaction_enabled .and. allocated(fields%phi)) then
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                phi_v = max(0.0_dp, fields%phi(i, j, k))
                k_m   = monod_consumption_coeff(phi_v, fields%B(i, j, k), cfg%biofilm)
                sub_loc = sub_loc + k_m * phi_v * dvol
             end do
          end do
       end do
    end if
    fields%biofilm_substrate_rate = global_sum(sub_loc, mesh%comm)

    if (.not. cfg%biofilm%growth_enabled) return

    ! Palier B3 : Croissance biologique + détachement pariétal
    det_loc = 0.0_dp
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (fields%B(i, j, k) <= 1.0e-12_dp .or. fields%solid_mask(i, j, k) /= 0_ip) cycle

             r_grow = 0.0_dp
             if (allocated(fields%phi)) then
                phi_v  = max(0.0_dp, fields%phi(i, j, k))
                r_grow = cfg%biofilm%mu_max * phi_v / max(1.0e-12_dp, cfg%biofilm%Ks + phi_v)
             end if

             r_det = 0.0_dp
             if (cfg%biofilm%k_det > 0.0_dp) then
                is_surface = (fields%B(i-1, j, k) < 0.05_dp) .or. (fields%B(i+1, j, k) < 0.05_dp) .or. &
                             (fields%B(i, j-1, k) < 0.05_dp) .or. (fields%B(i, j+1, k) < 0.05_dp) .or. &
                             (fields%B(i, j, k-1) < 0.05_dp) .or. (fields%B(i, j, k+1) < 0.05_dp)
                if (is_surface) then
                   call compute_velocity_gradient_3d(fields, mesh, i, j, k, g)
                   do b = 1_ip, 3_ip
                      do a = 1_ip, 3_ip
                         d_t(a, b) = 0.5_dp * (g(a, b) + g(b, a))
                      end do
                   end do
                   gdot    = sqrt(2.0_dp * max(0.0_dp, sum(d_t * d_t)))
                   tau_loc = fields%mu(i, j, k) * gdot
                   if (tau_loc > cfg%biofilm%tau_ce_bio) then
                      r_det = cfg%biofilm%k_det * (tau_loc / max(1.0e-12_dp, cfg%biofilm%tau_ce_bio) - 1.0_dp)
                   end if
                end if
             end if

             db_det = min(fields%B(i, j, k), dt_bio * r_det * fields%B(i, j, k))
             det_loc = det_loc + db_det * cfg%biofilm%rho_bio * dvol
             if (db_det > 0.0_dp .and. cfg%biofilm%couple_detachment_to_sediment .and. &
                 cfg%sediment%enabled .and. allocated(fields%S)) then
                fields%S(i, j, k) = min(cfg%sediment%S_max, fields%S(i, j, k) + &
                                        db_det * cfg%biofilm%rho_bio / max(1.0_dp, cfg%sediment%rho_s))
             end if

             fields%B(i, j, k) = max(0.0_dp, fields%B(i, j, k) + dt_bio * (r_grow - cfg%biofilm%kd) * fields%B(i, j, k) - db_det)
          end do
       end do
    end do
    fields%biofilm_detached_mass = fields%biofilm_detached_mass + global_sum(det_loc, mesh%comm)

    ! Redistribution conservative FCT 3D parallèle (plafond B <= 1 - eps_min)
    allocate(flux_in(0:nx+1, 0:ny+1, 0:nz+1))
    do pass = 1_ip, max(1_ip, cfg%biofilm%fct_max_passes)
       call sync_cell_scalar_3d(mesh, fields%B, fields%halos)
       flux_in = 0.0_dp
       max_exc = 0.0_dp
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                exc = fields%B(i, j, k) - b_max
                if (exc <= 1.0e-14_dp) cycle
                max_exc = max(max_exc, exc)
                nb_ok(1) = .not. (i == 1_ip  .and. mesh%is_boundary_left)   .and. (fields%solid_mask(i-1, j, k) == 0_ip)
                nb_ok(2) = .not. (i == nx    .and. mesh%is_boundary_right)  .and. (fields%solid_mask(i+1, j, k) == 0_ip)
                nb_ok(3) = .not. (j == 1_ip  .and. mesh%is_boundary_bottom) .and. (fields%solid_mask(i, j-1, k) == 0_ip)
                nb_ok(4) = .not. (j == ny    .and. mesh%is_boundary_top)    .and. (fields%solid_mask(i, j+1, k) == 0_ip)
                nb_ok(5) = .not. (k == 1_ip  .and. mesh%is_boundary_back)   .and. (fields%solid_mask(i, j, k-1) == 0_ip)
                nb_ok(6) = .not. (k == nz    .and. mesh%is_boundary_front)  .and. (fields%solid_mask(i, j, k+1) == 0_ip)
                n_nb = count(nb_ok)
                if (n_nb > 0_ip) then
                   share = exc / real(n_nb, dp)
                   fields%B(i, j, k) = b_max
                   if (nb_ok(1)) flux_in(i-1, j, k) = flux_in(i-1, j, k) + share
                   if (nb_ok(2)) flux_in(i+1, j, k) = flux_in(i+1, j, k) + share
                   if (nb_ok(3)) flux_in(i, j-1, k) = flux_in(i, j-1, k) + share
                   if (nb_ok(4)) flux_in(i, j+1, k) = flux_in(i, j+1, k) + share
                   if (nb_ok(5)) flux_in(i, j, k-1) = flux_in(i, j, k-1) + share
                   if (nb_ok(6)) flux_in(i, j, k+1) = flux_in(i, j, k+1) + share
                else
                   fields%B(i, j, k) = b_max
                end if
             end do
          end do
       end do
       if (global_max(max_exc, mesh%comm) <= 1.0e-12_dp) exit
       call accumulate_cell_halo_3d(mesh, flux_in)
       fields%B(1:nx, 1:ny, 1:nz) = fields%B(1:nx, 1:ny, 1:nz) + flux_in(1:nx, 1:ny, 1:nz)
    end do

    call biofilm3d_update_porous_fields(fields, mesh, cfg)
  end subroutine biofilm3d_step_growth

end module module_biofilm_3d
