!===============================================================================
! Module      : module_interface_vof_3d
! Description : Suivi d'interface diphasique VOF 3D en Fortran 2018 / MPI-3 :
!               - Initialisation 3D sous-maillée (DROPLET, BUBBLE, DAM_BREAK,
!                 RAYLEIGH_TAYLOR, ZALESAK_SPHERE, LEVEQUE_VORTEX, ...)
!               - Advection conservative WEYMOUTH_YUE 3D (6 permutations),
!                 CIAM 3D et VOF_TVD 3D (second anneau MPI)
!               - Lissage rhéologique sVOF Helmholtz 3D (PCG+GMG) & diffusif
!               - Propriétés physiques rho(Cs), mu(Cs) + arêtes harmoniques
!               - Courbure 3D (Height-Function 3x3 + div(n) 27-pts) & force
!                 capillaire CSF équilibrée (Balanced-Force) sur faces MAC
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_interface_vof_3d
  use module_precision, only: dp, ip
  use module_constants
  use module_config,    only: config_t
  use module_mesh_3d,   only: mesh_3d_t, x_center, y_center, z_center, x_face, y_face, z_face
  use module_fields_3d, only: flow_fields_3d_t
  use module_navier_stokes_3d, only: compute_face_densities_3d, compute_edge_viscosities_3d
  use module_mpi_comm_3d, only: exchange_halos_scalar_3d, apply_vof_bc_3d, &
                                exchange_tvd_second_ring_3d
  use module_linear_solvers_3d, only: solve_poisson_3d
  use module_interface_reconstruction_3d, only: interface_plane_3d_t, cut_box_volume_3d, &
                                                compute_alpha_3d, reconstruct_interface_3d, evaluate_limiter_3d
  use module_markers_3d, only: marker_cloud_3d_t, init_markers_from_vof_3d, advect_markers_rk2_3d, &
                               migrate_markers_mpi_3d, prune_and_reseed_markers_3d, &
                               compute_curvature_from_markers_3d, write_markers_vtk_3d, free_markers_3d
  implicit none
  private

  public :: global_marker_cloud_3d
  public :: set_initial_conditions_vof_3d
  public :: advect_vof_3d
  public :: smooth_svof_helmholtz_3d
  public :: smooth_diffusion_3d
  public :: update_physical_properties_3d
  public :: compute_curvature_and_csf_3d
  public :: write_vof_markers_vtk_3d
  public :: free_vof_markers_3d
  public :: reinit_vof_markers_on_restart_3d

  integer(ip),             save :: vof3d_step_counter = 0_ip
  type(marker_cloud_3d_t), save :: global_marker_cloud_3d

contains

  !-----------------------------------------------------------------------------
  ! Prédicat géométrique exact d'appartenance à la phase 1 (C=1) au point (x,y,z)
  !-----------------------------------------------------------------------------
  pure logical function point_in_phase1_3d(cfg, x, y, z) result(in1)
    type(config_t), intent(in) :: cfg
    real(dp),       intent(in) :: x, y, z
    real(dp) :: dx, dy, dz, r2, y_int, r_rad, slot_w, slot_y_max

    select case (cfg%ic_type)
    case (IC_DROPLET, IC_LEVEQUE_VORTEX)
       dx = x - cfg%ic_center_x
       dy = y - cfg%ic_center_y
       dz = z - cfg%ic_center_z
       if (cfg%ic_axis_a > 0.0_dp .and. cfg%ic_axis_b > 0.0_dp .and. cfg%ic_axis_c > 0.0_dp) then
          r2 = (dx / cfg%ic_axis_a) ** 2 + (dy / cfg%ic_axis_b) ** 2 + (dz / cfg%ic_axis_c) ** 2
          in1 = (r2 <= 1.0_dp)
       else
          in1 = (dx*dx + dy*dy + dz*dz <= cfg%ic_radius * cfg%ic_radius)
       end if

    case (IC_BUBBLE, IC_CYLINDER)
       dx = x - cfg%ic_center_x
       dy = y - cfg%ic_center_y
       dz = z - cfg%ic_center_z
       if (cfg%ic_axis_a > 0.0_dp .and. cfg%ic_axis_b > 0.0_dp .and. cfg%ic_axis_c > 0.0_dp) then
          r2 = (dx / cfg%ic_axis_a) ** 2 + (dy / cfg%ic_axis_b) ** 2 + (dz / cfg%ic_axis_c) ** 2
          in1 = (r2 > 1.0_dp)
       else
          in1 = (dx*dx + dy*dy + dz*dz > cfg%ic_radius * cfg%ic_radius)
       end if

    case (IC_ZALESAK_SPHERE)
       dx = x - cfg%ic_center_x
       dy = y - cfg%ic_center_y
       dz = z - cfg%ic_center_z
       r_rad = cfg%ic_radius
       slot_w = 0.30_dp * r_rad
       slot_y_max = cfg%ic_center_y + 0.50_dp * r_rad
       if (dx*dx + dy*dy + dz*dz <= r_rad * r_rad) then
          in1 = .not. (abs(dx) <= 0.5_dp * slot_w .and. y <= slot_y_max)
       else
          in1 = .false.
       end if

    case (IC_DAM_BREAK)
       in1 = (x >= cfg%ic_box_x0 .and. x <= cfg%ic_box_x1 .and. &
              y >= cfg%ic_box_y0 .and. y <= cfg%ic_box_y1 .and. &
              z >= cfg%ic_box_z0 .and. z <= cfg%ic_box_z1)

    case (IC_RAYLEIGH_TAYLOR)
       y_int = cfg%ic_center_y + cfg%ic_pert_amp * &
               cos(2.0_dp * PI * cfg%ic_pert_k * x / max(1.0e-12_dp, cfg%lx)) * &
               cos(2.0_dp * PI * cfg%ic_pert_k * z / max(1.0e-12_dp, cfg%lz))
       in1 = (y >= y_int)

    case (IC_LIQUID_SHEET)
       in1 = (abs(y - cfg%ic_center_y) <= 0.5_dp * cfg%ic_thickness)

    case (IC_VISCOUS_JET)
       dx = x - cfg%ic_center_x
       dz = z - cfg%ic_center_z
       in1 = (dx*dx + dz*dz <= (0.5_dp * cfg%ic_jet_width) ** 2 .and. &
              y >= cfg%ly - cfg%ic_jet_width)

    case default
       in1 = .true.
    end select
  end function point_in_phase1_3d

  !=============================================================================
  ! Routine : set_initial_conditions_vof_3d
  ! Rôle    : Initialise la fraction volumique C par sous-maillage adaptatif 8^3
  !           (512 sous-cellules sur la bande d'interface) + halos & CL VOF.
  !=============================================================================
  subroutine set_initial_conditions_vof_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip), parameter :: NSUB = 8_ip
    integer(ip), parameter :: NSUB_S = 4_ip
    integer(ip) :: i, j, k, si, sj, sk, nx, ny, nz, cnt, c_corners
    real(dp)    :: x0, x1, y0, y1, z0, z1, xs, ys, zs, sdx, sdy, sdz
    real(dp)    :: sx0, sx1, sy0, sy1, sz0, sz1, rx, ry, rz, rr, phi_v, v_acc, al_s
    real(dp)    :: nx_s, ny_s, nz_s, sgn_s, ax_a, ax_b, ax_c
    real(dp)    :: dx_min, dy_min, dz_min, dx_max, dy_max, dz_max, r2_min, r2_max
    logical     :: is_smooth_sphere

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    sdx = mesh%dx / real(NSUB, dp)
    sdy = mesh%dy / real(NSUB, dp)
    sdz = mesh%dz / real(NSUB, dp)
    is_smooth_sphere = (cfg%ic_type == IC_DROPLET .or. cfg%ic_type == IC_LEVEQUE_VORTEX .or. &
                        cfg%ic_type == IC_BUBBLE  .or. cfg%ic_type == IC_CYLINDER)

    if (cfg%ic_type == IC_UNIFORM) then
       fields%C = 1.0_dp
    else
       do k = 1_ip, nz
          z0 = z_face(mesh, k); z1 = z_face(mesh, k + 1_ip)
          do j = 1_ip, ny
             y0 = y_face(mesh, j); y1 = y_face(mesh, j + 1_ip)
             do i = 1_ip, nx
                x0 = x_face(mesh, i); x1 = x_face(mesh, i + 1_ip)

                if (is_smooth_sphere) then
                   sgn_s = merge(-1.0_dp, 1.0_dp, cfg%ic_type == IC_BUBBLE .or. cfg%ic_type == IC_CYLINDER)
                   if (cfg%ic_axis_a > 0.0_dp .and. cfg%ic_axis_b > 0.0_dp .and. cfg%ic_axis_c > 0.0_dp) then
                      ax_a = cfg%ic_axis_a; ax_b = cfg%ic_axis_b; ax_c = cfg%ic_axis_c
                   else
                      ax_a = cfg%ic_radius; ax_b = cfg%ic_radius; ax_c = cfg%ic_radius
                   end if
                   ! Test exact boîte-ellipsoïde : aucun cas effleuré manqué !
                   dx_min = max(0.0_dp, max(x0 - cfg%ic_center_x, cfg%ic_center_x - x1)) / ax_a
                   dy_min = max(0.0_dp, max(y0 - cfg%ic_center_y, cfg%ic_center_y - y1)) / ax_b
                   dz_min = max(0.0_dp, max(z0 - cfg%ic_center_z, cfg%ic_center_z - z1)) / ax_c
                   dx_max = max(abs(x0 - cfg%ic_center_x), abs(x1 - cfg%ic_center_x)) / ax_a
                   dy_max = max(abs(y0 - cfg%ic_center_y), abs(y1 - cfg%ic_center_y)) / ax_b
                   dz_max = max(abs(z0 - cfg%ic_center_z), abs(z1 - cfg%ic_center_z)) / ax_c
                   r2_min = dx_min*dx_min + dy_min*dy_min + dz_min*dz_min
                   r2_max = dx_max*dx_max + dy_max*dy_max + dz_max*dz_max

                   if (r2_min >= 1.0_dp) then
                      fields%C(i, j, k) = merge(1.0_dp, 0.0_dp, sgn_s < 0.0_dp)
                   else if (r2_max <= 1.0_dp) then
                      fields%C(i, j, k) = merge(0.0_dp, 1.0_dp, sgn_s < 0.0_dp)
                   else
                      ! Quadrature PLIC locale sur 4^3 sous-cubes : précision O((h/4)^2)
                      v_acc = 0.0_dp
                      do sk = 0_ip, NSUB_S - 1_ip
                         sz0 = z0 + real(sk, dp) * (mesh%dz / real(NSUB_S, dp))
                         sz1 = sz0 + mesh%dz / real(NSUB_S, dp)
                         zs  = 0.5_dp * (sz0 + sz1)
                         do sj = 0_ip, NSUB_S - 1_ip
                            sy0 = y0 + real(sj, dp) * (mesh%dy / real(NSUB_S, dp))
                            sy1 = sy0 + mesh%dy / real(NSUB_S, dp)
                            ys  = 0.5_dp * (sy0 + sy1)
                            do si = 0_ip, NSUB_S - 1_ip
                               sx0 = x0 + real(si, dp) * (mesh%dx / real(NSUB_S, dp))
                               sx1 = sx0 + mesh%dx / real(NSUB_S, dp)
                               xs  = 0.5_dp * (sx0 + sx1)
                               rx = (xs - cfg%ic_center_x) / ax_a
                               ry = (ys - cfg%ic_center_y) / ax_b
                               rz = (zs - cfg%ic_center_z) / ax_c
                               rr = sqrt(rx*rx + ry*ry + rz*rz)
                               if (rr > 1.0e-14_dp) then
                                  nx_s = rx / ax_a; ny_s = ry / ax_b; nz_s = rz / ax_c
                                  phi_v = 0.5_dp * (rr*rr - 1.0_dp) / sqrt(nx_s*nx_s + ny_s*ny_s + nz_s*nz_s)
                                  rr    = sqrt(nx_s*nx_s + ny_s*ny_s + nz_s*nz_s)
                                  nx_s  = sgn_s * nx_s / rr
                                  ny_s  = sgn_s * ny_s / rr
                                  nz_s  = sgn_s * nz_s / rr
                                  al_s  = sgn_s * phi_v - (nx_s * xs + ny_s * ys + nz_s * zs)
                                  v_acc = v_acc + cut_box_volume_3d(sx0, sx1, sy0, sy1, sz0, sz1, &
                                                                    nx_s, ny_s, nz_s, al_s)
                               else if (sgn_s > 0.0_dp) then
                                  v_acc = v_acc + (sx1 - sx0) * (sy1 - sy0) * (sz1 - sz0)
                               end if
                            end do
                         end do
                      end do
                      fields%C(i, j, k) = max(0.0_dp, min(1.0_dp, v_acc / (mesh%dx * mesh%dy * mesh%dz)))
                   end if
                else
                   ! Test rapide aux 8 sommets + centre pour formes générales
                   c_corners = 0_ip
                   if (point_in_phase1_3d(cfg, x0, y0, z0)) c_corners = c_corners + 1_ip
                   if (point_in_phase1_3d(cfg, x1, y0, z0)) c_corners = c_corners + 1_ip
                   if (point_in_phase1_3d(cfg, x0, y1, z0)) c_corners = c_corners + 1_ip
                   if (point_in_phase1_3d(cfg, x1, y1, z0)) c_corners = c_corners + 1_ip
                   if (point_in_phase1_3d(cfg, x0, y0, z1)) c_corners = c_corners + 1_ip
                   if (point_in_phase1_3d(cfg, x1, y0, z1)) c_corners = c_corners + 1_ip
                   if (point_in_phase1_3d(cfg, x0, y1, z1)) c_corners = c_corners + 1_ip
                   if (point_in_phase1_3d(cfg, x1, y1, z1)) c_corners = c_corners + 1_ip
                   if (point_in_phase1_3d(cfg, 0.5_dp*(x0+x1), 0.5_dp*(y0+y1), 0.5_dp*(z0+z1))) &
                        c_corners = c_corners + 1_ip

                   if (c_corners == 0_ip) then
                      fields%C(i, j, k) = 0.0_dp
                   else if (c_corners == 9_ip) then
                      fields%C(i, j, k) = 1.0_dp
                   else
                      cnt = 0_ip
                      do sk = 0_ip, NSUB - 1_ip
                         zs = z0 + (real(sk, dp) + 0.5_dp) * sdz
                         do sj = 0_ip, NSUB - 1_ip
                            ys = y0 + (real(sj, dp) + 0.5_dp) * sdy
                            do si = 0_ip, NSUB - 1_ip
                               xs = x0 + (real(si, dp) + 0.5_dp) * sdx
                               if (point_in_phase1_3d(cfg, xs, ys, zs)) cnt = cnt + 1_ip
                            end do
                         end do
                      end do
                      fields%C(i, j, k) = real(cnt, dp) / real(NSUB * NSUB * NSUB, dp)
                   end if
                end if
             end do
          end do
       end do
    end if

    call exchange_halos_scalar_3d(fields%C, mesh, fields%halos)
    call apply_vof_bc_3d(fields, mesh, cfg)
    fields%C_s     = fields%C
    fields%C_tilde = fields%C
    if (cfg%use_markers) then
       call init_markers_from_vof_3d(global_marker_cloud_3d, mesh, cfg, fields)
    end if
  end subroutine set_initial_conditions_vof_3d

  !-----------------------------------------------------------------------------
  ! Balayage unidirectionnel PLIC 3D selon l'axe dir (1=X, 2=Y, 3=Z)
  ! Mode weymouth_yue=.true. : ajoute le terme de dilatation C_d * dt * du/dx
  !-----------------------------------------------------------------------------
  subroutine sweep_plic_1d_3d(fields, mesh, cfg, dt, dir, use_wy, c_d)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    real(dp),               intent(in)    :: dt
    integer(ip),            intent(in)    :: dir
    logical,                intent(in)    :: use_wy
    real(dp),               intent(in)    :: c_d(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: dx, dy, dz, v_box, x0, x1, y0, y1, z0, z1
    real(dp)    :: vel, dist, f_val, c_up, div_1d, c_new
    real(dp)    :: c_loc(-1:1, -1:1, -1:1)
    type(interface_plane_3d_t) :: pl
    real(dp), allocatable :: nx_p(:,:,:), ny_p(:,:,:), nz_p(:,:,:), al_p(:,:,:)
    real(dp), allocatable :: flux(:,:,:)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    v_box = dx * dy * dz

    call exchange_halos_scalar_3d(fields%C, mesh, fields%halos)
    call apply_vof_bc_3d(fields, mesh, cfg)

    ! Reconstruction des plans PLIC sur la zone (1:nx, 1:ny, 1:nz) puis échange halos des plans
    allocate(nx_p(0:nx+1, 0:ny+1, 0:nz+1), ny_p(0:nx+1, 0:ny+1, 0:nz+1))
    allocate(nz_p(0:nx+1, 0:ny+1, 0:nz+1), al_p(0:nx+1, 0:ny+1, 0:nz+1))
    nx_p = 0.0_dp; ny_p = 0.0_dp; nz_p = 0.0_dp; al_p = 0.0_dp

    do k = 1_ip, nz
       z0 = z_face(mesh, k); z1 = z_face(mesh, k + 1_ip)
       do j = 1_ip, ny
          y0 = y_face(mesh, j); y1 = y_face(mesh, j + 1_ip)
          do i = 1_ip, nx
             if (fields%C(i, j, k) > 1.0e-10_dp .and. fields%C(i, j, k) < 1.0_dp - 1.0e-10_dp) then
                x0 = x_face(mesh, i); x1 = x_face(mesh, i + 1_ip)
                c_loc(-1:1, -1:1, -1:1) = fields%C(i-1:i+1, j-1:j+1, k-1:k+1)
                if (cfg%use_markers .and. cfg%marker_normals_plic .and. &
                    allocated(fields%has_marker_normal)) then
                   if (fields%has_marker_normal(i, j, k)) then
                      pl%nx = -fields%marker_nx(i, j, k)
                      pl%ny = -fields%marker_ny(i, j, k)
                      pl%nz = -fields%marker_nz(i, j, k)
                      pl%alpha = compute_alpha_3d(x0, x1, y0, y1, z0, z1, &
                                                  pl%nx, pl%ny, pl%nz, fields%C(i, j, k))
                   else
                      pl = reconstruct_interface_3d(cfg%reconstruction_method, c_loc, x0, x1, y0, y1, z0, z1)
                   end if
                else
                   pl = reconstruct_interface_3d(cfg%reconstruction_method, c_loc, x0, x1, y0, y1, z0, z1)
                end if
                nx_p(i, j, k) = pl%nx; ny_p(i, j, k) = pl%ny; nz_p(i, j, k) = pl%nz
                ! Stockage en coordonnées locales relatives au coin (x0, y0, z0)
                ! pour invariance lors de l'échange MPI (notamment bords périodiques)
                al_p(i, j, k) = pl%alpha + pl%nx * x0 + pl%ny * y0 + pl%nz * z0
             end if
          end do
       end do
    end do

    call exchange_halos_scalar_3d(nx_p, mesh, fields%halos)
    call exchange_halos_scalar_3d(ny_p, mesh, fields%halos)
    call exchange_halos_scalar_3d(nz_p, mesh, fields%halos)
    call exchange_halos_scalar_3d(al_p, mesh, fields%halos)

    select case (dir)
    case (1_ip) ! Balayage X
       allocate(flux(1:nx+1, 1:ny, 1:nz), source=0.0_dp)
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx + 1_ip
                vel = fields%u(i, j, k)
                if (vel >= 0.0_dp) then
                   c_up = fields%C(i - 1_ip, j, k)
                   dist = min(dx, vel * dt)
                   if (c_up <= 1.0e-10_dp) then
                      f_val = 0.0_dp
                   else if (c_up >= 1.0_dp - 1.0e-10_dp) then
                      f_val = dist * dy * dz
                   else
                      f_val = cut_box_volume_3d(dx - dist, dx, 0.0_dp, dy, 0.0_dp, dz, &
                                                nx_p(i-1,j,k), ny_p(i-1,j,k), nz_p(i-1,j,k), al_p(i-1,j,k))
                   end if
                   flux(i, j, k) = f_val
                else
                   c_up = fields%C(i, j, k)
                   dist = min(dx, -vel * dt)
                   if (c_up <= 1.0e-10_dp) then
                      f_val = 0.0_dp
                   else if (c_up >= 1.0_dp - 1.0e-10_dp) then
                      f_val = dist * dy * dz
                   else
                      f_val = cut_box_volume_3d(0.0_dp, dist, 0.0_dp, dy, 0.0_dp, dz, &
                                                nx_p(i,j,k), ny_p(i,j,k), nz_p(i,j,k), al_p(i,j,k))
                   end if
                   flux(i, j, k) = -f_val
                end if
             end do
          end do
       end do

       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                div_1d = (fields%u(i+1, j, k) - fields%u(i, j, k)) * dt / dx
                if (use_wy) then
                   c_new = fields%C(i, j, k) - (flux(i+1, j, k) - flux(i, j, k)) / v_box + c_d(i, j, k) * div_1d
                else
                   c_new = (fields%C(i, j, k) - (flux(i+1, j, k) - flux(i, j, k)) / v_box) / &
                           max(1.0e-6_dp, 1.0_dp - div_1d)
                end if
                fields%C(i, j, k) = max(0.0_dp, min(1.0_dp, c_new))
             end do
          end do
       end do

    case (2_ip) ! Balayage Y
       allocate(flux(1:nx, 1:ny+1, 1:nz), source=0.0_dp)
       do k = 1_ip, nz
          do j = 1_ip, ny + 1_ip
             do i = 1_ip, nx
                vel = fields%v(i, j, k)
                if (vel >= 0.0_dp) then
                   c_up = fields%C(i, j - 1_ip, k)
                   dist = min(dy, vel * dt)
                   if (c_up <= 1.0e-10_dp) then
                      f_val = 0.0_dp
                   else if (c_up >= 1.0_dp - 1.0e-10_dp) then
                      f_val = dx * dist * dz
                   else
                      f_val = cut_box_volume_3d(0.0_dp, dx, dy - dist, dy, 0.0_dp, dz, &
                                                nx_p(i,j-1,k), ny_p(i,j-1,k), nz_p(i,j-1,k), al_p(i,j-1,k))
                   end if
                   flux(i, j, k) = f_val
                else
                   c_up = fields%C(i, j, k)
                   dist = min(dy, -vel * dt)
                   if (c_up <= 1.0e-10_dp) then
                      f_val = 0.0_dp
                   else if (c_up >= 1.0_dp - 1.0e-10_dp) then
                      f_val = dx * dist * dz
                   else
                      f_val = cut_box_volume_3d(0.0_dp, dx, 0.0_dp, dist, 0.0_dp, dz, &
                                                nx_p(i,j,k), ny_p(i,j,k), nz_p(i,j,k), al_p(i,j,k))
                   end if
                   flux(i, j, k) = -f_val
                end if
             end do
          end do
       end do

       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                div_1d = (fields%v(i, j+1, k) - fields%v(i, j, k)) * dt / dy
                if (use_wy) then
                   c_new = fields%C(i, j, k) - (flux(i, j+1, k) - flux(i, j, k)) / v_box + c_d(i, j, k) * div_1d
                else
                   c_new = (fields%C(i, j, k) - (flux(i, j+1, k) - flux(i, j, k)) / v_box) / &
                           max(1.0e-6_dp, 1.0_dp - div_1d)
                end if
                fields%C(i, j, k) = max(0.0_dp, min(1.0_dp, c_new))
             end do
          end do
       end do

    case default ! Balayage Z
       allocate(flux(1:nx, 1:ny, 1:nz+1), source=0.0_dp)
       do k = 1_ip, nz + 1_ip
          do j = 1_ip, ny
             do i = 1_ip, nx
                vel = fields%w(i, j, k)
                if (vel >= 0.0_dp) then
                   c_up = fields%C(i, j, k - 1_ip)
                   dist = min(dz, vel * dt)
                   if (c_up <= 1.0e-10_dp) then
                      f_val = 0.0_dp
                   else if (c_up >= 1.0_dp - 1.0e-10_dp) then
                      f_val = dx * dy * dist
                   else
                      f_val = cut_box_volume_3d(0.0_dp, dx, 0.0_dp, dy, dz - dist, dz, &
                                                nx_p(i,j,k-1), ny_p(i,j,k-1), nz_p(i,j,k-1), al_p(i,j,k-1))
                   end if
                   flux(i, j, k) = f_val
                else
                   c_up = fields%C(i, j, k)
                   dist = min(dz, -vel * dt)
                   if (c_up <= 1.0e-10_dp) then
                      f_val = 0.0_dp
                   else if (c_up >= 1.0_dp - 1.0e-10_dp) then
                      f_val = dx * dy * dist
                   else
                      f_val = cut_box_volume_3d(0.0_dp, dx, 0.0_dp, dy, 0.0_dp, dist, &
                                                nx_p(i,j,k), ny_p(i,j,k), nz_p(i,j,k), al_p(i,j,k))
                   end if
                   flux(i, j, k) = -f_val
                end if
             end do
          end do
       end do

       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                div_1d = (fields%w(i, j, k+1) - fields%w(i, j, k)) * dt / dz
                if (use_wy) then
                   c_new = fields%C(i, j, k) - (flux(i, j, k+1) - flux(i, j, k)) / v_box + c_d(i, j, k) * div_1d
                else
                   c_new = (fields%C(i, j, k) - (flux(i, j, k+1) - flux(i, j, k)) / v_box) / &
                           max(1.0e-6_dp, 1.0_dp - div_1d)
                end if
                fields%C(i, j, k) = max(0.0_dp, min(1.0_dp, c_new))
             end do
          end do
       end do
    end select
  end subroutine sweep_plic_1d_3d

  !-----------------------------------------------------------------------------
  ! Advection VOF-TVD 3D (avec second anneau MPI)
  !-----------------------------------------------------------------------------
  subroutine advect_vof_tvd_3d(fields, mesh, cfg, dt)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    real(dp),               intent(in)    :: dt

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: vel, c_up, c_dn, c_uu, denom, r_val, psi, c_face
    logical     :: has_w, has_e, has_s, has_n, has_b, has_f
    real(dp), allocatable :: c_w2(:,:), c_e2(:,:), c_s2(:,:), c_n2(:,:), c_b2(:,:), c_f2(:,:)
    real(dp), allocatable :: fx(:,:,:), fy(:,:,:), fz(:,:,:)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    call exchange_halos_scalar_3d(fields%C, mesh, fields%halos)
    call apply_vof_bc_3d(fields, mesh, cfg)

    allocate(c_w2(0:ny+1, 0:nz+1), c_e2(0:ny+1, 0:nz+1))
    allocate(c_s2(0:nx+1, 0:nz+1), c_n2(0:nx+1, 0:nz+1))
    allocate(c_b2(0:nx+1, 0:ny+1), c_f2(0:nx+1, 0:ny+1))
    call exchange_tvd_second_ring_3d(mesh, fields%C, c_w2, c_e2, c_s2, c_n2, c_b2, c_f2, &
                                     has_w, has_e, has_s, has_n, has_b, has_f)

    allocate(fx(1:nx+1, 1:ny, 1:nz), fy(1:nx, 1:ny+1, 1:nz), fz(1:nx, 1:ny, 1:nz+1))

    ! Flux X
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx + 1_ip
             vel = fields%u(i, j, k)
             if (vel >= 0.0_dp) then
                c_up = fields%C(i-1, j, k); c_dn = fields%C(i, j, k)
                if (i - 2_ip >= 0_ip) then
                   c_uu = fields%C(i-2, j, k)
                else if (has_w) then
                   c_uu = c_w2(j, k)
                else
                   c_uu = c_up
                end if
             else
                c_up = fields%C(i, j, k); c_dn = fields%C(i-1, j, k)
                if (i + 1_ip <= nx + 1_ip) then
                   c_uu = fields%C(i+1, j, k)
                else if (has_e) then
                   c_uu = c_e2(j, k)
                else
                   c_uu = c_up
                end if
             end if
             denom = c_dn - c_up
             if (abs(denom) > 1.0e-12_dp) then
                r_val = (c_up - c_uu) / denom
                psi   = evaluate_limiter_3d(cfg%tvd_limiter, r_val)
             else
                psi   = 0.0_dp
             end if
             c_face = max(0.0_dp, min(1.0_dp, c_up + 0.5_dp * psi * denom))
             fx(i, j, k) = vel * c_face
          end do
       end do
    end do

    ! Flux Y
    do k = 1_ip, nz
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx
             vel = fields%v(i, j, k)
             if (vel >= 0.0_dp) then
                c_up = fields%C(i, j-1, k); c_dn = fields%C(i, j, k)
                if (j - 2_ip >= 0_ip) then
                   c_uu = fields%C(i, j-2, k)
                else if (has_s) then
                   c_uu = c_s2(i, k)
                else
                   c_uu = c_up
                end if
             else
                c_up = fields%C(i, j, k); c_dn = fields%C(i, j-1, k)
                if (j + 1_ip <= ny + 1_ip) then
                   c_uu = fields%C(i, j+1, k)
                else if (has_n) then
                   c_uu = c_n2(i, k)
                else
                   c_uu = c_up
                end if
             end if
             denom = c_dn - c_up
             if (abs(denom) > 1.0e-12_dp) then
                r_val = (c_up - c_uu) / denom
                psi   = evaluate_limiter_3d(cfg%tvd_limiter, r_val)
             else
                psi   = 0.0_dp
             end if
             c_face = max(0.0_dp, min(1.0_dp, c_up + 0.5_dp * psi * denom))
             fy(i, j, k) = vel * c_face
          end do
       end do
    end do

    ! Flux Z
    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny
          do i = 1_ip, nx
             vel = fields%w(i, j, k)
             if (vel >= 0.0_dp) then
                c_up = fields%C(i, j, k-1); c_dn = fields%C(i, j, k)
                if (k - 2_ip >= 0_ip) then
                   c_uu = fields%C(i, j, k-2)
                else if (has_b) then
                   c_uu = c_b2(i, j)
                else
                   c_uu = c_up
                end if
             else
                c_up = fields%C(i, j, k); c_dn = fields%C(i, j, k-1)
                if (k + 1_ip <= nz + 1_ip) then
                   c_uu = fields%C(i, j, k+1)
                else if (has_f) then
                   c_uu = c_f2(i, j)
                else
                   c_uu = c_up
                end if
             end if
             denom = c_dn - c_up
             if (abs(denom) > 1.0e-12_dp) then
                r_val = (c_up - c_uu) / denom
                psi   = evaluate_limiter_3d(cfg%tvd_limiter, r_val)
             else
                psi   = 0.0_dp
             end if
             c_face = max(0.0_dp, min(1.0_dp, c_up + 0.5_dp * psi * denom))
             fz(i, j, k) = vel * c_face
          end do
       end do
    end do

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             fields%C(i, j, k) = max(0.0_dp, min(1.0_dp, fields%C(i, j, k) - dt * ( &
                  (fx(i+1,j,k) - fx(i,j,k)) / mesh%dx + &
                  (fy(i,j+1,k) - fy(i,j,k)) / mesh%dy + &
                  (fz(i,j,k+1) - fz(i,j,k)) / mesh%dz)))
          end do
       end do
    end do
  end subroutine advect_vof_tvd_3d

  !=============================================================================
  ! Routine : advect_vof_3d
  ! Rôle    : Advection conservative 3D (WEYMOUTH_YUE 3D par défaut, CIAM, TVD)
  !           avec permutation cyclique des 6 ordres (XYZ, YZX, ZXY, XZY, YXZ, ZYX).
  !=============================================================================
  subroutine advect_vof_3d(fields, mesh, cfg, dt)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    real(dp),               intent(in)    :: dt

    integer(ip), parameter :: PERMS(3, 6) = reshape([ &
         1_ip, 2_ip, 3_ip, &
         2_ip, 3_ip, 1_ip, &
         3_ip, 1_ip, 2_ip, &
         1_ip, 3_ip, 2_ip, &
         2_ip, 1_ip, 3_ip, &
         3_ip, 2_ip, 1_ip ], [3, 6])

    integer(ip) :: perm_id, s, nx, ny, nz
    logical     :: use_wy
    real(dp), allocatable :: c_d(:, :, :)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    if (trim(adjustl(cfg%advection_method)) == "VOF_TVD") then
       call advect_vof_tvd_3d(fields, mesh, cfg, dt)
    else
       use_wy = (trim(adjustl(cfg%advection_method)) /= "CIAM")
       allocate(c_d(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
       where (fields%C > 0.5_dp) c_d = 1.0_dp

       perm_id = mod(vof3d_step_counter, 6_ip) + 1_ip
       vof3d_step_counter = vof3d_step_counter + 1_ip

       do s = 1_ip, 3_ip
          call sweep_plic_1d_3d(fields, mesh, cfg, dt, PERMS(s, perm_id), use_wy, c_d)
       end do
    end if

    call exchange_halos_scalar_3d(fields%C, mesh, fields%halos)
    call apply_vof_bc_3d(fields, mesh, cfg)

    if (cfg%use_markers) then
       call advect_markers_rk2_3d(global_marker_cloud_3d, mesh, cfg, fields, dt)
       call migrate_markers_mpi_3d(global_marker_cloud_3d, mesh, cfg)
       call prune_and_reseed_markers_3d(global_marker_cloud_3d, mesh, cfg, fields)
       call compute_curvature_from_markers_3d(global_marker_cloud_3d, mesh, cfg, fields)
    end if
  end subroutine advect_vof_3d

  !=============================================================================
  ! Routine : smooth_svof_helmholtz_3d
  ! Rôle    : Filtre de Helmholtz 3D (I - D * Delta) C_s = C résolu par PCG+GMG
  !=============================================================================
  subroutine smooth_svof_helmholtz_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, nx, ny, nz, iters
    real(dp)    :: d_filt, cx, cy, cz
    real(dp), allocatable :: aW(:,:,:), aE(:,:,:), aS(:,:,:), aN(:,:,:), aB(:,:,:), aF(:,:,:), aP(:,:,:)
    real(dp), allocatable :: rhs(:,:,:)

    if (.not. cfg%enable_svof_smoothing) then
       fields%C_s = fields%C
       return
    end if

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    d_filt = cfg%svof_filter_width * (mesh%dx * mesh%dy * mesh%dz) ** (2.0_dp / 3.0_dp)
    cx = d_filt / (mesh%dx * mesh%dx)
    cy = d_filt / (mesh%dy * mesh%dy)
    cz = d_filt / (mesh%dz * mesh%dz)

    allocate(aW(nx,ny,nz), aE(nx,ny,nz), aS(nx,ny,nz), aN(nx,ny,nz), aB(nx,ny,nz), aF(nx,ny,nz), aP(nx,ny,nz))
    allocate(rhs(nx,ny,nz))
    aW = 0.0_dp; aE = 0.0_dp; aS = 0.0_dp; aN = 0.0_dp; aB = 0.0_dp; aF = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (.not. (i == 1_ip .and. mesh%is_boundary_left))   aW(i,j,k) = cx
             if (.not. (i == nx   .and. mesh%is_boundary_right))  aE(i,j,k) = cx
             if (.not. (j == 1_ip .and. mesh%is_boundary_bottom)) aS(i,j,k) = cy
             if (.not. (j == ny   .and. mesh%is_boundary_top))    aN(i,j,k) = cy
             if (.not. (k == 1_ip .and. mesh%is_boundary_back))   aB(i,j,k) = cz
             if (.not. (k == nz   .and. mesh%is_boundary_front))  aF(i,j,k) = cz
             aP(i,j,k)  = 1.0_dp + aW(i,j,k) + aE(i,j,k) + aS(i,j,k) + aN(i,j,k) + aB(i,j,k) + aF(i,j,k)
             rhs(i,j,k) = fields%C(i, j, k)
          end do
       end do
    end do

    fields%C_s = fields%C
    call solve_poisson_3d(mesh, aW, aE, aS, aN, aB, aF, aP, rhs, fields%C_s, &
                          1.0e-8_dp, 100_ip, iters, .false., use_mg=.true.)
    fields%C_s = max(0.0_dp, min(1.0_dp, fields%C_s))
    call exchange_halos_scalar_3d(fields%C_s, mesh, fields%halos)
  end subroutine smooth_svof_helmholtz_3d

  !=============================================================================
  ! Routine : smooth_diffusion_3d
  ! Rôle    : Lissage diffusif parabolique explicite 3D de C -> C_tilde (CSF)
  !=============================================================================
  subroutine smooth_diffusion_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: s, n_steps, i, j, k, nx, ny, nz
    real(dp)    :: alpha_d
    real(dp), allocatable :: tmp(:, :, :)

    fields%C_tilde = fields%C
    if (.not. cfg%enable_diffusion_smoothing) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    n_steps = max(1_ip, cfg%diffusion_smoothing_steps)
    alpha_d = 0.12_dp ! Stable en 3D (< 1/6)
    allocate(tmp(1:nx, 1:ny, 1:nz))

    do s = 1_ip, n_steps
       call exchange_halos_scalar_3d(fields%C_tilde, mesh, fields%halos)
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                tmp(i,j,k) = fields%C_tilde(i,j,k) + alpha_d * ( &
                     fields%C_tilde(i-1,j,k) + fields%C_tilde(i+1,j,k) + &
                     fields%C_tilde(i,j-1,k) + fields%C_tilde(i,j+1,k) + &
                     fields%C_tilde(i,j,k-1) + fields%C_tilde(i,j,k+1) - &
                     6.0_dp * fields%C_tilde(i,j,k))
             end do
          end do
       end do
       fields%C_tilde(1:nx, 1:ny, 1:nz) = max(0.0_dp, min(1.0_dp, tmp))
    end do
    call exchange_halos_scalar_3d(fields%C_tilde, mesh, fields%halos)
  end subroutine smooth_diffusion_3d

  !=============================================================================
  ! Routine : update_physical_properties_3d
  ! Rôle    : Calcule rho(C_s), mu(C_s) puis les densités de faces MAC et les
  !           3 familles de viscosités harmoniques d'arêtes 3D.
  !=============================================================================
  subroutine update_physical_properties_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: cs

    call smooth_svof_helmholtz_3d(fields, mesh, cfg)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    do k = 0_ip, nz + 1_ip
       do j = 0_ip, ny + 1_ip
          do i = 0_ip, nx + 1_ip
             cs = max(0.0_dp, min(1.0_dp, fields%C_s(i, j, k)))
             fields%rho(i, j, k) = cs * cfg%rho1 + (1.0_dp - cs) * cfg%rho2
             fields%mu(i, j, k)  = cs * cfg%mu1  + (1.0_dp - cs) * cfg%mu2
          end do
       end do
    end do

    call exchange_halos_scalar_3d(fields%rho, mesh, fields%halos)
    call exchange_halos_scalar_3d(fields%mu,  mesh, fields%halos)
    call compute_face_densities_3d(fields, mesh)
    call compute_edge_viscosities_3d(fields, mesh)
  end subroutine update_physical_properties_3d

  !=============================================================================
  ! Routine : compute_curvature_and_csf_3d
  ! Rôle    : Calcule la courbure 3D (Height-Function 3x3 sur colonne locale
  !           avec fallback div(n) 27-points sur C_tilde) puis la force
  !           capillaire équilibrée (Balanced-Force) F_sigma_u/v/w.
  !=============================================================================
  subroutine compute_curvature_and_csf_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: i, j, k, ii, jj, kk, nx, ny, nz
    real(dp)    :: dx, dy, dz, gx, gy, gz, nrm, hx(-1:1,-1:1), w
    real(dp)    :: h_a, h_b, h_aa, h_bb, h_ab, denom, sgn_d, kap_hf, kap_f
    real(dp)    :: c_val, d1, d2
    logical     :: hf_ok
    real(dp), allocatable :: nfx(:,:,:), nfy(:,:,:), nfz(:,:,:)

    fields%curvature = 0.0_dp
    fields%fx_sigma  = 0.0_dp
    fields%fy_sigma  = 0.0_dp
    fields%fz_sigma  = 0.0_dp

    if (.not. cfg%enable_surface_tension .or. cfg%sigma <= 0.0_dp) return

    call smooth_diffusion_3d(fields, mesh, cfg)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz

    ! Normales unitaires de Parker-Youngs sur C_tilde
    allocate(nfx(0:nx+1, 0:ny+1, 0:nz+1), nfy(0:nx+1, 0:ny+1, 0:nz+1), nfz(0:nx+1, 0:ny+1, 0:nz+1))
    nfx = 0.0_dp; nfy = 0.0_dp; nfz = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             gx = 0.0_dp; gy = 0.0_dp; gz = 0.0_dp
             do kk = -1_ip, 1_ip
                do jj = -1_ip, 1_ip
                   w = merge(2.0_dp, 1.0_dp, jj == 0_ip) * merge(2.0_dp, 1.0_dp, kk == 0_ip)
                   gx = gx + w * (fields%C_tilde(i+1,j+jj,k+kk) - fields%C_tilde(i-1,j+jj,k+kk))
                end do
             end do
             do kk = -1_ip, 1_ip
                do ii = -1_ip, 1_ip
                   w = merge(2.0_dp, 1.0_dp, ii == 0_ip) * merge(2.0_dp, 1.0_dp, kk == 0_ip)
                   gy = gy + w * (fields%C_tilde(i+ii,j+1,k+kk) - fields%C_tilde(i+ii,j-1,k+kk))
                end do
             end do
             do jj = -1_ip, 1_ip
                do ii = -1_ip, 1_ip
                   w = merge(2.0_dp, 1.0_dp, ii == 0_ip) * merge(2.0_dp, 1.0_dp, jj == 0_ip)
                   gz = gz + w * (fields%C_tilde(i+ii,j+jj,k+1) - fields%C_tilde(i+ii,j+jj,k-1))
                end do
             end do
             gx = gx / (32.0_dp * dx); gy = gy / (32.0_dp * dy); gz = gz / (32.0_dp * dz)
             nrm = sqrt(gx*gx + gy*gy + gz*gz)
             if (nrm > 1.0e-12_dp) then
                nfx(i,j,k) = gx / nrm; nfy(i,j,k) = gy / nrm; nfz(i,j,k) = gz / nrm
             end if
          end do
       end do
    end do
    call exchange_halos_scalar_3d(nfx, mesh, fields%halos)
    call exchange_halos_scalar_3d(nfy, mesh, fields%halos)
    call exchange_halos_scalar_3d(nfz, mesh, fields%halos)

    ! Courbure kappa = -div(grad(C)/|grad(C)|) + raffinement Height-Function 3x3 local
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             fields%curvature(i,j,k) = -( &
                  (nfx(i+1,j,k) - nfx(i-1,j,k)) / (2.0_dp * dx) + &
                  (nfy(i,j+1,k) - nfy(i,j-1,k)) / (2.0_dp * dy) + &
                  (nfz(i,j,k+1) - nfz(i,j,k-1)) / (2.0_dp * dz))

             ! Tentative Height-Function 3x3 sur C (si colonne de 3 cellules monotone)
             c_val = fields%C(i,j,k)
             if (c_val > 1.0e-4_dp .and. c_val < 1.0_dp - 1.0e-4_dp) then
                hf_ok = .false.
                if (abs(nfz(i,j,k)) >= abs(nfx(i,j,k)) .and. abs(nfz(i,j,k)) >= abs(nfy(i,j,k))) then
                   if ((fields%C(i,j,k-1) > 0.99_dp .and. fields%C(i,j,k+1) < 0.01_dp) .or. &
                       (fields%C(i,j,k-1) < 0.01_dp .and. fields%C(i,j,k+1) > 0.99_dp)) then
                      do jj = -1_ip, 1_ip
                         do ii = -1_ip, 1_ip
                            hx(ii, jj) = (fields%C(i+ii,j+jj,k-1) + fields%C(i+ii,j+jj,k) + &
                                          fields%C(i+ii,j+jj,k+1)) * dz
                         end do
                      end do
                      d1 = dx; d2 = dy; sgn_d = -1.0_dp
                      hf_ok = .true.
                   end if
                else if (abs(nfy(i,j,k)) >= abs(nfx(i,j,k))) then
                   if ((fields%C(i,j-1,k) > 0.99_dp .and. fields%C(i,j+1,k) < 0.01_dp) .or. &
                       (fields%C(i,j-1,k) < 0.01_dp .and. fields%C(i,j+1,k) > 0.99_dp)) then
                      do kk = -1_ip, 1_ip
                         do ii = -1_ip, 1_ip
                            hx(ii, kk) = (fields%C(i+ii,j-1,k+kk) + fields%C(i+ii,j,k+kk) + &
                                          fields%C(i+ii,j+1,k+kk)) * dy
                         end do
                      end do
                      d1 = dx; d2 = dz; sgn_d = -1.0_dp
                      hf_ok = .true.
                   end if
                else
                   if ((fields%C(i-1,j,k) > 0.99_dp .and. fields%C(i+1,j,k) < 0.01_dp) .or. &
                       (fields%C(i-1,j,k) < 0.01_dp .and. fields%C(i+1,j,k) > 0.99_dp)) then
                      do kk = -1_ip, 1_ip
                         do jj = -1_ip, 1_ip
                            hx(jj, kk) = (fields%C(i-1,j+jj,k+kk) + fields%C(i,j+jj,k+kk) + &
                                          fields%C(i+1,j+jj,k+kk)) * dx
                         end do
                      end do
                      d1 = dy; d2 = dz; sgn_d = -1.0_dp
                      hf_ok = .true.
                   end if
                end if

                if (hf_ok) then
                   h_a  = (hx(1, 0) - hx(-1, 0)) / (2.0_dp * d1)
                   h_b  = (hx(0, 1) - hx(0, -1)) / (2.0_dp * d2)
                   h_aa = (hx(1, 0) - 2.0_dp * hx(0, 0) + hx(-1, 0)) / (d1 * d1)
                   h_bb = (hx(0, 1) - 2.0_dp * hx(0, 0) + hx(0, -1)) / (d2 * d2)
                   h_ab = (hx(1, 1) - hx(1, -1) - hx(-1, 1) + hx(-1, -1)) / (4.0_dp * d1 * d2)
                   denom = (1.0_dp + h_a*h_a + h_b*h_b) ** 1.5_dp
                   kap_hf = sgn_d * (h_aa * (1.0_dp + h_b*h_b) + h_bb * (1.0_dp + h_a*h_a) - &
                                     2.0_dp * h_a * h_b * h_ab) / max(1.0e-30_dp, denom)
                   ! Limitation de sécurité contre courbures aberrantes sur rayons < 2h
                   if (abs(kap_hf) <= 2.5_dp / min(dx, min(dy, dz))) fields%curvature(i,j,k) = kap_hf
                end if
             end if

             ! Substitution prioritaire par la courbure parabolique 3D des marqueurs CVI
             if (cfg%use_markers .and. cfg%marker_curvature .and. allocated(fields%marker_kappa)) then
                if (abs(fields%marker_kappa(i, j, k)) > 1.0e-12_dp) then
                   fields%curvature(i, j, k) = fields%marker_kappa(i, j, k)
                else if (fields%C(i,j,k) <= 1.0e-4_dp .or. fields%C(i,j,k) >= 1.0_dp - 1.0e-4_dp) then
                   fields%curvature(i, j, k) = 0.0_dp
                end if
             end if
          end do
       end do
    end do
    call exchange_halos_scalar_3d(fields%curvature, mesh, fields%halos)

    ! Force capillaire Balanced-Force sur les faces MAC : ne jamais moyenner avec kappa=0
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx + 1_ip
             kap_f = face_curvature_3d(fields%curvature(i-1,j,k), fields%curvature(i,j,k))
             fields%fx_sigma(i,j,k) = cfg%sigma * kap_f * (fields%C(i,j,k) - fields%C(i-1,j,k)) / dx
          end do
       end do
    end do
    do k = 1_ip, nz
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx
             kap_f = face_curvature_3d(fields%curvature(i,j-1,k), fields%curvature(i,j,k))
             fields%fy_sigma(i,j,k) = cfg%sigma * kap_f * (fields%C(i,j,k) - fields%C(i,j-1,k)) / dy
          end do
       end do
    end do
    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny
          do i = 1_ip, nx
             kap_f = face_curvature_3d(fields%curvature(i,j,k-1), fields%curvature(i,j,k))
             fields%fz_sigma(i,j,k) = cfg%sigma * kap_f * (fields%C(i,j,k) - fields%C(i,j,k-1)) / dz
          end do
       end do
    end do
  end subroutine compute_curvature_and_csf_3d

  pure real(dp) function face_curvature_3d(k1, k2) result(kf)
    real(dp), intent(in) :: k1, k2
    logical :: v1, v2
    v1 = (abs(k1) > 1.0e-12_dp)
    v2 = (abs(k2) > 1.0e-12_dp)
    if (v1 .and. v2) then
       kf = 0.5_dp * (k1 + k2)
    else if (v1) then
       kf = k1
    else if (v2) then
       kf = k2
    else
       kf = 0.0_dp
    end if
  end function face_curvature_3d

  subroutine write_vof_markers_vtk_3d(mesh, cfg, step)
    type(mesh_3d_t), intent(in) :: mesh
    type(config_t),  intent(in) :: cfg
    integer(ip),     intent(in) :: step
    if (cfg%use_markers .and. cfg%write_markers_vtk) then
       call write_markers_vtk_3d(global_marker_cloud_3d, mesh, cfg%output_dir, cfg%case_name, step)
    end if
  end subroutine write_vof_markers_vtk_3d

  subroutine free_vof_markers_3d()
    call free_markers_3d(global_marker_cloud_3d)
  end subroutine free_vof_markers_3d

  subroutine reinit_vof_markers_on_restart_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    call exchange_halos_scalar_3d(fields%C, mesh, fields%halos)
    call apply_vof_bc_3d(fields, mesh, cfg)
    fields%C_s     = fields%C
    fields%C_tilde = fields%C
    if (cfg%use_markers) then
       call free_markers_3d(global_marker_cloud_3d)
       call init_markers_from_vof_3d(global_marker_cloud_3d, mesh, cfg, fields)
    end if
  end subroutine reinit_vof_markers_on_restart_3d

end module module_interface_vof_3d
