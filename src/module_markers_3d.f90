!===============================================================================
! Module      : module_markers_3d
! Description : Nuage de marqueurs lagrangiens d'interface non connectés 3D
!               (Unconnected Marker-VOF 3D) et Interpolation Conservative de
!               Vitesse (CVI 3D) H(div)-conforme sur grille décalée MAC 3D :
!               - Ensemencement 3D sur polygones PLIC (triangulation 3..6 pts)
!               - Interpolation CVI 3D exacte (Wang et al. 2015 / Pusok 2017) :
!                 div(u_CVI) == D_{i,j,k} identiquement dans les 8 sous-octants
!               - Advection RK2-Heun avec routage MPI 6 passes (X->Y->Z->Z->Y->X)
!               - Migration MPI 3 passes (X -> Y -> Z) gérant arêtes et coins 3D
!               - Élagage par sous-octants 2x2x2 et ré-ensemencement PLIC local
!               - Courbure parabolique locale 3D (repère orthonormé tau1,tau2,eta,
!                 système normal 6x6 pondéré, filtrage angulaire films minces)
!               - Export VTK PolyData 3D (.vtk)
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_markers_3d
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi_f08
  use module_precision, only: dp, ip
  use module_constants
  use module_mesh_3d,   only: mesh_3d_t, x_face, y_face, z_face, x_center, y_center, z_center
  use module_config,    only: config_t
  use module_fields_3d, only: flow_fields_3d_t
  use module_mpi_comm_3d, only: exchange_halos_scalar_3d
  use module_interface_reconstruction_3d, only: interface_plane_3d_t, reconstruct_interface_3d, &
                                                clip_plane_in_hexahedron
  implicit none
  private

  public :: marker_3d_t, marker_cloud_3d_t
  public :: init_markers_from_vof_3d
  public :: interpolate_velocity_cvi_3d
  public :: advect_markers_rk2_3d
  public :: migrate_markers_mpi_3d
  public :: prune_and_reseed_markers_3d
  public :: compute_curvature_from_markers_3d
  public :: write_markers_vtk_3d
  public :: free_markers_3d

  !-----------------------------------------------------------------------------
  ! Particule-marqueur d'interface 3D sans connectivité
  !-----------------------------------------------------------------------------
  type :: marker_3d_t
     real(dp)    :: x = 0.0_dp, y = 0.0_dp, z = 0.0_dp
     real(dp)    :: nx = 0.0_dp, ny = 0.0_dp, nz = 0.0_dp  ! Normale orientée vers C=1
     real(dp)    :: kappa = 0.0_dp
     integer(ip) :: i_cell = 1_ip, j_cell = 1_ip, k_cell = 1_ip
     logical     :: active = .true.
  end type marker_3d_t

  !-----------------------------------------------------------------------------
  ! Conteneur dynamique local au sous-domaine MPI
  !-----------------------------------------------------------------------------
  type :: marker_cloud_3d_t
     type(marker_3d_t), allocatable :: list(:)
     integer(ip)                    :: count    = 0_ip
     integer(ip)                    :: capacity = 0_ip
     integer(ip),       allocatable :: count_in_cell(:, :, :)
  end type marker_cloud_3d_t

contains

  subroutine ensure_capacity_3d(cloud, min_cap)
    type(marker_cloud_3d_t), intent(inout) :: cloud
    integer(ip),             intent(in)    :: min_cap
    type(marker_3d_t), allocatable :: tmp(:)
    integer(ip) :: new_cap

    if (.not. allocated(cloud%list)) then
       new_cap = max(min_cap, 2048_ip)
       allocate(cloud%list(new_cap))
       cloud%capacity = new_cap
       cloud%count    = 0_ip
    else if (cloud%capacity < min_cap) then
       new_cap = max(min_cap, 2_ip * cloud%capacity)
       allocate(tmp(new_cap))
       if (cloud%count > 0_ip) tmp(1:cloud%count) = cloud%list(1:cloud%count)
       call move_alloc(tmp, cloud%list)
       cloud%capacity = new_cap
    end if
  end subroutine ensure_capacity_3d

  subroutine free_markers_3d(cloud)
    type(marker_cloud_3d_t), intent(inout) :: cloud
    if (allocated(cloud%list))          deallocate(cloud%list)
    if (allocated(cloud%count_in_cell)) deallocate(cloud%count_in_cell)
    cloud%count    = 0_ip
    cloud%capacity = 0_ip
  end subroutine free_markers_3d

  !-----------------------------------------------------------------------------
  ! Échange MPI bilatéral d'un tableau plat real(dp) entre deux voisins
  !-----------------------------------------------------------------------------
  subroutine mpi_exchange_buf_1d(comm, nbr_neg, nbr_pos, tag_base, &
                                 send_neg, n_sneg, send_pos, n_spos, &
                                 recv_neg, n_rneg, recv_pos, n_rpos)
    type(MPI_Comm),        intent(in)  :: comm
    integer(ip),           intent(in)  :: nbr_neg, nbr_pos, tag_base, n_sneg, n_spos
    real(dp),              intent(in)  :: send_neg(:), send_pos(:)
    real(dp), allocatable, intent(out) :: recv_neg(:), recv_pos(:)
    integer(ip),           intent(out) :: n_rneg, n_rpos

    integer(ip)      :: ierr, cnt_s(1), cnt_r(1)
    type(MPI_Status) :: st

    cnt_s(1) = n_sneg; cnt_r(1) = 0_ip
    call MPI_Sendrecv(cnt_s, 1_ip, MPI_INTEGER, nbr_neg, tag_base, &
                      cnt_r, 1_ip, MPI_INTEGER, nbr_pos, tag_base, comm, st, ierr)
    n_rpos = cnt_r(1)

    cnt_s(1) = n_spos; cnt_r(1) = 0_ip
    call MPI_Sendrecv(cnt_s, 1_ip, MPI_INTEGER, nbr_pos, tag_base + 1_ip, &
                      cnt_r, 1_ip, MPI_INTEGER, nbr_neg, tag_base + 1_ip, comm, st, ierr)
    n_rneg = cnt_r(1)

    allocate(recv_pos(max(1_ip, n_rpos)), recv_neg(max(1_ip, n_rneg)))
    recv_pos = 0.0_dp; recv_neg = 0.0_dp

    call MPI_Sendrecv(send_neg, n_sneg, MPI_DOUBLE_PRECISION, nbr_neg, tag_base + 2_ip, &
                      recv_pos, n_rpos, MPI_DOUBLE_PRECISION, nbr_pos, tag_base + 2_ip, comm, st, ierr)
    call MPI_Sendrecv(send_pos, n_spos, MPI_DOUBLE_PRECISION, nbr_pos, tag_base + 3_ip, &
                      recv_neg, n_rneg, MPI_DOUBLE_PRECISION, nbr_neg, tag_base + 3_ip, comm, st, ierr)
  end subroutine mpi_exchange_buf_1d

  !-----------------------------------------------------------------------------
  ! Ensemencement d'un polygone PLIC (3..6 sommets) dans une cellule (i,j,k)
  !-----------------------------------------------------------------------------
  subroutine seed_polygon_in_cell_3d(cloud, mesh, cfg, i, j, k, pl, n_per_cell, is_sphere_ic)
    type(marker_cloud_3d_t),    intent(inout) :: cloud
    type(mesh_3d_t),            intent(in)    :: mesh
    type(config_t),             intent(in)    :: cfg
    integer(ip),                intent(in)    :: i, j, k, n_per_cell
    type(interface_plane_3d_t), intent(in)    :: pl
    logical,                    intent(in)    :: is_sphere_ic

    real(dp)    :: x0, x1, y0, y1, z0, z1, px(6), py(6), pz(6)
    real(dp)    :: cx, cy, cz, xp, yp, zp, rx, ry, rz, rr, xp_p, yp_p, zp_p, sgn_c1, w_t
    integer(ip) :: n_pts, m, i1, i2

    x0 = x_face(mesh, i); x1 = x_face(mesh, i + 1_ip)
    y0 = y_face(mesh, j); y1 = y_face(mesh, j + 1_ip)
    z0 = z_face(mesh, k); z1 = z_face(mesh, k + 1_ip)

    call clip_plane_in_hexahedron(x0, x1, y0, y1, z0, z1, &
                                  pl%nx, pl%ny, pl%nz, pl%alpha, px, py, pz, n_pts)
    if (n_pts < 3_ip) return

    cx = sum(px(1:n_pts)) / real(n_pts, dp)
    cy = sum(py(1:n_pts)) / real(n_pts, dp)
    cz = sum(pz(1:n_pts)) / real(n_pts, dp)

    call ensure_capacity_3d(cloud, cloud%count + n_per_cell + 16_ip)
    do m = 1_ip, n_per_cell
       if (m == 1_ip) then
          xp = cx; yp = cy; zp = cz
       else
          i1 = mod(m - 2_ip, n_pts) + 1_ip
          i2 = mod(i1, n_pts) + 1_ip
          w_t = 0.5_dp + 0.15_dp * real(mod((m - 2_ip) / n_pts, 2_ip), dp)
          xp = (1.0_dp - w_t) * cx + 0.5_dp * w_t * (px(i1) + px(i2))
          yp = (1.0_dp - w_t) * cy + 0.5_dp * w_t * (py(i1) + py(i2))
          zp = (1.0_dp - w_t) * cz + 0.5_dp * w_t * (pz(i1) + pz(i2))
       end if

       cloud%count = cloud%count + 1_ip
       ! Normale orientée vers C=1 (opposée à la normale sortante PLIC)
       cloud%list(cloud%count)%nx    = -pl%nx
       cloud%list(cloud%count)%ny    = -pl%ny
       cloud%list(cloud%count)%nz    = -pl%nz
       cloud%list(cloud%count)%kappa = 0.0_dp

       if (is_sphere_ic) then
          rx = xp - cfg%ic_center_x
          ry = yp - cfg%ic_center_y
          rz = zp - cfg%ic_center_z
          rr = sqrt(rx*rx + ry*ry + rz*rz)
          if (rr > 1.0e-12_dp .and. abs(rr - cfg%ic_radius) <= 0.75_dp * sqrt(mesh%dx**2 + mesh%dy**2 + mesh%dz**2)) then
             xp_p = cfg%ic_center_x + cfg%ic_radius * (rx / rr)
             yp_p = cfg%ic_center_y + cfg%ic_radius * (ry / rr)
             zp_p = cfg%ic_center_z + cfg%ic_radius * (rz / rr)
             if (xp_p >= x0 - 1.0e-12_dp .and. xp_p <= x1 + 1.0e-12_dp .and. &
                 yp_p >= y0 - 1.0e-12_dp .and. yp_p <= y1 + 1.0e-12_dp .and. &
                 zp_p >= z0 - 1.0e-12_dp .and. zp_p <= z1 + 1.0e-12_dp) then
                xp = max(x0, min(x1, xp_p))
                yp = max(y0, min(y1, yp_p))
                zp = max(z0, min(z1, zp_p))
                if (cfg%ic_type == IC_DROPLET .or. cfg%ic_type == IC_LEVEQUE_VORTEX) then
                   sgn_c1 = -1.0_dp
                else
                   sgn_c1 =  1.0_dp
                end if
                cloud%list(cloud%count)%nx    = sgn_c1 * (rx / rr)
                cloud%list(cloud%count)%ny    = sgn_c1 * (ry / rr)
                cloud%list(cloud%count)%nz    = sgn_c1 * (rz / rr)
                cloud%list(cloud%count)%kappa = -2.0_dp * sgn_c1 / cfg%ic_radius
             end if
          end if
       end if

       cloud%list(cloud%count)%x      = xp
       cloud%list(cloud%count)%y      = yp
       cloud%list(cloud%count)%z      = zp
       cloud%list(cloud%count)%i_cell = i
       cloud%list(cloud%count)%j_cell = j
       cloud%list(cloud%count)%k_cell = k
       cloud%list(cloud%count)%active = .true.
       cloud%count_in_cell(i, j, k)   = cloud%count_in_cell(i, j, k) + 1_ip
    end do
  end subroutine seed_polygon_in_cell_3d

  !=============================================================================
  ! Routine : init_markers_from_vof_3d
  !=============================================================================
  subroutine init_markers_from_vof_3d(cloud, mesh, cfg, fields)
    type(marker_cloud_3d_t), intent(inout) :: cloud
    type(mesh_3d_t),         intent(in)    :: mesh
    type(config_t),          intent(in)    :: cfg
    type(flow_fields_3d_t),  intent(inout) :: fields

    integer(ip) :: i, j, k, nx, ny, nz, n_per
    real(dp)    :: c_val, c_loc(-1:1, -1:1, -1:1)
    logical     :: is_sph
    character(len=32) :: rec_m
    type(interface_plane_3d_t) :: pl

    if (.not. cfg%use_markers) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    n_per = max(3_ip, cfg%markers_per_cell)

    call ensure_capacity_3d(cloud, max(2048_ip, 6_ip * (nx*ny + ny*nz + nx*nz) * n_per))
    if (allocated(cloud%count_in_cell)) deallocate(cloud%count_in_cell)
    allocate(cloud%count_in_cell(0:nx+1, 0:ny+1, 0:nz+1), source=0_ip)
    cloud%count = 0_ip

    rec_m = trim(adjustl(cfg%reconstruction_method))
    if (rec_m == "NONE" .or. rec_m == "SLIC") rec_m = "ELVIRA"

    is_sph = (cfg%ic_type == IC_DROPLET .or. cfg%ic_type == IC_BUBBLE .or. &
              cfg%ic_type == IC_CYLINDER .or. cfg%ic_type == IC_LEVEQUE_VORTEX) .and. &
             (cfg%ic_radius > 0.0_dp) .and. &
             (cfg%ic_axis_a <= 0.0_dp .or. cfg%ic_axis_b <= 0.0_dp .or. cfg%ic_axis_c <= 0.0_dp)

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             c_val = fields%C(i, j, k)
             if (c_val <= 1.0e-2_dp .or. c_val >= 1.0_dp - 1.0e-2_dp) cycle
             c_loc(-1:1, -1:1, -1:1) = fields%C(i-1:i+1, j-1:j+1, k-1:k+1)
             pl = reconstruct_interface_3d(rec_m, c_loc, &
                  x_face(mesh, i), x_face(mesh, i+1), &
                  y_face(mesh, j), y_face(mesh, j+1), &
                  z_face(mesh, k), z_face(mesh, k+1))
             call seed_polygon_in_cell_3d(cloud, mesh, cfg, i, j, k, pl, n_per, is_sph)
          end do
       end do
    end do

    call compute_curvature_from_markers_3d(cloud, mesh, cfg, fields)
  end subroutine init_markers_from_vof_3d

  !=============================================================================
  ! Routine pure : interpolate_velocity_cvi_3d
  ! Rôle         : Interpolation Conservative de Vitesse 3D H(div)-conforme
  !                (Wang et al. 2015 / Pusok et al. 2017) sur grille MAC 3D.
  !                Garantit analytiquement dans les 8 sous-octants de (i,j,k) :
  !                  du_CVI/dx + dv_CVI/dy + dw_CVI/dz == D_{i,j,k}
  !                à précision machine (< 1e-14) dans le halo unique (0:n+1).
  !=============================================================================
  pure subroutine interpolate_velocity_cvi_3d(mesh, u, v, w, xp, yp, zp, scheme, up, vp, wp)
    type(mesh_3d_t),  intent(in)  :: mesh
    real(dp),         intent(in)  :: u(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),         intent(in)  :: v(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),         intent(in)  :: w(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),         intent(in)  :: xp, yp, zp
    character(len=*), intent(in)  :: scheme
    real(dp),         intent(out) :: up, vp, wp

    integer(ip) :: i, j, k, nx, ny, nz, i_v, j_u, k_u, i1, j1, k1
    real(dp)    :: dx, dy, dz, x0_loc, y0_loc, z0_loc
    real(dp)    :: xi_u, eta_u, zeta_u, xi_v, eta_v, zeta_v, xi_w, eta_w, zeta_w
    real(dp)    :: u_q1, v_q1, w_q1, sx, sy, sz, sgx, sgy, sgz
    real(dp)    :: a00, a10, a01, a11, b00, b10, b01, b11, c00, c10, c01, c11
    real(dp)    :: d_yz_a, d_xz_b, d_xy_c, al_u, al_v, al_w

    if (.not. (ieee_is_finite(xp) .and. ieee_is_finite(yp) .and. ieee_is_finite(zp))) then
       up = 0.0_dp; vp = 0.0_dp; wp = 0.0_dp
       return
    end if

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz

    x0_loc = x_face(mesh, 1_ip)
    y0_loc = y_face(mesh, 1_ip)
    z0_loc = z_face(mesh, 1_ip)

    i = max(1_ip, min(nx, int(floor((xp - x0_loc) / dx), ip) + 1_ip))
    j = max(1_ip, min(ny, int(floor((yp - y0_loc) / dy), ip) + 1_ip))
    k = max(1_ip, min(nz, int(floor((zp - z0_loc) / dz), ip) + 1_ip))

    ! Sous-octant de la cellule (i,j,k) par rapport à son centre (x_i^c, y_j^c, z_k^c)
    if (xp < x_center(mesh, i)) then
       i_v = i - 1_ip; i1 = i - 1_ip; sgx = -1.0_dp
    else
       i_v = i;        i1 = i + 1_ip; sgx =  1.0_dp
    end if
    if (yp < y_center(mesh, j)) then
       j_u = j - 1_ip; j1 = j - 1_ip; sgy = -1.0_dp
    else
       j_u = j;        j1 = j + 1_ip; sgy =  1.0_dp
    end if
    if (zp < z_center(mesh, k)) then
       k_u = k - 1_ip; k1 = k - 1_ip; sgz = -1.0_dp
    else
       k_u = k;        k1 = k + 1_ip; sgz =  1.0_dp
    end if

    xi_u   = max(0.0_dp, min(1.0_dp, (xp - x_face(mesh, i))     / dx))
    eta_u  = max(0.0_dp, min(1.0_dp, (yp - y_center(mesh, j_u)) / dy))
    zeta_u = max(0.0_dp, min(1.0_dp, (zp - z_center(mesh, k_u)) / dz))

    xi_v   = max(0.0_dp, min(1.0_dp, (xp - x_center(mesh, i_v)) / dx))
    eta_v  = max(0.0_dp, min(1.0_dp, (yp - y_face(mesh, j))     / dy))
    zeta_v = zeta_u

    xi_w   = xi_v
    eta_w  = eta_u
    zeta_w = max(0.0_dp, min(1.0_dp, (zp - z_face(mesh, k))     / dz))

    ! Trilinéaire Q1 sur chacune des 3 boîtes décalées MAC
    u_q1 = (1.0_dp - zeta_u) * ( &
             (1.0_dp - eta_u) * ((1.0_dp - xi_u)*u(i, j_u,   k_u)   + xi_u*u(i+1, j_u,   k_u))   + &
                       eta_u  * ((1.0_dp - xi_u)*u(i, j_u+1, k_u)   + xi_u*u(i+1, j_u+1, k_u)))  + &
                     zeta_u  * ( &
             (1.0_dp - eta_u) * ((1.0_dp - xi_u)*u(i, j_u,   k_u+1) + xi_u*u(i+1, j_u,   k_u+1)) + &
                       eta_u  * ((1.0_dp - xi_u)*u(i, j_u+1, k_u+1) + xi_u*u(i+1, j_u+1, k_u+1)))

    v_q1 = (1.0_dp - zeta_v) * ( &
             (1.0_dp - xi_v)  * ((1.0_dp - eta_v)*v(i_v,   j, k_u)   + eta_v*v(i_v,   j+1, k_u))   + &
                       xi_v   * ((1.0_dp - eta_v)*v(i_v+1, j, k_u)   + eta_v*v(i_v+1, j+1, k_u)))  + &
                     zeta_v  * ( &
             (1.0_dp - xi_v)  * ((1.0_dp - eta_v)*v(i_v,   j, k_u+1) + eta_v*v(i_v,   j+1, k_u+1)) + &
                       xi_v   * ((1.0_dp - eta_v)*v(i_v+1, j, k_u+1) + eta_v*v(i_v+1, j+1, k_u+1)))

    w_q1 = (1.0_dp - eta_w) * ( &
             (1.0_dp - xi_w)  * ((1.0_dp - zeta_w)*w(i_v,   j_u,   k) + zeta_w*w(i_v,   j_u,   k+1)) + &
                       xi_w   * ((1.0_dp - zeta_w)*w(i_v+1, j_u,   k) + zeta_w*w(i_v+1, j_u,   k+1))) + &
                     eta_w  * ( &
             (1.0_dp - xi_w)  * ((1.0_dp - zeta_w)*w(i_v,   j_u+1, k) + zeta_w*w(i_v,   j_u+1, k+1)) + &
                       xi_w   * ((1.0_dp - zeta_w)*w(i_v+1, j_u+1, k) + zeta_w*w(i_v+1, j_u+1, k+1)))

    if (trim(scheme) == "BILINEAR_RK2" .or. trim(scheme) == "TRILINEAR_RK2" .or. &
        trim(scheme) == "BILINEAR"     .or. trim(scheme) == "TRILINEAR") then
       up = u_q1; vp = v_q1; wp = w_q1
       return
    end if

    ! Correction quadratique CVI 3D exacte (H(div)-conforme)
    sx = xi_u   - 0.5_dp
    sy = eta_v  - 0.5_dp
    sz = zeta_w - 0.5_dp

    a00 = (u(i+1, j,  k)  - u(i, j,  k))  / dx
    a10 = (u(i+1, j1, k)  - u(i, j1, k))  / dx
    a01 = (u(i+1, j,  k1) - u(i, j,  k1)) / dx
    a11 = (u(i+1, j1, k1) - u(i, j1, k1)) / dx

    b00 = (v(i,  j+1, k)  - v(i,  j, k))  / dy
    b10 = (v(i1, j+1, k)  - v(i1, j, k))  / dy
    b01 = (v(i,  j+1, k1) - v(i,  j, k1)) / dy
    b11 = (v(i1, j+1, k1) - v(i1, j, k1)) / dy

    c00 = (w(i,  j,  k+1) - w(i,  j,  k)) / dz
    c10 = (w(i1, j,  k+1) - w(i1, j,  k)) / dz
    c01 = (w(i,  j1, k+1) - w(i,  j1, k)) / dz
    c11 = (w(i1, j1, k+1) - w(i1, j1, k)) / dz

    d_yz_a = sgy * sgz * (a11 - a10 - a01 + a00)
    d_xz_b = sgx * sgz * (b11 - b10 - b01 + b00)
    d_xy_c = sgx * sgy * (c11 - c10 - c01 + c00)

    al_u = sgx * ((b10 - b00) + (c10 - c00)) + 0.5_dp * (sz * d_xz_b + sy * d_xy_c)
    al_v = sgy * ((a10 - a00) + (c01 - c00)) + 0.5_dp * (sz * d_yz_a + sx * d_xy_c)
    al_w = sgz * ((a01 - a00) + (b01 - b00)) + 0.5_dp * (sy * d_yz_a + sx * d_xz_b)

    up = u_q1 + 0.5_dp * dx * xi_u   * (1.0_dp - xi_u)   * al_u
    vp = v_q1 + 0.5_dp * dy * eta_v  * (1.0_dp - eta_v)  * al_v
    wp = w_q1 + 0.5_dp * dz * zeta_w * (1.0_dp - zeta_w) * al_w
  end subroutine interpolate_velocity_cvi_3d

  !=============================================================================
  ! Routine : advect_markers_rk2_3d
  ! Rôle    : Advection RK2-Heun 3D avec routage MPI 6 passes (X->Y->Z aller,
  !           interpolation u2,v2,w2 sur le rang propriétaire, Z->Y->X retour).
  !           Garantit la parité MPI bit-à-bit sur les 6 faces, 12 arêtes & 8 coins.
  !=============================================================================
  subroutine advect_markers_rk2_3d(cloud, mesh, cfg, fields, dt)
    type(marker_cloud_3d_t), intent(inout) :: cloud
    type(mesh_3d_t),         intent(in)    :: mesh
    type(config_t),          intent(in)    :: cfg
    type(flow_fields_3d_t),  intent(in)    :: fields
    real(dp),                intent(in)    :: dt

    integer(ip), parameter :: NW = 7_ip ! (qid, dx, dy, dz, x/u2, y/v2, z/w2)
    integer(ip) :: p, k, nx, ny, nz, n_rem, n_cur, n_sneg, n_spos, n_rneg, n_rpos
    real(dp)    :: x0, y0, z0, xs, ys, zs, u1, v1, w1, u2, v2, w2
    real(dp)    :: xmin_l, xmax_l, ymin_l, ymax_l, zmin_l, zmax_l, coord
    real(dp), parameter :: eps_b = 1.0e-12_dp
    logical     :: per_x, per_y, per_z, out_x, out_y, out_z, use_old_u1

    integer(ip), allocatable :: rq_idx(:)
    real(dp),    allocatable :: rq_x0(:), rq_y0(:), rq_z0(:), rq_u1(:), rq_v1(:), rq_w1(:)
    real(dp),    allocatable :: pkt(:,:), s_neg(:), s_pos(:), r_neg(:), r_pos(:), tmp_p(:,:)

    if (.not. cfg%use_markers) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    xmin_l = x_face(mesh, 1_ip); xmax_l = x_face(mesh, nx + 1_ip)
    ymin_l = y_face(mesh, 1_ip); ymax_l = y_face(mesh, ny + 1_ip)
    zmin_l = z_face(mesh, 1_ip); zmax_l = z_face(mesh, nz + 1_ip)
    per_x = mesh%periodic_x; per_y = mesh%periodic_y; per_z = mesh%periodic_z
    use_old_u1 = fields%has_nm1 .and. (trim(adjustl(cfg%mode)) /= "VORTEX_ADVECTION")

    k = max(1_ip, cloud%count)
    allocate(rq_idx(k), rq_x0(k), rq_y0(k), rq_z0(k), rq_u1(k), rq_v1(k), rq_w1(k))
    allocate(pkt(NW, k))
    n_rem = 0_ip; n_cur = 0_ip

    do p = 1_ip, cloud%count
       if (.not. cloud%list(p)%active) cycle
       x0 = cloud%list(p)%x; y0 = cloud%list(p)%y; z0 = cloud%list(p)%z
       if (use_old_u1) then
          call interpolate_velocity_cvi_3d(mesh, fields%u_old, fields%v_old, fields%w_old, &
                                           x0, y0, z0, cfg%marker_advection_scheme, u1, v1, w1)
       else
          call interpolate_velocity_cvi_3d(mesh, fields%u, fields%v, fields%w, &
                                           x0, y0, z0, cfg%marker_advection_scheme, u1, v1, w1)
       end if
       xs = x0 + dt * u1
       ys = y0 + dt * v1
       zs = z0 + dt * w1

       if (per_x .and. mesh%px == 1_ip) then
          xs = xs - mesh%lx * floor(xs / mesh%lx)
          if (xs >= mesh%lx) xs = 0.0_dp
       else if (.not. per_x) then
          if (mesh%is_boundary_left  .and. xs < 0.0_dp)   xs = eps_b * mesh%dx
          if (mesh%is_boundary_right .and. xs >= mesh%lx) xs = mesh%lx - eps_b * mesh%dx
       end if
       if (per_y .and. mesh%py == 1_ip) then
          ys = ys - mesh%ly * floor(ys / mesh%ly)
          if (ys >= mesh%ly) ys = 0.0_dp
       else if (.not. per_y) then
          if (mesh%is_boundary_bottom .and. ys < 0.0_dp)   ys = eps_b * mesh%dy
          if (mesh%is_boundary_top    .and. ys >= mesh%ly) ys = mesh%ly - eps_b * mesh%dy
       end if
       if (per_z .and. mesh%pz == 1_ip) then
          zs = zs - mesh%lz * floor(zs / mesh%lz)
          if (zs >= mesh%lz) zs = 0.0_dp
       else if (.not. per_z) then
          if (mesh%is_boundary_back  .and. zs < 0.0_dp)   zs = eps_b * mesh%dz
          if (mesh%is_boundary_front .and. zs >= mesh%lz) zs = mesh%lz - eps_b * mesh%dz
       end if

       out_x = (mesh%px > 1_ip) .and. ((xs < xmin_l .and. mesh%neighbor_west /= MPI_PROC_NULL) .or. &
                                       (xs >= xmax_l .and. mesh%neighbor_east /= MPI_PROC_NULL))
       out_y = (mesh%py > 1_ip) .and. ((ys < ymin_l .and. mesh%neighbor_south /= MPI_PROC_NULL) .or. &
                                       (ys >= ymax_l .and. mesh%neighbor_north /= MPI_PROC_NULL))
       out_z = (mesh%pz > 1_ip) .and. ((zs < zmin_l .and. mesh%neighbor_back /= MPI_PROC_NULL) .or. &
                                       (zs >= zmax_l .and. mesh%neighbor_front /= MPI_PROC_NULL))

       if (mesh%size <= 1_ip .or. (.not. out_x .and. .not. out_y .and. .not. out_z)) then
          call interpolate_velocity_cvi_3d(mesh, fields%u, fields%v, fields%w, &
                                           xs, ys, zs, cfg%marker_advection_scheme, u2, v2, w2)
          cloud%list(p)%x = x0 + 0.5_dp * dt * (u1 + u2)
          cloud%list(p)%y = y0 + 0.5_dp * dt * (v1 + v2)
          cloud%list(p)%z = z0 + 0.5_dp * dt * (w1 + w2)
       else
          n_rem = n_rem + 1_ip
          rq_idx(n_rem) = p
          rq_x0(n_rem) = x0; rq_y0(n_rem) = y0; rq_z0(n_rem) = z0
          rq_u1(n_rem) = u1; rq_v1(n_rem) = v1; rq_w1(n_rem) = w1

          n_cur = n_cur + 1_ip
          pkt(1, n_cur) = real(n_rem, dp)
          pkt(2, n_cur) = 0.0_dp; pkt(3, n_cur) = 0.0_dp; pkt(4, n_cur) = 0.0_dp
          pkt(5, n_cur) = xs;     pkt(6, n_cur) = ys;     pkt(7, n_cur) = zs
       end if
    end do

    if (mesh%size > 1_ip) then
       ! Routage ALLER : X -> Y -> Z
       call route_axis_forward(1_ip, mesh%px, mesh%coord_x, mesh%neighbor_west, mesh%neighbor_east, &
                               xmin_l, xmax_l, mesh%lx, per_x, 700_ip)
       call route_axis_forward(2_ip, mesh%py, mesh%coord_y, mesh%neighbor_south, mesh%neighbor_north, &
                               ymin_l, ymax_l, mesh%ly, per_y, 710_ip)
       call route_axis_forward(3_ip, mesh%pz, mesh%coord_z, mesh%neighbor_back, mesh%neighbor_front, &
                               zmin_l, zmax_l, mesh%lz, per_z, 720_ip)

       ! Évaluation CVI de u2, v2, w2 sur le rang propriétaire de (x*, y*, z*)
       do p = 1_ip, n_cur
          call interpolate_velocity_cvi_3d(mesh, fields%u, fields%v, fields%w, &
               pkt(5, p), pkt(6, p), pkt(7, p), cfg%marker_advection_scheme, u2, v2, w2)
          pkt(5, p) = u2; pkt(6, p) = v2; pkt(7, p) = w2
       end do

       ! Routage RETOUR : Z -> Y -> X
       call route_axis_backward(3_ip, mesh%pz, mesh%neighbor_back,  mesh%neighbor_front, 730_ip)
       call route_axis_backward(2_ip, mesh%py, mesh%neighbor_south, mesh%neighbor_north, 740_ip)
       call route_axis_backward(1_ip, mesh%px, mesh%neighbor_west,  mesh%neighbor_east,  750_ip)

       do p = 1_ip, n_cur
          k = nint(pkt(1, p), ip)
          if (k >= 1_ip .and. k <= n_rem) then
             cloud%list(rq_idx(k))%x = rq_x0(k) + 0.5_dp * dt * (rq_u1(k) + pkt(5, p))
             cloud%list(rq_idx(k))%y = rq_y0(k) + 0.5_dp * dt * (rq_v1(k) + pkt(6, p))
             cloud%list(rq_idx(k))%z = rq_z0(k) + 0.5_dp * dt * (rq_w1(k) + pkt(7, p))
          end if
       end do
    end if

  contains

    subroutine route_axis_forward(ax, np_ax, c_ax, nbr_neg, nbr_pos, lo_b, hi_b, l_dom, is_per, tag)
      integer(ip), intent(in) :: ax, np_ax, c_ax, nbr_neg, nbr_pos, tag
      real(dp),    intent(in) :: lo_b, hi_b, l_dom
      logical,     intent(in) :: is_per
      integer(ip) :: idx_c, idx_d, m, n_keep, n_tot, o

      if (np_ax <= 1_ip) return
      idx_d = 1_ip + ax
      idx_c = 4_ip + ax
      allocate(s_neg(NW * max(1_ip, n_cur)), s_pos(NW * max(1_ip, n_cur)))
      n_sneg = 0_ip; n_spos = 0_ip; n_keep = 0_ip

      do m = 1_ip, n_cur
         coord = pkt(idx_c, m)
         if (coord < lo_b .and. nbr_neg /= MPI_PROC_NULL) then
            if (is_per .and. c_ax == 0_ip) pkt(idx_c, m) = coord + l_dom
            s_neg(n_sneg + 1_ip : n_sneg + NW) = pkt(1:NW, m)
            n_sneg = n_sneg + NW
         else if (coord >= hi_b .and. nbr_pos /= MPI_PROC_NULL) then
            if (is_per .and. c_ax == np_ax - 1_ip) pkt(idx_c, m) = coord - l_dom
            s_pos(n_spos + 1_ip : n_spos + NW) = pkt(1:NW, m)
            n_spos = n_spos + NW
         else
            n_keep = n_keep + 1_ip
            if (n_keep /= m) pkt(1:NW, n_keep) = pkt(1:NW, m)
         end if
      end do

      call mpi_exchange_buf_1d(mesh%comm, nbr_neg, nbr_pos, tag, &
                               s_neg, n_sneg, s_pos, n_spos, r_neg, n_rneg, r_pos, n_rpos)
      n_tot = n_keep + (n_rneg + n_rpos) / NW
      if (n_tot > size(pkt, 2)) then
         allocate(tmp_p(NW, max(n_tot + 16_ip, 2_ip * size(pkt, 2))))
         if (n_keep > 0_ip) tmp_p(:, 1:n_keep) = pkt(:, 1:n_keep)
         call move_alloc(tmp_p, pkt)
      end if
      n_cur = n_keep
      do m = 0_ip, n_rpos / NW - 1_ip
         o = m * NW
         n_cur = n_cur + 1_ip
         pkt(1:NW, n_cur) = r_pos(o + 1_ip : o + NW)
         pkt(idx_d, n_cur) = -1.0_dp
      end do
      do m = 0_ip, n_rneg / NW - 1_ip
         o = m * NW
         n_cur = n_cur + 1_ip
         pkt(1:NW, n_cur) = r_neg(o + 1_ip : o + NW)
         pkt(idx_d, n_cur) =  1.0_dp
      end do
      deallocate(s_neg, s_pos, r_neg, r_pos)
    end subroutine route_axis_forward

    subroutine route_axis_backward(ax, np_ax, nbr_neg, nbr_pos, tag)
      integer(ip), intent(in) :: ax, np_ax, nbr_neg, nbr_pos, tag
      integer(ip) :: idx_d, m, n_keep, n_tot, o, dir_v

      if (np_ax <= 1_ip) return
      idx_d = 1_ip + ax
      allocate(s_neg(NW * max(1_ip, n_cur)), s_pos(NW * max(1_ip, n_cur)))
      n_sneg = 0_ip; n_spos = 0_ip; n_keep = 0_ip

      do m = 1_ip, n_cur
         dir_v = nint(pkt(idx_d, m), ip)
         if (dir_v == 1_ip) then
            s_neg(n_sneg + 1_ip : n_sneg + NW) = pkt(1:NW, m)
            n_sneg = n_sneg + NW
         else if (dir_v == -1_ip) then
            s_pos(n_spos + 1_ip : n_spos + NW) = pkt(1:NW, m)
            n_spos = n_spos + NW
         else
            n_keep = n_keep + 1_ip
            if (n_keep /= m) pkt(1:NW, n_keep) = pkt(1:NW, m)
         end if
      end do

      call mpi_exchange_buf_1d(mesh%comm, nbr_neg, nbr_pos, tag, &
                               s_neg, n_sneg, s_pos, n_spos, r_neg, n_rneg, r_pos, n_rpos)
      n_tot = n_keep + (n_rneg + n_rpos) / NW
      if (n_tot > size(pkt, 2)) then
         allocate(tmp_p(NW, max(n_tot + 16_ip, 2_ip * size(pkt, 2))))
         if (n_keep > 0_ip) tmp_p(:, 1:n_keep) = pkt(:, 1:n_keep)
         call move_alloc(tmp_p, pkt)
      end if
      n_cur = n_keep
      do m = 0_ip, n_rpos / NW - 1_ip
         o = m * NW
         n_cur = n_cur + 1_ip
         pkt(1:NW, n_cur) = r_pos(o + 1_ip : o + NW)
      end do
      do m = 0_ip, n_rneg / NW - 1_ip
         o = m * NW
         n_cur = n_cur + 1_ip
         pkt(1:NW, n_cur) = r_neg(o + 1_ip : o + NW)
      end do
      deallocate(s_neg, s_pos, r_neg, r_pos)
    end subroutine route_axis_backward
  end subroutine advect_markers_rk2_3d

  !=============================================================================
  ! Routine : migrate_markers_mpi_3d
  ! Rôle    : Migre les marqueurs sortants en 3 passes (X -> Y -> Z) gérant
  !           exactement faces, arêtes, coins et périodicité 3D.
  !=============================================================================
  subroutine migrate_markers_mpi_3d(cloud, mesh, cfg)
    type(marker_cloud_3d_t), intent(inout) :: cloud
    type(mesh_3d_t),         intent(in)    :: mesh
    type(config_t),          intent(in)    :: cfg

    integer(ip), parameter :: NA = 7_ip ! (x, y, z, nx, ny, nz, kappa)
    integer(ip) :: p, k, nx, ny, nz, ic, jc, kc
    real(dp)    :: xmin_l, xmax_l, ymin_l, ymax_l, zmin_l, zmax_l, xp, yp, zp
    real(dp), parameter :: eps_b = 1.0e-12_dp

    if (.not. cfg%use_markers) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    xmin_l = x_face(mesh, 1_ip); xmax_l = x_face(mesh, nx + 1_ip)
    ymin_l = y_face(mesh, 1_ip); ymax_l = y_face(mesh, ny + 1_ip)
    zmin_l = z_face(mesh, 1_ip); zmax_l = z_face(mesh, nz + 1_ip)

    ! Application des CL globales (périodicité ou confinement parois)
    do p = 1_ip, cloud%count
       if (.not. cloud%list(p)%active) cycle
       if (mesh%periodic_x .and. mesh%px == 1_ip) then
          cloud%list(p)%x = cloud%list(p)%x - mesh%lx * floor(cloud%list(p)%x / mesh%lx)
          if (cloud%list(p)%x >= mesh%lx) cloud%list(p)%x = 0.0_dp
       else if (.not. mesh%periodic_x) then
          if (mesh%is_boundary_left  .and. cloud%list(p)%x < 0.0_dp)   cloud%list(p)%x = eps_b * mesh%dx
          if (mesh%is_boundary_right .and. cloud%list(p)%x >= mesh%lx) cloud%list(p)%x = mesh%lx - eps_b * mesh%dx
       end if
       if (mesh%periodic_y .and. mesh%py == 1_ip) then
          cloud%list(p)%y = cloud%list(p)%y - mesh%ly * floor(cloud%list(p)%y / mesh%ly)
          if (cloud%list(p)%y >= mesh%ly) cloud%list(p)%y = 0.0_dp
       else if (.not. mesh%periodic_y) then
          if (mesh%is_boundary_bottom .and. cloud%list(p)%y < 0.0_dp)   cloud%list(p)%y = eps_b * mesh%dy
          if (mesh%is_boundary_top    .and. cloud%list(p)%y >= mesh%ly) cloud%list(p)%y = mesh%ly - eps_b * mesh%dy
       end if
       if (mesh%periodic_z .and. mesh%pz == 1_ip) then
          cloud%list(p)%z = cloud%list(p)%z - mesh%lz * floor(cloud%list(p)%z / mesh%lz)
          if (cloud%list(p)%z >= mesh%lz) cloud%list(p)%z = 0.0_dp
       else if (.not. mesh%periodic_z) then
          if (mesh%is_boundary_back  .and. cloud%list(p)%z < 0.0_dp)   cloud%list(p)%z = eps_b * mesh%dz
          if (mesh%is_boundary_front .and. cloud%list(p)%z >= mesh%lz) cloud%list(p)%z = mesh%lz - eps_b * mesh%dz
       end if
    end do

    if (mesh%size > 1_ip) then
       call migrate_axis_3d(1_ip, mesh%px, mesh%coord_x, mesh%neighbor_west,  mesh%neighbor_east,  &
                            xmin_l, xmax_l, mesh%lx, mesh%periodic_x, 800_ip)
       call migrate_axis_3d(2_ip, mesh%py, mesh%coord_y, mesh%neighbor_south, mesh%neighbor_north, &
                            ymin_l, ymax_l, mesh%ly, mesh%periodic_y, 810_ip)
       call migrate_axis_3d(3_ip, mesh%pz, mesh%coord_z, mesh%neighbor_back,  mesh%neighbor_front, &
                            zmin_l, zmax_l, mesh%lz, mesh%periodic_z, 820_ip)
    end if

    ! Compactage et ré-indexation cellulaire
    if (.not. allocated(cloud%count_in_cell)) allocate(cloud%count_in_cell(0:nx+1, 0:ny+1, 0:nz+1))
    cloud%count_in_cell = 0_ip
    k = 0_ip
    do p = 1_ip, cloud%count
       if (.not. cloud%list(p)%active) cycle
       xp = cloud%list(p)%x; yp = cloud%list(p)%y; zp = cloud%list(p)%z
       if (.not. (ieee_is_finite(xp) .and. ieee_is_finite(yp) .and. ieee_is_finite(zp))) cycle
       ic = max(1_ip, min(nx, int(floor((xp - xmin_l) / mesh%dx), ip) + 1_ip))
       jc = max(1_ip, min(ny, int(floor((yp - ymin_l) / mesh%dy), ip) + 1_ip))
       kc = max(1_ip, min(nz, int(floor((zp - zmin_l) / mesh%dz), ip) + 1_ip))
       k = k + 1_ip
       if (k /= p) cloud%list(k) = cloud%list(p)
       cloud%list(k)%i_cell = ic; cloud%list(k)%j_cell = jc; cloud%list(k)%k_cell = kc
       cloud%count_in_cell(ic, jc, kc) = cloud%count_in_cell(ic, jc, kc) + 1_ip
    end do
    cloud%count = k

  contains

    subroutine migrate_axis_3d(ax, np_ax, c_ax, nbr_neg, nbr_pos, lo_b, hi_b, l_dom, is_per, tag)
      integer(ip), intent(in) :: ax, np_ax, c_ax, nbr_neg, nbr_pos, tag
      real(dp),    intent(in) :: lo_b, hi_b, l_dom
      logical,     intent(in) :: is_per
      real(dp), allocatable   :: s_neg(:), s_pos(:), r_neg(:), r_pos(:)
      integer(ip) :: m, n_sn, n_sp, n_rn, n_rp, o
      real(dp)    :: val, shifted

      if (np_ax <= 1_ip) return
      allocate(s_neg(NA * max(1_ip, cloud%count)), s_pos(NA * max(1_ip, cloud%count)))
      n_sn = 0_ip; n_sp = 0_ip

      do m = 1_ip, cloud%count
         if (.not. cloud%list(m)%active) cycle
         select case (ax)
         case (1_ip); val = cloud%list(m)%x
         case (2_ip); val = cloud%list(m)%y
         case default; val = cloud%list(m)%z
         end select

         if (val < lo_b .and. nbr_neg /= MPI_PROC_NULL) then
            shifted = val
            if (is_per .and. c_ax == 0_ip) shifted = val + l_dom
            call pack_marker(cloud%list(m), ax, shifted, s_neg(n_sn+1_ip : n_sn+NA))
            n_sn = n_sn + NA
            cloud%list(m)%active = .false.
         else if (val >= hi_b .and. nbr_pos /= MPI_PROC_NULL) then
            shifted = val
            if (is_per .and. c_ax == np_ax - 1_ip) shifted = val - l_dom
            call pack_marker(cloud%list(m), ax, shifted, s_pos(n_sp+1_ip : n_sp+NA))
            n_sp = n_sp + NA
            cloud%list(m)%active = .false.
         end if
      end do

      call mpi_exchange_buf_1d(mesh%comm, nbr_neg, nbr_pos, tag, &
                               s_neg, n_sn, s_pos, n_sp, r_neg, n_rn, r_pos, n_rp)
      call ensure_capacity_3d(cloud, cloud%count + (n_rn + n_rp) / NA + 16_ip)

      do m = 0_ip, n_rp / NA - 1_ip
         o = m * NA
         cloud%count = cloud%count + 1_ip
         call unpack_marker(r_pos(o+1_ip : o+NA), cloud%list(cloud%count))
      end do
      do m = 0_ip, n_rn / NA - 1_ip
         o = m * NA
         cloud%count = cloud%count + 1_ip
         call unpack_marker(r_neg(o+1_ip : o+NA), cloud%list(cloud%count))
      end do
      deallocate(s_neg, s_pos, r_neg, r_pos)
    end subroutine migrate_axis_3d

    pure subroutine pack_marker(mk, ax, c_new, buf)
      type(marker_3d_t), intent(in)  :: mk
      integer(ip),       intent(in)  :: ax
      real(dp),          intent(in)  :: c_new
      real(dp),          intent(out) :: buf(NA)
      buf(1) = mk%x; buf(2) = mk%y; buf(3) = mk%z
      buf(ax) = c_new
      buf(4) = mk%nx; buf(5) = mk%ny; buf(6) = mk%nz; buf(7) = mk%kappa
    end subroutine pack_marker

    pure subroutine unpack_marker(buf, mk)
      real(dp),          intent(in)  :: buf(NA)
      type(marker_3d_t), intent(out) :: mk
      mk%x = buf(1); mk%y = buf(2); mk%z = buf(3)
      mk%nx = buf(4); mk%ny = buf(5); mk%nz = buf(6); mk%kappa = buf(7)
      mk%active = .true.
    end subroutine unpack_marker
  end subroutine migrate_markers_mpi_3d

  !=============================================================================
  ! Routine : prune_and_reseed_markers_3d
  ! Rôle    : Élague les marqueurs hors bande ou en excès (> marker_max_per_cell
  !           via sous-octants 2x2x2) et ré-ensemence les cellules d'interface vides.
  !=============================================================================
  subroutine prune_and_reseed_markers_3d(cloud, mesh, cfg, fields)
    type(marker_cloud_3d_t), intent(inout) :: cloud
    type(mesh_3d_t),         intent(in)    :: mesh
    type(config_t),          intent(in)    :: cfg
    type(flow_fields_3d_t),  intent(in)    :: fields

    integer(ip) :: i, j, k, p, nx, ny, nz, max_m, n_per, ic, jc, kc, oct, k_w
    real(dp)    :: c_min_nb, c_max_nb, c_loc(-1:1,-1:1,-1:1), xc, yc, zc
    integer(ip), allocatable :: oct_cnt(:, :, :, :)
    character(len=32) :: rec_m
    type(interface_plane_3d_t) :: pl

    if (.not. cfg%use_markers) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    max_m = max(8_ip, cfg%marker_max_per_cell)
    n_per = max(3_ip, cfg%markers_per_cell)

    allocate(oct_cnt(8, nx, ny, nz), source=0_ip)
    cloud%count_in_cell = 0_ip

    ! 1. Suppression hors bande d'interface et élagage par sous-octants 2x2x2
    k_w = 0_ip
    do p = 1_ip, cloud%count
       if (.not. cloud%list(p)%active) cycle
       ic = cloud%list(p)%i_cell; jc = cloud%list(p)%j_cell; kc = cloud%list(p)%k_cell
       c_min_nb = minval(fields%C(ic-1:ic+1, jc-1:jc+1, kc-1:kc+1))
       c_max_nb = maxval(fields%C(ic-1:ic+1, jc-1:jc+1, kc-1:kc+1))
       if (c_max_nb < 1.0e-3_dp .or. c_min_nb > 1.0_dp - 1.0e-3_dp) cycle

       xc = x_center(mesh, ic); yc = y_center(mesh, jc); zc = z_center(mesh, kc)
       oct = 1_ip + merge(1_ip, 0_ip, cloud%list(p)%x >= xc) + &
                    merge(2_ip, 0_ip, cloud%list(p)%y >= yc) + &
                    merge(4_ip, 0_ip, cloud%list(p)%z >= zc)
       if (cloud%count_in_cell(ic, jc, kc) >= max_m .and. oct_cnt(oct, ic, jc, kc) >= max(1_ip, max_m / 8_ip)) cycle

       oct_cnt(oct, ic, jc, kc) = oct_cnt(oct, ic, jc, kc) + 1_ip
       cloud%count_in_cell(ic, jc, kc) = cloud%count_in_cell(ic, jc, kc) + 1_ip
       k_w = k_w + 1_ip
       if (k_w /= p) cloud%list(k_w) = cloud%list(p)
    end do
    cloud%count = k_w

    ! 2. Ré-ensemencement des cellules d'interface vides depuis PLIC
    rec_m = trim(adjustl(cfg%reconstruction_method))
    if (rec_m == "NONE" .or. rec_m == "SLIC") rec_m = "ELVIRA"
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (fields%C(i,j,k) > 0.02_dp .and. fields%C(i,j,k) < 0.98_dp .and. &
                 cloud%count_in_cell(i, j, k) == 0_ip) then
                c_loc(-1:1,-1:1,-1:1) = fields%C(i-1:i+1, j-1:j+1, k-1:k+1)
                pl = reconstruct_interface_3d(rec_m, c_loc, &
                     x_face(mesh, i), x_face(mesh, i+1), &
                     y_face(mesh, j), y_face(mesh, j+1), &
                     z_face(mesh, k), z_face(mesh, k+1))
                call seed_polygon_in_cell_3d(cloud, mesh, cfg, i, j, k, pl, n_per, .false.)
             end if
          end do
       end do
    end do
  end subroutine prune_and_reseed_markers_3d

  !-----------------------------------------------------------------------------
  ! Solveur linéaire dense 6x6 à pivot partiel (système normal quadrique 3D)
  !-----------------------------------------------------------------------------
  pure subroutine solve_6x6_linear(a_in, b_in, x_out, ok)
    real(dp), intent(in)  :: a_in(6, 6), b_in(6)
    real(dp), intent(out) :: x_out(6)
    logical,  intent(out) :: ok

    real(dp)    :: a(6, 6), b(6), piv, fac, tmp_r
    integer(ip) :: i, j, k, p_idx

    a = a_in; b = b_in; x_out = 0.0_dp; ok = .true.
    do k = 1_ip, 6_ip
       p_idx = k; piv = abs(a(k, k))
       do i = k + 1_ip, 6_ip
          if (abs(a(i, k)) > piv) then
             piv = abs(a(i, k)); p_idx = i
          end if
       end do
       if (piv < 1.0e-18_dp) then
          ok = .false.; return
       end if
       if (p_idx /= k) then
          do j = k, 6_ip
             tmp_r = a(k, j); a(k, j) = a(p_idx, j); a(p_idx, j) = tmp_r
          end do
          tmp_r = b(k); b(k) = b(p_idx); b(p_idx) = tmp_r
       end if
       do i = k + 1_ip, 6_ip
          fac = a(i, k) / a(k, k)
          do j = k + 1_ip, 6_ip
             a(i, j) = a(i, j) - fac * a(k, j)
          end do
          b(i) = b(i) - fac * b(k)
       end do
    end do
    do i = 6_ip, 1_ip, -1_ip
       tmp_r = b(i)
       do j = i + 1_ip, 6_ip
          tmp_r = tmp_r - a(i, j) * x_out(j)
       end do
       x_out(i) = tmp_r / a(i, i)
    end do
  end subroutine solve_6x6_linear

  !=============================================================================
  ! Routine : compute_curvature_from_markers_3d
  ! Rôle    : Ajuste une quadrique 3D locale pondérée dans (tau1, tau2, eta)
  !           sur les marqueurs (locaux + halo MPI 2.5h en 3 passes X->Y->Z)
  !           pour évaluer la courbure moyenne 3D kappa et les normales.
  !=============================================================================
  subroutine compute_curvature_from_markers_3d(cloud, mesh, cfg, fields)
    type(marker_cloud_3d_t), intent(inout) :: cloud
    type(mesh_3d_t),         intent(in)    :: mesh
    type(config_t),          intent(in)    :: cfg
    type(flow_fields_3d_t),  intent(inout) :: fields

    integer(ip), parameter :: NH = 6_ip ! (x, y, z, nx, ny, nz)
    integer(ip) :: i, j, k, nx, ny, nz, n_all, m, n_used, a, b, n_cells_h, c_id
    real(dp)    :: h_max, r_halo, r_search, r2_s, inv_2sig2, xmin_l, xmax_l, ymin_l, ymax_l, zmin_l, zmax_l
    real(dp)    :: x0, y0, z0, n0x, n0y, n0z, nrm, t1x, t1y, t1z, t2x, t2y, t2z
    real(dp)    :: dxm, dym, dzm, d2, dot_n, w, u_l, v_l, e_l, phi_b(6)
    real(dp)    :: mat(6, 6), rhs(6), coef(6), c1, c2, c3, c4, c5, denom, kap
    logical     :: ok_lin
    real(dp),    allocatable :: all_m(:, :)
    integer(ip), allocatable :: head(:, :, :), nxt(:)

    if (.not. cfg%use_markers) return
    if (.not. allocated(fields%marker_kappa)) return

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    h_max     = max(mesh%dx, max(mesh%dy, mesh%dz))
    r_halo    = 2.2_dp * h_max
    r_search  = 1.8_dp * h_max
    r2_s      = r_search * r_search
    inv_2sig2 = 0.5_dp / ((0.70_dp * h_max) ** 2)

    xmin_l = x_face(mesh, 1_ip); xmax_l = x_face(mesh, nx + 1_ip)
    ymin_l = y_face(mesh, 1_ip); ymax_l = y_face(mesh, ny + 1_ip)
    zmin_l = z_face(mesh, 1_ip); zmax_l = z_face(mesh, nz + 1_ip)

    ! 1. Collecte des marqueurs locaux + halo MPI de largeur 2.6h (3 passes X->Y->Z)
    allocate(all_m(NH, max(1_ip, cloud%count)))
    n_all = 0_ip
    do m = 1_ip, cloud%count
       if (.not. cloud%list(m)%active) cycle
       n_all = n_all + 1_ip
       all_m(1, n_all) = cloud%list(m)%x;  all_m(2, n_all) = cloud%list(m)%y;  all_m(3, n_all) = cloud%list(m)%z
       all_m(4, n_all) = cloud%list(m)%nx; all_m(5, n_all) = cloud%list(m)%ny; all_m(6, n_all) = cloud%list(m)%nz
    end do

    if (mesh%size > 1_ip) then
       call gather_halo_axis(1_ip, mesh%px, mesh%coord_x, mesh%neighbor_west,  mesh%neighbor_east,  &
                             xmin_l, xmax_l, mesh%lx, mesh%periodic_x, 850_ip)
       call gather_halo_axis(2_ip, mesh%py, mesh%coord_y, mesh%neighbor_south, mesh%neighbor_north, &
                             ymin_l, ymax_l, mesh%ly, mesh%periodic_y, 860_ip)
       call gather_halo_axis(3_ip, mesh%pz, mesh%coord_z, mesh%neighbor_back,  mesh%neighbor_front, &
                             zmin_l, zmax_l, mesh%lz, mesh%periodic_z, 870_ip)
    end if

    ! 2. Hachage spatial cellulaire sur boîte étendue (-2:nx+3, -2:ny+3, -2:nz+3)
    allocate(head(-2:nx+3, -2:ny+3, -2:nz+3), source=0_ip)
    allocate(nxt(max(1_ip, n_all)), source=0_ip)
    do m = 1_ip, n_all
       i = max(-2_ip, min(nx + 3_ip, int(floor((all_m(1, m) - xmin_l) / mesh%dx), ip) + 1_ip))
       j = max(-2_ip, min(ny + 3_ip, int(floor((all_m(2, m) - ymin_l) / mesh%dy), ip) + 1_ip))
       k = max(-2_ip, min(nz + 3_ip, int(floor((all_m(3, m) - zmin_l) / mesh%dz), ip) + 1_ip))
       nxt(m) = head(i, j, k)
       head(i, j, k) = m
    end do

    fields%marker_nx = 0.0_dp; fields%marker_ny = 0.0_dp; fields%marker_nz = 0.0_dp
    fields%marker_kappa = 0.0_dp
    if (allocated(fields%has_marker_normal)) fields%has_marker_normal = .false.
    if (allocated(fields%has_marker_kappa))  fields%has_marker_kappa  = .false.
    n_cells_h = 2_ip

    ! 3. Ajustement parabolique 3D par cellule d'interface
    do k = 1_ip, nz
       z0 = z_center(mesh, k)
       do j = 1_ip, ny
          y0 = y_center(mesh, j)
          do i = 1_ip, nx
             if (fields%C(i,j,k) <= 1.0e-4_dp .or. fields%C(i,j,k) >= 1.0_dp - 1.0e-4_dp) cycle

             ! Normale de référence moyenne et centre local des marqueurs dans la cellule
             n0x = 0.0_dp; n0y = 0.0_dp; n0z = 0.0_dp
             x0  = 0.0_dp; y0  = 0.0_dp; z0  = 0.0_dp
             n_used = 0_ip
             m = head(i, j, k)
             do while (m > 0_ip)
                x0  = x0  + all_m(1, m); y0  = y0  + all_m(2, m); z0  = z0  + all_m(3, m)
                n0x = n0x + all_m(4, m); n0y = n0y + all_m(5, m); n0z = n0z + all_m(6, m)
                n_used = n_used + 1_ip
                m = nxt(m)
             end do
             if (n_used > 0_ip) then
                x0 = x0 / real(n_used, dp); y0 = y0 / real(n_used, dp); z0 = z0 / real(n_used, dp)
             else
                x0 = x_center(mesh, i); y0 = y_center(mesh, j); z0 = z_center(mesh, k)
                do c_id = -1_ip, 1_ip
                   do b = -1_ip, 1_ip
                      do a = -1_ip, 1_ip
                         m = head(i + a, j + b, k + c_id)
                         do while (m > 0_ip)
                            n0x = n0x + all_m(4, m); n0y = n0y + all_m(5, m); n0z = n0z + all_m(6, m)
                            m = nxt(m)
                         end do
                      end do
                   end do
                end do
             end if
             nrm = sqrt(n0x*n0x + n0y*n0y + n0z*n0z)
             if (nrm <= 1.0e-12_dp) cycle
             n0x = n0x / nrm; n0y = n0y / nrm; n0z = n0z / nrm

             ! Base orthonormée locale (t1, t2, eta=n0)
             if (abs(n0x) <= abs(n0y) .and. abs(n0x) <= abs(n0z)) then
                t1x = 0.0_dp; t1y = -n0z; t1z = n0y
             else if (abs(n0y) <= abs(n0z)) then
                t1x = -n0z; t1y = 0.0_dp; t1z = n0x
             else
                t1x = -n0y; t1y = n0x; t1z = 0.0_dp
             end if
             nrm = sqrt(t1x*t1x + t1y*t1y + t1z*t1z)
             t1x = t1x / nrm; t1y = t1y / nrm; t1z = t1z / nrm
             t2x = n0y * t1z - n0z * t1y
             t2y = n0z * t1x - n0x * t1z
             t2z = n0x * t1y - n0y * t1x

             mat = 0.0_dp; rhs = 0.0_dp; n_used = 0_ip
             do c_id = -n_cells_h, n_cells_h
                do b = -n_cells_h, n_cells_h
                   do a = -n_cells_h, n_cells_h
                      m = head(i + a, j + b, k + c_id)
                      do while (m > 0_ip)
                         dxm = all_m(1, m) - x0; dym = all_m(2, m) - y0; dzm = all_m(3, m) - z0
                         d2  = dxm*dxm + dym*dym + dzm*dzm
                         if (d2 <= r2_s) then
                            dot_n = all_m(4, m)*n0x + all_m(5, m)*n0y + all_m(6, m)*n0z
                            if (dot_n > 0.5_dp) then
                               w   = exp(-d2 * inv_2sig2)
                               u_l = dxm*t1x + dym*t1y + dzm*t1z
                               v_l = dxm*t2x + dym*t2y + dzm*t2z
                               e_l = dxm*n0x + dym*n0y + dzm*n0z
                               phi_b = [1.0_dp, u_l, v_l, u_l*u_l, u_l*v_l, v_l*v_l]
                               p_row: block
                                  integer(ip) :: rr, cc
                                  do cc = 1_ip, 6_ip
                                     rhs(cc) = rhs(cc) + w * phi_b(cc) * e_l
                                     do rr = 1_ip, 6_ip
                                        mat(rr, cc) = mat(rr, cc) + w * phi_b(rr) * phi_b(cc)
                                     end do
                                  end do
                               end block p_row
                               n_used = n_used + 1_ip
                            end if
                         end if
                         m = nxt(m)
                      end do
                   end do
                end do
             end do

             fields%marker_nx(i, j, k) = n0x
             fields%marker_ny(i, j, k) = n0y
             fields%marker_nz(i, j, k) = n0z
             if (allocated(fields%has_marker_normal)) fields%has_marker_normal(i, j, k) = .true.
             if (n_used >= 9_ip) then
                call solve_6x6_linear(mat, rhs, coef, ok_lin)
                if (ok_lin) then
                   c1 = coef(2); c2 = coef(3); c3 = coef(4); c4 = coef(5); c5 = coef(6)
                   denom = (1.0_dp + c1*c1 + c2*c2) ** 1.5_dp
                   kap   = (2.0_dp * c3 * (1.0_dp + c2*c2) + 2.0_dp * c5 * (1.0_dp + c1*c1) - &
                            2.0_dp * c1 * c2 * c4) / max(1.0e-30_dp, denom)
                   if (abs(kap) <= 2.5_dp / min(mesh%dx, min(mesh%dy, mesh%dz))) then
                      fields%marker_kappa(i, j, k) = kap
                      if (allocated(fields%has_marker_kappa)) fields%has_marker_kappa(i, j, k) = .true.
                   end if
                end if
             end if
          end do
       end do
    end do

    call exchange_halos_scalar_3d(fields%marker_nx,    mesh, fields%halos)
    call exchange_halos_scalar_3d(fields%marker_ny,    mesh, fields%halos)
    call exchange_halos_scalar_3d(fields%marker_nz,    mesh, fields%halos)
    call exchange_halos_scalar_3d(fields%marker_kappa, mesh, fields%halos)

  contains

    subroutine gather_halo_axis(ax, np_ax, c_ax, nbr_neg, nbr_pos, lo_b, hi_b, l_dom, is_per, tag)
      integer(ip), intent(in) :: ax, np_ax, c_ax, nbr_neg, nbr_pos, tag
      real(dp),    intent(in) :: lo_b, hi_b, l_dom
      logical,     intent(in) :: is_per
      real(dp), allocatable   :: s_neg(:), s_pos(:), r_neg(:), r_pos(:), tmp_a(:,:)
      integer(ip) :: mm, n_sn, n_sp, n_rn, n_rp, n_tot, o
      real(dp)    :: val

      if (np_ax <= 1_ip) return
      allocate(s_neg(NH * max(1_ip, n_all)), s_pos(NH * max(1_ip, n_all)))
      n_sn = 0_ip; n_sp = 0_ip

      do mm = 1_ip, n_all
         val = all_m(ax, mm)
         if (val < lo_b + r_halo .and. nbr_neg /= MPI_PROC_NULL) then
            s_neg(n_sn+1_ip : n_sn+NH) = all_m(1:NH, mm)
            if (is_per .and. c_ax == 0_ip) s_neg(n_sn + ax) = val + l_dom
            n_sn = n_sn + NH
         end if
         if (val > hi_b - r_halo .and. nbr_pos /= MPI_PROC_NULL) then
            s_pos(n_sp+1_ip : n_sp+NH) = all_m(1:NH, mm)
            if (is_per .and. c_ax == np_ax - 1_ip) s_pos(n_sp + ax) = val - l_dom
            n_sp = n_sp + NH
         end if
      end do

      call mpi_exchange_buf_1d(mesh%comm, nbr_neg, nbr_pos, tag, &
                               s_neg, n_sn, s_pos, n_sp, r_neg, n_rn, r_pos, n_rp)
      n_tot = n_all + (n_rn + n_rp) / NH
      if (n_tot > size(all_m, 2)) then
         allocate(tmp_a(NH, max(n_tot + 32_ip, 2_ip * size(all_m, 2))))
         if (n_all > 0_ip) tmp_a(:, 1:n_all) = all_m(:, 1:n_all)
         call move_alloc(tmp_a, all_m)
      end if
      do mm = 0_ip, n_rp / NH - 1_ip
         o = mm * NH; n_all = n_all + 1_ip; all_m(1:NH, n_all) = r_pos(o+1_ip : o+NH)
      end do
      do mm = 0_ip, n_rn / NH - 1_ip
         o = mm * NH; n_all = n_all + 1_ip; all_m(1:NH, n_all) = r_neg(o+1_ip : o+NH)
      end do
      deallocate(s_neg, s_pos, r_neg, r_pos)
    end subroutine gather_halo_axis
  end subroutine compute_curvature_from_markers_3d

  !=============================================================================
  ! Routine : write_markers_vtk_3d
  ! Rôle    : Rassemble les marqueurs sur rang 0 et exporte un fichier VTK
  !           POLYDATA 3D (<dir>/<case>_markers_<step:06d>.vtk).
  !=============================================================================
  subroutine write_markers_vtk_3d(cloud, mesh, out_dir, case_name, step)
    type(marker_cloud_3d_t), intent(in) :: cloud
    type(mesh_3d_t),         intent(in) :: mesh
    character(len=*),        intent(in) :: out_dir, case_name
    integer(ip),             intent(in) :: step

    integer(ip), parameter :: NW = 7_ip
    integer(ip) :: p, n_loc, n_tot, u_vtk, io_s, ierr
    integer(ip), allocatable :: counts(:), rcnts(:), displs(:)
    real(dp),    allocatable :: loc_buf(:), glob_buf(:)
    character(len=512) :: fname
    character(len=6)   :: step_str

    n_loc = 0_ip
    do p = 1_ip, cloud%count
       if (cloud%list(p)%active) n_loc = n_loc + 1_ip
    end do
    allocate(loc_buf(max(1_ip, NW * n_loc)))
    n_loc = 0_ip
    do p = 1_ip, cloud%count
       if (.not. cloud%list(p)%active) cycle
       n_loc = n_loc + 1_ip
       loc_buf(NW*(n_loc-1_ip)+1_ip) = cloud%list(p)%x
       loc_buf(NW*(n_loc-1_ip)+2_ip) = cloud%list(p)%y
       loc_buf(NW*(n_loc-1_ip)+3_ip) = cloud%list(p)%z
       loc_buf(NW*(n_loc-1_ip)+4_ip) = cloud%list(p)%nx
       loc_buf(NW*(n_loc-1_ip)+5_ip) = cloud%list(p)%ny
       loc_buf(NW*(n_loc-1_ip)+6_ip) = cloud%list(p)%nz
       loc_buf(NW*(n_loc-1_ip)+7_ip) = cloud%list(p)%kappa
    end do

    if (mesh%rank == 0_ip) then
       allocate(counts(mesh%size), rcnts(mesh%size), displs(mesh%size))
    else
       allocate(counts(1), rcnts(1), displs(1))
    end if
    call MPI_Gather(n_loc, 1_ip, MPI_INTEGER, counts, 1_ip, MPI_INTEGER, 0_ip, mesh%comm, ierr)

    if (mesh%rank == 0_ip) then
       n_tot = sum(counts)
       rcnts = NW * counts
       displs(1) = 0_ip
       do p = 2_ip, mesh%size
          displs(p) = displs(p - 1_ip) + rcnts(p - 1_ip)
       end do
       allocate(glob_buf(max(1_ip, NW * n_tot)))
    else
       n_tot = 0_ip
       allocate(glob_buf(1))
    end if

    call MPI_Gatherv(loc_buf, NW * n_loc, MPI_DOUBLE_PRECISION, &
                     glob_buf, rcnts, displs, MPI_DOUBLE_PRECISION, 0_ip, mesh%comm, ierr)

    if (mesh%rank == 0_ip) then
       write(step_str, '(I6.6)') step
       write(fname, '(A,"/",A,"_markers_",A,".vtk")') trim(out_dir), trim(case_name), step_str
       open(newunit=u_vtk, file=trim(fname), status="replace", action="write", iostat=io_s)
       if (io_s == 0_ip) then
          write(u_vtk, '(A)') "# vtk DataFile Version 3.0"
          write(u_vtk, '(A)') "COVOF-3D Unconnected CVI Interface Markers"
          write(u_vtk, '(A)') "ASCII"
          write(u_vtk, '(A)') "DATASET POLYDATA"
          write(u_vtk, '(A,I0,A)') "POINTS ", n_tot, " double"
          do p = 0_ip, n_tot - 1_ip
             write(u_vtk, '(3ES18.10E3)') glob_buf(NW*p+1_ip), glob_buf(NW*p+2_ip), glob_buf(NW*p+3_ip)
          end do
          write(u_vtk, '(A,I0)') "POINT_DATA ", n_tot
          write(u_vtk, '(A)') "SCALARS Curvature double 1"
          write(u_vtk, '(A)') "LOOKUP_TABLE default"
          do p = 0_ip, n_tot - 1_ip
             write(u_vtk, '(ES18.10E3)') glob_buf(NW*p+7_ip)
          end do
          write(u_vtk, '(A)') "VECTORS Normal double"
          do p = 0_ip, n_tot - 1_ip
             write(u_vtk, '(3ES18.10E3)') glob_buf(NW*p+4_ip), glob_buf(NW*p+5_ip), glob_buf(NW*p+6_ip)
          end do
          close(u_vtk)
       end if
    end if
  end subroutine write_markers_vtk_3d

end module module_markers_3d
