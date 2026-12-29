!===============================================================================
! Module      : module_scalar_vsm_3d
! Description : Solveur hybride lagrangien-eulérien VSM-CVI 3D (Volume-Source
!               Markers + Conservative Velocity Interpolation H(div)-conforme)
!               pour transport de scalaires passifs à grand Péclet et sédiments
!               en suspension 3D sur grille MAC :
!               - Particules volumiques 3D (wx, wy, wz, phi)
!               - Advection RK2-Heun CVI 3D routée MPI 6 passes + migration 3 passes
!               - Projection P2G conservative par recouvrement 3D (accumulate_cell_halo_3d)
!               - Diffusion implicite 3D (Crank-Nicolson / Euler, PCG+GMG) avec
!                 diffusivité variable (LES + Millington-Quirk) et réaction Monod
!               - Mise à jour FLIP par recouvrement + ré-ensemencement SUBOCTANT_2X2X2
!               - Solveurs eulériens de comparaison (EULERIAN_TVD / EULERIAN_UPWIND)
!               - Transport sédimentaire 3D : chute Richardson-Zaki (Strang),
!                 Krieger-Dougherty, Krone-Partheniades sur lit 2D bed_mass(i,k)
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_scalar_vsm_3d
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi_f08
  use module_precision, only: dp, ip, i8
  use module_constants
  use module_mesh_3d,   only: mesh_3d_t, x_face, y_face, z_face, x_center, y_center, z_center, cell_volume
  use module_config,    only: config_t, scalar_source_3d_t, biofilm_diffusivity_factor, monod_consumption_coeff
  use module_fields_3d, only: flow_fields_3d_t
  use module_mpi_comm_3d, only: exchange_halos_scalar_3d, accumulate_cell_halo_3d, &
                                exchange_tvd_second_ring_3d, global_sum, global_max
  use module_linear_solvers_3d, only: solve_poisson_3d
  use module_interface_reconstruction_3d, only: evaluate_limiter_3d
  use module_markers_3d, only: interpolate_velocity_cvi_3d
  implicit none
  private

  public :: vsm_particle_3d_t, scalar_vsm_3d_t
  public :: vsm3d_free
  public :: vsm3d_init_from_field
  public :: vsm3d_init_scalar_ic
  public :: vsm3d_init_sediment_ic
  public :: vsm3d_advect_rk2
  public :: vsm3d_migrate_mpi
  public :: vsm3d_project_p2g
  public :: vsm3d_solve_diffusion
  public :: vsm3d_update_flip
  public :: vsm3d_prune_and_reseed
  public :: vsm3d_solve_eulerian_ade
  public :: vsm3d_step_scalar
  public :: vsm3d_settling_velocity
  public :: vsm3d_step_sediment

  type :: vsm_particle_3d_t
     real(dp)    :: x = 0.0_dp, y = 0.0_dp, z = 0.0_dp
     real(dp)    :: phi = 0.0_dp
     real(dp)    :: wx = 0.0_dp, wy = 0.0_dp, wz = 0.0_dp
     integer(ip) :: i_cell = 1_ip, j_cell = 1_ip, k_cell = 1_ip
     logical     :: active = .true.
  end type vsm_particle_3d_t

  type :: scalar_vsm_3d_t
     type(vsm_particle_3d_t), allocatable :: particles(:)
     integer(ip) :: count    = 0_ip
     integer(ip) :: capacity = 0_ip
     integer(i8) :: last_reseeding_ops = 0_i8
     logical     :: is_init  = .false.
  end type scalar_vsm_3d_t

contains

  subroutine ensure_vsm3d_capacity(solver, min_cap)
    type(scalar_vsm_3d_t), intent(inout) :: solver
    integer(ip),           intent(in)    :: min_cap
    type(vsm_particle_3d_t), allocatable :: tmp(:)
    integer(ip) :: new_cap

    if (.not. allocated(solver%particles)) then
       new_cap = max(min_cap, 2048_ip)
       allocate(solver%particles(new_cap))
       solver%capacity = new_cap
       solver%count    = 0_ip
    else if (solver%capacity < min_cap) then
       new_cap = max(min_cap, 2_ip * solver%capacity)
       allocate(tmp(new_cap))
       if (solver%count > 0_ip) tmp(1:solver%count) = solver%particles(1:solver%count)
       call move_alloc(tmp, solver%particles)
       solver%capacity = new_cap
    end if
  end subroutine ensure_vsm3d_capacity

  subroutine vsm3d_free(solver)
    type(scalar_vsm_3d_t), intent(inout) :: solver
    if (allocated(solver%particles)) deallocate(solver%particles)
    solver%count    = 0_ip
    solver%capacity = 0_ip
    solver%is_init  = .false.
  end subroutine vsm3d_free

  subroutine mpi_xchg_1d(comm, nbr_neg, nbr_pos, tag_base, &
                         s_neg, n_sn, s_pos, n_sp, r_neg, n_rn, r_pos, n_rp)
    type(MPI_Comm),        intent(in)  :: comm
    integer(ip),           intent(in)  :: nbr_neg, nbr_pos, tag_base, n_sn, n_sp
    real(dp),              intent(in)  :: s_neg(:), s_pos(:)
    real(dp), allocatable, intent(out) :: r_neg(:), r_pos(:)
    integer(ip),           intent(out) :: n_rn, n_rp
    integer(ip)      :: ierr, cs(1), cr(1)
    type(MPI_Status) :: st

    cs(1) = n_sn; cr(1) = 0_ip
    call MPI_Sendrecv(cs, 1_ip, MPI_INTEGER, nbr_neg, tag_base, &
                      cr, 1_ip, MPI_INTEGER, nbr_pos, tag_base, comm, st, ierr)
    n_rp = cr(1)
    cs(1) = n_sp; cr(1) = 0_ip
    call MPI_Sendrecv(cs, 1_ip, MPI_INTEGER, nbr_pos, tag_base + 1_ip, &
                      cr, 1_ip, MPI_INTEGER, nbr_neg, tag_base + 1_ip, comm, st, ierr)
    n_rn = cr(1)
    allocate(r_pos(max(1_ip, n_rp)), r_neg(max(1_ip, n_rn)))
    r_pos = 0.0_dp; r_neg = 0.0_dp
    call MPI_Sendrecv(s_neg, n_sn, MPI_DOUBLE_PRECISION, nbr_neg, tag_base + 2_ip, &
                      r_pos, n_rp, MPI_DOUBLE_PRECISION, nbr_pos, tag_base + 2_ip, comm, st, ierr)
    call MPI_Sendrecv(s_pos, n_sp, MPI_DOUBLE_PRECISION, nbr_pos, tag_base + 3_ip, &
                      r_neg, n_rn, MPI_DOUBLE_PRECISION, nbr_neg, tag_base + 3_ip, comm, st, ierr)
  end subroutine mpi_xchg_1d

  !-----------------------------------------------------------------------------
  ! Masque de cellules actives (confinement liquide C >= thresh + obstacles)
  !-----------------------------------------------------------------------------
  subroutine compute_active_mask_3d(mesh, fields, cfg, phase_conf, water_th, mask_obs, mask_out)
    type(mesh_3d_t),        intent(in)  :: mesh
    type(flow_fields_3d_t), intent(in)  :: fields
    type(config_t),         intent(in)  :: cfg
    logical,                intent(in)  :: phase_conf, mask_obs
    real(dp),               intent(in)  :: water_th
    integer(ip),            intent(out) :: mask_out(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)

    integer(ip) :: i, j, k, nx, ny, nz
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    mask_out = 1_ip
    do k = 0_ip, nz + 1_ip
       do j = 0_ip, ny + 1_ip
          do i = 0_ip, nx + 1_ip
             if (mask_obs .and. fields%solid_mask(i,j,k) /= 0_ip) mask_out(i,j,k) = 0_ip
             if (cfg%enable_two_phase .and. phase_conf) then
                if (fields%C(i,j,k) < water_th) mask_out(i,j,k) = 0_ip
             end if
          end do
       end do
    end do
  end subroutine compute_active_mask_3d

  !=============================================================================
  ! Initialisation du nuage VSM 3D depuis un champ eulérien déjà rempli
  !=============================================================================
  subroutine vsm3d_init_from_field(solver, mesh, field, active_mask, ppdpc)
    type(scalar_vsm_3d_t), intent(inout) :: solver
    type(mesh_3d_t),       intent(in)    :: mesh
    real(dp),              intent(in)    :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    integer(ip),           intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    integer(ip),           intent(in)    :: ppdpc

    integer(ip) :: i, j, k, si, sj, sk, nx, ny, nz, npd
    real(dp)    :: wx, wy, wz, x0, y0, z0

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    npd = max(1_ip, ppdpc)
    wx = mesh%dx / real(npd, dp); wy = mesh%dy / real(npd, dp); wz = mesh%dz / real(npd, dp)

    call ensure_vsm3d_capacity(solver, nx * ny * nz * npd * npd * npd + 64_ip)
    solver%count = 0_ip

    do k = 1_ip, nz
       z0 = z_face(mesh, k)
       do j = 1_ip, ny
          y0 = y_face(mesh, j)
          do i = 1_ip, nx
             if (active_mask(i, j, k) == 0_ip) cycle
             x0 = x_face(mesh, i)
             do sk = 0_ip, npd - 1_ip
                do sj = 0_ip, npd - 1_ip
                   do si = 0_ip, npd - 1_ip
                      solver%count = solver%count + 1_ip
                      solver%particles(solver%count)%x = x0 + (real(si, dp) + 0.5_dp) * wx
                      solver%particles(solver%count)%y = y0 + (real(sj, dp) + 0.5_dp) * wy
                      solver%particles(solver%count)%z = z0 + (real(sk, dp) + 0.5_dp) * wz
                      solver%particles(solver%count)%phi = field(i, j, k)
                      solver%particles(solver%count)%wx  = wx
                      solver%particles(solver%count)%wy  = wy
                      solver%particles(solver%count)%wz  = wz
                      solver%particles(solver%count)%i_cell = i
                      solver%particles(solver%count)%j_cell = j
                      solver%particles(solver%count)%k_cell = k
                      solver%particles(solver%count)%active = .true.
                   end do
                end do
             end do
          end do
       end do
    end do
    solver%is_init = .true.
  end subroutine vsm3d_init_from_field

  !=============================================================================
  ! Initialisation des champs scalaires Phi ou Sédiment S 3D depuis config_t
  !=============================================================================
  subroutine vsm3d_init_scalar_ic(solver, mesh, cfg, fields)
    type(scalar_vsm_3d_t),  intent(inout) :: solver
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    type(flow_fields_3d_t), intent(inout) :: fields

    integer(ip) :: i, j, k, nx, ny, nz
    integer(ip), allocatable :: mask(:, :, :)
    real(dp)    :: x, y, z, r2, r0

    if (.not. allocated(fields%phi)) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    fields%phi = 0.0_dp

    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny
          y = y_center(mesh, j)
          do i = 1_ip, nx
             x = x_center(mesh, i)
             select case (trim(adjustl(cfg%scalar_transport%ic_type)))
             case ("UNIFORM")
                fields%phi(i,j,k) = cfg%scalar_transport%ic_value
             case ("BOX")
                if (x >= cfg%scalar_transport%ic_x0 .and. x <= cfg%scalar_transport%ic_x1 .and. &
                    y >= cfg%scalar_transport%ic_y0 .and. y <= cfg%scalar_transport%ic_y1 .and. &
                    z >= cfg%scalar_transport%ic_z0 .and. z <= cfg%scalar_transport%ic_z1) then
                   fields%phi(i,j,k) = cfg%scalar_transport%ic_value
                end if
             case ("SPHERE", "DISK")
                r2 = (x - cfg%scalar_transport%ic_xc)**2 + (y - cfg%scalar_transport%ic_yc)**2 + &
                     (z - cfg%scalar_transport%ic_zc)**2
                if (r2 <= cfg%scalar_transport%ic_radius ** 2) fields%phi(i,j,k) = cfg%scalar_transport%ic_value
             case ("GAUSSIAN", "GAUSSIAN_3D")
                r0 = max(1.0e-6_dp, cfg%scalar_transport%ic_radius)
                r2 = ((x - cfg%scalar_transport%ic_xc)**2 + (y - cfg%scalar_transport%ic_yc)**2 + &
                      (z - cfg%scalar_transport%ic_zc)**2) / (r0 * r0)
                fields%phi(i,j,k) = cfg%scalar_transport%ic_value * exp(-r2)
             case default
                fields%phi(i,j,k) = 0.0_dp
             end select
          end do
       end do
    end do

    allocate(mask(0:nx+1, 0:ny+1, 0:nz+1))
    call compute_active_mask_3d(mesh, fields, cfg, cfg%scalar_transport%phase_confined, &
                                cfg%scalar_transport%water_threshold, cfg%scalar_transport%mask_obstacles, mask)
    where (mask == 0_ip) fields%phi = 0.0_dp
    call exchange_halos_scalar_3d(fields%phi, mesh, fields%halos)

    if (trim(adjustl(cfg%scalar_transport%scheme)) == "VSM_CVI" .or. &
        trim(adjustl(cfg%scalar_transport%scheme)) == "VSM_BILINEAR") then
       call vsm3d_init_from_field(solver, mesh, fields%phi, mask, cfg%vsm%ppdpc)
    end if
  end subroutine vsm3d_init_scalar_ic

  subroutine vsm3d_init_sediment_ic(solver, mesh, cfg, fields)
    type(scalar_vsm_3d_t),  intent(inout) :: solver
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    type(flow_fields_3d_t), intent(inout) :: fields

    integer(ip) :: i, j, k, nx, ny, nz
    integer(ip), allocatable :: mask(:, :, :)
    real(dp)    :: x, y, z, r2, ws_abs, diff_s

    if (.not. allocated(fields%S)) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    fields%S = 0.0_dp
    if (allocated(fields%bed_mass)) fields%bed_mass = cfg%sediment%initial_bed_mass

    ws_abs = abs(cfg%sediment%w_s0)
    diff_s = max(1.0e-12_dp, cfg%sediment%diffusivity)

    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny
          y = y_center(mesh, j)
          do i = 1_ip, nx
             x = x_center(mesh, i)
             select case (trim(adjustl(cfg%sediment%ic_type)))
             case ("UNIFORM")
                fields%S(i,j,k) = cfg%sediment%ic_value
             case ("BOX")
                if (x >= cfg%sediment%ic_x0 .and. x <= cfg%sediment%ic_x1 .and. &
                    y >= cfg%sediment%ic_y0 .and. y <= cfg%sediment%ic_y1 .and. &
                    z >= cfg%sediment%ic_z0 .and. z <= cfg%sediment%ic_z1) then
                   fields%S(i,j,k) = cfg%sediment%ic_value
                end if
             case ("SPHERE", "DISK")
                r2 = (x - cfg%sediment%ic_xc)**2 + (y - cfg%sediment%ic_yc)**2 + &
                     (z - cfg%sediment%ic_zc)**2
                if (r2 <= cfg%sediment%ic_radius ** 2) fields%S(i,j,k) = cfg%sediment%ic_value
             case ("ROUSE", "PARABOLIC_ROUSE")
                fields%S(i,j,k) = cfg%sediment%ic_value * exp(-ws_abs * y / diff_s)
             case default
                fields%S(i,j,k) = 0.0_dp
             end select
          end do
       end do
    end do

    allocate(mask(0:nx+1, 0:ny+1, 0:nz+1))
    call compute_active_mask_3d(mesh, fields, cfg, cfg%sediment%phase_confined, &
                                cfg%sediment%water_threshold, cfg%sediment%mask_obstacles, mask)
    where (mask == 0_ip) fields%S = 0.0_dp
    call exchange_halos_scalar_3d(fields%S, mesh, fields%halos)

    if (trim(adjustl(cfg%sediment%scheme)) == "VSM_CVI" .or. &
        trim(adjustl(cfg%sediment%scheme)) == "VSM_BILINEAR") then
       call vsm3d_init_from_field(solver, mesh, fields%S, mask, cfg%vsm%ppdpc)
    end if
  end subroutine vsm3d_init_sediment_ic

  !=============================================================================
  ! Advection RK2-Heun 3D avec CVI 3D et routage MPI 6 passes
  !=============================================================================
  subroutine vsm3d_advect_rk2(solver, mesh, fields, scheme, dt)
    type(scalar_vsm_3d_t),  intent(inout) :: solver
    type(mesh_3d_t),        intent(in)    :: mesh
    type(flow_fields_3d_t), intent(in)    :: fields
    character(len=*),       intent(in)    :: scheme
    real(dp),               intent(in)    :: dt

    integer(ip), parameter :: NW = 7_ip
    integer(ip) :: p, k, nx, ny, nz, n_rem, n_cur
    real(dp)    :: x0, y0, z0, xs, ys, zs, u1, v1, w1, u2, v2, w2
    real(dp)    :: xmin_l, xmax_l, ymin_l, ymax_l, zmin_l, zmax_l, coord
    real(dp), parameter :: eps_b = 1.0e-12_dp
    logical     :: out_x, out_y, out_z
    integer(ip), allocatable :: rq_idx(:)
    real(dp),    allocatable :: rq_x0(:), rq_y0(:), rq_z0(:), rq_u1(:), rq_v1(:), rq_w1(:)
    real(dp),    allocatable :: pkt(:,:), s_neg(:), s_pos(:), r_neg(:), r_pos(:), tmp_p(:,:)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    xmin_l = x_face(mesh, 1_ip); xmax_l = x_face(mesh, nx + 1_ip)
    ymin_l = y_face(mesh, 1_ip); ymax_l = y_face(mesh, ny + 1_ip)
    zmin_l = z_face(mesh, 1_ip); zmax_l = z_face(mesh, nz + 1_ip)

    k = max(1_ip, solver%count)
    allocate(rq_idx(k), rq_x0(k), rq_y0(k), rq_z0(k), rq_u1(k), rq_v1(k), rq_w1(k))
    allocate(pkt(NW, k))
    n_rem = 0_ip; n_cur = 0_ip

    do p = 1_ip, solver%count
       if (.not. solver%particles(p)%active) cycle
       x0 = solver%particles(p)%x; y0 = solver%particles(p)%y; z0 = solver%particles(p)%z
       call interpolate_velocity_cvi_3d(mesh, fields%u, fields%v, fields%w, x0, y0, z0, scheme, u1, v1, w1)
       xs = x0 + dt * u1; ys = y0 + dt * v1; zs = z0 + dt * w1

       if (mesh%periodic_x .and. mesh%px == 1_ip) then
          xs = xs - mesh%lx * floor(xs / mesh%lx); if (xs >= mesh%lx) xs = 0.0_dp
       else if (.not. mesh%periodic_x) then
          if (mesh%is_boundary_left  .and. xs < 0.0_dp)   xs = eps_b * mesh%dx
          if (mesh%is_boundary_right .and. xs >= mesh%lx) xs = mesh%lx - eps_b * mesh%dx
       end if
       if (mesh%periodic_y .and. mesh%py == 1_ip) then
          ys = ys - mesh%ly * floor(ys / mesh%ly); if (ys >= mesh%ly) ys = 0.0_dp
       else if (.not. mesh%periodic_y) then
          if (mesh%is_boundary_bottom .and. ys < 0.0_dp)   ys = eps_b * mesh%dy
          if (mesh%is_boundary_top    .and. ys >= mesh%ly) ys = mesh%ly - eps_b * mesh%dy
       end if
       if (mesh%periodic_z .and. mesh%pz == 1_ip) then
          zs = zs - mesh%lz * floor(zs / mesh%lz); if (zs >= mesh%lz) zs = 0.0_dp
       else if (.not. mesh%periodic_z) then
          if (mesh%is_boundary_back  .and. zs < 0.0_dp)   zs = eps_b * mesh%dz
          if (mesh%is_boundary_front .and. zs >= mesh%lz) zs = mesh%lz - eps_b * mesh%dz
       end if

       out_x = (mesh%px > 1_ip) .and. ((xs < xmin_l .and. mesh%neighbor_west  /= MPI_PROC_NULL) .or. &
                                       (xs >= xmax_l .and. mesh%neighbor_east /= MPI_PROC_NULL))
       out_y = (mesh%py > 1_ip) .and. ((ys < ymin_l .and. mesh%neighbor_south /= MPI_PROC_NULL) .or. &
                                       (ys >= ymax_l .and. mesh%neighbor_north /= MPI_PROC_NULL))
       out_z = (mesh%pz > 1_ip) .and. ((zs < zmin_l .and. mesh%neighbor_back  /= MPI_PROC_NULL) .or. &
                                       (zs >= zmax_l .and. mesh%neighbor_front /= MPI_PROC_NULL))

       if (mesh%size <= 1_ip .or. (.not. out_x .and. .not. out_y .and. .not. out_z)) then
          call interpolate_velocity_cvi_3d(mesh, fields%u, fields%v, fields%w, xs, ys, zs, scheme, u2, v2, w2)
          solver%particles(p)%x = x0 + 0.5_dp * dt * (u1 + u2)
          solver%particles(p)%y = y0 + 0.5_dp * dt * (v1 + v2)
          solver%particles(p)%z = z0 + 0.5_dp * dt * (w1 + w2)
       else
          n_rem = n_rem + 1_ip
          rq_idx(n_rem) = p; rq_x0(n_rem) = x0; rq_y0(n_rem) = y0; rq_z0(n_rem) = z0
          rq_u1(n_rem)  = u1; rq_v1(n_rem) = v1; rq_w1(n_rem) = w1
          n_cur = n_cur + 1_ip
          pkt(:, n_cur) = [real(n_rem, dp), 0.0_dp, 0.0_dp, 0.0_dp, xs, ys, zs]
       end if
    end do

    if (mesh%size > 1_ip) then
       call vsm_route_fwd(1_ip, mesh%px, mesh%coord_x, mesh%neighbor_west,  mesh%neighbor_east,  &
                          xmin_l, xmax_l, mesh%lx, mesh%periodic_x, 900_ip)
       call vsm_route_fwd(2_ip, mesh%py, mesh%coord_y, mesh%neighbor_south, mesh%neighbor_north, &
                          ymin_l, ymax_l, mesh%ly, mesh%periodic_y, 910_ip)
       call vsm_route_fwd(3_ip, mesh%pz, mesh%coord_z, mesh%neighbor_back,  mesh%neighbor_front, &
                          zmin_l, zmax_l, mesh%lz, mesh%periodic_z, 920_ip)
       do p = 1_ip, n_cur
          call interpolate_velocity_cvi_3d(mesh, fields%u, fields%v, fields%w, &
                                           pkt(5,p), pkt(6,p), pkt(7,p), scheme, u2, v2, w2)
          pkt(5,p) = u2; pkt(6,p) = v2; pkt(7,p) = w2
       end do
       call vsm_route_bwd(3_ip, mesh%pz, mesh%neighbor_back,  mesh%neighbor_front, 930_ip)
       call vsm_route_bwd(2_ip, mesh%py, mesh%neighbor_south, mesh%neighbor_north, 940_ip)
       call vsm_route_bwd(1_ip, mesh%px, mesh%neighbor_west,  mesh%neighbor_east,  950_ip)
       do p = 1_ip, n_cur
          k = nint(pkt(1, p), ip)
          if (k >= 1_ip .and. k <= n_rem) then
             solver%particles(rq_idx(k))%x = rq_x0(k) + 0.5_dp * dt * (rq_u1(k) + pkt(5,p))
             solver%particles(rq_idx(k))%y = rq_y0(k) + 0.5_dp * dt * (rq_v1(k) + pkt(6,p))
             solver%particles(rq_idx(k))%z = rq_z0(k) + 0.5_dp * dt * (rq_w1(k) + pkt(7,p))
          end if
       end do
    end if

  contains

    subroutine vsm_route_fwd(ax, np_ax, c_ax, nbr_neg, nbr_pos, lo_b, hi_b, l_dom, is_per, tag)
      integer(ip), intent(in) :: ax, np_ax, c_ax, nbr_neg, nbr_pos, tag
      real(dp),    intent(in) :: lo_b, hi_b, l_dom
      logical,     intent(in) :: is_per
      integer(ip) :: idx_d, idx_c, m, n_keep, n_sn, n_sp, n_rn, n_rp, n_tot, o

      if (np_ax <= 1_ip) return
      idx_d = 1_ip + ax; idx_c = 4_ip + ax
      allocate(s_neg(NW * max(1_ip, n_cur)), s_pos(NW * max(1_ip, n_cur)))
      n_sn = 0_ip; n_sp = 0_ip; n_keep = 0_ip
      do m = 1_ip, n_cur
         coord = pkt(idx_c, m)
         if (coord < lo_b .and. nbr_neg /= MPI_PROC_NULL) then
            if (is_per .and. c_ax == 0_ip) pkt(idx_c, m) = coord + l_dom
            s_neg(n_sn+1_ip:n_sn+NW) = pkt(1:NW, m); n_sn = n_sn + NW
         else if (coord >= hi_b .and. nbr_pos /= MPI_PROC_NULL) then
            if (is_per .and. c_ax == np_ax - 1_ip) pkt(idx_c, m) = coord - l_dom
            s_pos(n_sp+1_ip:n_sp+NW) = pkt(1:NW, m); n_sp = n_sp + NW
         else
            n_keep = n_keep + 1_ip
            if (n_keep /= m) pkt(1:NW, n_keep) = pkt(1:NW, m)
         end if
      end do
      call mpi_xchg_1d(mesh%comm, nbr_neg, nbr_pos, tag, s_neg, n_sn, s_pos, n_sp, r_neg, n_rn, r_pos, n_rp)
      n_tot = n_keep + (n_rn + n_rp) / NW
      if (n_tot > size(pkt, 2)) then
         allocate(tmp_p(NW, max(n_tot + 16_ip, 2_ip * size(pkt, 2))))
         if (n_keep > 0_ip) tmp_p(:, 1:n_keep) = pkt(:, 1:n_keep)
         call move_alloc(tmp_p, pkt)
      end if
      n_cur = n_keep
      do m = 0_ip, n_rp / NW - 1_ip
         o = m * NW; n_cur = n_cur + 1_ip; pkt(1:NW, n_cur) = r_pos(o+1_ip:o+NW); pkt(idx_d, n_cur) = -1.0_dp
      end do
      do m = 0_ip, n_rn / NW - 1_ip
         o = m * NW; n_cur = n_cur + 1_ip; pkt(1:NW, n_cur) = r_neg(o+1_ip:o+NW); pkt(idx_d, n_cur) =  1.0_dp
      end do
      deallocate(s_neg, s_pos, r_neg, r_pos)
    end subroutine vsm_route_fwd

    subroutine vsm_route_bwd(ax, np_ax, nbr_neg, nbr_pos, tag)
      integer(ip), intent(in) :: ax, np_ax, nbr_neg, nbr_pos, tag
      integer(ip) :: idx_d, m, n_keep, n_sn, n_sp, n_rn, n_rp, n_tot, o, dv

      if (np_ax <= 1_ip) return
      idx_d = 1_ip + ax
      allocate(s_neg(NW * max(1_ip, n_cur)), s_pos(NW * max(1_ip, n_cur)))
      n_sn = 0_ip; n_sp = 0_ip; n_keep = 0_ip
      do m = 1_ip, n_cur
         dv = nint(pkt(idx_d, m), ip)
         if (dv == 1_ip) then
            s_neg(n_sn+1_ip:n_sn+NW) = pkt(1:NW, m); n_sn = n_sn + NW
         else if (dv == -1_ip) then
            s_pos(n_sp+1_ip:n_sp+NW) = pkt(1:NW, m); n_sp = n_sp + NW
         else
            n_keep = n_keep + 1_ip
            if (n_keep /= m) pkt(1:NW, n_keep) = pkt(1:NW, m)
         end if
      end do
      call mpi_xchg_1d(mesh%comm, nbr_neg, nbr_pos, tag, s_neg, n_sn, s_pos, n_sp, r_neg, n_rn, r_pos, n_rp)
      n_tot = n_keep + (n_rn + n_rp) / NW
      if (n_tot > size(pkt, 2)) then
         allocate(tmp_p(NW, max(n_tot + 16_ip, 2_ip * size(pkt, 2))))
         if (n_keep > 0_ip) tmp_p(:, 1:n_keep) = pkt(:, 1:n_keep)
         call move_alloc(tmp_p, pkt)
      end if
      n_cur = n_keep
      do m = 0_ip, n_rp / NW - 1_ip
         o = m * NW; n_cur = n_cur + 1_ip; pkt(1:NW, n_cur) = r_pos(o+1_ip:o+NW)
      end do
      do m = 0_ip, n_rn / NW - 1_ip
         o = m * NW; n_cur = n_cur + 1_ip; pkt(1:NW, n_cur) = r_neg(o+1_ip:o+NW)
      end do
      deallocate(s_neg, s_pos, r_neg, r_pos)
    end subroutine vsm_route_bwd
  end subroutine vsm3d_advect_rk2

  !=============================================================================
  ! Migration MPI 3 passes (X -> Y -> Z) des particules volumiques VSM 3D
  !=============================================================================
  subroutine vsm3d_migrate_mpi(solver, mesh)
    type(scalar_vsm_3d_t), intent(inout) :: solver
    type(mesh_3d_t),       intent(in)    :: mesh

    integer(ip), parameter :: NA = 7_ip ! (x, y, z, phi, wx, wy, wz)
    integer(ip) :: p, k, nx, ny, nz
    real(dp)    :: xmin_l, xmax_l, ymin_l, ymax_l, zmin_l, zmax_l, xp, yp, zp
    real(dp), parameter :: eps_b = 1.0e-12_dp

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    xmin_l = x_face(mesh, 1_ip); xmax_l = x_face(mesh, nx + 1_ip)
    ymin_l = y_face(mesh, 1_ip); ymax_l = y_face(mesh, ny + 1_ip)
    zmin_l = z_face(mesh, 1_ip); zmax_l = z_face(mesh, nz + 1_ip)

    do p = 1_ip, solver%count
       if (.not. solver%particles(p)%active) cycle
       if (mesh%periodic_x .and. mesh%px == 1_ip) then
          solver%particles(p)%x = solver%particles(p)%x - mesh%lx * floor(solver%particles(p)%x / mesh%lx)
          if (solver%particles(p)%x >= mesh%lx) solver%particles(p)%x = 0.0_dp
       else if (.not. mesh%periodic_x) then
          if (mesh%is_boundary_left  .and. solver%particles(p)%x < 0.0_dp)   solver%particles(p)%x = eps_b * mesh%dx
          if (mesh%is_boundary_right .and. solver%particles(p)%x >= mesh%lx) solver%particles(p)%x = mesh%lx - eps_b * mesh%dx
       end if
       if (mesh%periodic_y .and. mesh%py == 1_ip) then
          solver%particles(p)%y = solver%particles(p)%y - mesh%ly * floor(solver%particles(p)%y / mesh%ly)
          if (solver%particles(p)%y >= mesh%ly) solver%particles(p)%y = 0.0_dp
       else if (.not. mesh%periodic_y) then
          if (mesh%is_boundary_bottom .and. solver%particles(p)%y < 0.0_dp)   solver%particles(p)%y = eps_b * mesh%dy
          if (mesh%is_boundary_top    .and. solver%particles(p)%y >= mesh%ly) solver%particles(p)%y = mesh%ly - eps_b * mesh%dy
       end if
       if (mesh%periodic_z .and. mesh%pz == 1_ip) then
          solver%particles(p)%z = solver%particles(p)%z - mesh%lz * floor(solver%particles(p)%z / mesh%lz)
          if (solver%particles(p)%z >= mesh%lz) solver%particles(p)%z = 0.0_dp
       else if (.not. mesh%periodic_z) then
          if (mesh%is_boundary_back  .and. solver%particles(p)%z < 0.0_dp)   solver%particles(p)%z = eps_b * mesh%dz
          if (mesh%is_boundary_front .and. solver%particles(p)%z >= mesh%lz) solver%particles(p)%z = mesh%lz - eps_b * mesh%dz
       end if
    end do

    if (mesh%size > 1_ip) then
       call mig_ax(1_ip, mesh%px, mesh%coord_x, mesh%neighbor_west,  mesh%neighbor_east,  &
                   xmin_l, xmax_l, mesh%lx, mesh%periodic_x, 960_ip)
       call mig_ax(2_ip, mesh%py, mesh%coord_y, mesh%neighbor_south, mesh%neighbor_north, &
                   ymin_l, ymax_l, mesh%ly, mesh%periodic_y, 970_ip)
       call mig_ax(3_ip, mesh%pz, mesh%coord_z, mesh%neighbor_back,  mesh%neighbor_front, &
                   zmin_l, zmax_l, mesh%lz, mesh%periodic_z, 980_ip)
    end if

    k = 0_ip
    do p = 1_ip, solver%count
       if (.not. solver%particles(p)%active) cycle
       xp = solver%particles(p)%x; yp = solver%particles(p)%y; zp = solver%particles(p)%z
       if (.not. (ieee_is_finite(xp) .and. ieee_is_finite(yp) .and. ieee_is_finite(zp))) cycle
       k = k + 1_ip
       if (k /= p) solver%particles(k) = solver%particles(p)
       solver%particles(k)%i_cell = max(1_ip, min(nx, int(floor((xp - xmin_l) / mesh%dx), ip) + 1_ip))
       solver%particles(k)%j_cell = max(1_ip, min(ny, int(floor((yp - ymin_l) / mesh%dy), ip) + 1_ip))
       solver%particles(k)%k_cell = max(1_ip, min(nz, int(floor((zp - zmin_l) / mesh%dz), ip) + 1_ip))
    end do
    solver%count = k

  contains

    subroutine mig_ax(ax, np_ax, c_ax, nbr_neg, nbr_pos, lo_b, hi_b, l_dom, is_per, tag)
      integer(ip), intent(in) :: ax, np_ax, c_ax, nbr_neg, nbr_pos, tag
      real(dp),    intent(in) :: lo_b, hi_b, l_dom
      logical,     intent(in) :: is_per
      real(dp), allocatable   :: s_neg(:), s_pos(:), r_neg(:), r_pos(:)
      integer(ip) :: m, n_sn, n_sp, n_rn, n_rp, o
      real(dp)    :: val, sh, buf(NA)

      if (np_ax <= 1_ip) return
      allocate(s_neg(NA * max(1_ip, solver%count)), s_pos(NA * max(1_ip, solver%count)))
      n_sn = 0_ip; n_sp = 0_ip
      do m = 1_ip, solver%count
         if (.not. solver%particles(m)%active) cycle
         select case (ax)
         case (1_ip); val = solver%particles(m)%x
         case (2_ip); val = solver%particles(m)%y
         case default; val = solver%particles(m)%z
         end select
         if (val < lo_b .and. nbr_neg /= MPI_PROC_NULL) then
            sh = val; if (is_per .and. c_ax == 0_ip) sh = val + l_dom
            buf = [solver%particles(m)%x, solver%particles(m)%y, solver%particles(m)%z, &
                   solver%particles(m)%phi, solver%particles(m)%wx, solver%particles(m)%wy, solver%particles(m)%wz]
            buf(ax) = sh
            s_neg(n_sn+1_ip:n_sn+NA) = buf; n_sn = n_sn + NA
            solver%particles(m)%active = .false.
         else if (val >= hi_b .and. nbr_pos /= MPI_PROC_NULL) then
            sh = val; if (is_per .and. c_ax == np_ax - 1_ip) sh = val - l_dom
            buf = [solver%particles(m)%x, solver%particles(m)%y, solver%particles(m)%z, &
                   solver%particles(m)%phi, solver%particles(m)%wx, solver%particles(m)%wy, solver%particles(m)%wz]
            buf(ax) = sh
            s_pos(n_sp+1_ip:n_sp+NA) = buf; n_sp = n_sp + NA
            solver%particles(m)%active = .false.
         end if
      end do
      call mpi_xchg_1d(mesh%comm, nbr_neg, nbr_pos, tag, s_neg, n_sn, s_pos, n_sp, r_neg, n_rn, r_pos, n_rp)
      call ensure_vsm3d_capacity(solver, solver%count + (n_rn + n_rp) / NA + 16_ip)
      do m = 0_ip, n_rp / NA - 1_ip
         o = m * NA; solver%count = solver%count + 1_ip
         solver%particles(solver%count)%x   = r_pos(o+1_ip); solver%particles(solver%count)%y = r_pos(o+2_ip)
         solver%particles(solver%count)%z   = r_pos(o+3_ip); solver%particles(solver%count)%phi = r_pos(o+4_ip)
         solver%particles(solver%count)%wx  = r_pos(o+5_ip); solver%particles(solver%count)%wy  = r_pos(o+6_ip)
         solver%particles(solver%count)%wz  = r_pos(o+7_ip); solver%particles(solver%count)%active = .true.
      end do
      do m = 0_ip, n_rn / NA - 1_ip
         o = m * NA; solver%count = solver%count + 1_ip
         solver%particles(solver%count)%x   = r_neg(o+1_ip); solver%particles(solver%count)%y = r_neg(o+2_ip)
         solver%particles(solver%count)%z   = r_neg(o+3_ip); solver%particles(solver%count)%phi = r_neg(o+4_ip)
         solver%particles(solver%count)%wx  = r_neg(o+5_ip); solver%particles(solver%count)%wy  = r_neg(o+6_ip)
         solver%particles(solver%count)%wz  = r_neg(o+7_ip); solver%particles(solver%count)%active = .true.
      end do
      deallocate(s_neg, s_pos, r_neg, r_pos)
    end subroutine mig_ax
  end subroutine vsm3d_migrate_mpi

  !=============================================================================
  ! Projection P2G conservative par recouvrement 3D + accumulate_cell_halo_3d
  !=============================================================================
  subroutine vsm3d_project_p2g(solver, mesh, active_mask, phi_out)
    type(scalar_vsm_3d_t), intent(in)    :: solver
    type(mesh_3d_t),       intent(in)    :: mesh
    integer(ip),           intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),              intent(inout) :: phi_out(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)

    integer(ip) :: nx, ny, nz, p, di, dj, dk, ci, cj, ck, n_ov, m
    integer(ip) :: oi(27), oj(27), ok(27)
    real(dp)    :: ov(27), vp, x0p, x1p, y0p, y1p, z0p, z1p, ox, oy, oz, ov_s, sc
    real(dp), allocatable :: num_a(:,:,:), den_a(:,:,:)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    allocate(num_a(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)
    allocate(den_a(0:nx+1, 0:ny+1, 0:nz+1), source=0.0_dp)

    do p = 1_ip, solver%count
       if (.not. solver%particles(p)%active) cycle
       vp  = solver%particles(p)%wx * solver%particles(p)%wy * solver%particles(p)%wz
       x0p = solver%particles(p)%x - 0.5_dp * solver%particles(p)%wx
       x1p = solver%particles(p)%x + 0.5_dp * solver%particles(p)%wx
       y0p = solver%particles(p)%y - 0.5_dp * solver%particles(p)%wy
       y1p = solver%particles(p)%y + 0.5_dp * solver%particles(p)%wy
       z0p = solver%particles(p)%z - 0.5_dp * solver%particles(p)%wz
       z1p = solver%particles(p)%z + 0.5_dp * solver%particles(p)%wz

       n_ov = 0_ip; ov_s = 0.0_dp
       do dk = -1_ip, 1_ip
          ck = solver%particles(p)%k_cell + dk
          if (ck < 0_ip .or. ck > nz + 1_ip) cycle
          if ((ck == 0_ip .and. mesh%is_boundary_back) .or. (ck == nz + 1_ip .and. mesh%is_boundary_front)) cycle
          oz = max(0.0_dp, min(z1p, z_face(mesh, ck+1_ip)) - max(z0p, z_face(mesh, ck)))
          if (oz <= 0.0_dp) cycle
          do dj = -1_ip, 1_ip
             cj = solver%particles(p)%j_cell + dj
             if (cj < 0_ip .or. cj > ny + 1_ip) cycle
             if ((cj == 0_ip .and. mesh%is_boundary_bottom) .or. (cj == ny + 1_ip .and. mesh%is_boundary_top)) cycle
             oy = max(0.0_dp, min(y1p, y_face(mesh, cj+1_ip)) - max(y0p, y_face(mesh, cj)))
             if (oy <= 0.0_dp) cycle
             do di = -1_ip, 1_ip
                ci = solver%particles(p)%i_cell + di
                if (ci < 0_ip .or. ci > nx + 1_ip) cycle
                if ((ci == 0_ip .and. mesh%is_boundary_left) .or. (ci == nx + 1_ip .and. mesh%is_boundary_right)) cycle
                if (active_mask(ci, cj, ck) == 0_ip) cycle
                ox = max(0.0_dp, min(x1p, x_face(mesh, ci+1_ip)) - max(x0p, x_face(mesh, ci)))
                if (ox <= 0.0_dp) cycle
                n_ov = n_ov + 1_ip
                oi(n_ov) = ci; oj(n_ov) = cj; ok(n_ov) = ck
                ov(n_ov) = ox * oy * oz
                ov_s = ov_s + ov(n_ov)
             end do
          end do
       end do

       if (ov_s > 1.0e-30_dp) then
          sc = vp / ov_s
          do m = 1_ip, n_ov
             num_a(oi(m), oj(m), ok(m)) = num_a(oi(m), oj(m), ok(m)) + (ov(m) * sc) * solver%particles(p)%phi
             den_a(oi(m), oj(m), ok(m)) = den_a(oi(m), oj(m), ok(m)) + (ov(m) * sc)
          end do
       else
          ci = solver%particles(p)%i_cell; cj = solver%particles(p)%j_cell; ck = solver%particles(p)%k_cell
          if (active_mask(ci, cj, ck) /= 0_ip) then
             num_a(ci, cj, ck) = num_a(ci, cj, ck) + vp * solver%particles(p)%phi
             den_a(ci, cj, ck) = den_a(ci, cj, ck) + vp
          end if
       end if
    end do

    call accumulate_cell_halo_3d(mesh, num_a)
    call accumulate_cell_halo_3d(mesh, den_a)

    do ck = 1_ip, nz
       do cj = 1_ip, ny
          do ci = 1_ip, nx
             if (active_mask(ci, cj, ck) == 0_ip) then
                phi_out(ci, cj, ck) = 0.0_dp
             else if (den_a(ci, cj, ck) > 1.0e-30_dp) then
                phi_out(ci, cj, ck) = num_a(ci, cj, ck) / den_a(ci, cj, ck)
             end if
          end do
       end do
    end do
    call exchange_halos_scalar_3d(phi_out, mesh)
  end subroutine vsm3d_project_p2g

  !=============================================================================
  ! Diffusion implicite 3D + réaction Monod + sources volumiques (PCG+GMG)
  !=============================================================================
  subroutine vsm3d_solve_diffusion(mesh, cfg, fields, active_mask, d_mol, sc_t, &
                                   k_rxn, src_vol, dt, use_cn, phi_io)
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    type(flow_fields_3d_t), intent(in)    :: fields
    integer(ip),            intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),               intent(in)    :: d_mol, sc_t, dt
    real(dp),               intent(in)    :: k_rxn(1:mesh%nx_local, 1:mesh%ny_local, 1:mesh%nz_local)
    real(dp),               intent(in)    :: src_vol(1:mesh%nx_local, 1:mesh%ny_local, 1:mesh%nz_local)
    logical,                intent(in)    :: use_cn
    real(dp),               intent(inout) :: phi_io(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)

    integer(ip) :: i, j, k, nx, ny, nz, iters
    real(dp)    :: th, dx2, dy2, dz2, d_loc, d_nb, df, lap_exp
    real(dp), allocatable :: diff_c(:,:,:), aW(:,:,:), aE(:,:,:), aS(:,:,:), aN(:,:,:), aB(:,:,:), aF(:,:,:), aP(:,:,:)
    real(dp), allocatable :: rhs(:,:,:)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    th = merge(0.5_dp, 1.0_dp, use_cn)
    dx2 = mesh%dx * mesh%dx; dy2 = mesh%dy * mesh%dy; dz2 = mesh%dz * mesh%dz

    allocate(diff_c(0:nx+1, 0:ny+1, 0:nz+1), source=d_mol)
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             d_loc = d_mol
             if (cfg%turbulence%enabled .and. allocated(fields%mu_t)) then
                d_loc = d_loc + fields%mu_t(i,j,k) / max(1.0e-12_dp, fields%rho(i,j,k) * sc_t)
             end if
             if (cfg%biofilm%enabled .and. allocated(fields%eps_f) .and. allocated(fields%B)) then
                d_loc = d_loc * biofilm_diffusivity_factor(fields%B(i,j,k), fields%eps_f(i,j,k), cfg%biofilm)
             end if
             diff_c(i, j, k) = d_loc
          end do
       end do
    end do
    call exchange_halos_scalar_3d(diff_c, mesh)
    call exchange_halos_scalar_3d(phi_io, mesh)

    allocate(aW(nx,ny,nz), aE(nx,ny,nz), aS(nx,ny,nz), aN(nx,ny,nz), aB(nx,ny,nz), aF(nx,ny,nz), aP(nx,ny,nz))
    allocate(rhs(nx,ny,nz))
    aW = 0.0_dp; aE = 0.0_dp; aS = 0.0_dp; aN = 0.0_dp; aB = 0.0_dp; aF = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (active_mask(i, j, k) == 0_ip) then
                aP(i,j,k) = 1.0_dp; rhs(i,j,k) = 0.0_dp
                cycle
             end if
             d_loc = diff_c(i, j, k)
             lap_exp = 0.0_dp

             ! Face Ouest
             if (.not. (i == 1_ip .and. mesh%is_boundary_left)) then
                if (active_mask(i-1, j, k) /= 0_ip) then
                   d_nb = diff_c(i-1, j, k)
                   df   = 2.0_dp * d_loc * d_nb / max(1.0e-30_dp, d_loc + d_nb)
                   aW(i,j,k) = th * dt * df / dx2
                   lap_exp = lap_exp + (1.0_dp - th) * dt * df * (phi_io(i-1,j,k) - phi_io(i,j,k)) / dx2
                end if
             end if
             ! Face Est
             if (.not. (i == nx .and. mesh%is_boundary_right)) then
                if (active_mask(i+1, j, k) /= 0_ip) then
                   d_nb = diff_c(i+1, j, k)
                   df   = 2.0_dp * d_loc * d_nb / max(1.0e-30_dp, d_loc + d_nb)
                   aE(i,j,k) = th * dt * df / dx2
                   lap_exp = lap_exp + (1.0_dp - th) * dt * df * (phi_io(i+1,j,k) - phi_io(i,j,k)) / dx2
                end if
             end if
             ! Face Sud
             if (.not. (j == 1_ip .and. mesh%is_boundary_bottom)) then
                if (active_mask(i, j-1, k) /= 0_ip) then
                   d_nb = diff_c(i, j-1, k)
                   df   = 2.0_dp * d_loc * d_nb / max(1.0e-30_dp, d_loc + d_nb)
                   aS(i,j,k) = th * dt * df / dy2
                   lap_exp = lap_exp + (1.0_dp - th) * dt * df * (phi_io(i,j-1,k) - phi_io(i,j,k)) / dy2
                end if
             end if
             ! Face Nord
             if (.not. (j == ny .and. mesh%is_boundary_top)) then
                if (active_mask(i, j+1, k) /= 0_ip) then
                   d_nb = diff_c(i, j+1, k)
                   df   = 2.0_dp * d_loc * d_nb / max(1.0e-30_dp, d_loc + d_nb)
                   aN(i,j,k) = th * dt * df / dy2
                   lap_exp = lap_exp + (1.0_dp - th) * dt * df * (phi_io(i,j+1,k) - phi_io(i,j,k)) / dy2
                end if
             end if
             ! Face Arrière
             if (.not. (k == 1_ip .and. mesh%is_boundary_back)) then
                if (active_mask(i, j, k-1) /= 0_ip) then
                   d_nb = diff_c(i, j, k-1)
                   df   = 2.0_dp * d_loc * d_nb / max(1.0e-30_dp, d_loc + d_nb)
                   aB(i,j,k) = th * dt * df / dz2
                   lap_exp = lap_exp + (1.0_dp - th) * dt * df * (phi_io(i,j,k-1) - phi_io(i,j,k)) / dz2
                end if
             end if
             ! Face Avant
             if (.not. (k == nz .and. mesh%is_boundary_front)) then
                if (active_mask(i, j, k+1) /= 0_ip) then
                   d_nb = diff_c(i, j, k+1)
                   df   = 2.0_dp * d_loc * d_nb / max(1.0e-30_dp, d_loc + d_nb)
                   aF(i,j,k) = th * dt * df / dz2
                   lap_exp = lap_exp + (1.0_dp - th) * dt * df * (phi_io(i,j,k+1) - phi_io(i,j,k)) / dz2
                end if
             end if

             aP(i,j,k)  = 1.0_dp + dt * max(0.0_dp, k_rxn(i,j,k)) + &
                          aW(i,j,k) + aE(i,j,k) + aS(i,j,k) + aN(i,j,k) + aB(i,j,k) + aF(i,j,k)
             rhs(i,j,k) = phi_io(i,j,k) + lap_exp + dt * src_vol(i,j,k)

             ! Conditions de Dirichlet scalaire sur les 6 faces si activées (ex. Thiele / entrée)
             if (i == 1_ip .and. mesh%is_boundary_left .and. cfg%bc_left%phi_type == BC_DIRICHLET) then
                aP(i,j,k)  = aP(i,j,k)  + 2.0_dp * th * dt * d_loc / dx2
                rhs(i,j,k) = rhs(i,j,k) + 2.0_dp * dt * d_loc * cfg%bc_left%phi_val / dx2 &
                                        - 2.0_dp * (1.0_dp - th) * dt * d_loc * phi_io(i,j,k) / dx2
             end if
             if (j == ny .and. mesh%is_boundary_top .and. cfg%bc_top%phi_type == BC_DIRICHLET) then
                aP(i,j,k)  = aP(i,j,k)  + 2.0_dp * th * dt * d_loc / dy2
                rhs(i,j,k) = rhs(i,j,k) + 2.0_dp * dt * d_loc * cfg%bc_top%phi_val / dy2 &
                                        - 2.0_dp * (1.0_dp - th) * dt * d_loc * phi_io(i,j,k) / dy2
             end if
          end do
       end do
    end do

    call solve_poisson_3d(mesh, aW, aE, aS, aN, aB, aF, aP, rhs, phi_io, &
                          1.0e-12_dp, 300_ip, iters, .false., use_mg=.true.)
    call exchange_halos_scalar_3d(phi_io, mesh)
  end subroutine vsm3d_solve_diffusion

  !=============================================================================
  ! Mise à jour FLIP par recouvrement 3D (delta_phi = phi_new - phi_star)
  !=============================================================================
  subroutine vsm3d_update_flip(solver, mesh, active_mask, delta_phi)
    type(scalar_vsm_3d_t), intent(inout) :: solver
    type(mesh_3d_t),       intent(in)    :: mesh
    integer(ip),           intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),              intent(in)    :: delta_phi(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)

    integer(ip) :: nx, ny, nz, p, di, dj, dk, ci, cj, ck
    real(dp)    :: x0p, x1p, y0p, y1p, z0p, z1p, ox, oy, oz, ov, w_sum, d_acc

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    do p = 1_ip, solver%count
       if (.not. solver%particles(p)%active) cycle
       x0p = solver%particles(p)%x - 0.5_dp * solver%particles(p)%wx
       x1p = solver%particles(p)%x + 0.5_dp * solver%particles(p)%wx
       y0p = solver%particles(p)%y - 0.5_dp * solver%particles(p)%wy
       y1p = solver%particles(p)%y + 0.5_dp * solver%particles(p)%wy
       z0p = solver%particles(p)%z - 0.5_dp * solver%particles(p)%wz
       z1p = solver%particles(p)%z + 0.5_dp * solver%particles(p)%wz

       w_sum = 0.0_dp; d_acc = 0.0_dp
       do dk = -1_ip, 1_ip
          ck = solver%particles(p)%k_cell + dk
          if (ck < 0_ip .or. ck > nz + 1_ip) cycle
          oz = max(0.0_dp, min(z1p, z_face(mesh, ck+1_ip)) - max(z0p, z_face(mesh, ck)))
          if (oz <= 0.0_dp) cycle
          do dj = -1_ip, 1_ip
             cj = solver%particles(p)%j_cell + dj
             if (cj < 0_ip .or. cj > ny + 1_ip) cycle
             oy = max(0.0_dp, min(y1p, y_face(mesh, cj+1_ip)) - max(y0p, y_face(mesh, cj)))
             if (oy <= 0.0_dp) cycle
             do di = -1_ip, 1_ip
                ci = solver%particles(p)%i_cell + di
                if (ci < 0_ip .or. ci > nx + 1_ip) cycle
                if (active_mask(ci, cj, ck) == 0_ip) cycle
                ox = max(0.0_dp, min(x1p, x_face(mesh, ci+1_ip)) - max(x0p, x_face(mesh, ci)))
                if (ox <= 0.0_dp) cycle
                ov = ox * oy * oz
                w_sum = w_sum + ov
                d_acc = d_acc + ov * delta_phi(ci, cj, ck)
             end do
          end do
       end do

       if (w_sum > 1.0e-30_dp) then
          solver%particles(p)%phi = solver%particles(p)%phi + d_acc / w_sum
       else
          solver%particles(p)%phi = solver%particles(p)%phi + &
               delta_phi(solver%particles(p)%i_cell, solver%particles(p)%j_cell, solver%particles(p)%k_cell)
       end if
    end do
  end subroutine vsm3d_update_flip

  !=============================================================================
  ! Élagage / Ré-ensemencement conservatif SUBOCTANT_2X2X2 (8 sous-octants)
  !=============================================================================
  subroutine vsm3d_prune_and_reseed(solver, mesh, active_mask, phi_grid, max_per_oct)
    type(scalar_vsm_3d_t), intent(inout) :: solver
    type(mesh_3d_t),       intent(in)    :: mesh
    integer(ip),           intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),              intent(in)    :: phi_grid(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    integer(ip),           intent(in)    :: max_per_oct

    integer(ip) :: nx, ny, nz, p, ic, jc, kc, oct, k_w, i, j, k, lim
    integer(ip), allocatable :: cnt_cell(:,:,:), oct_cnt(:,:,:,:), oct_keep(:,:,:,:)
    real(dp),    allocatable :: oct_vol(:,:,:,:), oct_mass(:,:,:,:)
    real(dp),    allocatable :: oct_x(:,:,:,:), oct_y(:,:,:,:), oct_z(:,:,:,:)
    real(dp)    :: vp, s_vol

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    lim = max(2_ip, max_per_oct)

    allocate(cnt_cell(nx, ny, nz), source=0_ip)
    allocate(oct_cnt(8, nx, ny, nz), source=0_ip)
    allocate(oct_keep(8, nx, ny, nz), source=0_ip)
    allocate(oct_vol(8, nx, ny, nz), source=0.0_dp)
    allocate(oct_mass(8, nx, ny, nz), source=0.0_dp)
    allocate(oct_x(8, nx, ny, nz), oct_y(8, nx, ny, nz), oct_z(8, nx, ny, nz))
    oct_x = 0.0_dp; oct_y = 0.0_dp; oct_z = 0.0_dp

    solver%last_reseeding_ops = 0_i8

    do p = 1_ip, solver%count
       if (.not. solver%particles(p)%active) cycle
       ic = solver%particles(p)%i_cell; jc = solver%particles(p)%j_cell; kc = solver%particles(p)%k_cell
       if (active_mask(ic, jc, kc) == 0_ip) then
          solver%particles(p)%active = .false.
          cycle
       end if
       oct = 1_ip + merge(1_ip, 0_ip, solver%particles(p)%x >= x_center(mesh, ic)) + &
                    merge(2_ip, 0_ip, solver%particles(p)%y >= y_center(mesh, jc)) + &
                    merge(4_ip, 0_ip, solver%particles(p)%z >= z_center(mesh, kc))
       cnt_cell(ic, jc, kc) = cnt_cell(ic, jc, kc) + 1_ip
       oct_cnt(oct, ic, jc, kc) = oct_cnt(oct, ic, jc, kc) + 1_ip
       vp = solver%particles(p)%wx * solver%particles(p)%wy * solver%particles(p)%wz
       oct_vol(oct, ic, jc, kc)  = oct_vol(oct, ic, jc, kc)  + vp
       oct_mass(oct, ic, jc, kc) = oct_mass(oct, ic, jc, kc) + vp * solver%particles(p)%phi
       oct_x(oct, ic, jc, kc)    = oct_x(oct, ic, jc, kc)    + vp * solver%particles(p)%x
       oct_y(oct, ic, jc, kc)    = oct_y(oct, ic, jc, kc)    + vp * solver%particles(p)%y
       oct_z(oct, ic, jc, kc)    = oct_z(oct, ic, jc, kc)    + vp * solver%particles(p)%z
       if (oct_keep(oct, ic, jc, kc) == 0_ip) oct_keep(oct, ic, jc, kc) = p
    end do

    ! Fusion conservative invariante par permutation (barycentre volumique)
    do p = 1_ip, solver%count
       if (.not. solver%particles(p)%active) cycle
       ic = solver%particles(p)%i_cell; jc = solver%particles(p)%j_cell; kc = solver%particles(p)%k_cell
       oct = 1_ip + merge(1_ip, 0_ip, solver%particles(p)%x >= x_center(mesh, ic)) + &
                    merge(2_ip, 0_ip, solver%particles(p)%y >= y_center(mesh, jc)) + &
                    merge(4_ip, 0_ip, solver%particles(p)%z >= z_center(mesh, kc))
       if (oct_cnt(oct, ic, jc, kc) > lim) then
          if (p == oct_keep(oct, ic, jc, kc)) then
             vp = max(1.0e-30_dp, oct_vol(oct, ic, jc, kc))
             s_vol = (vp / (mesh%dx * mesh%dy * mesh%dz)) ** (1.0_dp / 3.0_dp)
             solver%particles(p)%x   = oct_x(oct, ic, jc, kc) / vp
             solver%particles(p)%y   = oct_y(oct, ic, jc, kc) / vp
             solver%particles(p)%z   = oct_z(oct, ic, jc, kc) / vp
             solver%particles(p)%phi = oct_mass(oct, ic, jc, kc) / vp
             solver%particles(p)%wx  = s_vol * mesh%dx
             solver%particles(p)%wy  = s_vol * mesh%dy
             solver%particles(p)%wz  = s_vol * mesh%dz
             solver%last_reseeding_ops = solver%last_reseeding_ops + 1_i8
          else
             solver%particles(p)%active = .false.
          end if
       end if
    end do

    ! Compactage
    k_w = 0_ip
    do p = 1_ip, solver%count
       if (solver%particles(p)%active) then
          k_w = k_w + 1_ip
          if (k_w /= p) solver%particles(k_w) = solver%particles(p)
       end if
    end do
    solver%count = k_w

    ! Ré-ensemencement des cellules actives vides
    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (active_mask(i, j, k) /= 0_ip .and. cnt_cell(i, j, k) == 0_ip) then
                call ensure_vsm3d_capacity(solver, solver%count + 16_ip)
                solver%count = solver%count + 1_ip
                solver%particles(solver%count)%x   = x_center(mesh, i)
                solver%particles(solver%count)%y   = y_center(mesh, j)
                solver%particles(solver%count)%z   = z_center(mesh, k)
                solver%particles(solver%count)%phi = phi_grid(i, j, k)
                solver%particles(solver%count)%wx  = mesh%dx
                solver%particles(solver%count)%wy  = mesh%dy
                solver%particles(solver%count)%wz  = mesh%dz
                solver%particles(solver%count)%i_cell = i
                solver%particles(solver%count)%j_cell = j
                solver%particles(solver%count)%k_cell = k
                solver%particles(solver%count)%active = .true.
                solver%last_reseeding_ops = solver%last_reseeding_ops + 1_i8
             end if
          end do
       end do
    end do
  end subroutine vsm3d_prune_and_reseed

  !=============================================================================
  ! Solveur eulérien ADE 3D (EULERIAN_TVD Superbee / EULERIAN_UPWIND + Diffusion)
  !=============================================================================
  subroutine vsm3d_solve_eulerian_ade(mesh, cfg, fields, active_mask, use_tvd, d_mol, sc_t, &
                                      k_rxn, src_vol, dt, phi_io)
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    type(flow_fields_3d_t), intent(in)    :: fields
    integer(ip),            intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    logical,                intent(in)    :: use_tvd
    real(dp),               intent(in)    :: d_mol, sc_t, dt
    real(dp),               intent(in)    :: k_rxn(1:mesh%nx_local, 1:mesh%ny_local, 1:mesh%nz_local)
    real(dp),               intent(in)    :: src_vol(1:mesh%nx_local, 1:mesh%ny_local, 1:mesh%nz_local)
    real(dp),               intent(inout) :: phi_io(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: vel, p_up, p_dn, p_uu, den, r_v, psi, pf
    logical     :: hw, he, hs, hn, hb, hf
    real(dp), allocatable :: w2(:,:), e2(:,:), s2(:,:), n2(:,:), b2(:,:), f2(:,:)
    real(dp), allocatable :: fx(:,:,:), fy(:,:,:), fz(:,:,:)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    call exchange_halos_scalar_3d(phi_io, mesh)

    allocate(w2(0:ny+1,0:nz+1), e2(0:ny+1,0:nz+1), s2(0:nx+1,0:nz+1), n2(0:nx+1,0:nz+1))
    allocate(b2(0:nx+1,0:ny+1), f2(0:nx+1,0:ny+1))
    hw = .false.; he = .false.; hs = .false.; hn = .false.; hb = .false.; hf = .false.
    if (use_tvd) call exchange_tvd_second_ring_3d(mesh, phi_io, w2, e2, s2, n2, b2, f2, hw, he, hs, hn, hb, hf)

    allocate(fx(1:nx+1, 1:ny, 1:nz), fy(1:nx, 1:ny+1, 1:nz), fz(1:nx, 1:ny, 1:nz+1))
    fx = 0.0_dp; fy = 0.0_dp; fz = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx + 1_ip
             if (active_mask(i-1,j,k) == 0_ip .or. active_mask(i,j,k) == 0_ip) cycle
             vel = fields%u(i,j,k)
             if (vel >= 0.0_dp) then
                p_up = phi_io(i-1,j,k); p_dn = phi_io(i,j,k)
                if (i >= 2_ip) then
                   p_uu = phi_io(max(0_ip, i-2_ip), j, k)
                else if (hw) then
                   p_uu = w2(j, k)
                else
                   p_uu = p_up
                end if
             else
                p_up = phi_io(i,j,k); p_dn = phi_io(i-1,j,k)
                if (i <= nx) then
                   p_uu = phi_io(min(nx+1_ip, i+1_ip), j, k)
                else if (he) then
                   p_uu = e2(j, k)
                else
                   p_uu = p_up
                end if
             end if
             psi = 0.0_dp; den = p_dn - p_up
             if (use_tvd .and. abs(den) > 1.0e-14_dp) then
                r_v = (p_up - p_uu) / den; psi = evaluate_limiter_3d("SUPERBEE", r_v)
             end if
             pf = p_up + 0.5_dp * psi * den
             fx(i,j,k) = vel * pf
          end do
       end do
    end do

    do k = 1_ip, nz
       do j = 1_ip, ny + 1_ip
          do i = 1_ip, nx
             if (active_mask(i,j-1,k) == 0_ip .or. active_mask(i,j,k) == 0_ip) cycle
             vel = fields%v(i,j,k)
             if (vel >= 0.0_dp) then
                p_up = phi_io(i,j-1,k); p_dn = phi_io(i,j,k)
                if (j >= 2_ip) then
                   p_uu = phi_io(i, max(0_ip, j-2_ip), k)
                else if (hs) then
                   p_uu = s2(i, k)
                else
                   p_uu = p_up
                end if
             else
                p_up = phi_io(i,j,k); p_dn = phi_io(i,j-1,k)
                if (j <= ny) then
                   p_uu = phi_io(i, min(ny+1_ip, j+1_ip), k)
                else if (hn) then
                   p_uu = n2(i, k)
                else
                   p_uu = p_up
                end if
             end if
             psi = 0.0_dp; den = p_dn - p_up
             if (use_tvd .and. abs(den) > 1.0e-14_dp) then
                r_v = (p_up - p_uu) / den; psi = evaluate_limiter_3d("SUPERBEE", r_v)
             end if
             pf = p_up + 0.5_dp * psi * den
             fy(i,j,k) = vel * pf
          end do
       end do
    end do

    do k = 1_ip, nz + 1_ip
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (active_mask(i,j,k-1) == 0_ip .or. active_mask(i,j,k) == 0_ip) cycle
             vel = fields%w(i,j,k)
             if (vel >= 0.0_dp) then
                p_up = phi_io(i,j,k-1); p_dn = phi_io(i,j,k)
                if (k >= 2_ip) then
                   p_uu = phi_io(i, j, max(0_ip, k-2_ip))
                else if (hb) then
                   p_uu = b2(i, j)
                else
                   p_uu = p_up
                end if
             else
                p_up = phi_io(i,j,k); p_dn = phi_io(i,j,k-1)
                if (k <= nz) then
                   p_uu = phi_io(i, j, min(nz+1_ip, k+1_ip))
                else if (hf) then
                   p_uu = f2(i, j)
                else
                   p_uu = p_up
                end if
             end if
             psi = 0.0_dp; den = p_dn - p_up
             if (use_tvd .and. abs(den) > 1.0e-14_dp) then
                r_v = (p_up - p_uu) / den; psi = evaluate_limiter_3d("SUPERBEE", r_v)
             end if
             pf = p_up + 0.5_dp * psi * den
             fz(i,j,k) = vel * pf
          end do
       end do
    end do

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             if (active_mask(i,j,k) /= 0_ip) then
                phi_io(i,j,k) = phi_io(i,j,k) - dt * ( &
                     (fx(i+1,j,k) - fx(i,j,k)) / mesh%dx + &
                     (fy(i,j+1,k) - fy(i,j,k)) / mesh%dy + &
                     (fz(i,j,k+1) - fz(i,j,k)) / mesh%dz)
             end if
          end do
       end do
    end do

    call vsm3d_solve_diffusion(mesh, cfg, fields, active_mask, d_mol, sc_t, k_rxn, src_vol, dt, .true., phi_io)
  end subroutine vsm3d_solve_eulerian_ade

  !-----------------------------------------------------------------------------
  ! Évaluation des sources volumiques 3D (BOX / SPHERE)
  !-----------------------------------------------------------------------------
  subroutine eval_sources_3d(mesh, sources, t_now, src_out)
    type(mesh_3d_t),          intent(in)  :: mesh
    type(scalar_source_3d_t), intent(in)  :: sources(:)
    real(dp),                 intent(in)  :: t_now
    real(dp),                 intent(out) :: src_out(1:mesh%nx_local, 1:mesh%ny_local, 1:mesh%nz_local)
    integer(ip) :: s, i, j, k
    real(dp)    :: x, y, z, r2

    src_out = 0.0_dp
    do s = 1_ip, size(sources)
       if (t_now < sources(s)%t_start .or. t_now > sources(s)%t_end) cycle
       do k = 1_ip, mesh%nz_local
          z = z_center(mesh, k)
          do j = 1_ip, mesh%ny_local
             y = y_center(mesh, j)
             do i = 1_ip, mesh%nx_local
                x = x_center(mesh, i)
                if (trim(adjustl(sources(s)%stype)) == "SPHERE") then
                   r2 = (x - sources(s)%xc)**2 + (y - sources(s)%yc)**2 + (z - sources(s)%zc)**2
                   if (r2 <= sources(s)%radius ** 2) src_out(i,j,k) = src_out(i,j,k) + sources(s)%rate
                else
                   if (x >= sources(s)%x0 .and. x <= sources(s)%x1 .and. &
                       y >= sources(s)%y0 .and. y <= sources(s)%y1 .and. &
                       z >= sources(s)%z0 .and. z <= sources(s)%z1) then
                      src_out(i,j,k) = src_out(i,j,k) + sources(s)%rate
                   end if
                end if
             end do
          end do
       end do
    end do
  end subroutine eval_sources_3d

  !=============================================================================
  ! Pas temporel complet pour le scalaire passif / substrat Phi 3D
  !=============================================================================
  subroutine vsm3d_step_scalar(solver, mesh, cfg, fields, t_now, dt)
    type(scalar_vsm_3d_t),  intent(inout) :: solver
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    type(flow_fields_3d_t), intent(inout) :: fields
    real(dp),               intent(in)    :: t_now, dt

    integer(ip) :: nx, ny, nz, i, j, k
    integer(ip), allocatable :: mask(:,:,:)
    real(dp),    allocatable :: k_rxn(:,:,:), src_v(:,:,:), phi_star(:,:,:), d_phi(:,:,:)
    character(len=32) :: sch, adv_sch

    if (.not. cfg%scalar_transport%enabled .or. .not. allocated(fields%phi)) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    allocate(mask(0:nx+1, 0:ny+1, 0:nz+1))
    call compute_active_mask_3d(mesh, fields, cfg, cfg%scalar_transport%phase_confined, &
                                cfg%scalar_transport%water_threshold, cfg%scalar_transport%mask_obstacles, mask)

    allocate(k_rxn(nx, ny, nz), source=0.0_dp)
    if (cfg%biofilm%enabled .and. cfg%biofilm%reaction_enabled .and. allocated(fields%B)) then
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                k_rxn(i,j,k) = monod_consumption_coeff(max(0.0_dp, fields%phi(i,j,k)), fields%B(i,j,k), cfg%biofilm)
             end do
          end do
       end do
    end if

    allocate(src_v(nx, ny, nz), source=0.0_dp)
    if (allocated(cfg%scalar_transport%sources)) then
       if (size(cfg%scalar_transport%sources) > 0_ip) call eval_sources_3d(mesh, cfg%scalar_transport%sources, t_now, src_v)
    end if

    sch = trim(adjustl(cfg%scalar_transport%scheme))
    if (sch == "EULERIAN_TVD" .or. sch == "EULERIAN_UPWIND") then
       call vsm3d_solve_eulerian_ade(mesh, cfg, fields, mask, (sch == "EULERIAN_TVD"), &
            cfg%scalar_transport%diffusivity, cfg%turbulence%Sc_t_phi, k_rxn, src_v, dt, fields%phi)
    else
       if (.not. solver%is_init) call vsm3d_init_from_field(solver, mesh, fields%phi, mask, cfg%vsm%ppdpc)
       adv_sch = merge("TRILINEAR_RK2", "CVI_RK2      ", sch == "VSM_BILINEAR")
       call vsm3d_advect_rk2(solver, mesh, fields, trim(adv_sch), dt)
       call vsm3d_migrate_mpi(solver, mesh)
       call vsm3d_project_p2g(solver, mesh, mask, fields%phi)

       allocate(phi_star(0:nx+1, 0:ny+1, 0:nz+1), d_phi(0:nx+1, 0:ny+1, 0:nz+1))
       phi_star = fields%phi
       call vsm3d_solve_diffusion(mesh, cfg, fields, mask, cfg%scalar_transport%diffusivity, &
            cfg%turbulence%Sc_t_phi, k_rxn, src_v, dt, &
            (trim(adjustl(cfg%vsm%diffusion_time)) == "CRANK_NICOLSON"), fields%phi)
       d_phi = fields%phi - phi_star
       call vsm3d_update_flip(solver, mesh, mask, d_phi)
       call vsm3d_prune_and_reseed(solver, mesh, mask, fields%phi, cfg%vsm%max_per_octant)
    end if
  end subroutine vsm3d_step_scalar

  !=============================================================================
  ! Vitesse de chute sédimentaire entravée de Richardson-Zaki
  !=============================================================================
  pure real(dp) function vsm3d_settling_velocity(s_conc, cfg) result(ws)
    real(dp),       intent(in) :: s_conc
    type(config_t), intent(in) :: cfg
    real(dp) :: s_eff, ratio

    s_eff = max(0.0_dp, min(cfg%sediment%S_max * 0.99_dp, s_conc))
    if (trim(adjustl(cfg%sediment%settling_model)) == "RICHARDSON_ZAKI") then
       ratio = max(0.0_dp, 1.0_dp - s_eff / max(1.0e-6_dp, cfg%sediment%S_max))
       ws = cfg%sediment%w_s0 * (ratio ** cfg%sediment%rz_exponent)
    else
       ws = cfg%sediment%w_s0
    end if
  end function vsm3d_settling_velocity

  !=============================================================================
  ! Pas temporel complet Sédiments / Turbidité 3D (Chute + Krone-Partheniades)
  !=============================================================================
  subroutine vsm3d_step_sediment(solver, mesh, cfg, fields, t_now, dt)
    type(scalar_vsm_3d_t),  intent(inout) :: solver
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg
    type(flow_fields_3d_t), intent(inout) :: fields
    real(dp),               intent(in)    :: t_now, dt

    integer(ip) :: nx, ny, nz, i, j, k
    integer(ip), allocatable :: mask(:,:,:)
    real(dp),    allocatable :: k_rxn(:,:,:), src_v(:,:,:), s_star(:,:,:), d_s(:,:,:), f_set(:,:,:)
    real(dp)    :: ws_j, tau_b, u_b, w_b, speed_b, dep_flux, ero_flux, net_bed, s_max_c
    character(len=32) :: sch

    if (.not. cfg%sediment%enabled .or. .not. allocated(fields%S)) return
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    allocate(mask(0:nx+1, 0:ny+1, 0:nz+1))
    call compute_active_mask_3d(mesh, fields, cfg, cfg%sediment%phase_confined, &
                                cfg%sediment%water_threshold, cfg%sediment%mask_obstacles, mask)
    allocate(k_rxn(nx, ny, nz), source=0.0_dp)
    allocate(src_v(nx, ny, nz), source=0.0_dp)
    if (allocated(cfg%sediment%sources)) then
       if (size(cfg%sediment%sources) > 0_ip) call eval_sources_3d(mesh, cfg%sediment%sources, t_now, src_v)
    end if

    ! 1. Transport advectif-diffusif (VSM-CVI ou Eulérien TVD)
    sch = trim(adjustl(cfg%sediment%scheme))
    if (sch == "EULERIAN_TVD" .or. sch == "EULERIAN_UPWIND") then
       call vsm3d_solve_eulerian_ade(mesh, cfg, fields, mask, (sch == "EULERIAN_TVD"), &
            cfg%sediment%diffusivity, cfg%turbulence%Sc_t_S, k_rxn, src_v, dt, fields%S)
    else
       if (.not. solver%is_init) call vsm3d_init_from_field(solver, mesh, fields%S, mask, cfg%vsm%ppdpc)
       call vsm3d_advect_rk2(solver, mesh, fields, "CVI_RK2", dt)
       call vsm3d_migrate_mpi(solver, mesh)
       call vsm3d_project_p2g(solver, mesh, mask, fields%S)
       allocate(s_star(0:nx+1, 0:ny+1, 0:nz+1), d_s(0:nx+1, 0:ny+1, 0:nz+1))
       s_star = fields%S
       call vsm3d_solve_diffusion(mesh, cfg, fields, mask, cfg%sediment%diffusivity, &
            cfg%turbulence%Sc_t_S, k_rxn, src_v, dt, .true., fields%S)
       d_s = fields%S - s_star
       call vsm3d_update_flip(solver, mesh, mask, d_s)
    end if

    ! 2. Chute verticale Richardson-Zaki (schéma amont conservatif + faces MPI Y) + Krone-Partheniades
    if (abs(cfg%sediment%w_s0) > 1.0e-15_dp) then
       call exchange_halos_scalar_3d(fields%S, mesh)
       allocate(f_set(nx, 1:ny+1, nz), source=0.0_dp)
       do k = 1_ip, nz
          do j = 1_ip, ny + 1_ip
             if (j == 1_ip .and. mesh%is_boundary_bottom) cycle
             if (j == ny + 1_ip .and. mesh%is_boundary_top) cycle
             do i = 1_ip, nx
                if (mask(i,j,k) /= 0_ip .and. mask(i,j-1,k) /= 0_ip) then
                   ws_j = abs(vsm3d_settling_velocity(fields%S(i,j,k), cfg))
                   f_set(i, j, k) = -ws_j * max(0.0_dp, fields%S(i,j,k))
                end if
             end do
          end do
          ! Face de fond (j = 1) : Krone-Partheniades
          if (mesh%is_boundary_bottom .and. cfg%sediment%bed_flux_enabled .and. allocated(fields%bed_mass)) then
             do i = 1_ip, nx
                if (mask(i, 1, k) == 0_ip) cycle
                u_b = 0.5_dp * (fields%u(i, 1, k) + fields%u(i+1, 1, k))
                w_b = 0.5_dp * (fields%w(i, 1, k) + fields%w(i, 1, k+1))
                speed_b = sqrt(u_b*u_b + w_b*w_b)
                tau_b   = 2.0_dp * fields%mu(i, 1, k) * speed_b / mesh%dy
                ws_j    = abs(vsm3d_settling_velocity(fields%S(i, 1, k), cfg))
                if (cfg%sediment%tau_cd > 0.0_dp) then
                   dep_flux = ws_j * max(0.0_dp, fields%S(i, 1, k)) * max(0.0_dp, 1.0_dp - tau_b / cfg%sediment%tau_cd)
                else
                   dep_flux = ws_j * max(0.0_dp, fields%S(i, 1, k))
                end if
                ero_flux = 0.0_dp
                if (cfg%sediment%M_e > 0.0_dp .and. tau_b > cfg%sediment%tau_ce) then
                   ero_flux = (cfg%sediment%M_e / max(1.0_dp, cfg%sediment%rho_s)) * &
                              (tau_b / max(1.0e-12_dp, cfg%sediment%tau_ce) - 1.0_dp)
                   if (.not. cfg%sediment%erodible_infinite_bed) then
                      ero_flux = min(ero_flux, fields%bed_mass(i, k) / max(1.0e-15_dp, dt))
                   end if
                end if
                net_bed = dep_flux - ero_flux
                f_set(i, 1, k) = -net_bed
                fields%bed_mass(i, k) = max(0.0_dp, fields%bed_mass(i, k) + dt * net_bed)
             end do
          end if
       end do

       s_max_c = cfg%sediment%S_max
       if (.not. allocated(s_star)) allocate(s_star(0:nx+1, 0:ny+1, 0:nz+1), d_s(0:nx+1, 0:ny+1, 0:nz+1))
       s_star = fields%S
       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                if (mask(i,j,k) /= 0_ip) then
                   fields%S(i,j,k) = max(0.0_dp, min(s_max_c, fields%S(i,j,k) - &
                                     dt * (f_set(i,j+1,k) - f_set(i,j,k)) / mesh%dy))
                end if
             end do
          end do
       end do
       call exchange_halos_scalar_3d(fields%S, mesh)
       if (solver%is_init .and. sch /= "EULERIAN_TVD" .and. sch /= "EULERIAN_UPWIND") then
          d_s = fields%S - s_star
          call vsm3d_update_flip(solver, mesh, mask, d_s)
          call vsm3d_prune_and_reseed(solver, mesh, mask, fields%S, cfg%vsm%max_per_octant)
       end if
    end if
  end subroutine vsm3d_step_sediment

end module module_scalar_vsm_3d
