!===============================================================================
! Module      : module_mesh_3d
! Description : Topologie cartésienne 3D décomposée en domaines parallèles via
!               MPI-3 (mpi_f08 : MPI_Dims_create / MPI_Cart_create /
!               MPI_Cart_shift), métriques de grille décalée MAC 3D et
!               prédicats géométriques d'obstacles / lits rugueux 3D.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_mesh_3d
  use mpi_f08
  use module_precision, only: dp, ip, i8
  use module_constants, only: TWO_PI, OBS_NONE, OBS_BOX, OBS_SPHERE, &
                              OBS_CYLINDER_Z, OBS_CYLINDER_Y, OBS_CYLINDER_X, &
                              OBS_SINUS_3D, OBS_ELLIPSOID
  use module_config,    only: obstacle_3d_t
  implicit none
  private

  public :: mesh_3d_t, init_mesh_3d, destroy_mesh_3d
  public :: x_face, y_face, z_face, x_center, y_center, z_center, cell_volume
  public :: rough_sinus_bed_3d, nikuradse_log_coeff
  public :: is_in_obstacle_3d, point_obstacle_distance_3d

  !-----------------------------------------------------------------------------
  ! Maillage cartésien 3D partitionné sur grille MPI (px x py x pz)
  !-----------------------------------------------------------------------------
  type :: mesh_3d_t
     ! Dimensions globales et longueurs physiques [m]
     integer(ip) :: nx_global = 32_ip, ny_global = 32_ip, nz_global = 32_ip
     real(dp)    :: lx = 1.0_dp, ly = 1.0_dp, lz = 1.0_dp
     real(dp)    :: dx = 0.0_dp, dy = 0.0_dp, dz = 0.0_dp

     ! Topologie cartésienne MPI-3 (typage fort mpi_f08)
     integer(ip)    :: rank      = 0_ip
     integer(ip)    :: size      = 1_ip
     type(MPI_Comm) :: comm      = MPI_COMM_WORLD
     type(MPI_Comm) :: cart_comm = MPI_COMM_NULL
     integer(ip)    :: px = 1_ip, py = 1_ip, pz = 1_ip
     integer(ip)    :: coord_x = 0_ip, coord_y = 0_ip, coord_z = 0_ip

     ! 6 voisins cardinaux
     integer(ip) :: neighbor_west  = MPI_PROC_NULL  ! x-
     integer(ip) :: neighbor_east  = MPI_PROC_NULL  ! x+
     integer(ip) :: neighbor_south = MPI_PROC_NULL  ! y-
     integer(ip) :: neighbor_north = MPI_PROC_NULL  ! y+
     integer(ip) :: neighbor_back  = MPI_PROC_NULL  ! z-
     integer(ip) :: neighbor_front = MPI_PROC_NULL  ! z+

     ! Périodicités globales
     logical :: periodic_x = .false.
     logical :: periodic_y = .false.
     logical :: periodic_z = .false.

     ! Indicateurs de frontières physiques externes (faux si périodique)
     logical :: is_boundary_left   = .false.
     logical :: is_boundary_right  = .false.
     logical :: is_boundary_bottom = .false.
     logical :: is_boundary_top    = .false.
     logical :: is_boundary_back   = .false.
     logical :: is_boundary_front  = .false.

     ! Partition locale (base 1 pour les indices globaux)
     integer(ip) :: nx_local = 32_ip, ny_local = 32_ip, nz_local = 32_ip
     integer(ip) :: i_start_global = 1_ip
     integer(ip) :: j_start_global = 1_ip
     integer(ip) :: k_start_global = 1_ip
     integer(i8) :: n_cells_global = 0_i8
     integer(i8) :: n_cells_local  = 0_i8
  end type mesh_3d_t

contains

  !-----------------------------------------------------------------------------
  ! Partition 1D équilibrée avec distribution du reste sur les premiers rangs
  !-----------------------------------------------------------------------------
  pure subroutine partition_1d(n_global, p_dim, coord, n_local, start_global)
    integer(ip), intent(in)  :: n_global, p_dim, coord
    integer(ip), intent(out) :: n_local, start_global
    integer(ip) :: base, rem

    base = n_global / p_dim
    rem  = mod(n_global, p_dim)
    if (coord < rem) then
       n_local      = base + 1_ip
       start_global = coord * n_local + 1_ip
    else
       n_local      = base
       start_global = rem * (base + 1_ip) + (coord - rem) * base + 1_ip
    end if
  end subroutine partition_1d

  !=============================================================================
  ! Routine : init_mesh_3d
  ! Rôle    : Factorise le nombre de processus en (px, py, pz) (automatique ou
  !           guidée), crée le communicateur cartésien 3D mpi_f08, identifie
  !           les 6 voisins cardinaux et calcule le partitionnement local.
  !=============================================================================
  subroutine init_mesh_3d(mesh, comm_parent, nx, ny, nz, lx, ly, lz, &
                          periodic_x, periodic_y, periodic_z, px_in, py_in, pz_in)
    type(mesh_3d_t), intent(out) :: mesh
    type(MPI_Comm),  intent(in)  :: comm_parent
    integer(ip),     intent(in)  :: nx, ny, nz
    real(dp),        intent(in)  :: lx, ly, lz
    logical,         intent(in)  :: periodic_x, periodic_y, periodic_z
    integer(ip),     intent(in), optional :: px_in, py_in, pz_in

    integer(ip) :: dims(3), coords(3), ierr, size_in
    logical     :: periods(3)

    call MPI_Comm_size(comm_parent, size_in, ierr)
    mesh%size = size_in

    mesh%nx_global = nx
    mesh%ny_global = ny
    mesh%nz_global = nz
    mesh%lx = lx
    mesh%ly = ly
    mesh%lz = lz
    mesh%dx = lx / real(nx, dp)
    mesh%dy = ly / real(ny, dp)
    mesh%dz = lz / real(nz, dp)

    mesh%periodic_x = periodic_x
    mesh%periodic_y = periodic_y
    mesh%periodic_z = periodic_z

    dims = 0_ip
    if (present(px_in)) dims(1) = max(0_ip, px_in)
    if (present(py_in)) dims(2) = max(0_ip, py_in)
    if (present(pz_in)) dims(3) = max(0_ip, pz_in)
    call MPI_Dims_create(mesh%size, 3_ip, dims, ierr)
    mesh%px = dims(1)
    mesh%py = dims(2)
    mesh%pz = dims(3)

    periods = [periodic_x, periodic_y, periodic_z]
    call MPI_Cart_create(comm_parent, 3_ip, dims, periods, .true., mesh%cart_comm, ierr)
    mesh%comm = mesh%cart_comm

    call MPI_Comm_rank(mesh%cart_comm, mesh%rank, ierr)
    call MPI_Cart_coords(mesh%cart_comm, mesh%rank, 3_ip, coords, ierr)
    mesh%coord_x = coords(1)
    mesh%coord_y = coords(2)
    mesh%coord_z = coords(3)

    ! 6 voisins cardinaux (X=0, Y=1, Z=2)
    call MPI_Cart_shift(mesh%cart_comm, 0_ip, 1_ip, mesh%neighbor_west,  mesh%neighbor_east,  ierr)
    call MPI_Cart_shift(mesh%cart_comm, 1_ip, 1_ip, mesh%neighbor_south, mesh%neighbor_north, ierr)
    call MPI_Cart_shift(mesh%cart_comm, 2_ip, 1_ip, mesh%neighbor_back,  mesh%neighbor_front, ierr)

    ! Répartition équilibrée sur les 3 axes
    call partition_1d(nx, mesh%px, mesh%coord_x, mesh%nx_local, mesh%i_start_global)
    call partition_1d(ny, mesh%py, mesh%coord_y, mesh%ny_local, mesh%j_start_global)
    call partition_1d(nz, mesh%pz, mesh%coord_z, mesh%nz_local, mesh%k_start_global)

    mesh%n_cells_global = int(nx, i8) * int(ny, i8) * int(nz, i8)
    mesh%n_cells_local  = int(mesh%nx_local, i8) * int(mesh%ny_local, i8) * int(mesh%nz_local, i8)

    ! Frontières physiques externes (une frontière périodique a un voisin valide)
    mesh%is_boundary_left   = (mesh%neighbor_west  == MPI_PROC_NULL)
    mesh%is_boundary_right  = (mesh%neighbor_east  == MPI_PROC_NULL)
    mesh%is_boundary_bottom = (mesh%neighbor_south == MPI_PROC_NULL)
    mesh%is_boundary_top    = (mesh%neighbor_north == MPI_PROC_NULL)
    mesh%is_boundary_back   = (mesh%neighbor_back  == MPI_PROC_NULL)
    mesh%is_boundary_front  = (mesh%neighbor_front == MPI_PROC_NULL)
  end subroutine init_mesh_3d

  !=============================================================================
  ! Routine : destroy_mesh_3d
  !=============================================================================
  subroutine destroy_mesh_3d(mesh)
    type(mesh_3d_t), intent(inout) :: mesh
    integer(ip) :: ierr

    if (mesh%cart_comm /= MPI_COMM_NULL) then
       call MPI_Comm_free(mesh%cart_comm, ierr)
       mesh%cart_comm = MPI_COMM_NULL
       mesh%comm      = MPI_COMM_NULL
    end if
  end subroutine destroy_mesh_3d

  !=============================================================================
  ! Fonctions métriques pures MAC 3D
  !=============================================================================
  pure real(dp) function x_face(mesh, i)
    type(mesh_3d_t), intent(in) :: mesh
    integer(ip),     intent(in) :: i
    x_face = real(mesh%i_start_global - 1_ip + i - 1_ip, dp) * mesh%dx
  end function x_face

  pure real(dp) function y_face(mesh, j)
    type(mesh_3d_t), intent(in) :: mesh
    integer(ip),     intent(in) :: j
    y_face = real(mesh%j_start_global - 1_ip + j - 1_ip, dp) * mesh%dy
  end function y_face

  pure real(dp) function z_face(mesh, k)
    type(mesh_3d_t), intent(in) :: mesh
    integer(ip),     intent(in) :: k
    z_face = real(mesh%k_start_global - 1_ip + k - 1_ip, dp) * mesh%dz
  end function z_face

  pure real(dp) function x_center(mesh, i)
    type(mesh_3d_t), intent(in) :: mesh
    integer(ip),     intent(in) :: i
    x_center = (real(mesh%i_start_global - 1_ip + i - 1_ip, dp) + 0.5_dp) * mesh%dx
  end function x_center

  pure real(dp) function y_center(mesh, j)
    type(mesh_3d_t), intent(in) :: mesh
    integer(ip),     intent(in) :: j
    y_center = (real(mesh%j_start_global - 1_ip + j - 1_ip, dp) + 0.5_dp) * mesh%dy
  end function y_center

  pure real(dp) function z_center(mesh, k)
    type(mesh_3d_t), intent(in) :: mesh
    integer(ip),     intent(in) :: k
    z_center = (real(mesh%k_start_global - 1_ip + k - 1_ip, dp) + 0.5_dp) * mesh%dz
  end function z_center

  pure real(dp) function cell_volume(mesh)
    type(mesh_3d_t), intent(in) :: mesh
    cell_volume = mesh%dx * mesh%dy * mesh%dz
  end function cell_volume

  !=============================================================================
  ! Géométrie analytique du lit sinusoïdal 3D (ROUGH_BED_SINUS_3D)
  !=============================================================================
  pure real(dp) function rough_sinus_bed_3d(x, z, x0, y0, z0, amp, lam_x, lam_z, ph_x, ph_z)
    real(dp), intent(in) :: x, z, x0, y0, z0, amp, lam_x, lam_z, ph_x, ph_z
    real(dp) :: lx_eff, lz_eff, wave_x, wave_z

    lx_eff = merge(lam_x, 0.2_dp, lam_x > 1.0e-12_dp)
    wave_x = sin(TWO_PI * (x - x0) / lx_eff + ph_x)
    if (lam_z > 1.0e-12_dp) then
       lz_eff = lam_z
       wave_z = cos(TWO_PI * (z - z0) / lz_eff + ph_z)
       rough_sinus_bed_3d = y0 + 0.5_dp * max(0.0_dp, amp) * (1.0_dp + wave_x * wave_z)
    else
       rough_sinus_bed_3d = y0 + 0.5_dp * max(0.0_dp, amp) * (1.0_dp + wave_x)
    end if
  end function rough_sinus_bed_3d

  !=============================================================================
  ! Loi de paroi logarithmique rugueuse de Nikuradse : C_log
  !=============================================================================
  pure real(dp) function nikuradse_log_coeff(dy, roughness_ks)
    real(dp), intent(in) :: dy, roughness_ks
    real(dp), parameter :: KAPPA = 0.41_dp
    real(dp) :: z1, ks, denom, ratio

    z1    = 0.5_dp * max(1.0e-15_dp, dy)
    ks    = max(1.0e-15_dp, roughness_ks)
    denom = log(1.0_dp + 30.0_dp * z1 / ks)
    if (denom <= 1.0e-12_dp) then
       nikuradse_log_coeff = 0.0_dp
       return
    end if
    ratio = KAPPA / denom
    nikuradse_log_coeff = ratio * ratio
  end function nikuradse_log_coeff

  !=============================================================================
  ! Prédicat d'inclusion géométrique 3D (Darcy-Brinkman)
  !=============================================================================
  pure logical function is_in_obstacle_3d(x, y, z, obs)
    real(dp),            intent(in) :: x, y, z
    type(obstacle_3d_t), intent(in) :: obs
    real(dp), parameter :: TOL = 1.0e-9_dp
    real(dp) :: dx, dy, dz, y_bed, rx, ry, rz

    is_in_obstacle_3d = .false.
    select case (obs%obs_type)
    case (OBS_BOX)
       if (x >= obs%x0 - TOL .and. x <= obs%x1 + TOL .and. &
           y >= obs%y0 - TOL .and. y <= obs%y1 + TOL .and. &
           z >= obs%z0 - TOL .and. z <= obs%z1 + TOL) then
          is_in_obstacle_3d = .true.
       end if

    case (OBS_SPHERE)
       dx = x - obs%xc; dy = y - obs%yc; dz = z - obs%zc
       if (dx*dx + dy*dy + dz*dz <= (obs%radius + TOL)**2) then
          is_in_obstacle_3d = .true.
       end if

    case (OBS_CYLINDER_Z)
       if (z >= obs%z0 - TOL .and. z <= obs%z1 + TOL) then
          dx = x - obs%xc; dy = y - obs%yc
          if (dx*dx + dy*dy <= (obs%radius + TOL)**2) is_in_obstacle_3d = .true.
       end if

    case (OBS_CYLINDER_Y)
       if (y >= obs%y0 - TOL .and. y <= obs%y1 + TOL) then
          dx = x - obs%xc; dz = z - obs%zc
          if (dx*dx + dz*dz <= (obs%radius + TOL)**2) is_in_obstacle_3d = .true.
       end if

    case (OBS_CYLINDER_X)
       if (x >= obs%x0 - TOL .and. x <= obs%x1 + TOL) then
          dy = y - obs%yc; dz = z - obs%zc
          if (dy*dy + dz*dz <= (obs%radius + TOL)**2) is_in_obstacle_3d = .true.
       end if

    case (OBS_SINUS_3D)
       if (x >= obs%x0 - TOL .and. x <= obs%x1 + TOL .and. &
           z >= obs%z0 - TOL .and. z <= obs%z1 + TOL) then
          y_bed = rough_sinus_bed_3d(x, z, obs%x0, obs%y0, obs%z0, obs%amplitude, &
                                     obs%wavelength_x, obs%wavelength_z, obs%phase_x, obs%phase_z)
          if (y >= -TOL .and. y <= y_bed + TOL) is_in_obstacle_3d = .true.
       end if

    case (OBS_ELLIPSOID)
       rx = max(1.0e-12_dp, obs%rx)
       ry = max(1.0e-12_dp, obs%ry)
       rz = max(1.0e-12_dp, obs%rz)
       dx = (x - obs%xc) / rx
       dy = (y - obs%yc) / ry
       dz = (z - obs%zc) / rz
       if (dx*dx + dy*dy + dz*dz <= 1.0_dp + TOL) is_in_obstacle_3d = .true.

    case default
       is_in_obstacle_3d = .false.
    end select
  end function is_in_obstacle_3d

  !=============================================================================
  ! Distance signée / euclidienne approchée d'un point (x, y, z) à un obstacle 3D
  !=============================================================================
  pure real(dp) function point_obstacle_distance_3d(x, y, z, obs)
    real(dp),            intent(in) :: x, y, z
    type(obstacle_3d_t), intent(in) :: obs
    real(dp) :: dx, dy, dz, x_cl, z_cl, y_bed

    select case (obs%obs_type)
    case (OBS_SPHERE)
       point_obstacle_distance_3d = norm2([x - obs%xc, y - obs%yc, z - obs%zc]) - obs%radius

    case (OBS_CYLINDER_Z)
       dx = hypot(x - obs%xc, y - obs%yc) - obs%radius
       dz = max(obs%z0 - z, 0.0_dp, z - obs%z1)
       point_obstacle_distance_3d = merge(hypot(max(0.0_dp, dx), dz), dx, dz > 0.0_dp)

    case (OBS_CYLINDER_Y)
       dx = hypot(x - obs%xc, z - obs%zc) - obs%radius
       dy = max(obs%y0 - y, 0.0_dp, y - obs%y1)
       point_obstacle_distance_3d = merge(hypot(max(0.0_dp, dx), dy), dx, dy > 0.0_dp)

    case (OBS_CYLINDER_X)
       dy = hypot(y - obs%yc, z - obs%zc) - obs%radius
       dx = max(obs%x0 - x, 0.0_dp, x - obs%x1)
       point_obstacle_distance_3d = merge(hypot(max(0.0_dp, dy), dx), dy, dx > 0.0_dp)

    case (OBS_SINUS_3D)
       x_cl  = max(obs%x0, min(obs%x1, x))
       z_cl  = max(obs%z0, min(obs%z1, z))
       y_bed = rough_sinus_bed_3d(x_cl, z_cl, obs%x0, obs%y0, obs%z0, obs%amplitude, &
                                  obs%wavelength_x, obs%wavelength_z, obs%phase_x, obs%phase_z)
       dx = max(obs%x0 - x, 0.0_dp, x - obs%x1)
       dz = max(obs%z0 - z, 0.0_dp, z - obs%z1)
       if (dx > 0.0_dp .or. dz > 0.0_dp) then
          point_obstacle_distance_3d = norm2([dx, max(0.0_dp, y - y_bed), dz])
       else
          point_obstacle_distance_3d = y - y_bed
       end if

    case default
       dx = max(obs%x0 - x, 0.0_dp, x - obs%x1)
       dy = max(obs%y0 - y, 0.0_dp, y - obs%y1)
       dz = max(obs%z0 - z, 0.0_dp, z - obs%z1)
       point_obstacle_distance_3d = norm2([dx, dy, dz])
    end select
  end function point_obstacle_distance_3d

end module module_mesh_3d
