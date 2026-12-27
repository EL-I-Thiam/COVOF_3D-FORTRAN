!===============================================================================
! Test        : test_mesh_fields_3d
! Description : Vérification parallèle MPI-3 (mpi_f08) Jour 1 :
!               - Décomposition 3D sur grille impaire 33 x 35 x 37 à np=1,3,8,12
!               - Preuve de bijection globale exacte (somme des cellules & hash)
!               - Symétrie réciproque des 6 voisins cardinaux (non-périodique &
!                 périodique 3D)
!               - Prédicats géométriques d'obstacles 3D (BOX, SPHERE, CYLINDER,
!                 SINUS_3D, ELLIPSOID)
!               - Allocation complète / optionnelle / libération de fields_3d
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_mesh_fields_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision, only: dp, ip, i8
  use module_constants
  use module_config,    only: obstacle_3d_t
  use module_mesh_3d
  use module_fields_3d
  implicit none

  integer(ip), parameter :: NX_G = 33_ip, NY_G = 35_ip, NZ_G = 37_ip
  real(dp),    parameter :: LX = 1.65_dp, LY = 1.75_dp, LZ = 1.85_dp

  type(mesh_3d_t)        :: mesh, mesh_per
  type(flow_fields_3d_t) :: fields
  type(obstacle_3d_t)    :: o_box, o_sph, o_cyl, o_sin, o_ell
  integer(ip)            :: ierr, i, j, k, ig, jg, kg
  integer(i8)            :: count_loc, count_tot, hash_loc, hash_tot, hash_expected
  integer(i8)            :: sx, sy, sz
  real(dp)               :: x_first, x_last, y_first, y_last, z_first, z_last, dist_val

  call MPI_Init(ierr)

  !-----------------------------------------------------------------------------
  ! 1. Maillage non-périodique 33 x 35 x 37
  !-----------------------------------------------------------------------------
  call init_mesh_3d(mesh, MPI_COMM_WORLD, NX_G, NY_G, NZ_G, LX, LY, LZ, &
                    .false., .false., .false.)

  if (mesh%nx_local <= 0_ip .or. mesh%ny_local <= 0_ip .or. mesh%nz_local <= 0_ip) then
     write(error_unit, '(A,I0)') "ECHEC: sous-domaine vide sur rang ", mesh%rank
     call MPI_Abort(MPI_COMM_WORLD, 1_ip, ierr)
  end if

  ! Somme exacte des cellules et hash linéaire global (bijectivité sans trou ni doublon)
  count_loc = mesh%n_cells_local
  hash_loc  = 0_i8
  do k = 1_ip, mesh%nz_local
     kg = mesh%k_start_global + k - 1_ip
     do j = 1_ip, mesh%ny_local
        jg = mesh%j_start_global + j - 1_ip
        do i = 1_ip, mesh%nx_local
           ig = mesh%i_start_global + i - 1_ip
           hash_loc = hash_loc + int(ig, i8) + 100_i8 * int(jg, i8) + 10000_i8 * int(kg, i8)
        end do
     end do
  end do

  call MPI_Allreduce(count_loc, count_tot, 1_ip, MPI_INTEGER8, MPI_SUM, mesh%comm, ierr)
  call MPI_Allreduce(hash_loc,  hash_tot,  1_ip, MPI_INTEGER8, MPI_SUM, mesh%comm, ierr)

  sx = int(NX_G, i8) * int(NX_G + 1_ip, i8) / 2_i8
  sy = int(NY_G, i8) * int(NY_G + 1_ip, i8) / 2_i8
  sz = int(NZ_G, i8) * int(NZ_G + 1_ip, i8) / 2_i8
  hash_expected = sx * int(NY_G, i8) * int(NZ_G, i8) &
                + 100_i8   * int(NX_G, i8) * sy * int(NZ_G, i8) &
                + 10000_i8 * int(NX_G, i8) * int(NY_G, i8) * sz

  if (count_tot /= mesh%n_cells_global .or. hash_tot /= hash_expected) then
     write(error_unit, '(A,I0,A,I0,A,I0,A,I0)') "ECHEC partition: count=", count_tot, &
          " exp=", mesh%n_cells_global, " hash=", hash_tot, " exp=", hash_expected
     call MPI_Abort(MPI_COMM_WORLD, 2_ip, ierr)
  end if

  ! Vérification des bornes physiques externes
  x_first = x_face(mesh, 1_ip)
  x_last  = x_face(mesh, mesh%nx_local + 1_ip)
  y_first = y_face(mesh, 1_ip)
  y_last  = y_face(mesh, mesh%ny_local + 1_ip)
  z_first = z_face(mesh, 1_ip)
  z_last  = z_face(mesh, mesh%nz_local + 1_ip)

  if (mesh%is_boundary_left   .and. abs(x_first)      > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 3_ip, ierr)
  if (mesh%is_boundary_right  .and. abs(x_last - LX)  > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 4_ip, ierr)
  if (mesh%is_boundary_bottom .and. abs(y_first)      > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 5_ip, ierr)
  if (mesh%is_boundary_top    .and. abs(y_last - LY)  > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 6_ip, ierr)
  if (mesh%is_boundary_back   .and. abs(z_first)      > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 7_ip, ierr)
  if (mesh%is_boundary_front  .and. abs(z_last - LZ)  > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 8_ip, ierr)

  ! Vérification de la réciprocité des 6 voisins cardinaux
  call check_neighbor_pair(mesh%comm, mesh%rank, mesh%neighbor_west,  mesh%neighbor_east,  10_ip)
  call check_neighbor_pair(mesh%comm, mesh%rank, mesh%neighbor_south, mesh%neighbor_north, 20_ip)
  call check_neighbor_pair(mesh%comm, mesh%rank, mesh%neighbor_back,  mesh%neighbor_front, 30_ip)

  !-----------------------------------------------------------------------------
  ! 2. Maillage périodique 3D : aucun voisin ne doit être MPI_PROC_NULL
  !-----------------------------------------------------------------------------
  call init_mesh_3d(mesh_per, MPI_COMM_WORLD, NX_G, NY_G, NZ_G, LX, LY, LZ, &
                    .true., .true., .true.)
  if (mesh_per%is_boundary_left .or. mesh_per%is_boundary_right .or. &
      mesh_per%is_boundary_bottom .or. mesh_per%is_boundary_top .or. &
      mesh_per%is_boundary_back .or. mesh_per%is_boundary_front) then
     write(error_unit, '(A)') "ECHEC: drapeau de frontière physique vrai sur domaine périodique 3D"
     call MPI_Abort(MPI_COMM_WORLD, 9_ip, ierr)
  end if
  call check_neighbor_pair(mesh_per%comm, mesh_per%rank, mesh_per%neighbor_west,  mesh_per%neighbor_east,  40_ip)
  call check_neighbor_pair(mesh_per%comm, mesh_per%rank, mesh_per%neighbor_south, mesh_per%neighbor_north, 50_ip)
  call check_neighbor_pair(mesh_per%comm, mesh_per%rank, mesh_per%neighbor_back,  mesh_per%neighbor_front, 60_ip)

  !-----------------------------------------------------------------------------
  ! 3. Prédicats géométriques d'obstacles 3D
  !-----------------------------------------------------------------------------
  o_box%obs_type = OBS_BOX
  o_box%x0 = 0.2_dp; o_box%y0 = 0.2_dp; o_box%z0 = 0.2_dp
  o_box%x1 = 0.6_dp; o_box%y1 = 0.6_dp; o_box%z1 = 0.6_dp
  if (.not. is_in_obstacle_3d(0.4_dp, 0.4_dp, 0.4_dp, o_box)) call MPI_Abort(MPI_COMM_WORLD, 11_ip, ierr)
  if (is_in_obstacle_3d(0.8_dp, 0.4_dp, 0.4_dp, o_box))       call MPI_Abort(MPI_COMM_WORLD, 12_ip, ierr)

  o_sph%obs_type = OBS_SPHERE
  o_sph%xc = 0.5_dp; o_sph%yc = 0.5_dp; o_sph%zc = 0.5_dp; o_sph%radius = 0.2_dp
  if (.not. is_in_obstacle_3d(0.6_dp, 0.5_dp, 0.5_dp, o_sph)) call MPI_Abort(MPI_COMM_WORLD, 13_ip, ierr)
  dist_val = point_obstacle_distance_3d(0.8_dp, 0.5_dp, 0.5_dp, o_sph)
  if (abs(dist_val - 0.1_dp) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 14_ip, ierr)

  o_cyl%obs_type = OBS_CYLINDER_Z
  o_cyl%xc = 0.5_dp; o_cyl%yc = 0.5_dp; o_cyl%z0 = 0.1_dp; o_cyl%z1 = 0.9_dp; o_cyl%radius = 0.1_dp
  if (.not. is_in_obstacle_3d(0.55_dp, 0.5_dp, 0.5_dp, o_cyl)) call MPI_Abort(MPI_COMM_WORLD, 15_ip, ierr)
  if (is_in_obstacle_3d(0.55_dp, 0.5_dp, 0.95_dp, o_cyl))      call MPI_Abort(MPI_COMM_WORLD, 16_ip, ierr)

  o_sin%obs_type = OBS_SINUS_3D
  o_sin%x0 = 0.0_dp; o_sin%x1 = 1.0_dp; o_sin%z0 = 0.0_dp; o_sin%z1 = 1.0_dp
  o_sin%y0 = 0.1_dp; o_sin%amplitude = 0.04_dp; o_sin%wavelength_x = 0.5_dp; o_sin%wavelength_z = 0.5_dp
  if (.not. is_in_obstacle_3d(0.125_dp, 0.12_dp, 0.0_dp, o_sin)) call MPI_Abort(MPI_COMM_WORLD, 17_ip, ierr)
  if (is_in_obstacle_3d(0.125_dp, 0.20_dp, 0.0_dp, o_sin))       call MPI_Abort(MPI_COMM_WORLD, 18_ip, ierr)

  o_ell%obs_type = OBS_ELLIPSOID
  o_ell%xc = 0.5_dp; o_ell%yc = 0.5_dp; o_ell%zc = 0.5_dp
  o_ell%rx = 0.3_dp; o_ell%ry = 0.2_dp; o_ell%rz = 0.1_dp
  if (.not. is_in_obstacle_3d(0.75_dp, 0.5_dp, 0.5_dp, o_ell)) call MPI_Abort(MPI_COMM_WORLD, 19_ip, ierr)
  if (is_in_obstacle_3d(0.5_dp, 0.5_dp, 0.65_dp, o_ell))       call MPI_Abort(MPI_COMM_WORLD, 20_ip, ierr)

  !-----------------------------------------------------------------------------
  ! 4. Allocation complète + optionnelle + vérification tailles des tampons halos
  !-----------------------------------------------------------------------------
  call fields%allocate(mesh)
  call allocate_optional_fields_3d(fields, compressible=.true., markers=.true., &
                                   scalar_phi=.true., sediment=.true., &
                                   turbulence=.true., biofilm=.true.)

  if (size(fields%u, 1) /= mesh%nx_local + 2_ip .or. &
      size(fields%u, 2) /= mesh%ny_local + 2_ip .or. &
      size(fields%u, 3) /= mesh%nz_local + 2_ip) then
     call MPI_Abort(MPI_COMM_WORLD, 21_ip, ierr)
  end if
  if (size(fields%halos%send_w, 1) /= mesh%ny_local + 2_ip .or. &
      size(fields%halos%send_w, 2) /= mesh%nz_local + 2_ip) then
     call MPI_Abort(MPI_COMM_WORLD, 22_ip, ierr)
  end if
  if (size(fields%bed_mass, 1) /= mesh%nx_local + 2_ip .or. &
      size(fields%bed_mass, 2) /= mesh%nz_local + 2_ip) then
     call MPI_Abort(MPI_COMM_WORLD, 23_ip, ierr)
  end if

  call fields%free()
  call destroy_mesh_3d(mesh_per)
  call destroy_mesh_3d(mesh)

  if (mesh%rank == 0_ip) then
     write(output_unit, '(A,I0,A,I0,A,I0,A,I0,A)') &
          "PASS: test_mesh_fields_3d (np=", mesh%size, ", topo=", mesh%px, "x", mesh%py, "x", mesh%pz, ")"
  end if

  call MPI_Finalize(ierr)

contains

  subroutine check_neighbor_pair(comm, my_rank, nbr_minus, nbr_plus, base_tag)
    type(MPI_Comm), intent(in) :: comm
    integer(ip),    intent(in) :: my_rank, nbr_minus, nbr_plus, base_tag
    integer(ip)                :: recv_from_minus, recv_from_plus, ierr_loc
    type(MPI_Status)           :: st

    recv_from_minus = MPI_PROC_NULL
    recv_from_plus  = MPI_PROC_NULL
    call MPI_Sendrecv(my_rank, 1_ip, MPI_INTEGER, nbr_plus,  base_tag,     &
                      recv_from_minus, 1_ip, MPI_INTEGER, nbr_minus, base_tag,     comm, st, ierr_loc)
    call MPI_Sendrecv(my_rank, 1_ip, MPI_INTEGER, nbr_minus, base_tag + 1_ip, &
                      recv_from_plus,  1_ip, MPI_INTEGER, nbr_plus,  base_tag + 1_ip, comm, st, ierr_loc)

    if (nbr_minus /= MPI_PROC_NULL .and. recv_from_minus /= nbr_minus) then
       write(error_unit, '(A)') "ECHEC: voisinage MPI non réciproque (sens -)"
       call MPI_Abort(comm, 99_ip, ierr_loc)
    end if
    if (nbr_plus /= MPI_PROC_NULL .and. recv_from_plus /= nbr_plus) then
       write(error_unit, '(A)') "ECHEC: voisinage MPI non réciproque (sens +)"
       call MPI_Abort(comm, 98_ip, ierr_loc)
    end if
  end subroutine check_neighbor_pair

end program test_mesh_fields_3d
