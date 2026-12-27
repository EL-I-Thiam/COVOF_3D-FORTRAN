!===============================================================================
! Test        : test_vtk_binary_3d
! Description : Génère un export parallèle VTK XML binaire appended raw
!               (.pvtr + .vtr via access='stream') et _history.csv sur 8 rangs
!               avec champs analytiques connus pour vérification binaire Python.
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_vtk_binary_3d
  use, intrinsic :: iso_fortran_env, only: output_unit
  use mpi_f08
  use module_precision,    only: dp, ip
  use module_mesh_3d
  use module_fields_3d
  use module_mpi_comm_3d,  only: exchange_halos_velocity_3d
  use module_vtk_writer_3d, only: vtk_writer_3d_t
  implicit none

  integer(ip), parameter :: NX_G = 16_ip, NY_G = 14_ip, NZ_G = 12_ip
  real(dp),    parameter :: LX = 1.6_dp, LY = 1.4_dp, LZ = 1.2_dp

  type(mesh_3d_t)        :: mesh
  type(flow_fields_3d_t) :: fields
  type(vtk_writer_3d_t)  :: writer
  integer(ip)            :: ierr, i, j, k, nx, ny, nz
  real(dp)               :: xc, yc, zc

  call MPI_Init(ierr)
  call init_mesh_3d(mesh, MPI_COMM_WORLD, NX_G, NY_G, NZ_G, LX, LY, LZ, &
                    .false., .false., .false.)
  call fields%allocate(mesh)
  call allocate_optional_fields_3d(fields, scalar_phi=.true.)

  nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

  ! Remplissage analytique exact
  do k = 1_ip, nz
     zc = z_center(mesh, k)
     do j = 1_ip, ny
        yc = y_center(mesh, j)
        do i = 1_ip, nx
           xc = x_center(mesh, i)
           fields%C(i, j, k)   = 0.5_dp * (1.0_dp + sin(xc) * cos(yc) * cos(zc))
           fields%p(i, j, k)   = 10.0_dp * xc + 20.0_dp * yc + 30.0_dp * zc
           fields%rho(i, j, k) = 1000.0_dp * fields%C(i, j, k) + 1.2_dp * (1.0_dp - fields%C(i, j, k))
           fields%mu(i, j, k)  = 1.0e-3_dp
           fields%div(i, j, k) = 0.0_dp
           fields%T(i, j, k)   = 300.0_dp + xc - yc + 2.0_dp * zc
           fields%phi(i, j, k) = xc * yc * zc
           fields%solid_mask(i, j, k) = merge(1_ip, 0_ip, xc < 0.3_dp .and. yc < 0.3_dp)
        end do
     end do
  end do

  ! Champ vitesse affine (moyenne aux centres exacte)
  do k = 0_ip, nz + 1_ip
     do j = 0_ip, ny + 1_ip
        do i = 0_ip, nx + 1_ip
           fields%u(i, j, k) = 2.0_dp * x_face(mesh, i)
           fields%v(i, j, k) = -1.0_dp * y_face(mesh, j)
           fields%w(i, j, k) = -1.0_dp * z_face(mesh, k)
        end do
     end do
  end do
  call exchange_halos_velocity_3d(fields, mesh)

  call writer%init(mesh, "output_vtk_test_3d", "test_bin3d", use_binary=.true.)
  call writer%write_step(mesh, fields, 1_ip, 0.25_dp)
  call writer%write_diagnostics(mesh, fields, 1_ip, 0.25_dp, 0.01_dp)
  call writer%finalize()

  call fields%free()
  call destroy_mesh_3d(mesh)
  if (mesh%rank == 0_ip) then
     write(output_unit, '(A)') "PASS: test_vtk_binary_3d write complete"
  end if
  call MPI_Finalize(ierr)
end program test_vtk_binary_3d
