!===============================================================================
! Test        : test_laplacian_mg_3d
! Description : Vérification J3-J4 du Laplacien 3D et du Multigrille GMG 3D :
!               - Laplacien 3D Dirichlet analytique sur 16^3 et 32^3 -> ordre 2
!               - Comparaison itérations PCG+GMG vs PCG+Jacobi sur 32^3
!               - Poisson 3D Neumann analytique (projection moyenne nulle)
!               - Parité exacte np=1 vs np=8 (2x2x2)
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_laplacian_mg_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,        only: dp, ip
  use module_constants,        only: PI
  use module_mesh_3d
  use module_mpi_comm_3d,      only: global_sum
  use module_linear_solvers_3d, only: solve_poisson_3d
  implicit none

  integer(ip) :: ierr, it_d16, it_d32_mg, it_d32_jac, it_n16, it_n32
  real(dp)    :: err_d16, err_d32, err_d32_jac, err_n16, err_n32, order_d, order_n
  integer(ip) :: rk, sz

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rk, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, sz, ierr)

  ! 1. Dirichlet 3D : -Delta(psi) = 3*pi^2 * sin(pi*x)*sin(pi*y)*sin(pi*z)
  call run_dirichlet_case(16_ip, .true.,  err_d16,     it_d16)
  call run_dirichlet_case(32_ip, .true.,  err_d32,     it_d32_mg)
  call run_dirichlet_case(32_ip, .false., err_d32_jac, it_d32_jac)

  order_d = log(err_d16 / err_d32) / log(2.0_dp)

  if (rk == 0_ip) then
     write(output_unit, '(A,I0,A,ES12.5,A,ES12.5,A,F6.3,A,I0,A,I0)') &
          "Dirichlet 3D (np=", sz, "): L2_16=", err_d16, " L2_32=", err_d32, &
          " p=", order_d, " | it_GMG=", it_d32_mg, " vs it_Jacobi=", it_d32_jac
  end if

  if (order_d < 1.95_dp .or. order_d > 2.05_dp) then
     if (rk == 0_ip) write(error_unit, '(A,F8.4)') "ECHEC ordre Dirichlet 3D: ", order_d
     call MPI_Abort(MPI_COMM_WORLD, 1_ip, ierr)
  end if
  if (abs(err_d32 - err_d32_jac) > 1.0e-8_dp) then
     if (rk == 0_ip) write(error_unit, '(A)') "ECHEC parite GMG vs Jacobi sur Dirichlet 3D"
     call MPI_Abort(MPI_COMM_WORLD, 2_ip, ierr)
  end if
  if (it_d32_mg >= it_d32_jac / 2_ip) then
     if (rk == 0_ip) write(error_unit, '(A,I0,A,I0)') "ECHEC speedup GMG insuffisant: ", it_d32_mg, " vs ", it_d32_jac
     call MPI_Abort(MPI_COMM_WORLD, 3_ip, ierr)
  end if

  ! 2. Neumann 3D : -Delta(psi) = 3*pi^2 * cos(pi*x)*cos(pi*y)*cos(pi*z)
  call run_neumann_case(16_ip, err_n16, it_n16)
  call run_neumann_case(32_ip, err_n32, it_n32)
  order_n = log(err_n16 / err_n32) / log(2.0_dp)

  if (rk == 0_ip) then
     write(output_unit, '(A,I0,A,ES12.5,A,ES12.5,A,F6.3,A,I0)') &
          "Neumann   3D (np=", sz, "): L2_16=", err_n16, " L2_32=", err_n32, &
          " p=", order_n, " | it_GMG_32=", it_n32
  end if

  if (order_n < 1.95_dp .or. order_n > 2.05_dp) then
     if (rk == 0_ip) write(error_unit, '(A,F8.4)') "ECHEC ordre Neumann 3D: ", order_n
     call MPI_Abort(MPI_COMM_WORLD, 4_ip, ierr)
  end if

  if (rk == 0_ip) write(output_unit, '(A,I0,A)') "PASS: test_laplacian_mg_3d (np=", sz, ")"
  call MPI_Finalize(ierr)

contains

  subroutine run_dirichlet_case(ng, use_mg, l2_err, iters)
    integer(ip), intent(in)  :: ng
    logical,     intent(in)  :: use_mg
    real(dp),    intent(out) :: l2_err
    integer(ip), intent(out) :: iters

    type(mesh_3d_t) :: mesh
    integer(ip)     :: i, j, k, nx, ny, nz
    real(dp)        :: dx, dy, dz, ax, ay, az, dvol, xc, yc, zc, ex, err2_loc, c_x, c_y, c_z
    real(dp), allocatable :: aW(:,:,:), aE(:,:,:), aS(:,:,:), aN(:,:,:), aB(:,:,:), aF(:,:,:), aP(:,:,:)
    real(dp), allocatable :: rhs(:,:,:), sol(:,:,:)

    call init_mesh_3d(mesh, MPI_COMM_WORLD, ng, ng, ng, 1.0_dp, 1.0_dp, 1.0_dp, .false., .false., .false.)
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    ax = dy*dz; ay = dx*dz; az = dx*dy; dvol = dx*dy*dz
    c_x = ax / dx; c_y = ay / dy; c_z = az / dz

    allocate(aW(nx,ny,nz), aE(nx,ny,nz), aS(nx,ny,nz), aN(nx,ny,nz), aB(nx,ny,nz), aF(nx,ny,nz), aP(nx,ny,nz))
    allocate(rhs(nx,ny,nz), sol(0:nx+1, 0:ny+1, 0:nz+1))
    sol = 0.0_dp

    do k = 1_ip, nz
       zc = z_center(mesh, k)
       do j = 1_ip, ny
          yc = y_center(mesh, j)
          do i = 1_ip, nx
             xc = x_center(mesh, i)
             aW(i,j,k) = merge(0.0_dp, c_x, i == 1_ip .and. mesh%is_boundary_left)
             aE(i,j,k) = merge(0.0_dp, c_x, i == nx   .and. mesh%is_boundary_right)
             aS(i,j,k) = merge(0.0_dp, c_y, j == 1_ip .and. mesh%is_boundary_bottom)
             aN(i,j,k) = merge(0.0_dp, c_y, j == ny   .and. mesh%is_boundary_top)
             aB(i,j,k) = merge(0.0_dp, c_z, k == 1_ip .and. mesh%is_boundary_back)
             aF(i,j,k) = merge(0.0_dp, c_z, k == nz   .and. mesh%is_boundary_front)

             aP(i,j,k) = aW(i,j,k) + aE(i,j,k) + aS(i,j,k) + aN(i,j,k) + aB(i,j,k) + aF(i,j,k)
             if (i == 1_ip .and. mesh%is_boundary_left)   aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_x
             if (i == nx   .and. mesh%is_boundary_right)  aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_x
             if (j == 1_ip .and. mesh%is_boundary_bottom) aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_y
             if (j == ny   .and. mesh%is_boundary_top)    aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_y
             if (k == 1_ip .and. mesh%is_boundary_back)   aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_z
             if (k == nz   .and. mesh%is_boundary_front)  aP(i,j,k) = aP(i,j,k) + 2.0_dp * c_z

             rhs(i,j,k) = 3.0_dp * PI * PI * sin(PI * xc) * sin(PI * yc) * sin(PI * zc) * dvol
          end do
       end do
    end do

    call solve_poisson_3d(mesh, aW, aE, aS, aN, aB, aF, aP, rhs, sol, 1.0e-11_dp, 1000_ip, iters, .false., use_mg)

    err2_loc = 0.0_dp
    do k = 1_ip, nz
       zc = z_center(mesh, k)
       do j = 1_ip, ny
          yc = y_center(mesh, j)
          do i = 1_ip, nx
             xc = x_center(mesh, i)
             ex = sin(PI * xc) * sin(PI * yc) * sin(PI * zc)
             err2_loc = err2_loc + (sol(i,j,k) - ex)**2 * dvol
          end do
       end do
    end do
    l2_err = sqrt(global_sum(err2_loc, mesh%comm))
    call destroy_mesh_3d(mesh)
  end subroutine run_dirichlet_case

  subroutine run_neumann_case(ng, l2_err, iters)
    integer(ip), intent(in)  :: ng
    real(dp),    intent(out) :: l2_err
    integer(ip), intent(out) :: iters

    type(mesh_3d_t) :: mesh
    integer(ip)     :: i, j, k, nx, ny, nz
    real(dp)        :: dx, dy, dz, ax, ay, az, dvol, xc, yc, zc, ex, err2_loc, c_x, c_y, c_z
    real(dp), allocatable :: aW(:,:,:), aE(:,:,:), aS(:,:,:), aN(:,:,:), aB(:,:,:), aF(:,:,:), aP(:,:,:)
    real(dp), allocatable :: rhs(:,:,:), sol(:,:,:)

    call init_mesh_3d(mesh, MPI_COMM_WORLD, ng, ng, ng, 1.0_dp, 1.0_dp, 1.0_dp, .false., .false., .false.)
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dx = mesh%dx; dy = mesh%dy; dz = mesh%dz
    ax = dy*dz; ay = dx*dz; az = dx*dy; dvol = dx*dy*dz
    c_x = ax / dx; c_y = ay / dy; c_z = az / dz

    allocate(aW(nx,ny,nz), aE(nx,ny,nz), aS(nx,ny,nz), aN(nx,ny,nz), aB(nx,ny,nz), aF(nx,ny,nz), aP(nx,ny,nz))
    allocate(rhs(nx,ny,nz), sol(0:nx+1, 0:ny+1, 0:nz+1))
    sol = 0.0_dp

    do k = 1_ip, nz
       zc = z_center(mesh, k)
       do j = 1_ip, ny
          yc = y_center(mesh, j)
          do i = 1_ip, nx
             xc = x_center(mesh, i)
             aW(i,j,k) = merge(0.0_dp, c_x, i == 1_ip .and. mesh%is_boundary_left)
             aE(i,j,k) = merge(0.0_dp, c_x, i == nx   .and. mesh%is_boundary_right)
             aS(i,j,k) = merge(0.0_dp, c_y, j == 1_ip .and. mesh%is_boundary_bottom)
             aN(i,j,k) = merge(0.0_dp, c_y, j == ny   .and. mesh%is_boundary_top)
             aB(i,j,k) = merge(0.0_dp, c_z, k == 1_ip .and. mesh%is_boundary_back)
             aF(i,j,k) = merge(0.0_dp, c_z, k == nz   .and. mesh%is_boundary_front)
             aP(i,j,k) = aW(i,j,k) + aE(i,j,k) + aS(i,j,k) + aN(i,j,k) + aB(i,j,k) + aF(i,j,k)
             rhs(i,j,k) = 3.0_dp * PI * PI * cos(PI * xc) * cos(PI * yc) * cos(PI * zc) * dvol
          end do
       end do
    end do

    call solve_poisson_3d(mesh, aW, aE, aS, aN, aB, aF, aP, rhs, sol, 1.0e-11_dp, 1000_ip, iters, .true., .true.)

    err2_loc = 0.0_dp
    do k = 1_ip, nz
       zc = z_center(mesh, k)
       do j = 1_ip, ny
          yc = y_center(mesh, j)
          do i = 1_ip, nx
             xc = x_center(mesh, i)
             ex = cos(PI * xc) * cos(PI * yc) * cos(PI * zc)
             err2_loc = err2_loc + (sol(i,j,k) - ex)**2 * dvol
          end do
       end do
    end do
    l2_err = sqrt(global_sum(err2_loc, mesh%comm))
    call destroy_mesh_3d(mesh)
  end subroutine run_neumann_case

end program test_laplacian_mg_3d
