!===============================================================================
! Test        : test_f18_mpi_smoke
! Description : Vérification minimale Fortran 2018 + topologie cartésienne 3D
!               via mpi_f08 (MPI_Dims_create / MPI_Cart_create / MPI_Cart_shift).
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_f18_mpi_smoke
  use, intrinsic :: iso_fortran_env, only: error_unit
  use mpi_f08
  use module_precision, only: dp, ip
  implicit none

  integer(ip)      :: rank, nprocs, ierr
  integer(ip)      :: dims(3), coords(3)
  logical          :: periods(3)
  type(MPI_Comm)   :: cart_comm
  integer(ip)      :: w_nbr, e_nbr, s_nbr, n_nbr, b_nbr, f_nbr
  real(dp)         :: val_loc, val_sum

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)

  dims = 0_ip
  call MPI_Dims_create(nprocs, 3_ip, dims, ierr)
  periods = [.false., .false., .false.]
  call MPI_Cart_create(MPI_COMM_WORLD, 3_ip, dims, periods, .true., cart_comm, ierr)
  call MPI_Cart_coords(cart_comm, rank, 3_ip, coords, ierr)

  call MPI_Cart_shift(cart_comm, 0_ip, 1_ip, w_nbr, e_nbr, ierr)
  call MPI_Cart_shift(cart_comm, 1_ip, 1_ip, s_nbr, n_nbr, ierr)
  call MPI_Cart_shift(cart_comm, 2_ip, 1_ip, b_nbr, f_nbr, ierr)

  val_loc = 1.0_dp
  call MPI_Allreduce(val_loc, val_sum, 1_ip, MPI_DOUBLE_PRECISION, MPI_SUM, cart_comm, ierr)
  if (abs(val_sum - real(nprocs, dp)) > 1.0e-12_dp) then
     write(error_unit, '(A)') "ECHEC: reduction MPI_Allreduce incoherente"
     call MPI_Abort(MPI_COMM_WORLD, 1_ip, ierr)
  end if

  call MPI_Comm_free(cart_comm, ierr)
  call MPI_Finalize(ierr)
end program test_f18_mpi_smoke
