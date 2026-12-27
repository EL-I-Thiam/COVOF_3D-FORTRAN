!===============================================================================
! Programme   : covof3d_main
! Description : Point d'entrée CLI Fortran 2018 / MPI-3 (mpi_f08) de COVOF-3D.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program covof3d_main
  use, intrinsic :: iso_fortran_env, only: output_unit
  use mpi_f08
  use module_precision, only: dp, ip
  implicit none

  integer(ip) :: rank, nprocs, ierr

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)

  if (rank == 0_ip) then
     write(output_unit, '(A)') "COVOF-3D Fortran 2018 / MPI-3 (mpi_f08) — Socle initialise"
     write(output_unit, '(A,I0,A,I0)') "  Processus MPI actifs : ", nprocs, " | Precision dp (bits) = ", storage_size(1.0_dp)
  end if

  call MPI_Finalize(ierr)
end program covof3d_main
