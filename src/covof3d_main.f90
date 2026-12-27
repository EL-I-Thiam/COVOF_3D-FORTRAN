!===============================================================================
! Programme   : covof3d_main
! Description : Point d'entrée CLI Fortran 2018 / MPI-3 (mpi_f08) de COVOF-3D.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program covof3d_main
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,     only: dp, ip
  use module_simulation_3d, only: simulation_3d_t
  implicit none

  integer(ip)           :: rank, nprocs, ierr, argc
  character(len=512)    :: cfg_file
  type(simulation_3d_t) :: sim
  logical               :: ok

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)

  argc = command_argument_count()
  if (argc < 1_ip) then
     if (rank == 0_ip) then
        write(output_unit, '(A)') "COVOF-3D Fortran 2018 / MPI-3 (mpi_f08)"
        write(output_unit, '(A,I0,A,I0)') "  Processus MPI actifs : ", nprocs, &
             " | Precision dp (bits) = ", storage_size(1.0_dp)
        write(output_unit, '(A)') "  Usage : mpirun -np <N> covof3d_fortran <case.json>"
     end if
     call MPI_Finalize(ierr)
     stop
  end if

  call get_command_argument(1_ip, cfg_file)
  ok = sim%init(MPI_COMM_WORLD, trim(cfg_file))
  if (.not. ok) then
     if (rank == 0_ip) then
        write(error_unit, '(A,A)') "ERREUR: impossible d'initialiser COVOF-3D depuis : ", trim(cfg_file)
     end if
     call MPI_Abort(MPI_COMM_WORLD, 1_ip, ierr)
  end if

  if (sim%mesh%rank == 0_ip) then
     write(output_unit, '(A,A)') "COVOF-3D Cas : ", trim(sim%config%case_name)
     write(output_unit, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') &
          "  Maillage : ", sim%mesh%nx_global, "x", sim%mesh%ny_global, "x", sim%mesh%nz_global, &
          " | MPI : ", sim%mesh%px, "x", sim%mesh%py, "x", sim%mesh%pz
  end if

  call sim%run()
  call sim%destroy()
  call MPI_Finalize(ierr)
end program covof3d_main
