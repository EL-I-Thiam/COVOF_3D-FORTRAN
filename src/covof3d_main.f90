!===============================================================================
! Programme   : covof3d_main
! Description : Point d'entrée CLI Fortran 2018 / MPI-3 (mpi_f08) de COVOF-3D.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program covof3d_main
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision, only: dp, ip
  use module_constants, only: BC_PERIODIC
  use module_config,    only: config_t, load_config_from_json
  use module_mesh_3d,   only: mesh_3d_t, init_mesh_3d, destroy_mesh_3d
  use module_fields_3d, only: flow_fields_3d_t, allocate_fields_3d, deallocate_fields_3d
  implicit none

  integer(ip)            :: rank, nprocs, ierr, argc, io_err
  character(len=512)     :: cfg_file
  type(config_t)         :: cfg
  type(mesh_3d_t)        :: mesh
  type(flow_fields_3d_t) :: fields
  logical                :: per_x, per_y, per_z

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
  call load_config_from_json(trim(cfg_file), cfg, io_err)
  if (io_err /= 0_ip) then
     if (rank == 0_ip) then
        write(error_unit, '(A,A)') "ERREUR: impossible de lire la configuration JSON : ", trim(cfg_file)
     end if
     call MPI_Abort(MPI_COMM_WORLD, 1_ip, ierr)
  end if

  per_x = (cfg%bc_left%btype   == BC_PERIODIC .or. cfg%bc_right%btype == BC_PERIODIC)
  per_y = (cfg%bc_bottom%btype == BC_PERIODIC .or. cfg%bc_top%btype   == BC_PERIODIC)
  per_z = (cfg%bc_back%btype   == BC_PERIODIC .or. cfg%bc_front%btype == BC_PERIODIC)

  call init_mesh_3d(mesh, MPI_COMM_WORLD, cfg%nx, cfg%ny, cfg%nz, cfg%lx, cfg%ly, cfg%lz, &
                    per_x, per_y, per_z, cfg%px, cfg%py, cfg%pz)
  call allocate_fields_3d(fields, mesh%nx_local, mesh%ny_local, mesh%nz_local)

  if (mesh%rank == 0_ip) then
     write(output_unit, '(A,A)') "COVOF-3D Cas : ", trim(cfg%case_name)
     write(output_unit, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') &
          "  Maillage global : ", mesh%nx_global, " x ", mesh%ny_global, " x ", mesh%nz_global, &
          " | Topologie MPI : ", mesh%px, " x ", mesh%py, " x ", mesh%pz, ")"
  end if

  call deallocate_fields_3d(fields)
  call destroy_mesh_3d(mesh)
  call MPI_Finalize(ierr)
end program covof3d_main
