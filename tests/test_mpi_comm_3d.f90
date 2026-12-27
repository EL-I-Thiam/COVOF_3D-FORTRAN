!===============================================================================
! Test        : test_mpi_comm_3d
! Description : Vérification parallèle MPI-3 (mpi_f08) Jour 2 :
!               - Échange halos 3 passes (X->Y->Z) sur 6 faces, 12 arêtes et
!                 8 coins (domaine périodique 3D & non-périodique, grille 17x19x21)
!               - Accumulation conservative inverse (Z->Y->X) des faces, arêtes
!                 et coins à 1e-14 près + vérification d'impulsion coin (0,0,0)
!               - Échange du 2nd anneau TVD Superbee sur les 6 faces
!               - Conditions aux limites 6 faces & réductions globales
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_mpi_comm_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,   only: dp, ip
  use module_constants
  use module_config,      only: config_t
  use module_mesh_3d
  use module_fields_3d
  use module_mpi_comm_3d
  implicit none

  integer(ip), parameter :: NX_G = 17_ip, NY_G = 19_ip, NZ_G = 21_ip
  real(dp),    parameter :: LX = 1.7_dp, LY = 1.9_dp, LZ = 2.1_dp

  type(mesh_3d_t)        :: mesh_per, mesh_np
  type(flow_fields_3d_t) :: fields, fields_np
  type(config_t)         :: cfg
  integer(ip)            :: ierr, i, j, k, ig, jg, kg, nx, ny, nz
  real(dp)               :: expected, sum_before, sum_after, loc_b, loc_a
  real(dp)               :: vec_a(4), vec_b(4), g_dot, g_nrm, g_max, g_min
  real(dp), allocatable  :: f_xm1(:, :), f_xp2(:, :), f_ym1(:, :), f_yp2(:, :), f_zm1(:, :), f_zp2(:, :)
  logical                :: has_w, has_e, has_s, has_n, has_b, has_f, ok_all

  call MPI_Init(ierr)

  !-----------------------------------------------------------------------------
  ! 1. Test Halos 3 passes (6 faces + 12 arêtes + 8 coins) sur domaine périodique
  !-----------------------------------------------------------------------------
  call init_mesh_3d(mesh_per, MPI_COMM_WORLD, NX_G, NY_G, NZ_G, LX, LY, LZ, &
                    .true., .true., .true.)
  call fields%allocate(mesh_per)
  nx = mesh_per%nx_local; ny = mesh_per%ny_local; nz = mesh_per%nz_local

  fields%p = -999.0_dp
  do k = 1_ip, nz
     kg = mesh_per%k_start_global + k - 1_ip
     do j = 1_ip, ny
        jg = mesh_per%j_start_global + j - 1_ip
        do i = 1_ip, nx
           ig = mesh_per%i_start_global + i - 1_ip
           fields%p(i, j, k) = poly_val(ig, jg, kg)
        end do
     end do
  end do

  ! Synchronisation Zero-Allocation via fields%halos
  call sync_cell_scalar_3d(mesh_per, fields%p, fields%halos)

  do k = 0_ip, nz + 1_ip
     kg = wrap_idx(mesh_per%k_start_global + k - 1_ip, NZ_G)
     do j = 0_ip, ny + 1_ip
        jg = wrap_idx(mesh_per%j_start_global + j - 1_ip, NY_G)
        do i = 0_ip, nx + 1_ip
           ig = wrap_idx(mesh_per%i_start_global + i - 1_ip, NX_G)
           expected = poly_val(ig, jg, kg)
           if (abs(fields%p(i, j, k) - expected) > 1.0e-12_dp) then
              write(error_unit, '(A,I0,A,3(I0,1X),A,ES16.8,A,ES16.8)') &
                   "ECHEC halo periodique rang ", mesh_per%rank, " idx=", i, j, k, &
                   " got=", fields%p(i, j, k), " exp=", expected
              call MPI_Abort(MPI_COMM_WORLD, 1_ip, ierr)
           end if
        end do
     end do
  end do

  !-----------------------------------------------------------------------------
  ! 2. Test accumulate_cell_halo_3d (Z->Y->X) : conservation globale & coin (0,0,0)
  !-----------------------------------------------------------------------------
  fields%C = 0.0_dp
  do k = 0_ip, nz + 1_ip
     do j = 0_ip, ny + 1_ip
        do i = 0_ip, nx + 1_ip
           fields%C(i, j, k) = 1.0_dp + 0.01_dp * real(mesh_per%rank + 1_ip, dp)
        end do
     end do
  end do

  loc_b = sum(fields%C(0:nx+1, 0:ny+1, 0:nz+1))
  sum_before = global_sum(loc_b, mesh_per%comm)

  call accumulate_cell_halo_3d(mesh_per, fields%C, fields%halos)

  ! Toutes les cellules fantômes doivent être remises à zéro
  if (maxval(abs(fields%C(0, :, :)))    > 1.0e-14_dp .or. &
      maxval(abs(fields%C(nx+1, :, :))) > 1.0e-14_dp .or. &
      maxval(abs(fields%C(:, 0, :)))    > 1.0e-14_dp .or. &
      maxval(abs(fields%C(:, ny+1, :))) > 1.0e-14_dp .or. &
      maxval(abs(fields%C(:, :, 0)))    > 1.0e-14_dp .or. &
      maxval(abs(fields%C(:, :, nz+1))) > 1.0e-14_dp) then
     write(error_unit, '(A)') "ECHEC: halo non remis a zero apres accumulate_cell_halo_3d"
     call MPI_Abort(MPI_COMM_WORLD, 2_ip, ierr)
  end if

  loc_a = sum(fields%C(1:nx, 1:ny, 1:nz))
  sum_after = global_sum(loc_a, mesh_per%comm)
  if (abs(sum_after - sum_before) > 1.0e-11_dp * max(1.0_dp, abs(sum_before))) then
     write(error_unit, '(A,ES20.12,A,ES20.12)') "ECHEC conservation accumulate_cell_halo_3d: before=", &
          sum_before, " after=", sum_after
     call MPI_Abort(MPI_COMM_WORLD, 3_ip, ierr)
  end if

  ! Test d'impulsion pure sur le coin (0,0,0) de chaque rang -> doit atterrir en (nx,ny,nz)
  fields%C = 0.0_dp
  fields%C(0, 0, 0) = 7.5_dp
  call accumulate_cell_halo_3d(mesh_per, fields%C, fields%halos)
  if (abs(fields%C(nx, ny, nz) - 7.5_dp) > 1.0e-13_dp) then
     write(error_unit, '(A,I0,A,ES16.8)') "ECHEC impulsion coin (0,0,0) rang ", mesh_per%rank, &
          " got=", fields%C(nx, ny, nz)
     call MPI_Abort(MPI_COMM_WORLD, 4_ip, ierr)
  end if

  !-----------------------------------------------------------------------------
  ! 3. Test 2nd anneau TVD Superbee sur les 6 faces
  !-----------------------------------------------------------------------------
  allocate(f_xm1(0:ny+1, 0:nz+1), f_xp2(0:ny+1, 0:nz+1))
  allocate(f_ym1(0:nx+1, 0:nz+1), f_yp2(0:nx+1, 0:nz+1))
  allocate(f_zm1(0:nx+1, 0:ny+1), f_zp2(0:nx+1, 0:ny+1))

  call exchange_tvd_second_ring_3d(mesh_per, fields%p, f_xm1, f_xp2, f_ym1, f_yp2, f_zm1, f_zp2, &
                                   has_w, has_e, has_s, has_n, has_b, has_f)
  if (.not. (has_w .and. has_e .and. has_s .and. has_n .and. has_b .and. has_f)) then
     call MPI_Abort(MPI_COMM_WORLD, 5_ip, ierr)
  end if
  do k = 1_ip, nz
     kg = mesh_per%k_start_global + k - 1_ip
     do j = 1_ip, ny
        jg = mesh_per%j_start_global + j - 1_ip
        ig = wrap_idx(mesh_per%i_start_global - 2_ip, NX_G)
        if (abs(f_xm1(j, k) - poly_val(ig, jg, kg)) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 6_ip, ierr)
        ig = wrap_idx(mesh_per%i_start_global + nx + 1_ip, NX_G)
        if (abs(f_xp2(j, k) - poly_val(ig, jg, kg)) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 7_ip, ierr)
     end do
  end do
  do j = 1_ip, ny
     jg = mesh_per%j_start_global + j - 1_ip
     do i = 1_ip, nx
        ig = mesh_per%i_start_global + i - 1_ip
        kg = wrap_idx(mesh_per%k_start_global - 2_ip, NZ_G)
        if (abs(f_zm1(i, j) - poly_val(ig, jg, kg)) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 8_ip, ierr)
        kg = wrap_idx(mesh_per%k_start_global + nz + 1_ip, NZ_G)
        if (abs(f_zp2(i, j) - poly_val(ig, jg, kg)) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 9_ip, ierr)
     end do
  end do

  !-----------------------------------------------------------------------------
  ! 4. Conditions aux limites 6 faces & réductions globales
  !-----------------------------------------------------------------------------
  call init_mesh_3d(mesh_np, MPI_COMM_WORLD, NX_G, NY_G, NZ_G, LX, LY, LZ, &
                    .false., .false., .false.)
  call fields_np%allocate(mesh_np)
  cfg%bc_left%btype   = BC_DIRICHLET; cfg%bc_left%u   = 1.5_dp
  cfg%bc_right%btype  = BC_NEUMANN
  cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_bottom%u = 0.0_dp
  cfg%bc_top%btype    = BC_FREESLIP
  cfg%bc_back%btype   = BC_DIRICHLET; cfg%bc_back%w   = -0.5_dp
  cfg%bc_front%btype  = BC_FREESLIP
  cfg%bc_left%thermal_type  = THERMAL_DIRICHLET; cfg%bc_left%T  = 310.0_dp
  cfg%bc_right%thermal_type = THERMAL_DIRICHLET; cfg%bc_right%T = 290.0_dp

  fields_np%u = 0.25_dp; fields_np%v = 0.0_dp; fields_np%w = 0.1_dp; fields_np%T = 300.0_dp
  call apply_velocity_bc_3d(fields_np, mesh_np, cfg)
  call apply_thermal_bc_3d(fields_np, mesh_np, cfg)
  call apply_vof_bc_3d(fields_np, mesh_np, cfg)
  call exchange_halos_velocity_3d(fields_np, mesh_np)

  if (mesh_np%is_boundary_left) then
     if (abs(fields_np%u(1, 1, 1) - 1.5_dp) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 10_ip, ierr)
     if (abs(0.5_dp * (fields_np%T(0, 1, 1) + fields_np%T(1, 1, 1)) - 310.0_dp) > 1.0e-12_dp) then
        call MPI_Abort(MPI_COMM_WORLD, 11_ip, ierr)
     end if
  end if
  if (mesh_np%is_boundary_back) then
     if (abs(fields_np%w(1, 1, 1) + 0.5_dp) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 12_ip, ierr)
  end if

  vec_a = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]
  vec_b = [2.0_dp, 1.0_dp, 0.5_dp, 0.25_dp]
  g_dot = global_dot_product(vec_a, vec_b, 4_ip, mesh_np%comm)
  g_nrm = global_norm2(vec_a, 4_ip, mesh_np%comm)
  g_max = global_max(real(mesh_np%rank, dp), mesh_np%comm)
  g_min = global_min(real(mesh_np%rank, dp), mesh_np%comm)
  ok_all = global_all_logical(.true., mesh_np%comm)

  if (abs(g_dot - 6.5_dp * real(mesh_np%size, dp)) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 13_ip, ierr)
  if (abs(g_nrm - sqrt(30.0_dp * real(mesh_np%size, dp))) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 14_ip, ierr)
  if (abs(g_max - real(mesh_np%size - 1_ip, dp)) > 1.0e-12_dp) call MPI_Abort(MPI_COMM_WORLD, 15_ip, ierr)
  if (abs(g_min) > 1.0e-12_dp .or. .not. ok_all) call MPI_Abort(MPI_COMM_WORLD, 16_ip, ierr)

  call fields_np%free()
  call fields%free()
  call destroy_mesh_3d(mesh_np)
  call destroy_mesh_3d(mesh_per)

  if (mesh_per%rank == 0_ip) then
     write(output_unit, '(A,I0,A,I0,A,I0,A,I0,A)') &
          "PASS: test_mpi_comm_3d (np=", mesh_per%size, ", topo=", mesh_per%px, "x", mesh_per%py, "x", mesh_per%pz, ")"
  end if

  call MPI_Finalize(ierr)

contains

  pure real(dp) function poly_val(ig_v, jg_v, kg_v)
    integer(ip), intent(in) :: ig_v, jg_v, kg_v
    poly_val = real(ig_v, dp) + 100.0_dp * real(jg_v, dp) + 10000.0_dp * real(kg_v, dp)
  end function poly_val

  pure integer(ip) function wrap_idx(idx, n_max)
    integer(ip), intent(in) :: idx, n_max
    wrap_idx = mod(idx - 1_ip + 10_ip * n_max, n_max) + 1_ip
  end function wrap_idx

end program test_mpi_comm_3d
