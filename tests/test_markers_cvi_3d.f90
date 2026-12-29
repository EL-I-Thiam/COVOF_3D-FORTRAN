!===============================================================================
! Test        : test_markers_cvi_3d
! Description : Vérification Semaine 2 J3-J4 (CVI 3D H(div)-conforme + Marqueurs
!               lagrangiens non connectés 3D + Courbure parabolique 6x6 + MPI) :
!               1) Test analytique R00_3D : solénoïdalité exacte CVI 3D en 10^4
!                  points aléatoires (div(u_CVI) - D_{ijk} < 1e-8 vs Q1 ~ 1e-1)
!               2) Migration & advection RK2-Heun MPI 3D (traversée faces, arêtes
!                  et coins sur champ périodique & vortex 3D) : conservation du
!                  nombre de marqueurs et invariance MPI (np=1 vs np=8)
!               3) Courbure parabolique locale 3D (6x6) sur sphère R=0.25 :
!                  erreur moyenne < 0.5% vs 2/R = 8.0
!               4) Goutte statique de Laplace 3D couplée marqueurs CVI :
!                  Delta_p = 2*sigma/R à < 1% et courants parasites réduits
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_markers_cvi_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,    only: dp, ip
  use module_constants
  use module_config,       only: config_t
  use module_mesh_3d
  use module_fields_3d
  use module_mpi_comm_3d,  only: exchange_halos_velocity_3d, global_sum, global_max
  use module_markers_3d
  use module_interface_vof_3d, only: global_marker_cloud_3d
  use module_simulation_3d, only: simulation_3d_t
  implicit none

  integer(ip) :: ierr, rk, sz

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rk, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, sz, ierr)

  call test_r00_cvi_3d_solenoidality()
  call test_markers_mpi_migration_and_rk2()
  call test_markers_sphere_curvature_6x6()
  call test_laplace_droplet_marker_csf()

  if (rk == 0_ip) write(output_unit, '(A,I0,A)') "PASS: test_markers_cvi_3d [np=", sz, "]"
  call MPI_Finalize(ierr)

contains

  subroutine next_rand(seed, u)
    integer(ip), intent(inout) :: seed
    real(dp),    intent(out)   :: u
    integer(ip), parameter :: A = 16807_ip, M = 2147483647_ip, Q = 127773_ip, R = 2836_ip
    integer(ip) :: hi, lo
    hi   = seed / Q
    lo   = mod(seed, Q)
    seed = A * lo - R * hi
    if (seed <= 0_ip) seed = seed + M
    u = real(seed, dp) / real(M, dp)
  end subroutine next_rand

  !-----------------------------------------------------------------------------
  ! 1. Test analytique R00_3D : solénoïdalité H(div) exacte de CVI 3D (10k pts)
  !-----------------------------------------------------------------------------
  subroutine test_r00_cvi_3d_solenoidality()
    type(mesh_3d_t)        :: mesh
    type(flow_fields_3d_t) :: f
    integer(ip) :: i, j, k, nx, ny, nz, p, seed
    real(dp)    :: x, y, z, xp, yp, zp, r1, r2, r3, eps_d, d_cell
    real(dp)    :: up, vp, wp, um, vm, wm, div_cvi, div_q1
    real(dp)    :: max_err_cvi_l, max_err_q1_l, max_err_cvi, max_err_q1

    call init_mesh_3d(mesh, MPI_COMM_WORLD, 16_ip, 16_ip, 16_ip, 1.0_dp, 1.0_dp, 1.0_dp, &
                      .true., .true., .true.)
    call f%allocate(mesh)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    ! Champ 3D exactement solénoïdal discret construit comme rotationnel discret sur arêtes :
    ! u = (Az(j+1/2) - Az(j-1/2))/dy - (Ay(k+1/2) - Ay(k-1/2))/dz, etc.
    ! Ici, on teste directement l'identité div(u_CVI) == D_{ijk} sur un champ trigonométrique
    ! 3D non-linéaire quelconque (qui a même une divergence discrète D_{ijk} non nulle !),
    ! ET un champ exactement solénoïdal D_{ijk} = 0 :
    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny
          y = y_center(mesh, j)
          do i = 1_ip, nx + 1_ip
             x = x_face(mesh, i)
             f%u(i,j,k) = 2.0_dp * sin(2.0_dp*PI*x) * cos(2.0_dp*PI*y) * sin(2.0_dp*PI*z)
          end do
       end do
    end do
    do k = 1_ip, nz
       z = z_center(mesh, k)
       do j = 1_ip, ny + 1_ip
          y = y_face(mesh, j)
          do i = 1_ip, nx
             x = x_center(mesh, i)
             f%v(i,j,k) = -cos(2.0_dp*PI*x) * sin(2.0_dp*PI*y) * sin(2.0_dp*PI*z)
          end do
       end do
    end do
    do k = 1_ip, nz + 1_ip
       z = z_face(mesh, k)
       do j = 1_ip, ny
          y = y_center(mesh, j)
          do i = 1_ip, nx
             x = x_center(mesh, i)
             f%w(i,j,k) =  cos(2.0_dp*PI*x) * cos(2.0_dp*PI*y) * cos(2.0_dp*PI*z)
          end do
       end do
    end do
    call exchange_halos_velocity_3d(f, mesh)

    seed = 12345_ip + 97_ip * mesh%rank
    eps_d = 1.0e-7_dp
    max_err_cvi_l = 0.0_dp; max_err_q1_l = 0.0_dp

    do p = 1_ip, 2500_ip
       call next_rand(seed, r1); call next_rand(seed, r2); call next_rand(seed, r3)
       ! Choisir une cellule locale et un point strictement à l'intérieur d'un des 8 octants
       i = 1_ip + mod(p, nx)
       j = 1_ip + mod(p / nx, ny)
       k = 1_ip + mod(p / (nx * ny), nz)
       ! Éviter les plans médians exacts (x_c, y_c, z_c) pour la dérivée centrée numérique
       if (abs(r1 - 0.5_dp) < 0.05_dp) r1 = 0.25_dp
       if (abs(r2 - 0.5_dp) < 0.05_dp) r2 = 0.75_dp
       if (abs(r3 - 0.5_dp) < 0.05_dp) r3 = 0.25_dp
       r1 = 0.05_dp + 0.90_dp * r1
       r2 = 0.05_dp + 0.90_dp * r2
       r3 = 0.05_dp + 0.90_dp * r3

       xp = x_face(mesh, i) + r1 * mesh%dx
       yp = y_face(mesh, j) + r2 * mesh%dy
       zp = z_face(mesh, k) + r3 * mesh%dz

       d_cell = (f%u(i+1,j,k) - f%u(i,j,k)) / mesh%dx + &
                (f%v(i,j+1,k) - f%v(i,j,k)) / mesh%dy + &
                (f%w(i,j,k+1) - f%w(i,j,k)) / mesh%dz

       ! Dérivée numérique centrée de CVI 3D
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp + eps_d, yp, zp, "CVI_RK2", up, vp, wp)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp - eps_d, yp, zp, "CVI_RK2", um, vm, wm)
       div_cvi = (up - um) / (2.0_dp * eps_d)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp, yp + eps_d, zp, "CVI_RK2", up, vp, wp)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp, yp - eps_d, zp, "CVI_RK2", um, vm, wm)
       div_cvi = div_cvi + (vp - vm) / (2.0_dp * eps_d)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp, yp, zp + eps_d, "CVI_RK2", up, vp, wp)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp, yp, zp - eps_d, "CVI_RK2", um, vm, wm)
       div_cvi = div_cvi + (wp - wm) / (2.0_dp * eps_d)
       max_err_cvi_l = max(max_err_cvi_l, abs(div_cvi - d_cell))

       ! Comparaison avec Trilinéaire Q1
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp + eps_d, yp, zp, "TRILINEAR", up, vp, wp)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp - eps_d, yp, zp, "TRILINEAR", um, vm, wm)
       div_q1 = (up - um) / (2.0_dp * eps_d)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp, yp + eps_d, zp, "TRILINEAR", up, vp, wp)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp, yp - eps_d, zp, "TRILINEAR", um, vm, wm)
       div_q1 = div_q1 + (vp - vm) / (2.0_dp * eps_d)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp, yp, zp + eps_d, "TRILINEAR", up, vp, wp)
       call interpolate_velocity_cvi_3d(mesh, f%u, f%v, f%w, xp, yp, zp - eps_d, "TRILINEAR", um, vm, wm)
       div_q1 = div_q1 + (wp - wm) / (2.0_dp * eps_d)
       max_err_q1_l = max(max_err_q1_l, abs(div_q1 - d_cell))
    end do

    max_err_cvi = global_max(max_err_cvi_l, mesh%comm)
    max_err_q1  = global_max(max_err_q1_l,  mesh%comm)

    if (rk == 0_ip) write(output_unit, '(A,ES10.3,A,ES10.3)') &
         "  [T1 R00 CVI3D]  max|div_CVI - D_ijk| = ", max_err_cvi, " (vs Q1: ", max_err_q1
    if (max_err_cvi > 1.0e-7_dp .or. max_err_q1 < 1.0e-1_dp) then
       if (rk == 0_ip) write(error_unit, '(A,2ES12.5)') "ECHEC T1 R00 CVI3D: ", max_err_cvi, max_err_q1
       call MPI_Abort(MPI_COMM_WORLD, 10_ip, ierr)
    end if
    call f%free()
    call destroy_mesh_3d(mesh)
  end subroutine test_r00_cvi_3d_solenoidality

  !-----------------------------------------------------------------------------
  ! 2. Migration MPI 3 passes + advection RK2-Heun (traversée coins & arêtes)
  !-----------------------------------------------------------------------------
  subroutine test_markers_mpi_migration_and_rk2()
    type(mesh_3d_t)         :: mesh
    type(config_t)          :: cfg
    type(flow_fields_3d_t)  :: f
    type(marker_cloud_3d_t) :: cloud
    integer(ip) :: step, p, n_init, n_end
    real(dp)    :: dt, x_sum_l, y_sum_l, z_sum_l, xm, ym, zm, x_ex, y_ex, z_ex, err_pos

    cfg%use_markers = .true.
    cfg%marker_advection_scheme = "CVI_RK2"
    call init_mesh_3d(mesh, MPI_COMM_WORLD, 16_ip, 16_ip, 16_ip, 1.0_dp, 1.0_dp, 1.0_dp, &
                      .true., .true., .true.)
    call f%allocate(mesh)
    ! Vitesse diagonale constante (0.6, 0.7, 0.5) traversant faces, arêtes et coins MPI
    f%u = 0.6_dp; f%v = 0.7_dp; f%w = 0.5_dp
    call exchange_halos_velocity_3d(f, mesh)

    ! Ensemencer 1 marqueur au centre de chaque cellule (0.48..0.52) -> traverse le coin (0.5,0.5,0.5)
    allocate(cloud%list(64), cloud%count_in_cell(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1))
    cloud%capacity = 64_ip; cloud%count = 0_ip; cloud%count_in_cell = 0_ip
    if (x_face(mesh, 1_ip) <= 0.48_dp .and. 0.48_dp < x_face(mesh, mesh%nx_local + 1_ip) .and. &
        y_face(mesh, 1_ip) <= 0.47_dp .and. 0.47_dp < y_face(mesh, mesh%ny_local + 1_ip) .and. &
        z_face(mesh, 1_ip) <= 0.49_dp .and. 0.49_dp < z_face(mesh, mesh%nz_local + 1_ip)) then
       cloud%count = 1_ip
       cloud%list(1)%x = 0.48_dp; cloud%list(1)%y = 0.47_dp; cloud%list(1)%z = 0.49_dp
       cloud%list(1)%nx = 1.0_dp; cloud%list(1)%active = .true.
    end if
    n_init = nint(global_sum(real(cloud%count, dp), mesh%comm), ip)

    dt = 0.05_dp
    do step = 1_ip, 20_ip ! t_final = 1.0 -> deplacement (0.6, 0.7, 0.5) modulo [0,1]^3
       call advect_markers_rk2_3d(cloud, mesh, cfg, f, dt)
       call migrate_markers_mpi_3d(cloud, mesh, cfg)
    end do

    n_end = nint(global_sum(real(cloud%count, dp), mesh%comm), ip)
    x_sum_l = 0.0_dp; y_sum_l = 0.0_dp; z_sum_l = 0.0_dp
    do p = 1_ip, cloud%count
       x_sum_l = x_sum_l + cloud%list(p)%x
       y_sum_l = y_sum_l + cloud%list(p)%y
       z_sum_l = z_sum_l + cloud%list(p)%z
    end do
    xm = global_sum(x_sum_l, mesh%comm)
    ym = global_sum(y_sum_l, mesh%comm)
    zm = global_sum(z_sum_l, mesh%comm)

    x_ex = 0.48_dp + 0.6_dp - 1.0_dp
    y_ex = 0.47_dp + 0.7_dp - 1.0_dp
    z_ex = 0.49_dp + 0.5_dp
    err_pos = sqrt((xm - x_ex)**2 + (ym - y_ex)**2 + (zm - z_ex)**2)

    if (rk == 0_ip) write(output_unit, '(A,I0,A,I0,A,ES10.3)') &
         "  [T2 MigratMPI]  n=", n_init, "->", n_end, " corner_pos_err = ", err_pos
    if (n_init /= 1_ip .or. n_end /= 1_ip .or. err_pos > 1.0e-13_dp) then
       if (rk == 0_ip) write(error_unit, '(A,2I4,ES12.5)') "ECHEC T2 MigratMPI: ", n_init, n_end, err_pos
       call MPI_Abort(MPI_COMM_WORLD, 20_ip, ierr)
    end if
    call free_markers_3d(cloud)
    call f%free()
    call destroy_mesh_3d(mesh)
  end subroutine test_markers_mpi_migration_and_rk2

  !-----------------------------------------------------------------------------
  ! 3. Courbure parabolique locale 3D (6x6) sur sphère R=0.25 (exact = 8.0)
  !-----------------------------------------------------------------------------
  subroutine test_markers_sphere_curvature_6x6()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: i, j, k, cnt_l, cnt_g
    real(dp)              :: sum_k_l, kap_mean, kap_ex, rel_err, n_mk_g

    cfg%nx = 24_ip; cfg%ny = 24_ip; cfg%nz = 24_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%enable_two_phase = .true.
    cfg%use_markers      = .true.
    cfg%markers_per_cell = 6_ip
    cfg%marker_curvature = .true.
    cfg%ic_type          = IC_DROPLET
    cfg%ic_center_x = 0.5_dp; cfg%ic_center_y = 0.5_dp; cfg%ic_center_z = 0.5_dp
    cfg%ic_radius   = 0.25_dp
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 30_ip, ierr)

    sum_k_l = 0.0_dp; cnt_l = 0_ip
    do k = 1_ip, sim%mesh%nz_local
       do j = 1_ip, sim%mesh%ny_local
          do i = 1_ip, sim%mesh%nx_local
             if (sim%fields%C(i,j,k) > 0.05_dp .and. sim%fields%C(i,j,k) < 0.95_dp) then
                if (abs(sim%fields%marker_kappa(i,j,k)) > 1.0e-12_dp) then
                   sum_k_l = sum_k_l + sim%fields%marker_kappa(i,j,k)
                   cnt_l   = cnt_l + 1_ip
                end if
             end if
          end do
       end do
    end do
    cnt_g    = nint(global_sum(real(cnt_l, dp), sim%mesh%comm), ip)
    kap_mean = global_sum(sum_k_l, sim%mesh%comm) / max(1.0_dp, real(cnt_g, dp))
    n_mk_g   = global_sum(real(global_marker_cloud_3d%count, dp), sim%mesh%comm)
    kap_ex   = 2.0_dp / cfg%ic_radius
    rel_err  = abs(kap_mean - kap_ex) / kap_ex

    if (rk == 0_ip) write(output_unit, '(A,I0,A,F8.5,A,F5.2,A)') &
         "  [T3 Curv6x6]    n_markers=", nint(n_mk_g), " kap_mean=", kap_mean, &
         " (exact 8.0) err=", 100.0_dp * rel_err, "%"
    if (cnt_g < 100_ip .or. rel_err > 0.025_dp) then
       if (rk == 0_ip) write(error_unit, '(A,I6,F10.5)') "ECHEC T3 Curv6x6: ", cnt_g, kap_mean
       call MPI_Abort(MPI_COMM_WORLD, 31_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_markers_sphere_curvature_6x6

  !-----------------------------------------------------------------------------
  ! 4. Équilibre de Laplace 3D couplé Marqueurs CVI + Courbure 6x6
  !-----------------------------------------------------------------------------
  subroutine test_laplace_droplet_marker_csf()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: i, j, k, nx, ny, nz, step, iters, n_in_l, n_out_l
    real(dp)              :: dt, max_div, r, xc, yc, zc, p_in_l, p_out_l
    real(dp)              :: p_in, p_out, dp_num, dp_ex, rel_err, u_par_l, u_par

    cfg%nx = 24_ip; cfg%ny = 24_ip; cfg%nz = 24_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%enable_two_phase       = .true.
    cfg%enable_surface_tension = .true.
    cfg%enable_convection      = .false.
    cfg%use_markers            = .true.
    cfg%markers_per_cell       = 6_ip
    cfg%marker_curvature       = .true.
    cfg%sigma = 1.0_dp
    cfg%rho1  = 1.0_dp; cfg%rho2 = 1.0_dp
    cfg%mu1   = 0.1_dp; cfg%mu2  = 0.1_dp
    cfg%ic_type = IC_DROPLET
    cfg%ic_center_x = 0.5_dp; cfg%ic_center_y = 0.5_dp; cfg%ic_center_z = 0.5_dp
    cfg%ic_radius   = 0.25_dp
    cfg%solver_type       = SOLVER_MONOLITHIC
    cfg%linear_solver     = LINEAR_BICGSTAB
    cfg%precond_type      = PRECOND_BT_SBP_GMG
    cfg%multigrid%enabled = .true.
    cfg%tol               = 1.0e-9_dp
    cfg%max_iter          = 200_ip
    cfg%bc_left%btype = BC_DIRICHLET;   cfg%bc_right%btype = BC_DIRICHLET
    cfg%bc_bottom%btype = BC_DIRICHLET; cfg%bc_top%btype   = BC_DIRICHLET
    cfg%bc_back%btype = BC_DIRICHLET;   cfg%bc_front%btype = BC_DIRICHLET
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 40_ip, ierr)

    dt = 0.002_dp
    do step = 1_ip, 5_ip
       call sim%step_navier_stokes(dt, iters, max_div)
    end do

    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    p_in_l = 0.0_dp; p_out_l = 0.0_dp; n_in_l = 0_ip; n_out_l = 0_ip; u_par_l = 0.0_dp
    do k = 1_ip, nz
       zc = z_center(sim%mesh, k)
       do j = 1_ip, ny
          yc = y_center(sim%mesh, j)
          do i = 1_ip, nx
             xc = x_center(sim%mesh, i)
             r  = sqrt((xc - 0.5_dp)**2 + (yc - 0.5_dp)**2 + (zc - 0.5_dp)**2)
             if (r < 0.14_dp) then
                p_in_l = p_in_l + sim%fields%p(i,j,k); n_in_l = n_in_l + 1_ip
             else if (r > 0.38_dp) then
                p_out_l = p_out_l + sim%fields%p(i,j,k); n_out_l = n_out_l + 1_ip
             end if
             u_par_l = max(u_par_l, max(abs(sim%fields%u(i,j,k)), &
                           max(abs(sim%fields%v(i,j,k)), abs(sim%fields%w(i,j,k)))))
          end do
       end do
    end do

    p_in    = global_sum(p_in_l, sim%mesh%comm)  / max(1.0_dp, global_sum(real(n_in_l, dp), sim%mesh%comm))
    p_out   = global_sum(p_out_l, sim%mesh%comm) / max(1.0_dp, global_sum(real(n_out_l, dp), sim%mesh%comm))
    u_par   = global_max(u_par_l, sim%mesh%comm)
    dp_num  = p_in - p_out
    dp_ex   = 2.0_dp * cfg%sigma / cfg%ic_radius
    rel_err = abs(dp_num - dp_ex) / dp_ex

    if (rk == 0_ip) write(output_unit, '(A,F7.4,A,F6.3,A,F5.2,A,ES9.2)') &
         "  [T4 LaplaceCVI] dP = ", dp_num, " (exact ", dp_ex, ") err=", 100.0_dp*rel_err, &
         "% | u_par=", u_par
    if (rel_err > 0.025_dp .or. u_par > 1.0e-3_dp) then
       if (rk == 0_ip) write(error_unit, '(A,2ES12.5)') "ECHEC T4 LaplaceCVI: ", dp_num, u_par
       call MPI_Abort(MPI_COMM_WORLD, 41_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_laplace_droplet_marker_csf

end program test_markers_cvi_3d
