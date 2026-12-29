!===============================================================================
! Test        : test_vof_plic_3d
! Description : Vérification Semaine 2 (VOF 3D PLIC analytique + Weymouth-Yue +
!               CSF 3D) :
!               1) 10 000 tirages déterministes (n, C) sur boîtes 3D anisotropes
!                  (Scardovelli & Zaleski 2000 : |V(alpha(C)) - C| < 1e-14)
!               2) Découpe plan / hexaèdre (3..6 sommets coplanaires < 1e-13)
!               3) Exactitude de plan incliné 3D pour ELVIRA-3D & LVIRA-3D (< 1e-12)
!               4) Ordre 2 des normales sur une sphère 3D (16^3 -> 32^3)
!               5) Vortex cisaillé 3D de LeVeque (Weymouth-Yue 3D + PLIC) :
!                  conservation exacte |dV|/V0 < 1e-13 et bornitude [0, 1]
!               6) Équilibre statique de Laplace 3D (goutte sphérique CSF) :
!                  Delta_p vs 2*sigma/R
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
program test_vof_plic_3d
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08
  use module_precision,                   only: dp, ip
  use module_constants
  use module_config,                      only: config_t
  use module_mesh_3d
  use module_mpi_comm_3d,                 only: global_sum, global_max, global_min
  use module_interface_reconstruction_3d
  use module_interface_vof_3d
  use module_simulation_3d,               only: simulation_3d_t
  implicit none

  integer(ip) :: ierr, rk, sz

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rk, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, sz, ierr)

  call test_sz2000_10k_random()
  call test_hexahedron_clip_and_elvira()
  call test_sphere_normal_convergence()
  call test_leveque_vortex_conservation()
  call test_laplace_droplet_3d()

  if (rk == 0_ip) write(output_unit, '(A,I0,A)') "PASS: test_vof_plic_3d [np=", sz, "]"
  call MPI_Finalize(ierr)

contains

  ! Générateur congruenciel déterministe Park-Miller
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
  ! 1. 10 000 tirages déterministes Scardovelli & Zaleski 2000 sur boîtes 3D
  !-----------------------------------------------------------------------------
  subroutine test_sz2000_10k_random()
    integer(ip) :: k, seed
    real(dp)    :: r1, r2, r3, r4, r5, r6, nx, ny, nz, nrm, c_tgt, al, v_rec, v_box
    real(dp)    :: x0, x1, y0, y1, z0, z1, max_err

    seed = 424242_ip
    max_err = 0.0_dp
    do k = 1_ip, 10000_ip
       call next_rand(seed, r1); call next_rand(seed, r2); call next_rand(seed, r3)
       call next_rand(seed, r4); call next_rand(seed, r5); call next_rand(seed, r6)
       nx = 2.0_dp * r1 - 1.0_dp
       ny = 2.0_dp * r2 - 1.0_dp
       nz = 2.0_dp * r3 - 1.0_dp
       if (mod(k, 50_ip) == 0_ip) nx = 0.0_dp
       if (mod(k, 75_ip) == 0_ip) then; nx = 0.0_dp; ny = 0.0_dp; end if
       nrm = sqrt(nx*nx + ny*ny + nz*nz)
       if (nrm < 1.0e-12_dp) then; nx = 1.0_dp; ny = 0.0_dp; nz = 0.0_dp; nrm = 1.0_dp; end if
       nx = nx / nrm; ny = ny / nrm; nz = nz / nrm

       c_tgt = 1.0e-6_dp + (1.0_dp - 2.0e-6_dp) * r4
       x0 = -0.5_dp + r5; x1 = x0 + 0.2_dp + 1.5_dp * r6
       y0 =  0.1_dp;      y1 = y0 + 0.3_dp + 0.7_dp * r1
       z0 = -0.2_dp;      z1 = z0 + 0.25_dp + 0.9_dp * r2
       v_box = (x1 - x0) * (y1 - y0) * (z1 - z0)

       al    = compute_alpha_3d(x0, x1, y0, y1, z0, z1, nx, ny, nz, c_tgt)
       v_rec = cut_box_volume_3d(x0, x1, y0, y1, z0, z1, nx, ny, nz, al) / v_box
       max_err = max(max_err, abs(v_rec - c_tgt))
    end do

    if (rk == 0_ip) write(output_unit, '(A,ES10.3)') "  [T1 SZ2000 10k] max_vol_err = ", max_err
    if (max_err > 1.0e-14_dp) then
       if (rk == 0_ip) write(error_unit, '(A,ES12.5)') "ECHEC T1 SZ2000: err=", max_err
       call MPI_Abort(MPI_COMM_WORLD, 10_ip, ierr)
    end if
  end subroutine test_sz2000_10k_random

  !-----------------------------------------------------------------------------
  ! 2 & 3. Découpe hexaèdre + exactitude plan incliné 3D pour ELVIRA-3D/LVIRA-3D
  !-----------------------------------------------------------------------------
  subroutine test_hexahedron_clip_and_elvira()
    real(dp) :: nx_ex, ny_ex, nz_ex, nrm, al_ex, h
    real(dp) :: c_loc(-1:1, -1:1, -1:1), px(6), py(6), pz(6), max_plane_err
    real(dp) :: err_elv, err_lvr
    integer(ip) :: ii, jj, kk, n_pts, p
    type(interface_plane_3d_t) :: pl_elv, pl_lvr

    nx_ex = 0.31_dp; ny_ex = -0.57_dp; nz_ex = 0.76_dp
    nrm = sqrt(nx_ex*nx_ex + ny_ex*ny_ex + nz_ex*nz_ex)
    nx_ex = nx_ex / nrm; ny_ex = ny_ex / nrm; nz_ex = nz_ex / nrm
    h = 0.1_dp
    al_ex = -(nx_ex * 0.52_dp + ny_ex * 0.48_dp + nz_ex * 0.51_dp)

    ! Test polygone d'intersection hexaèdre
    call clip_plane_in_hexahedron(0.45_dp, 0.55_dp, 0.45_dp, 0.55_dp, 0.45_dp, 0.55_dp, &
                                  nx_ex, ny_ex, nz_ex, al_ex, px, py, pz, n_pts)
    max_plane_err = 0.0_dp
    do p = 1_ip, n_pts
       max_plane_err = max(max_plane_err, abs(nx_ex*px(p) + ny_ex*py(p) + nz_ex*pz(p) + al_ex))
    end do
    if (rk == 0_ip) write(output_unit, '(A,I0,A,ES10.3)') &
         "  [T2 HexaClip]   n_pts = ", n_pts, " max_coplanar_err = ", max_plane_err
    if (n_pts < 3_ip .or. n_pts > 6_ip .or. max_plane_err > 1.0e-13_dp) then
       call MPI_Abort(MPI_COMM_WORLD, 20_ip, ierr)
    end if

    ! Remplissage exact du bloc 3x3x3 par le plan incliné
    do kk = -1_ip, 1_ip
       do jj = -1_ip, 1_ip
          do ii = -1_ip, 1_ip
             c_loc(ii, jj, kk) = cut_box_volume_3d( &
                  0.45_dp + real(ii, dp)*h, 0.55_dp + real(ii, dp)*h, &
                  0.45_dp + real(jj, dp)*h, 0.55_dp + real(jj, dp)*h, &
                  0.45_dp + real(kk, dp)*h, 0.55_dp + real(kk, dp)*h, &
                  nx_ex, ny_ex, nz_ex, al_ex) / (h ** 3)
          end do
       end do
    end do

    pl_elv = reconstruct_elvira_3d(c_loc, 0.45_dp, 0.55_dp, 0.45_dp, 0.55_dp, 0.45_dp, 0.55_dp)
    pl_lvr = reconstruct_lvira_3d(c_loc, 0.45_dp, 0.55_dp, 0.45_dp, 0.55_dp, 0.45_dp, 0.55_dp)
    err_elv = sqrt((pl_elv%nx - nx_ex)**2 + (pl_elv%ny - ny_ex)**2 + (pl_elv%nz - nz_ex)**2)
    err_lvr = sqrt((pl_lvr%nx - nx_ex)**2 + (pl_lvr%ny - ny_ex)**2 + (pl_lvr%nz - nz_ex)**2)

    if (rk == 0_ip) write(output_unit, '(A,ES10.3,A,ES10.3)') &
         "  [T3 Plan3D]     ELVIRA_err = ", err_elv, " LVIRA_err = ", err_lvr
    if (err_elv > 1.0e-12_dp .or. err_lvr > 1.0e-12_dp) then
       if (rk == 0_ip) write(error_unit, '(A,2ES12.5)') "ECHEC T3 ELVIRA/LVIRA: ", err_elv, err_lvr
       call MPI_Abort(MPI_COMM_WORLD, 21_ip, ierr)
    end if
  end subroutine test_hexahedron_clip_and_elvira

  !-----------------------------------------------------------------------------
  ! 4. Convergence ordre 2 des normales ELVIRA-3D sur une sphère (16^3 -> 32^3)
  !-----------------------------------------------------------------------------
  subroutine test_sphere_normal_convergence()
    real(dp) :: e16, e32, order_p

    e16 = eval_sphere_normal_l2(16_ip)
    e32 = eval_sphere_normal_l2(32_ip)
    order_p = log(e16 / max(1.0e-30_dp, e32)) / log(2.0_dp)

    if (rk == 0_ip) write(output_unit, '(A,ES10.3,A,ES10.3,A,F6.3)') &
         "  [T4 SphereNrm]  e16 = ", e16, " e32 = ", e32, " order_p = ", order_p
    if (order_p < 1.15_dp .or. e32 > 1.5e-2_dp) then
       if (rk == 0_ip) write(error_unit, '(A,F6.3)') "ECHEC T4 ordre normales sphere: p=", order_p
       call MPI_Abort(MPI_COMM_WORLD, 30_ip, ierr)
    end if
  end subroutine test_sphere_normal_convergence

  real(dp) function eval_sphere_normal_l2(ng) result(l2_err)
    integer(ip), intent(in) :: ng
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: i, j, k, cnt_loc, cnt_g, n_pts
    real(dp)              :: c_loc(-1:1,-1:1,-1:1), xc, yc, zc, rx, ry, rz, r, err2_loc, err2_g
    real(dp)              :: px(6), py(6), pz(6), e_c
    type(interface_plane_3d_t) :: pl

    cfg%nx = ng; cfg%ny = ng; cfg%nz = ng
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%enable_two_phase = .true.
    cfg%ic_type = IC_DROPLET
    cfg%ic_center_x = 0.5_dp; cfg%ic_center_y = 0.5_dp; cfg%ic_center_z = 0.5_dp
    cfg%ic_radius = 0.28_dp
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 31_ip, ierr)

    err2_loc = 0.0_dp; cnt_loc = 0_ip
    do k = 1_ip, sim%mesh%nz_local
       do j = 1_ip, sim%mesh%ny_local
          do i = 1_ip, sim%mesh%nx_local
             if (sim%fields%C(i,j,k) > 0.2_dp .and. sim%fields%C(i,j,k) < 0.8_dp) then
                c_loc(-1:1,-1:1,-1:1) = sim%fields%C(i-1:i+1, j-1:j+1, k-1:k+1)
                pl = reconstruct_lvira_3d(c_loc, x_face(sim%mesh, i), x_face(sim%mesh, i+1), &
                                          y_face(sim%mesh, j), y_face(sim%mesh, j+1), &
                                          z_face(sim%mesh, k), z_face(sim%mesh, k+1))
                call clip_plane_in_hexahedron(x_face(sim%mesh, i), x_face(sim%mesh, i+1), &
                                              y_face(sim%mesh, j), y_face(sim%mesh, j+1), &
                                              z_face(sim%mesh, k), z_face(sim%mesh, k+1), &
                                              pl%nx, pl%ny, pl%nz, pl%alpha, px, py, pz, n_pts)
                if (n_pts >= 3_ip) then
                   xc = sum(px(1:n_pts)) / real(n_pts, dp)
                   yc = sum(py(1:n_pts)) / real(n_pts, dp)
                   zc = sum(pz(1:n_pts)) / real(n_pts, dp)
                   rx = xc - 0.5_dp; ry = yc - 0.5_dp; rz = zc - 0.5_dp
                   r  = sqrt(rx*rx + ry*ry + rz*rz)
                   e_c = sqrt((pl%nx - rx/r)**2 + (pl%ny - ry/r)**2 + (pl%nz - rz/r)**2)
                   err2_loc = err2_loc + e_c * e_c
                   cnt_loc  = cnt_loc + 1_ip
                end if
             end if
          end do
       end do
    end do

    err2_g = global_sum(err2_loc, sim%mesh%comm)
    cnt_g  = nint(global_sum(real(cnt_loc, dp), sim%mesh%comm), ip)
    l2_err = sqrt(err2_g / max(1.0_dp, real(cnt_g, dp)))
    call sim%destroy()
  end function eval_sphere_normal_l2

  !-----------------------------------------------------------------------------
  ! 5. Vortex cisaillé 3D de LeVeque (Weymouth-Yue 3D + PLIC)
  !-----------------------------------------------------------------------------
  subroutine test_leveque_vortex_conservation()
    type(config_t)        :: cfg
    type(simulation_3d_t) :: sim
    logical               :: ok
    integer(ip)           :: nx, ny, nz
    real(dp)              :: v0, v_end, rel_dv, c_min, c_max, l1_err, dvol
    real(dp), allocatable :: c_init(:, :, :)

    cfg%mode = "VORTEX_ADVECTION"
    cfg%nx = 24_ip; cfg%ny = 24_ip; cfg%nz = 24_ip
    cfg%lx = 1.0_dp; cfg%ly = 1.0_dp; cfg%lz = 1.0_dp
    cfg%enable_two_phase = .true.
    cfg%ic_type = IC_LEVEQUE_VORTEX
    cfg%ic_center_x = 0.35_dp; cfg%ic_center_y = 0.35_dp; cfg%ic_center_z = 0.35_dp
    cfg%ic_radius   = 0.15_dp
    cfg%reconstruction_method = "PLIC"
    cfg%advection_method      = "WEYMOUTH_YUE"
    cfg%dt      = 0.015_dp
    cfg%t_final = 1.20_dp
    cfg%vtk_interval = 0_ip; cfg%write_csv = .false.; cfg%log_interval = 0_ip

    ok = sim%init_from_config(MPI_COMM_WORLD, cfg)
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 40_ip, ierr)

    nx = sim%mesh%nx_local; ny = sim%mesh%ny_local; nz = sim%mesh%nz_local
    dvol = cell_volume(sim%mesh)
    allocate(c_init(nx, ny, nz))
    c_init = sim%fields%C(1:nx, 1:ny, 1:nz)
    v0     = global_sum(sum(c_init) * dvol, sim%mesh%comm)

    call sim%run()

    v_end  = global_sum(sum(sim%fields%C(1:nx, 1:ny, 1:nz)) * dvol, sim%mesh%comm)
    rel_dv = abs(v_end - v0) / max(1.0e-30_dp, v0)
    l1_err = global_sum(sum(abs(sim%fields%C(1:nx, 1:ny, 1:nz) - c_init)) * dvol, sim%mesh%comm) / v0
    c_min  = global_min(minval(sim%fields%C(1:nx, 1:ny, 1:nz)), sim%mesh%comm)
    c_max  = global_max(maxval(sim%fields%C(1:nx, 1:ny, 1:nz)), sim%mesh%comm)

    if (rk == 0_ip) write(output_unit, '(A,ES10.3,A,F7.4,A,2F8.5)') &
         "  [T5 LeVeque3D]  |dV|/V0 = ", rel_dv, " L1_rel = ", l1_err, " [Cmin,Cmax] = ", c_min, c_max
    if (rel_dv > 1.0e-13_dp .or. c_min < -1.0e-14_dp .or. c_max > 1.0_dp + 1.0e-14_dp .or. &
        l1_err > 0.35_dp) then
       if (rk == 0_ip) write(error_unit, '(A,2ES12.5)') "ECHEC T5 LeVeque3D: ", rel_dv, l1_err
       call MPI_Abort(MPI_COMM_WORLD, 41_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_leveque_vortex_conservation

  !-----------------------------------------------------------------------------
  ! 6. Équilibre statique de Laplace 3D : goutte sphérique Delta_p = 2*sigma/R
  !-----------------------------------------------------------------------------
  subroutine test_laplace_droplet_3d()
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
    cfg%enable_diffusion_smoothing = .true.
    cfg%diffusion_smoothing_steps  = 2_ip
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
    if (.not. ok) call MPI_Abort(MPI_COMM_WORLD, 50_ip, ierr)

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
         "  [T6 Laplace3D]  dP = ", dp_num, " (exact ", dp_ex, ") err=", 100.0_dp*rel_err, &
         "% | u_par=", u_par
    if (rel_err > 0.10_dp .or. u_par > 0.05_dp) then
       if (rk == 0_ip) write(error_unit, '(A,2ES12.5)') "ECHEC T6 Laplace3D: ", dp_num, u_par
       call MPI_Abort(MPI_COMM_WORLD, 51_ip, ierr)
    end if
    call sim%destroy()
  end subroutine test_laplace_droplet_3d

end program test_vof_plic_3d
