!===============================================================================
! Module      : module_mpi_comm_3d
! Description : Primitives de communication MPI-3 (mpi_f08) pour COVOF-3D :
!               - Échanges de halos non bloquants en 3 passes (X -> Y -> Z)
!                 propageant exactement les 6 faces, 12 arêtes et 8 coins
!                 avec politique Zero-Allocation via halo_buffers_3d_t
!               - Accumulation conservative de halos en 3 passes inverses
!                 (Z -> Y -> X) pour projection particule-vers-grille P2G 3D
!               - Échange du 2nd anneau (6 faces) pour schéma TVD Superbee 3D
!               - Conditions aux limites sur les 6 faces (vitesse, énergie, VOF)
!               - Réductions globales distribuées (sum, max, min, dot, norm2)
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_mpi_comm_3d
  use mpi_f08
  use module_precision, only: dp, ip
  use module_constants
  use module_mesh_3d,   only: mesh_3d_t, x_center, y_center, z_center, x_face, y_face, z_face
  use module_fields_3d, only: flow_fields_3d_t, halo_buffers_3d_t
  use module_config,    only: config_t, bc_t
  implicit none
  private

  public :: exchange_halos_scalar_3d
  public :: exchange_halos_6faces_3d
  public :: sync_cell_scalar_3d
  public :: sync_u_3d, sync_v_3d, sync_w_3d
  public :: exchange_halos_velocity_3d
  public :: accumulate_cell_halo_3d
  public :: exchange_tvd_second_ring_3d
  public :: apply_velocity_bc_3d
  public :: apply_thermal_bc_3d
  public :: apply_vof_bc_3d
  public :: global_sum, global_max, global_min
  public :: global_dot_product, global_norm2, global_all_logical

contains

  !=============================================================================
  ! Routine : exchange_halos_scalar_3d
  ! Rôle    : Synchronise les 1-couches fantômes d'un champ 3D en 3 passes
  !           orthogonales (X -> Y -> Z), propageant faces, arêtes et coins.
  !           Politique Zero-Allocation lorsque bufs (fields%halos) est fourni.
  !=============================================================================
  subroutine exchange_halos_scalar_3d(field, mesh, bufs)
    type(mesh_3d_t),         intent(in)              :: mesh
    real(dp),                intent(inout)           :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    type(halo_buffers_3d_t), intent(inout), optional :: bufs

    type(halo_buffers_3d_t) :: local_bufs
    integer(ip) :: nx, ny, nz

    nx = mesh%nx_local
    ny = mesh%ny_local
    nz = mesh%nz_local

    if (present(bufs)) then
       call exchange_halos_3d_core(field, mesh, bufs%send_w, bufs%recv_w, bufs%send_e, bufs%recv_e, &
                                                bufs%send_s, bufs%recv_s, bufs%send_n, bufs%recv_n, &
                                                bufs%send_b, bufs%recv_b, bufs%send_f, bufs%recv_f)
    else
       allocate(local_bufs%send_w(0:ny+1, 0:nz+1), local_bufs%recv_w(0:ny+1, 0:nz+1))
       allocate(local_bufs%send_e(0:ny+1, 0:nz+1), local_bufs%recv_e(0:ny+1, 0:nz+1))
       allocate(local_bufs%send_s(0:nx+1, 0:nz+1), local_bufs%recv_s(0:nx+1, 0:nz+1))
       allocate(local_bufs%send_n(0:nx+1, 0:nz+1), local_bufs%recv_n(0:nx+1, 0:nz+1))
       allocate(local_bufs%send_b(0:nx+1, 0:ny+1), local_bufs%recv_b(0:nx+1, 0:ny+1))
       allocate(local_bufs%send_f(0:nx+1, 0:ny+1), local_bufs%recv_f(0:nx+1, 0:ny+1))
       call exchange_halos_3d_core(field, mesh, local_bufs%send_w, local_bufs%recv_w, &
                                                local_bufs%send_e, local_bufs%recv_e, &
                                                local_bufs%send_s, local_bufs%recv_s, &
                                                local_bufs%send_n, local_bufs%recv_n, &
                                                local_bufs%send_b, local_bufs%recv_b, &
                                                local_bufs%send_f, local_bufs%recv_f)
    end if
  end subroutine exchange_halos_scalar_3d

  subroutine exchange_halos_3d_core(field, mesh, sw, rw, se, re, ss, rs, sn, rn, sb, rb, sf, rf)
    type(mesh_3d_t), intent(in) :: mesh
    real(dp), intent(inout) :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp), intent(inout), contiguous :: sw(0:, 0:), rw(0:, 0:), se(0:, 0:), re(0:, 0:)
    real(dp), intent(inout), contiguous :: ss(0:, 0:), rs(0:, 0:), sn(0:, 0:), rn(0:, 0:)
    real(dp), intent(inout), contiguous :: sb(0:, 0:), rb(0:, 0:), sf(0:, 0:), rf(0:, 0:)

    integer(ip)       :: nx, ny, nz, cnt_x, cnt_y, cnt_z, n_reqs, ierr
    type(MPI_Request) :: reqs(4)

    nx = mesh%nx_local
    ny = mesh%ny_local
    nz = mesh%nz_local

    !---------------------------------------------------------------------------
    ! Passe 1 : Direction X (Ouest <-> Est) sur (1:ny, 1:nz)
    !---------------------------------------------------------------------------
    if (mesh%px == 1_ip) then
       if (mesh%periodic_x) then
          field(0,    1:ny, 1:nz) = field(nx, 1:ny, 1:nz)
          field(nx+1, 1:ny, 1:nz) = field(1,  1:ny, 1:nz)
       end if
    else
       cnt_x  = (ny + 2_ip) * (nz + 2_ip)
       n_reqs = 0_ip
       if (mesh%neighbor_west /= MPI_PROC_NULL) then
          sw(0:ny+1, 0:nz+1) = field(1, 0:ny+1, 0:nz+1)
          call MPI_Irecv(rw, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 10_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(sw, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 11_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_east /= MPI_PROC_NULL) then
          se(0:ny+1, 0:nz+1) = field(nx, 0:ny+1, 0:nz+1)
          call MPI_Irecv(re, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 11_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(se, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 10_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (n_reqs > 0_ip) call MPI_Waitall(n_reqs, reqs(1:n_reqs), MPI_STATUSES_IGNORE, ierr)
       if (mesh%neighbor_west /= MPI_PROC_NULL) field(0,    1:ny, 1:nz) = rw(1:ny, 1:nz)
       if (mesh%neighbor_east /= MPI_PROC_NULL) field(nx+1, 1:ny, 1:nz) = re(1:ny, 1:nz)
    end if

    !---------------------------------------------------------------------------
    ! Passe 2 : Direction Y (Sud <-> Nord) sur (0:nx+1, 1:nz) -> arêtes XY
    !---------------------------------------------------------------------------
    if (mesh%py == 1_ip) then
       if (mesh%periodic_y) then
          field(0:nx+1, 0,    1:nz) = field(0:nx+1, ny, 1:nz)
          field(0:nx+1, ny+1, 1:nz) = field(0:nx+1, 1,  1:nz)
       end if
    else
       cnt_y  = (nx + 2_ip) * (nz + 2_ip)
       n_reqs = 0_ip
       if (mesh%neighbor_south /= MPI_PROC_NULL) then
          ss(0:nx+1, 0:nz+1) = field(0:nx+1, 1, 0:nz+1)
          call MPI_Irecv(rs, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 20_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(ss, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 21_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_north /= MPI_PROC_NULL) then
          sn(0:nx+1, 0:nz+1) = field(0:nx+1, ny, 0:nz+1)
          call MPI_Irecv(rn, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 21_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(sn, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 20_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (n_reqs > 0_ip) call MPI_Waitall(n_reqs, reqs(1:n_reqs), MPI_STATUSES_IGNORE, ierr)
       if (mesh%neighbor_south /= MPI_PROC_NULL) field(0:nx+1, 0,    1:nz) = rs(0:nx+1, 1:nz)
       if (mesh%neighbor_north /= MPI_PROC_NULL) field(0:nx+1, ny+1, 1:nz) = rn(0:nx+1, 1:nz)
    end if

    !---------------------------------------------------------------------------
    ! Passe 3 : Direction Z (Arrière <-> Avant) sur (0:nx+1, 0:ny+1) -> arêtes & 8 coins
    !---------------------------------------------------------------------------
    if (mesh%pz == 1_ip) then
       if (mesh%periodic_z) then
          field(0:nx+1, 0:ny+1, 0)    = field(0:nx+1, 0:ny+1, nz)
          field(0:nx+1, 0:ny+1, nz+1) = field(0:nx+1, 0:ny+1, 1)
       end if
    else
       cnt_z  = (nx + 2_ip) * (ny + 2_ip)
       n_reqs = 0_ip
       if (mesh%neighbor_back /= MPI_PROC_NULL) then
          sb(0:nx+1, 0:ny+1) = field(0:nx+1, 0:ny+1, 1)
          call MPI_Irecv(rb, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_back, 30_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(sb, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_back, 31_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_front /= MPI_PROC_NULL) then
          sf(0:nx+1, 0:ny+1) = field(0:nx+1, 0:ny+1, nz)
          call MPI_Irecv(rf, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_front, 31_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(sf, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_front, 30_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (n_reqs > 0_ip) call MPI_Waitall(n_reqs, reqs(1:n_reqs), MPI_STATUSES_IGNORE, ierr)
       if (mesh%neighbor_back  /= MPI_PROC_NULL) field(0:nx+1, 0:ny+1, 0)    = rb(0:nx+1, 0:ny+1)
       if (mesh%neighbor_front /= MPI_PROC_NULL) field(0:nx+1, 0:ny+1, nz+1) = rf(0:nx+1, 0:ny+1)
    end if
  end subroutine exchange_halos_3d_core

  !=============================================================================
  ! Routine : exchange_halos_6faces_3d
  ! Rôle    : Synchronise simultanément les 6 faces cardinales d'un champ 3D en
  !           un seul MPI_Waitall (latence divisée par 3) pour stencils 7-pts
  !           (GMG, RB-GS, Laplacien, Schur) sans dépendance d'arêtes ni coins.
  !=============================================================================
  subroutine exchange_halos_6faces_3d(field, mesh, bufs)
    type(mesh_3d_t),         intent(in)    :: mesh
    real(dp),                intent(inout) :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    type(halo_buffers_3d_t), intent(inout) :: bufs

    integer(ip)       :: nx, ny, nz, cnt_x, cnt_y, cnt_z, n_reqs, ierr
    type(MPI_Request) :: reqs(12)

    nx = mesh%nx_local
    ny = mesh%ny_local
    nz = mesh%nz_local
    n_reqs = 0_ip

    if (mesh%px == 1_ip) then
       if (mesh%periodic_x) then
          field(0,    1:ny, 1:nz) = field(nx, 1:ny, 1:nz)
          field(nx+1, 1:ny, 1:nz) = field(1,  1:ny, 1:nz)
       end if
    else
       cnt_x = (ny + 2_ip) * (nz + 2_ip)
       if (mesh%neighbor_west /= MPI_PROC_NULL) then
          bufs%send_w(1:ny, 1:nz) = field(1, 1:ny, 1:nz)
          call MPI_Irecv(bufs%recv_w, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_west, &
                         110_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(bufs%send_w, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_west, &
                         111_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_east /= MPI_PROC_NULL) then
          bufs%send_e(1:ny, 1:nz) = field(nx, 1:ny, 1:nz)
          call MPI_Irecv(bufs%recv_e, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_east, &
                         111_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(bufs%send_e, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_east, &
                         110_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
    end if

    if (mesh%py == 1_ip) then
       if (mesh%periodic_y) then
          field(1:nx, 0,    1:nz) = field(1:nx, ny, 1:nz)
          field(1:nx, ny+1, 1:nz) = field(1:nx, 1,  1:nz)
       end if
    else
       cnt_y = (nx + 2_ip) * (nz + 2_ip)
       if (mesh%neighbor_south /= MPI_PROC_NULL) then
          bufs%send_s(1:nx, 1:nz) = field(1:nx, 1, 1:nz)
          call MPI_Irecv(bufs%recv_s, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_south, &
                         120_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(bufs%send_s, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_south, &
                         121_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_north /= MPI_PROC_NULL) then
          bufs%send_n(1:nx, 1:nz) = field(1:nx, ny, 1:nz)
          call MPI_Irecv(bufs%recv_n, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_north, &
                         121_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(bufs%send_n, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_north, &
                         120_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
    end if

    if (mesh%pz == 1_ip) then
       if (mesh%periodic_z) then
          field(1:nx, 1:ny, 0)    = field(1:nx, 1:ny, nz)
          field(1:nx, 1:ny, nz+1) = field(1:nx, 1:ny, 1)
       end if
    else
       cnt_z = (nx + 2_ip) * (ny + 2_ip)
       if (mesh%neighbor_back /= MPI_PROC_NULL) then
          bufs%send_b(1:nx, 1:ny) = field(1:nx, 1:ny, 1)
          call MPI_Irecv(bufs%recv_b, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_back, &
                         130_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(bufs%send_b, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_back, &
                         131_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_front /= MPI_PROC_NULL) then
          bufs%send_f(1:nx, 1:ny) = field(1:nx, 1:ny, nz)
          call MPI_Irecv(bufs%recv_f, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_front, &
                         131_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(bufs%send_f, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_front, &
                         130_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
    end if

    if (n_reqs > 0_ip) call MPI_Waitall(n_reqs, reqs(1:n_reqs), MPI_STATUSES_IGNORE, ierr)

    if (mesh%px > 1_ip) then
       if (mesh%neighbor_west /= MPI_PROC_NULL) field(0,    1:ny, 1:nz) = bufs%recv_w(1:ny, 1:nz)
       if (mesh%neighbor_east /= MPI_PROC_NULL) field(nx+1, 1:ny, 1:nz) = bufs%recv_e(1:ny, 1:nz)
    end if
    if (mesh%py > 1_ip) then
       if (mesh%neighbor_south /= MPI_PROC_NULL) field(1:nx, 0,    1:nz) = bufs%recv_s(1:nx, 1:nz)
       if (mesh%neighbor_north /= MPI_PROC_NULL) field(1:nx, ny+1, 1:nz) = bufs%recv_n(1:nx, 1:nz)
    end if
    if (mesh%pz > 1_ip) then
       if (mesh%neighbor_back  /= MPI_PROC_NULL) field(1:nx, 1:ny, 0)    = bufs%recv_b(1:nx, 1:ny)
       if (mesh%neighbor_front /= MPI_PROC_NULL) field(1:nx, 1:ny, nz+1) = bufs%recv_f(1:nx, 1:ny)
    end if
  end subroutine exchange_halos_6faces_3d

  !-----------------------------------------------------------------------------
  ! Alias sémantiques alignés sur COVOF-2D
  !-----------------------------------------------------------------------------
  subroutine sync_cell_scalar_3d(mesh, field, bufs)
    type(mesh_3d_t),         intent(in)              :: mesh
    real(dp),                intent(inout)           :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    type(halo_buffers_3d_t), intent(inout), optional :: bufs
    call exchange_halos_scalar_3d(field, mesh, bufs)
  end subroutine sync_cell_scalar_3d

  subroutine sync_u_3d(mesh, u, bufs)
    type(mesh_3d_t),         intent(in)              :: mesh
    real(dp),                intent(inout)           :: u(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    type(halo_buffers_3d_t), intent(inout), optional :: bufs
    call exchange_halos_scalar_3d(u, mesh, bufs)
  end subroutine sync_u_3d

  subroutine sync_v_3d(mesh, v, bufs)
    type(mesh_3d_t),         intent(in)              :: mesh
    real(dp),                intent(inout)           :: v(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    type(halo_buffers_3d_t), intent(inout), optional :: bufs
    call exchange_halos_scalar_3d(v, mesh, bufs)
  end subroutine sync_v_3d

  subroutine sync_w_3d(mesh, w, bufs)
    type(mesh_3d_t),         intent(in)              :: mesh
    real(dp),                intent(inout)           :: w(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    type(halo_buffers_3d_t), intent(inout), optional :: bufs
    call exchange_halos_scalar_3d(w, mesh, bufs)
  end subroutine sync_w_3d

  subroutine exchange_halos_velocity_3d(fields, mesh)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    call exchange_halos_scalar_3d(fields%u, mesh, fields%halos)
    call exchange_halos_scalar_3d(fields%v, mesh, fields%halos)
    call exchange_halos_scalar_3d(fields%w, mesh, fields%halos)
  end subroutine exchange_halos_velocity_3d

  !=============================================================================
  ! Routine : accumulate_cell_halo_3d
  ! Rôle    : Accumulation conservative inverse (Z -> Y -> X) des valeurs
  !           déposées dans les couches fantômes (faces, arêtes, coins) vers
  !           les cellules intérieures propriétaires (projection P2G VSM 3D).
  !           Conserve la somme globale à la précision machine (1e-15).
  !=============================================================================
  subroutine accumulate_cell_halo_3d(mesh, field, bufs)
    type(mesh_3d_t),         intent(in)              :: mesh
    real(dp),                intent(inout)           :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    type(halo_buffers_3d_t), intent(inout), optional :: bufs

    type(halo_buffers_3d_t) :: local_bufs
    integer(ip) :: nx, ny, nz

    nx = mesh%nx_local
    ny = mesh%ny_local
    nz = mesh%nz_local

    if (present(bufs)) then
       call accumulate_halo_3d_core(field, mesh, bufs%send_w, bufs%recv_w, bufs%send_e, bufs%recv_e, &
                                                 bufs%send_s, bufs%recv_s, bufs%send_n, bufs%recv_n, &
                                                 bufs%send_b, bufs%recv_b, bufs%send_f, bufs%recv_f)
    else
       allocate(local_bufs%send_w(0:ny+1, 0:nz+1), local_bufs%recv_w(0:ny+1, 0:nz+1))
       allocate(local_bufs%send_e(0:ny+1, 0:nz+1), local_bufs%recv_e(0:ny+1, 0:nz+1))
       allocate(local_bufs%send_s(0:nx+1, 0:nz+1), local_bufs%recv_s(0:nx+1, 0:nz+1))
       allocate(local_bufs%send_n(0:nx+1, 0:nz+1), local_bufs%recv_n(0:nx+1, 0:nz+1))
       allocate(local_bufs%send_b(0:nx+1, 0:ny+1), local_bufs%recv_b(0:nx+1, 0:ny+1))
       allocate(local_bufs%send_f(0:nx+1, 0:ny+1), local_bufs%recv_f(0:nx+1, 0:ny+1))
       call accumulate_halo_3d_core(field, mesh, local_bufs%send_w, local_bufs%recv_w, &
                                                 local_bufs%send_e, local_bufs%recv_e, &
                                                 local_bufs%send_s, local_bufs%recv_s, &
                                                 local_bufs%send_n, local_bufs%recv_n, &
                                                 local_bufs%send_b, local_bufs%recv_b, &
                                                 local_bufs%send_f, local_bufs%recv_f)
    end if
  end subroutine accumulate_cell_halo_3d

  subroutine accumulate_halo_3d_core(field, mesh, sw, rw, se, re, ss, rs, sn, rn, sb, rb, sf, rf)
    type(mesh_3d_t), intent(in) :: mesh
    real(dp), intent(inout) :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp), intent(inout), contiguous :: sw(0:, 0:), rw(0:, 0:), se(0:, 0:), re(0:, 0:)
    real(dp), intent(inout), contiguous :: ss(0:, 0:), rs(0:, 0:), sn(0:, 0:), rn(0:, 0:)
    real(dp), intent(inout), contiguous :: sb(0:, 0:), rb(0:, 0:), sf(0:, 0:), rf(0:, 0:)

    integer(ip)       :: nx, ny, nz, cnt_x, cnt_y, cnt_z, n_reqs, ierr
    type(MPI_Request) :: reqs(4)

    nx = mesh%nx_local
    ny = mesh%ny_local
    nz = mesh%nz_local

    !---------------------------------------------------------------------------
    ! Passe 1 inverse : Direction Z (k=0 -> back%nz, k=nz+1 -> front%1)
    !---------------------------------------------------------------------------
    if (mesh%pz == 1_ip) then
       if (mesh%periodic_z) then
          field(0:nx+1, 0:ny+1, nz)   = field(0:nx+1, 0:ny+1, nz) + field(0:nx+1, 0:ny+1, 0)
          field(0:nx+1, 0:ny+1, 1)    = field(0:nx+1, 0:ny+1, 1)  + field(0:nx+1, 0:ny+1, nz+1)
          field(0:nx+1, 0:ny+1, 0)    = 0.0_dp
          field(0:nx+1, 0:ny+1, nz+1) = 0.0_dp
       end if
    else
       cnt_z  = (nx + 2_ip) * (ny + 2_ip)
       n_reqs = 0_ip
       if (mesh%neighbor_back /= MPI_PROC_NULL) then
          sb(0:nx+1, 0:ny+1) = field(0:nx+1, 0:ny+1, 0)
          call MPI_Irecv(rb, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_back, 130_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(sb, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_back, 131_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_front /= MPI_PROC_NULL) then
          sf(0:nx+1, 0:ny+1) = field(0:nx+1, 0:ny+1, nz+1)
          call MPI_Irecv(rf, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_front, 131_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(sf, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_front, 130_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (n_reqs > 0_ip) call MPI_Waitall(n_reqs, reqs(1:n_reqs), MPI_STATUSES_IGNORE, ierr)
       if (mesh%neighbor_back /= MPI_PROC_NULL) then
          field(0:nx+1, 0:ny+1, 1) = field(0:nx+1, 0:ny+1, 1) + rb(0:nx+1, 0:ny+1)
          field(0:nx+1, 0:ny+1, 0) = 0.0_dp
       end if
       if (mesh%neighbor_front /= MPI_PROC_NULL) then
          field(0:nx+1, 0:ny+1, nz)   = field(0:nx+1, 0:ny+1, nz) + rf(0:nx+1, 0:ny+1)
          field(0:nx+1, 0:ny+1, nz+1) = 0.0_dp
       end if
    end if

    !---------------------------------------------------------------------------
    ! Passe 2 inverse : Direction Y (j=0 -> south%ny, j=ny+1 -> north%1)
    !---------------------------------------------------------------------------
    if (mesh%py == 1_ip) then
       if (mesh%periodic_y) then
          field(0:nx+1, ny,   1:nz) = field(0:nx+1, ny, 1:nz) + field(0:nx+1, 0,    1:nz)
          field(0:nx+1, 1,    1:nz) = field(0:nx+1, 1,  1:nz) + field(0:nx+1, ny+1, 1:nz)
          field(0:nx+1, 0,    1:nz) = 0.0_dp
          field(0:nx+1, ny+1, 1:nz) = 0.0_dp
       end if
    else
       cnt_y  = (nx + 2_ip) * (nz + 2_ip)
       n_reqs = 0_ip
       if (mesh%neighbor_south /= MPI_PROC_NULL) then
          ss(0:nx+1, 0:nz+1) = field(0:nx+1, 0, 0:nz+1)
          call MPI_Irecv(rs, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 120_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(ss, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 121_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_north /= MPI_PROC_NULL) then
          sn(0:nx+1, 0:nz+1) = field(0:nx+1, ny+1, 0:nz+1)
          call MPI_Irecv(rn, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 121_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(sn, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 120_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (n_reqs > 0_ip) call MPI_Waitall(n_reqs, reqs(1:n_reqs), MPI_STATUSES_IGNORE, ierr)
       if (mesh%neighbor_south /= MPI_PROC_NULL) then
          field(0:nx+1, 1, 1:nz) = field(0:nx+1, 1, 1:nz) + rs(0:nx+1, 1:nz)
          field(0:nx+1, 0, 1:nz) = 0.0_dp
       end if
       if (mesh%neighbor_north /= MPI_PROC_NULL) then
          field(0:nx+1, ny,   1:nz) = field(0:nx+1, ny, 1:nz) + rn(0:nx+1, 1:nz)
          field(0:nx+1, ny+1, 1:nz) = 0.0_dp
       end if
    end if

    !---------------------------------------------------------------------------
    ! Passe 3 inverse : Direction X (i=0 -> west%nx, i=nx+1 -> east%1)
    !---------------------------------------------------------------------------
    if (mesh%px == 1_ip) then
       if (mesh%periodic_x) then
          field(nx,   1:ny, 1:nz) = field(nx, 1:ny, 1:nz) + field(0,    1:ny, 1:nz)
          field(1,    1:ny, 1:nz) = field(1,  1:ny, 1:nz) + field(nx+1, 1:ny, 1:nz)
          field(0,    1:ny, 1:nz) = 0.0_dp
          field(nx+1, 1:ny, 1:nz) = 0.0_dp
       end if
    else
       cnt_x  = (ny + 2_ip) * (nz + 2_ip)
       n_reqs = 0_ip
       if (mesh%neighbor_west /= MPI_PROC_NULL) then
          sw(0:ny+1, 0:nz+1) = field(0, 0:ny+1, 0:nz+1)
          call MPI_Irecv(rw, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 110_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(sw, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 111_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (mesh%neighbor_east /= MPI_PROC_NULL) then
          se(0:ny+1, 0:nz+1) = field(nx+1, 0:ny+1, 0:nz+1)
          call MPI_Irecv(re, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 111_ip, mesh%comm, reqs(n_reqs+1_ip), ierr)
          call MPI_Isend(se, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 110_ip, mesh%comm, reqs(n_reqs+2_ip), ierr)
          n_reqs = n_reqs + 2_ip
       end if
       if (n_reqs > 0_ip) call MPI_Waitall(n_reqs, reqs(1:n_reqs), MPI_STATUSES_IGNORE, ierr)
       if (mesh%neighbor_west /= MPI_PROC_NULL) then
          field(1, 1:ny, 1:nz) = field(1, 1:ny, 1:nz) + rw(1:ny, 1:nz)
          field(0, 1:ny, 1:nz) = 0.0_dp
       end if
       if (mesh%neighbor_east /= MPI_PROC_NULL) then
          field(nx,   1:ny, 1:nz) = field(nx, 1:ny, 1:nz) + re(1:ny, 1:nz)
          field(nx+1, 1:ny, 1:nz) = 0.0_dp
       end if
    end if
  end subroutine accumulate_halo_3d_core

  !=============================================================================
  ! Routine : exchange_tvd_second_ring_3d
  ! Rôle    : Échange le second anneau (i=-1, nx+2; j=-1, ny+2; k=-1, nz+2)
  !           d'un champ 3D pour limiteurs TVD Superbee sur les 6 faces.
  !=============================================================================
  subroutine exchange_tvd_second_ring_3d(mesh, f, f_xm1, f_xp2, f_ym1, f_yp2, f_zm1, f_zp2, &
                                         has_w, has_e, has_s, has_n, has_b, has_f)
    type(mesh_3d_t), intent(in)  :: mesh
    real(dp),        intent(in)  :: f(0:mesh%nx_local+1, 0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(out) :: f_xm1(0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(out) :: f_xp2(0:mesh%ny_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(out) :: f_ym1(0:mesh%nx_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(out) :: f_yp2(0:mesh%nx_local+1, 0:mesh%nz_local+1)
    real(dp),        intent(out) :: f_zm1(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(out) :: f_zp2(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    logical,         intent(out) :: has_w, has_e, has_s, has_n, has_b, has_f

    integer(ip) :: nx, ny, nz, cnt_x, cnt_y, cnt_z, i_e, i_w, j_n, j_s, k_f, k_b, ierr
    real(dp), allocatable :: sx_r(:, :), sx_l(:, :), sy_t(:, :), sy_b(:, :), sz_f(:, :), sz_b(:, :)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    has_w = (.not. mesh%is_boundary_left)
    has_e = (.not. mesh%is_boundary_right)
    has_s = (.not. mesh%is_boundary_bottom)
    has_n = (.not. mesh%is_boundary_top)
    has_b = (.not. mesh%is_boundary_back)
    has_f = (.not. mesh%is_boundary_front)

    f_xm1 = 0.0_dp; f_xp2 = 0.0_dp
    f_ym1 = 0.0_dp; f_yp2 = 0.0_dp
    f_zm1 = 0.0_dp; f_zp2 = 0.0_dp

    ! Direction X
    if (mesh%px == 1_ip) then
       if (has_w .and. nx >= 2_ip) then
          f_xm1(:, :) = f(nx - 1_ip, :, :)
          f_xp2(:, :) = f(2_ip,      :, :)
       else
          has_w = .false.; has_e = .false.
       end if
    else
       i_e = min(nx, 2_ip); i_w = max(1_ip, nx - 1_ip)
       cnt_x = (ny + 2_ip) * (nz + 2_ip)
       allocate(sx_r(0:ny+1, 0:nz+1), sx_l(0:ny+1, 0:nz+1))
       sx_r(:, :) = f(i_w, :, :); sx_l(:, :) = f(i_e, :, :)
       call MPI_Sendrecv(sx_r, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 211_ip, &
                         f_xm1, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 211_ip, mesh%comm, MPI_STATUS_IGNORE, ierr)
       call MPI_Sendrecv(sx_l, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 212_ip, &
                         f_xp2, cnt_x, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 212_ip, mesh%comm, MPI_STATUS_IGNORE, ierr)
    end if

    ! Direction Y
    if (mesh%py == 1_ip) then
       if (has_s .and. ny >= 2_ip) then
          f_ym1(:, :) = f(:, ny - 1_ip, :)
          f_yp2(:, :) = f(:, 2_ip,      :)
       else
          has_s = .false.; has_n = .false.
       end if
    else
       j_n = min(ny, 2_ip); j_s = max(1_ip, ny - 1_ip)
       cnt_y = (nx + 2_ip) * (nz + 2_ip)
       allocate(sy_t(0:nx+1, 0:nz+1), sy_b(0:nx+1, 0:nz+1))
       sy_t(:, :) = f(:, j_s, :); sy_b(:, :) = f(:, j_n, :)
       call MPI_Sendrecv(sy_t, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 221_ip, &
                         f_ym1, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 221_ip, mesh%comm, MPI_STATUS_IGNORE, ierr)
       call MPI_Sendrecv(sy_b, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 222_ip, &
                         f_yp2, cnt_y, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 222_ip, mesh%comm, MPI_STATUS_IGNORE, ierr)
    end if

    ! Direction Z
    if (mesh%pz == 1_ip) then
       if (has_b .and. nz >= 2_ip) then
          f_zm1(:, :) = f(:, :, nz - 1_ip)
          f_zp2(:, :) = f(:, :, 2_ip)
       else
          has_b = .false.; has_f = .false.
       end if
    else
       k_f = min(nz, 2_ip); k_b = max(1_ip, nz - 1_ip)
       cnt_z = (nx + 2_ip) * (ny + 2_ip)
       allocate(sz_f(0:nx+1, 0:ny+1), sz_b(0:nx+1, 0:ny+1))
       sz_f(:, :) = f(:, :, k_b); sz_b(:, :) = f(:, :, k_f)
       call MPI_Sendrecv(sz_f, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_front, 231_ip, &
                         f_zm1, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_back, 231_ip, mesh%comm, MPI_STATUS_IGNORE, ierr)
       call MPI_Sendrecv(sz_b, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_back, 232_ip, &
                         f_zp2, cnt_z, MPI_DOUBLE_PRECISION, mesh%neighbor_front, 232_ip, mesh%comm, MPI_STATUS_IGNORE, ierr)
    end if
  end subroutine exchange_tvd_second_ring_3d

  !-----------------------------------------------------------------------------
  ! Évaluation d'un profil d'entrée 3D sur une face (UNIFORM, PARABOLIC, JET_INLET)
  !-----------------------------------------------------------------------------
  pure real(dp) function eval_inlet_profile_3d(bc, base_val, c1, c2, l1, l2)
    type(bc_t), intent(in) :: bc
    real(dp),   intent(in) :: base_val, c1, c2, l1, l2
    real(dp) :: s1, s2, r2, r_jet

    select case (trim(bc%profile))
    case ("PARABOLIC")
       s1 = c1 / max(1.0e-12_dp, l1)
       s2 = c2 / max(1.0e-12_dp, l2)
       eval_inlet_profile_3d = base_val * 36.0_dp * s1 * (1.0_dp - s1) * s2 * (1.0_dp - s2)
    case ("PARABOLIC_1D")
       s1 = c1 / max(1.0e-12_dp, l1)
       eval_inlet_profile_3d = base_val * 6.0_dp * s1 * (1.0_dp - s1)
    case ("JET_INLET")
       r_jet = merge(bc%jet_radius, 0.5_dp * bc%jet_width, bc%jet_radius > 0.0_dp)
       r2 = (c1 - bc%jet_center_1)**2 + (c2 - bc%jet_center_2)**2
       eval_inlet_profile_3d = merge(base_val, 0.0_dp, r2 <= r_jet * r_jet)
    case default
       eval_inlet_profile_3d = base_val
    end select
  end function eval_inlet_profile_3d

  !=============================================================================
  ! Routine : apply_velocity_bc_3d
  ! Rôle    : Applique les conditions aux limites hydrodynamiques MAC 3D sur
  !           les 6 faces externes (left, right, bottom, top, back, front).
  !=============================================================================
  subroutine apply_velocity_bc_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: nx, ny, nz, i, j, k
    real(dp)    :: xc, yc, zc, u_in, v_in, w_in

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    ! Face Ouest (x = 0)
    if (mesh%is_boundary_left) then
       do k = 0_ip, nz + 1_ip
          zc = z_center(mesh, k)
          do j = 0_ip, ny + 1_ip
             yc = y_center(mesh, j)
             select case (cfg%bc_left%btype)
             case (BC_DIRICHLET)
                u_in = eval_inlet_profile_3d(cfg%bc_left, cfg%bc_left%u, yc, zc, mesh%ly, mesh%lz)
                fields%u(1, j, k) = u_in
                fields%u(0, j, k) = u_in
                fields%v(0, j, k) = 2.0_dp * cfg%bc_left%v - fields%v(1, j, k)
                fields%w(0, j, k) = 2.0_dp * cfg%bc_left%w - fields%w(1, j, k)
             case (BC_FREESLIP)
                fields%u(1, j, k) = 0.0_dp
                fields%u(0, j, k) = 0.0_dp
                fields%v(0, j, k) = fields%v(1, j, k)
                fields%w(0, j, k) = fields%w(1, j, k)
             case (BC_NEUMANN)
                fields%u(0, j, k) = fields%u(1, j, k)
                fields%v(0, j, k) = fields%v(1, j, k)
                fields%w(0, j, k) = fields%w(1, j, k)
             end select
          end do
       end do
    end if

    ! Face Est (x = lx)
    if (mesh%is_boundary_right) then
       do k = 0_ip, nz + 1_ip
          zc = z_center(mesh, k)
          do j = 0_ip, ny + 1_ip
             yc = y_center(mesh, j)
             select case (cfg%bc_right%btype)
             case (BC_DIRICHLET)
                u_in = eval_inlet_profile_3d(cfg%bc_right, cfg%bc_right%u, yc, zc, mesh%ly, mesh%lz)
                fields%u(nx+1, j, k) = u_in
                fields%v(nx+1, j, k) = 2.0_dp * cfg%bc_right%v - fields%v(nx, j, k)
                fields%w(nx+1, j, k) = 2.0_dp * cfg%bc_right%w - fields%w(nx, j, k)
             case (BC_FREESLIP)
                fields%u(nx+1, j, k) = 0.0_dp
                fields%v(nx+1, j, k) = fields%v(nx, j, k)
                fields%w(nx+1, j, k) = fields%w(nx, j, k)
             case (BC_NEUMANN)
                fields%u(nx+1, j, k) = fields%u(nx, j, k)
                fields%v(nx+1, j, k) = fields%v(nx, j, k)
                fields%w(nx+1, j, k) = fields%w(nx, j, k)
             end select
          end do
       end do
    end if

    ! Face Sud (y = 0)
    if (mesh%is_boundary_bottom) then
       do k = 0_ip, nz + 1_ip
          zc = z_center(mesh, k)
          do i = 0_ip, nx + 1_ip
             xc = x_center(mesh, i)
             select case (cfg%bc_bottom%btype)
             case (BC_DIRICHLET)
                v_in = eval_inlet_profile_3d(cfg%bc_bottom, cfg%bc_bottom%v, xc, zc, mesh%lx, mesh%lz)
                fields%v(i, 1, k) = v_in
                fields%v(i, 0, k) = v_in
                fields%u(i, 0, k) = 2.0_dp * cfg%bc_bottom%u - fields%u(i, 1, k)
                fields%w(i, 0, k) = 2.0_dp * cfg%bc_bottom%w - fields%w(i, 1, k)
             case (BC_FREESLIP)
                fields%v(i, 1, k) = 0.0_dp
                fields%v(i, 0, k) = 0.0_dp
                fields%u(i, 0, k) = fields%u(i, 1, k)
                fields%w(i, 0, k) = fields%w(i, 1, k)
             case (BC_NEUMANN)
                fields%v(i, 0, k) = fields%v(i, 1, k)
                fields%u(i, 0, k) = fields%u(i, 1, k)
                fields%w(i, 0, k) = fields%w(i, 1, k)
             end select
          end do
       end do
    end if

    ! Face Nord (y = ly)
    if (mesh%is_boundary_top) then
       do k = 0_ip, nz + 1_ip
          zc = z_center(mesh, k)
          do i = 0_ip, nx + 1_ip
             xc = x_center(mesh, i)
             select case (cfg%bc_top%btype)
             case (BC_DIRICHLET)
                v_in = eval_inlet_profile_3d(cfg%bc_top, cfg%bc_top%v, xc, zc, mesh%lx, mesh%lz)
                fields%v(i, ny+1, k) = v_in
                fields%u(i, ny+1, k) = 2.0_dp * cfg%bc_top%u - fields%u(i, ny, k)
                fields%w(i, ny+1, k) = 2.0_dp * cfg%bc_top%w - fields%w(i, ny, k)
             case (BC_FREESLIP)
                fields%v(i, ny+1, k) = 0.0_dp
                fields%u(i, ny+1, k) = fields%u(i, ny, k)
                fields%w(i, ny+1, k) = fields%w(i, ny, k)
             case (BC_NEUMANN)
                fields%v(i, ny+1, k) = fields%v(i, ny, k)
                fields%u(i, ny+1, k) = fields%u(i, ny, k)
                fields%w(i, ny+1, k) = fields%w(i, ny, k)
             end select
          end do
       end do
    end if

    ! Face Arrière (z = 0)
    if (mesh%is_boundary_back) then
       do j = 0_ip, ny + 1_ip
          yc = y_center(mesh, j)
          do i = 0_ip, nx + 1_ip
             xc = x_center(mesh, i)
             select case (cfg%bc_back%btype)
             case (BC_DIRICHLET)
                w_in = eval_inlet_profile_3d(cfg%bc_back, cfg%bc_back%w, xc, yc, mesh%lx, mesh%ly)
                fields%w(i, j, 1) = w_in
                fields%w(i, j, 0) = w_in
                fields%u(i, j, 0) = 2.0_dp * cfg%bc_back%u - fields%u(i, j, 1)
                fields%v(i, j, 0) = 2.0_dp * cfg%bc_back%v - fields%v(i, j, 1)
             case (BC_FREESLIP)
                fields%w(i, j, 1) = 0.0_dp
                fields%w(i, j, 0) = 0.0_dp
                fields%u(i, j, 0) = fields%u(i, j, 1)
                fields%v(i, j, 0) = fields%v(i, j, 1)
             case (BC_NEUMANN)
                fields%w(i, j, 0) = fields%w(i, j, 1)
                fields%u(i, j, 0) = fields%u(i, j, 1)
                fields%v(i, j, 0) = fields%v(i, j, 1)
             end select
          end do
       end do
    end if

    ! Face Avant (z = lz)
    if (mesh%is_boundary_front) then
       do j = 0_ip, ny + 1_ip
          yc = y_center(mesh, j)
          do i = 0_ip, nx + 1_ip
             xc = x_center(mesh, i)
             select case (cfg%bc_front%btype)
             case (BC_DIRICHLET)
                w_in = eval_inlet_profile_3d(cfg%bc_front, cfg%bc_front%w, xc, yc, mesh%lx, mesh%ly)
                fields%w(i, j, nz+1) = w_in
                fields%u(i, j, nz+1) = 2.0_dp * cfg%bc_front%u - fields%u(i, j, nz)
                fields%v(i, j, nz+1) = 2.0_dp * cfg%bc_front%v - fields%v(i, j, nz)
             case (BC_FREESLIP)
                fields%w(i, j, nz+1) = 0.0_dp
                fields%u(i, j, nz+1) = fields%u(i, j, nz)
                fields%v(i, j, nz+1) = fields%v(i, j, nz)
             case (BC_NEUMANN)
                fields%w(i, j, nz+1) = fields%w(i, j, nz)
                fields%u(i, j, nz+1) = fields%u(i, j, nz)
                fields%v(i, j, nz+1) = fields%v(i, j, nz)
             end select
          end do
       end do
    end if
  end subroutine apply_velocity_bc_3d

  !=============================================================================
  ! Routine : apply_thermal_bc_3d
  !=============================================================================
  subroutine apply_thermal_bc_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: nx, ny, nz

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    if (mesh%is_boundary_left) then
       if (cfg%bc_left%thermal_type == THERMAL_DIRICHLET) then
          fields%T(0, 1:ny, 1:nz) = 2.0_dp * cfg%bc_left%T - fields%T(1, 1:ny, 1:nz)
       else
          fields%T(0, 1:ny, 1:nz) = fields%T(1, 1:ny, 1:nz)
       end if
    end if
    if (mesh%is_boundary_right) then
       if (cfg%bc_right%thermal_type == THERMAL_DIRICHLET) then
          fields%T(nx+1, 1:ny, 1:nz) = 2.0_dp * cfg%bc_right%T - fields%T(nx, 1:ny, 1:nz)
       else
          fields%T(nx+1, 1:ny, 1:nz) = fields%T(nx, 1:ny, 1:nz)
       end if
    end if
    if (mesh%is_boundary_bottom) then
       if (cfg%bc_bottom%thermal_type == THERMAL_DIRICHLET) then
          fields%T(1:nx, 0, 1:nz) = 2.0_dp * cfg%bc_bottom%T - fields%T(1:nx, 1, 1:nz)
       else
          fields%T(1:nx, 0, 1:nz) = fields%T(1:nx, 1, 1:nz)
       end if
    end if
    if (mesh%is_boundary_top) then
       if (cfg%bc_top%thermal_type == THERMAL_DIRICHLET) then
          fields%T(1:nx, ny+1, 1:nz) = 2.0_dp * cfg%bc_top%T - fields%T(1:nx, ny, 1:nz)
       else
          fields%T(1:nx, ny+1, 1:nz) = fields%T(1:nx, ny, 1:nz)
       end if
    end if
    if (mesh%is_boundary_back) then
       if (cfg%bc_back%thermal_type == THERMAL_DIRICHLET) then
          fields%T(1:nx, 1:ny, 0) = 2.0_dp * cfg%bc_back%T - fields%T(1:nx, 1:ny, 1)
       else
          fields%T(1:nx, 1:ny, 0) = fields%T(1:nx, 1:ny, 1)
       end if
    end if
    if (mesh%is_boundary_front) then
       if (cfg%bc_front%thermal_type == THERMAL_DIRICHLET) then
          fields%T(1:nx, 1:ny, nz+1) = 2.0_dp * cfg%bc_front%T - fields%T(1:nx, 1:ny, nz)
       else
          fields%T(1:nx, 1:ny, nz+1) = fields%T(1:nx, 1:ny, nz)
       end if
    end if
  end subroutine apply_thermal_bc_3d

  !=============================================================================
  ! Routine : apply_vof_bc_3d
  !=============================================================================
  subroutine apply_vof_bc_3d(fields, mesh, cfg)
    type(flow_fields_3d_t), intent(inout) :: fields
    type(mesh_3d_t),        intent(in)    :: mesh
    type(config_t),         intent(in)    :: cfg

    integer(ip) :: nx, ny, nz, i, j, k
    real(dp)    :: xc, zc, r2, r_jet

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local

    if (mesh%is_boundary_left) then
       if (cfg%bc_left%water_height >= 0.0_dp) then
          do k = 1_ip, nz
             do j = 1_ip, ny
                fields%C(0, j, k) = max(0.0_dp, min(1.0_dp, (cfg%bc_left%water_height - y_face(mesh, j)) / mesh%dy))
             end do
          end do
       else
          fields%C(0, 1:ny, 1:nz) = fields%C(1, 1:ny, 1:nz)
       end if
    end if
    if (mesh%is_boundary_right)  fields%C(nx+1, 1:ny, 1:nz) = fields%C(nx, 1:ny, 1:nz)
    if (mesh%is_boundary_bottom) fields%C(1:nx, 0,    1:nz) = fields%C(1:nx, 1, 1:nz)
    if (mesh%is_boundary_top) then
       if (trim(cfg%bc_top%profile) == "JET_INLET") then
          r_jet = merge(cfg%bc_top%jet_radius, 0.5_dp * cfg%bc_top%jet_width, cfg%bc_top%jet_radius > 0.0_dp)
          do k = 1_ip, nz
             zc = z_center(mesh, k)
             do i = 1_ip, nx
                xc = x_center(mesh, i)
                r2 = (xc - cfg%bc_top%jet_center_1)**2 + (zc - cfg%bc_top%jet_center_2)**2
                fields%C(i, ny+1, k) = merge(0.0_dp, 1.0_dp, r2 <= r_jet * r_jet)
             end do
          end do
       else
          fields%C(1:nx, ny+1, 1:nz) = fields%C(1:nx, ny, 1:nz)
       end if
    end if
    if (mesh%is_boundary_back)  fields%C(1:nx, 1:ny, 0)    = fields%C(1:nx, 1:ny, 1)
    if (mesh%is_boundary_front) fields%C(1:nx, 1:ny, nz+1) = fields%C(1:nx, 1:ny, nz)
  end subroutine apply_vof_bc_3d

  !=============================================================================
  ! Réductions globales MPI-3 (mpi_f08)
  !=============================================================================
  real(dp) function global_sum(local_val, comm)
    real(dp),       intent(in) :: local_val
    type(MPI_Comm), intent(in) :: comm
    real(dp)    :: res
    integer(ip) :: ierr
    call MPI_Allreduce(local_val, res, 1_ip, MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
    global_sum = res
  end function global_sum

  real(dp) function global_max(local_val, comm)
    real(dp),       intent(in) :: local_val
    type(MPI_Comm), intent(in) :: comm
    real(dp)    :: res
    integer(ip) :: ierr
    call MPI_Allreduce(local_val, res, 1_ip, MPI_DOUBLE_PRECISION, MPI_MAX, comm, ierr)
    global_max = res
  end function global_max

  real(dp) function global_min(local_val, comm)
    real(dp),       intent(in) :: local_val
    type(MPI_Comm), intent(in) :: comm
    real(dp)    :: res
    integer(ip) :: ierr
    call MPI_Allreduce(local_val, res, 1_ip, MPI_DOUBLE_PRECISION, MPI_MIN, comm, ierr)
    global_min = res
  end function global_min

  real(dp) function global_dot_product(a, b, n, comm)
    integer(ip),    intent(in) :: n
    real(dp),       intent(in) :: a(n), b(n)
    type(MPI_Comm), intent(in) :: comm
    real(dp) :: loc
    loc = dot_product(a, b)
    global_dot_product = global_sum(loc, comm)
  end function global_dot_product

  real(dp) function global_norm2(a, n, comm)
    integer(ip),    intent(in) :: n
    real(dp),       intent(in) :: a(n)
    type(MPI_Comm), intent(in) :: comm
    global_norm2 = sqrt(max(0.0_dp, global_dot_product(a, a, n, comm)))
  end function global_norm2

  logical function global_all_logical(flag, comm)
    logical,        intent(in) :: flag
    type(MPI_Comm), intent(in) :: comm
    logical     :: res
    integer(ip) :: ierr
    call MPI_Allreduce(flag, res, 1_ip, MPI_LOGICAL, MPI_LAND, comm, ierr)
    global_all_logical = res
  end function global_all_logical

end module module_mpi_comm_3d
