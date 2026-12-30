!===============================================================================
! Module      : module_checkpoint_3d
! Description : Sauvegarde et reprise parallèles binaires (Checkpoint/Restart)
!               via MPI-IO collectif (MPI_File_open, MPI_Type_create_subarray,
!               MPI_File_set_view, MPI_File_write_all / MPI_File_read_all).
!               Format portable indépendant de la topologie MPI (px x py x pz) :
!               un checkpoint écrit sur np=4 peut être repris sur np=1 ou np=8
!               avec continuité exacte à la précision machine.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_checkpoint_3d
  use mpi_f08
  use module_precision, only: dp, ip
  use module_mesh_3d,   only: mesh_3d_t
  use module_fields_3d, only: flow_fields_3d_t
  use module_mpi_comm_3d, only: exchange_halos_velocity_3d, sync_cell_scalar_3d, &
                                sync_u_3d, sync_v_3d, sync_w_3d
  implicit none
  private

  public :: checkpoint_write_3d, checkpoint_read_3d

  character(len=16),            parameter :: CKPT_MAGIC   = "COVOF3D_CKPT_V01"
  integer(ip),                  parameter :: CKPT_VERSION = 1_ip
  integer(kind=MPI_OFFSET_KIND), parameter :: HEADER_BYTES = 128_MPI_OFFSET_KIND

  integer(ip), parameter :: BIT_NM1  = 1_ip
  integer(ip), parameter :: BIT_PHI  = 2_ip
  integer(ip), parameter :: BIT_SED  = 4_ip
  integer(ip), parameter :: BIT_BIO  = 8_ip
  integer(ip), parameter :: BIT_COMP = 16_ip

contains

  !-----------------------------------------------------------------------------
  ! Écriture collective MPI-IO d'un sous-tableau 3D continu (topologie libre)
  !-----------------------------------------------------------------------------
  subroutine write_subarray_3d(fh, offset, gsizes, lsizes, starts, buf)
    type(MPI_File),                intent(in)    :: fh
    integer(kind=MPI_OFFSET_KIND), intent(inout) :: offset
    integer(ip),                   intent(in)    :: gsizes(3), lsizes(3), starts(3)
    real(dp),                      intent(in)    :: buf(lsizes(1), lsizes(2), lsizes(3))

    type(MPI_Datatype) :: ftype
    type(MPI_Status)   :: status
    integer(ip)        :: ierr, n_loc
    integer(kind=MPI_OFFSET_KIND) :: n_glob

    call MPI_Type_create_subarray(3_ip, gsizes, lsizes, starts, MPI_ORDER_FORTRAN, &
                                  MPI_DOUBLE_PRECISION, ftype, ierr)
    call MPI_Type_commit(ftype, ierr)
    call MPI_File_set_view(fh, offset, MPI_DOUBLE_PRECISION, ftype, "native", MPI_INFO_NULL, ierr)

    n_loc = lsizes(1) * lsizes(2) * lsizes(3)
    call MPI_File_write_all(fh, buf, n_loc, MPI_DOUBLE_PRECISION, status, ierr)
    call MPI_Type_free(ftype, ierr)

    n_glob = int(gsizes(1), MPI_OFFSET_KIND) * int(gsizes(2), MPI_OFFSET_KIND) * &
             int(gsizes(3), MPI_OFFSET_KIND)
    offset = offset + n_glob * 8_MPI_OFFSET_KIND
  end subroutine write_subarray_3d

  !-----------------------------------------------------------------------------
  ! Lecture collective MPI-IO d'un sous-tableau 3D continu (topologie libre)
  !-----------------------------------------------------------------------------
  subroutine read_subarray_3d(fh, offset, gsizes, lsizes, starts, buf)
    type(MPI_File),                intent(in)    :: fh
    integer(kind=MPI_OFFSET_KIND), intent(inout) :: offset
    integer(ip),                   intent(in)    :: gsizes(3), lsizes(3), starts(3)
    real(dp),                      intent(out)   :: buf(lsizes(1), lsizes(2), lsizes(3))

    type(MPI_Datatype) :: ftype
    type(MPI_Status)   :: status
    integer(ip)        :: ierr, n_loc
    integer(kind=MPI_OFFSET_KIND) :: n_glob

    call MPI_Type_create_subarray(3_ip, gsizes, lsizes, starts, MPI_ORDER_FORTRAN, &
                                  MPI_DOUBLE_PRECISION, ftype, ierr)
    call MPI_Type_commit(ftype, ierr)
    call MPI_File_set_view(fh, offset, MPI_DOUBLE_PRECISION, ftype, "native", MPI_INFO_NULL, ierr)

    n_loc = lsizes(1) * lsizes(2) * lsizes(3)
    call MPI_File_read_all(fh, buf, n_loc, MPI_DOUBLE_PRECISION, status, ierr)
    call MPI_Type_free(ftype, ierr)

    n_glob = int(gsizes(1), MPI_OFFSET_KIND) * int(gsizes(2), MPI_OFFSET_KIND) * &
             int(gsizes(3), MPI_OFFSET_KIND)
    offset = offset + n_glob * 8_MPI_OFFSET_KIND
  end subroutine read_subarray_3d

  !=============================================================================
  ! Routine : checkpoint_write_3d
  ! Rôle    : Sauvegarde l'état complet (métadonnées + champs MAC/VOF/optionnels)
  !           dans un unique fichier binaire collectif MPI-IO.
  !=============================================================================
  subroutine checkpoint_write_3d(filename, mesh, fields, step, time, dt, ierr_out)
    character(len=*),       intent(in)  :: filename
    type(mesh_3d_t),        intent(in)  :: mesh
    type(flow_fields_3d_t), intent(in)  :: fields
    integer(ip),            intent(in)  :: step
    real(dp),               intent(in)  :: time, dt
    integer(ip),            intent(out) :: ierr_out

    type(MPI_File)                :: fh
    type(MPI_Status)              :: status
    integer(ip)                   :: ierr, nx, ny, nz, u_nx, v_ny, w_nz, mask
    integer(ip)                   :: hdr_i(8), g_c(3), l_c(3), s_c(3)
    integer(ip)                   :: g_u(3), l_u(3), g_v(3), l_v(3), g_w(3), l_w(3)
    real(dp)                      :: hdr_r(8)
    integer(kind=MPI_OFFSET_KIND) :: off
    real(dp), allocatable         :: buf_c(:, :, :), buf_u(:, :, :), buf_v(:, :, :), buf_w(:, :, :)

    ierr_out = 0_ip
    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    u_nx = merge(nx + 1_ip, nx, mesh%is_boundary_right)
    v_ny = merge(ny + 1_ip, ny, mesh%is_boundary_top)
    w_nz = merge(nz + 1_ip, nz, mesh%is_boundary_front)

    mask = 0_ip
    if (fields%has_nm1) mask = ior(mask, BIT_NM1)
    if (allocated(fields%phi))   mask = ior(mask, BIT_PHI)
    if (allocated(fields%S))     mask = ior(mask, BIT_SED)
    if (allocated(fields%B))     mask = ior(mask, BIT_BIO)
    if (allocated(fields%rho_e)) mask = ior(mask, BIT_COMP)

    call MPI_File_open(mesh%comm, trim(filename), ior(MPI_MODE_WRONLY, MPI_MODE_CREATE), &
                       MPI_INFO_NULL, fh, ierr)
    if (ierr /= 0_ip) then
       ierr_out = ierr
       return
    end if
    call MPI_File_set_size(fh, 0_MPI_OFFSET_KIND, ierr)

    ! En-tête binaire écrit par le rang 0 (128 octets réservés)
    if (mesh%rank == 0_ip) then
       hdr_i = [CKPT_VERSION, step, mesh%nx_global, mesh%ny_global, mesh%nz_global, &
                mask, merge(1_ip, 0_ip, fields%has_nm1), 0_ip]
       hdr_r = [time, dt, mesh%lx, mesh%ly, mesh%lz, 0.0_dp, 0.0_dp, 0.0_dp]
       call MPI_File_write_at(fh, 0_MPI_OFFSET_KIND,  CKPT_MAGIC, 16_ip, MPI_CHARACTER,        status, ierr)
       call MPI_File_write_at(fh, 16_MPI_OFFSET_KIND, hdr_i,       8_ip, MPI_INTEGER,          status, ierr)
       call MPI_File_write_at(fh, 48_MPI_OFFSET_KIND, hdr_r,       8_ip, MPI_DOUBLE_PRECISION, status, ierr)
    end if
    call MPI_Barrier(mesh%comm, ierr)

    s_c = [mesh%i_start_global - 1_ip, mesh%j_start_global - 1_ip, mesh%k_start_global - 1_ip]
    g_c = [mesh%nx_global,        mesh%ny_global,        mesh%nz_global]
    l_c = [nx,                    ny,                    nz]
    g_u = [mesh%nx_global + 1_ip, mesh%ny_global,        mesh%nz_global]
    l_u = [u_nx,                  ny,                    nz]
    g_v = [mesh%nx_global,        mesh%ny_global + 1_ip, mesh%nz_global]
    l_v = [nx,                    v_ny,                  nz]
    g_w = [mesh%nx_global,        mesh%ny_global,        mesh%nz_global + 1_ip]
    l_w = [nx,                    ny,                    w_nz]

    allocate(buf_c(nx, ny, nz), buf_u(u_nx, ny, nz), buf_v(nx, v_ny, nz), buf_w(nx, ny, w_nz))
    off = HEADER_BYTES

    ! Champs MAC fondamentaux
    buf_u = fields%u(1:u_nx, 1:ny, 1:nz); call write_subarray_3d(fh, off, g_u, l_u, s_c, buf_u)
    buf_v = fields%v(1:nx, 1:v_ny, 1:nz); call write_subarray_3d(fh, off, g_v, l_v, s_c, buf_v)
    buf_w = fields%w(1:nx, 1:ny, 1:w_nz); call write_subarray_3d(fh, off, g_w, l_w, s_c, buf_w)
    buf_c = fields%p(1:nx, 1:ny, 1:nz);   call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    buf_c = fields%C(1:nx, 1:ny, 1:nz);   call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    buf_c = fields%T(1:nx, 1:ny, 1:nz);   call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    buf_c = fields%rho(1:nx, 1:ny, 1:nz); call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    buf_c = fields%mu(1:nx, 1:ny, 1:nz);  call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)

    ! Champs n-1 (u_old, v_old, w_old, T_old, rho_old) pour continuité exacte GEAR/BDF2 & AB2
    if (iand(mask, BIT_NM1) /= 0_ip) then
       buf_u = fields%u_old(1:u_nx, 1:ny, 1:nz); call write_subarray_3d(fh, off, g_u, l_u, s_c, buf_u)
       buf_v = fields%v_old(1:nx, 1:v_ny, 1:nz); call write_subarray_3d(fh, off, g_v, l_v, s_c, buf_v)
       buf_w = fields%w_old(1:nx, 1:ny, 1:w_nz); call write_subarray_3d(fh, off, g_w, l_w, s_c, buf_w)
       buf_c = fields%T_old(1:nx, 1:ny, 1:nz);   call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       buf_c = fields%rho_old(1:nx, 1:ny, 1:nz); call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    end if
    if (iand(mask, BIT_PHI) /= 0_ip) then
       buf_c = fields%phi(1:nx, 1:ny, 1:nz); call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    end if
    if (iand(mask, BIT_SED) /= 0_ip) then
       buf_c = fields%S(1:nx, 1:ny, 1:nz);   call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    end if
    if (iand(mask, BIT_BIO) /= 0_ip) then
       buf_c = fields%B(1:nx, 1:ny, 1:nz);   call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    end if
    if (iand(mask, BIT_COMP) /= 0_ip) then
       buf_c = fields%rho_e(1:nx, 1:ny, 1:nz);  call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       buf_c = fields%energy(1:nx, 1:ny, 1:nz); call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       buf_c = fields%p_old(1:nx, 1:ny, 1:nz);  call write_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
    end if

    deallocate(buf_c, buf_u, buf_v, buf_w)
    call MPI_File_close(fh, ierr)
    ierr_out = ierr
  end subroutine checkpoint_write_3d

  !=============================================================================
  ! Routine : checkpoint_read_3d
  ! Rôle    : Recharge un checkpoint MPI-IO sur une topologie MPI quelconque,
  !           vérifie la compatibilité de grille et resynchronise tous les halos.
  !=============================================================================
  subroutine checkpoint_read_3d(filename, mesh, fields, step, time, dt, ierr_out)
    character(len=*),       intent(in)    :: filename
    type(mesh_3d_t),        intent(in)    :: mesh
    type(flow_fields_3d_t), intent(inout) :: fields
    integer(ip),            intent(out)   :: step
    real(dp),               intent(out)   :: time, dt
    integer(ip),            intent(out)   :: ierr_out

    type(MPI_File)                :: fh
    type(MPI_Status)              :: status
    character(len=16)             :: magic_in
    integer(ip)                   :: ierr, nx, ny, nz, u_nx, v_ny, w_nz, mask
    integer(ip)                   :: hdr_i(8), g_c(3), l_c(3), s_c(3)
    integer(ip)                   :: g_u(3), l_u(3), g_v(3), l_v(3), g_w(3), l_w(3)
    real(dp)                      :: hdr_r(8)
    integer(kind=MPI_OFFSET_KIND) :: off
    real(dp), allocatable         :: buf_c(:, :, :), buf_u(:, :, :), buf_v(:, :, :), buf_w(:, :, :)

    step = 0_ip; time = 0.0_dp; dt = 0.0_dp; ierr_out = 0_ip

    call MPI_File_open(mesh%comm, trim(filename), MPI_MODE_RDONLY, MPI_INFO_NULL, fh, ierr)
    if (ierr /= 0_ip) then
       ierr_out = ierr
       return
    end if

    magic_in = ""; hdr_i = 0_ip; hdr_r = 0.0_dp
    if (mesh%rank == 0_ip) then
       call MPI_File_read_at(fh, 0_MPI_OFFSET_KIND,  magic_in, 16_ip, MPI_CHARACTER,        status, ierr)
       call MPI_File_read_at(fh, 16_MPI_OFFSET_KIND, hdr_i,     8_ip, MPI_INTEGER,          status, ierr)
       call MPI_File_read_at(fh, 48_MPI_OFFSET_KIND, hdr_r,     8_ip, MPI_DOUBLE_PRECISION, status, ierr)
    end if
    call MPI_Bcast(magic_in, 16_ip, MPI_CHARACTER,        0_ip, mesh%comm, ierr)
    call MPI_Bcast(hdr_i,     8_ip, MPI_INTEGER,          0_ip, mesh%comm, ierr)
    call MPI_Bcast(hdr_r,     8_ip, MPI_DOUBLE_PRECISION, 0_ip, mesh%comm, ierr)

    if (magic_in /= CKPT_MAGIC .or. hdr_i(1) /= CKPT_VERSION .or. &
        hdr_i(3) /= mesh%nx_global .or. hdr_i(4) /= mesh%ny_global .or. hdr_i(5) /= mesh%nz_global) then
       call MPI_File_close(fh, ierr)
       ierr_out = -1_ip
       return
    end if

    step = hdr_i(2)
    mask = hdr_i(6)
    time = hdr_r(1)
    dt   = hdr_r(2)
    fields%has_nm1 = (hdr_i(7) /= 0_ip)

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    u_nx = merge(nx + 1_ip, nx, mesh%is_boundary_right)
    v_ny = merge(ny + 1_ip, ny, mesh%is_boundary_top)
    w_nz = merge(nz + 1_ip, nz, mesh%is_boundary_front)

    s_c = [mesh%i_start_global - 1_ip, mesh%j_start_global - 1_ip, mesh%k_start_global - 1_ip]
    g_c = [mesh%nx_global,        mesh%ny_global,        mesh%nz_global]
    l_c = [nx,                    ny,                    nz]
    g_u = [mesh%nx_global + 1_ip, mesh%ny_global,        mesh%nz_global]
    l_u = [u_nx,                  ny,                    nz]
    g_v = [mesh%nx_global,        mesh%ny_global + 1_ip, mesh%nz_global]
    l_v = [nx,                    v_ny,                  nz]
    g_w = [mesh%nx_global,        mesh%ny_global,        mesh%nz_global + 1_ip]
    l_w = [nx,                    ny,                    w_nz]

    allocate(buf_c(nx, ny, nz), buf_u(u_nx, ny, nz), buf_v(nx, v_ny, nz), buf_w(nx, ny, w_nz))
    off = HEADER_BYTES

    call read_subarray_3d(fh, off, g_u, l_u, s_c, buf_u); fields%u(1:u_nx, 1:ny, 1:nz)   = buf_u
    call read_subarray_3d(fh, off, g_v, l_v, s_c, buf_v); fields%v(1:nx, 1:v_ny, 1:nz)   = buf_v
    call read_subarray_3d(fh, off, g_w, l_w, s_c, buf_w); fields%w(1:nx, 1:ny, 1:w_nz)   = buf_w
    call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c); fields%p(1:nx, 1:ny, 1:nz)     = buf_c
    call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c); fields%C(1:nx, 1:ny, 1:nz)     = buf_c
    call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c); fields%T(1:nx, 1:ny, 1:nz)     = buf_c
    call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c); fields%rho(1:nx, 1:ny, 1:nz)   = buf_c
    call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c); fields%mu(1:nx, 1:ny, 1:nz)    = buf_c

    if (iand(mask, BIT_NM1) /= 0_ip) then
       call read_subarray_3d(fh, off, g_u, l_u, s_c, buf_u); fields%u_old(1:u_nx, 1:ny, 1:nz) = buf_u
       call read_subarray_3d(fh, off, g_v, l_v, s_c, buf_v); fields%v_old(1:nx, 1:v_ny, 1:nz) = buf_v
       call read_subarray_3d(fh, off, g_w, l_w, s_c, buf_w); fields%w_old(1:nx, 1:ny, 1:w_nz) = buf_w
       call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c); fields%T_old(1:nx, 1:ny, 1:nz)   = buf_c
       call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c); fields%rho_old(1:nx, 1:ny, 1:nz) = buf_c
    end if
    if (iand(mask, BIT_PHI) /= 0_ip) then
       call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       if (allocated(fields%phi)) fields%phi(1:nx, 1:ny, 1:nz) = buf_c
    end if
    if (iand(mask, BIT_SED) /= 0_ip) then
       call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       if (allocated(fields%S)) fields%S(1:nx, 1:ny, 1:nz) = buf_c
    end if
    if (iand(mask, BIT_BIO) /= 0_ip) then
       call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       if (allocated(fields%B)) fields%B(1:nx, 1:ny, 1:nz) = buf_c
    end if
    if (iand(mask, BIT_COMP) /= 0_ip) then
       call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       if (allocated(fields%rho_e))  fields%rho_e(1:nx, 1:ny, 1:nz)  = buf_c
       call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       if (allocated(fields%energy)) fields%energy(1:nx, 1:ny, 1:nz) = buf_c
       call read_subarray_3d(fh, off, g_c, l_c, s_c, buf_c)
       if (allocated(fields%p_old))  fields%p_old(1:nx, 1:ny, 1:nz)  = buf_c
    end if

    deallocate(buf_c, buf_u, buf_v, buf_w)
    call MPI_File_close(fh, ierr)

    ! Synchronisation complète des halos après reprise
    call exchange_halos_velocity_3d(fields, mesh)
    call sync_cell_scalar_3d(mesh, fields%p,   fields%halos)
    call sync_cell_scalar_3d(mesh, fields%C,   fields%halos)
    call sync_cell_scalar_3d(mesh, fields%T,   fields%halos)
    call sync_cell_scalar_3d(mesh, fields%rho, fields%halos)
    call sync_cell_scalar_3d(mesh, fields%mu,  fields%halos)
    if (fields%has_nm1) then
       call sync_cell_scalar_3d(mesh, fields%T_old,   fields%halos)
       call sync_cell_scalar_3d(mesh, fields%rho_old, fields%halos)
       call sync_u_3d(mesh, fields%u_old, fields%halos)
       call sync_v_3d(mesh, fields%v_old, fields%halos)
       call sync_w_3d(mesh, fields%w_old, fields%halos)
    end if
    if (allocated(fields%phi))   call sync_cell_scalar_3d(mesh, fields%phi,   fields%halos)
    if (allocated(fields%S))     call sync_cell_scalar_3d(mesh, fields%S,     fields%halos)
    if (allocated(fields%B))     call sync_cell_scalar_3d(mesh, fields%B,     fields%halos)
    if (allocated(fields%rho_e)) call sync_cell_scalar_3d(mesh, fields%rho_e, fields%halos)
    if (allocated(fields%p_old)) call sync_cell_scalar_3d(mesh, fields%p_old, fields%halos)
    ierr_out = ierr
  end subroutine checkpoint_read_3d

end module module_checkpoint_3d
