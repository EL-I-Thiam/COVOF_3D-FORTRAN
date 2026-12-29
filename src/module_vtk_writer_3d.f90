!===============================================================================
! Module      : module_vtk_writer_3d
! Description : Exportateur parallèle VTK XML RectilinearGrid (.pvtr / .vtr)
!               en binaire brut natif Fortran 2018 (format="appended"
!               encoding="raw" via access='stream', zéro dépendance externe)
!               et diagnostics globaux CSV (_history.csv) pour COVOF-3D.
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 / MPI-3 (mpi_f08)
!===============================================================================
module module_vtk_writer_3d
  use, intrinsic :: iso_fortran_env, only: int32, int64
  use mpi_f08
  use module_precision,   only: dp, ip, i4, i8
  use module_mesh_3d,     only: mesh_3d_t, x_face, y_face, z_face, x_center, y_center, z_center, cell_volume
  use module_fields_3d,   only: flow_fields_3d_t
  use module_mpi_comm_3d, only: global_sum, global_max
  implicit none
  private

  public :: vtk_writer_3d_t

  type :: vtk_writer_3d_t
     character(len=512) :: output_dir = "output"
     character(len=128) :: case_name  = "covof3d_case"
     integer(ip)        :: csv_unit   = 0_ip
     logical            :: is_open    = .false.
     logical            :: binary     = .true.
  contains
     procedure :: init              => vtk3d_init
     procedure :: write_step        => vtk3d_write_step
     procedure :: write_diagnostics => vtk3d_write_diagnostics
     procedure :: finalize          => vtk3d_finalize
  end type vtk_writer_3d_t

contains

  !-----------------------------------------------------------------------------
  ! Helper : écrit une ligne terminée par LF (char(10)) dans un flux stream
  !-----------------------------------------------------------------------------
  subroutine write_stream_line(u, line)
    integer(ip),      intent(in) :: u
    character(len=*), intent(in) :: line
    write(u) line // new_line('a')
  end subroutine write_stream_line

  !=============================================================================
  ! Routine : vtk3d_init
  !=============================================================================
  subroutine vtk3d_init(this, mesh, out_dir, name, use_binary)
    class(vtk_writer_3d_t), intent(inout) :: this
    type(mesh_3d_t),        intent(in)    :: mesh
    character(len=*),       intent(in)    :: out_dir, name
    logical,                intent(in), optional :: use_binary

    character(len=512) :: csv_path, mkdir_cmd
    integer(ip)        :: io_stat, ierr

    this%output_dir = trim(out_dir)
    this%case_name  = trim(name)
    this%binary     = .true.
    if (present(use_binary)) this%binary = use_binary

    if (mesh%rank == 0_ip) then
       mkdir_cmd = "mkdir -p " // trim(this%output_dir)
       call execute_command_line(trim(mkdir_cmd))

       csv_path = trim(this%output_dir) // "/" // trim(this%case_name) // "_history.csv"
       open(newunit=this%csv_unit, file=trim(csv_path), status="replace", action="write", iostat=io_stat)
       if (io_stat == 0_ip) then
          this%is_open = .true.
          write(this%csv_unit, '(A)') &
               "step,time,dt,com_x,com_y,com_z,rise_velocity,bubble_volume,kinetic_energy," // &
               "max_u,max_div,avg_rho_gas,avg_p_gas,mean_nusselt"
          flush(this%csv_unit)
       end if
    end if
    call MPI_Barrier(mesh%comm, ierr)
  end subroutine vtk3d_init

  !=============================================================================
  ! Routine : vtk3d_write_step
  ! Rôle    : Écrit un fichier .vtr local par rang en binaire appended raw
  !           (access='stream') et assemble le fichier maître .pvtr sur rang 0.
  !=============================================================================
  subroutine vtk3d_write_step(this, mesh, fields, step, time)
    class(vtk_writer_3d_t), intent(in) :: this
    type(mesh_3d_t),        intent(in) :: mesh
    type(flow_fields_3d_t), intent(in) :: fields
    integer(ip),            intent(in) :: step
    real(dp),               intent(in) :: time

    character(len=6)   :: step_str
    character(len=512) :: vtr_file, pvtr_file, piece_rel
    character(len=256) :: line_buf
    integer(ip) :: nx, ny, nz, xs, xe, ys, ye, zs, ze
    integer(ip) :: u_vtr, u_pvtr, io_stat, i, j, k, p, ierr
    integer(i4) :: nbytes_x, nbytes_y, nbytes_z, nbytes_s, nbytes_v, nbytes_i
    integer(i8) :: off_x, off_y, off_z, off_C, off_p, off_rho, off_mu, off_div, off_vel
    integer(i8) :: off_T, off_mask, off_mut, off_phi, off_S, off_B, cur_off
    integer(ip), allocatable :: ext_loc(:), ext_all(:, :)
    real(dp),    allocatable :: x_coords(:), y_coords(:), z_coords(:)
    real(dp),    allocatable :: buf_s(:, :, :), buf_v(:, :, :, :)
    integer(i4), allocatable :: buf_i(:, :, :)
    logical :: has_mut, has_phi, has_S, has_B

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    xs = mesh%i_start_global - 1_ip; xe = xs + nx
    ys = mesh%j_start_global - 1_ip; ye = ys + ny
    zs = mesh%k_start_global - 1_ip; ze = zs + nz

    has_mut = allocated(fields%mu_t)
    has_phi = allocated(fields%phi)
    has_S   = allocated(fields%S)
    has_B   = allocated(fields%B)

    write(step_str, '(I6.6)') step
    write(vtr_file, '(A,"/",A,"_p",I0,"_",A,".vtr")') &
         trim(this%output_dir), trim(this%case_name), mesh%rank, step_str

    ! Préparation des vecteurs de coordonnées de faces
    allocate(x_coords(nx+1), y_coords(ny+1), z_coords(nz+1))
    do i = 1_ip, nx + 1_ip
       x_coords(i) = x_face(mesh, i)
    end do
    do j = 1_ip, ny + 1_ip
       y_coords(j) = y_face(mesh, j)
    end do
    do k = 1_ip, nz + 1_ip
       z_coords(k) = z_face(mesh, k)
    end do

    ! Tailles exactes en octets (header UInt32 = 4 octets + données contiguës)
    nbytes_x = int((nx + 1_ip) * 8_ip, i4)
    nbytes_y = int((ny + 1_ip) * 8_ip, i4)
    nbytes_z = int((nz + 1_ip) * 8_ip, i4)
    nbytes_s = int(nx * ny * nz * 8_ip, i4)
    nbytes_v = int(nx * ny * nz * 3_ip * 8_ip, i4)
    nbytes_i = int(nx * ny * nz * 4_ip, i4)

    ! Calcul des offsets binaires dans <AppendedData>
    cur_off = 0_i8
    off_x   = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_x, i8)
    off_y   = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_y, i8)
    off_z   = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_z, i8)
    off_C   = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    off_p   = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    off_rho = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    off_mu  = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    off_div = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    off_T   = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    off_mask= cur_off; cur_off = cur_off + 4_i8 + int(nbytes_i, i8)
    off_vel = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_v, i8)

    off_mut = 0_i8; off_phi = 0_i8; off_S = 0_i8; off_B = 0_i8
    if (has_mut) then
       off_mut = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    end if
    if (has_phi) then
       off_phi = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    end if
    if (has_S) then
       off_S = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    end if
    if (has_B) then
       off_B = cur_off; cur_off = cur_off + 4_i8 + int(nbytes_s, i8)
    end if

    ! Préparation des blocs contigus intérieurs (1:nx, 1:ny, 1:nz)
    allocate(buf_s(nx, ny, nz), buf_v(3, nx, ny, nz), buf_i(nx, ny, nz))

    open(newunit=u_vtr, file=trim(vtr_file), access="stream", form="unformatted", &
         status="replace", action="write", iostat=io_stat)
    if (io_stat == 0_ip) then
       call write_stream_line(u_vtr, '<?xml version="1.0"?>')
       call write_stream_line(u_vtr, &
            '<VTKFile type="RectilinearGrid" version="1.0" byte_order="LittleEndian" header_type="UInt32">')
       write(line_buf, '(A,5(I0," "),I0,A)') '  <RectilinearGrid WholeExtent="', xs, xe, ys, ye, zs, ze, '">'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,ES18.10E3,A)') &
            '    <FieldData><DataArray type="Float64" Name="TimeValue" NumberOfTuples="1" format="ascii">', &
            time, '</DataArray></FieldData>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,5(I0," "),I0,A)') '    <Piece Extent="', xs, xe, ys, ye, zs, ze, '">'
       call write_stream_line(u_vtr, trim(line_buf))

       ! Coordonnées
       call write_stream_line(u_vtr, '      <Coordinates>')
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="x_coords" format="appended" offset="', off_x, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="y_coords" format="appended" offset="', off_y, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="z_coords" format="appended" offset="', off_z, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       call write_stream_line(u_vtr, '      </Coordinates>')

       ! CellData
       call write_stream_line(u_vtr, '      <CellData Scalars="PhaseIndicator" Vectors="Velocity">')
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="PhaseIndicator" format="appended" offset="', off_C, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="Pressure" format="appended" offset="', off_p, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="Density" format="appended" offset="', off_rho, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="Viscosity" format="appended" offset="', off_mu, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="Divergence" format="appended" offset="', off_div, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="Temperature" format="appended" offset="', off_T, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Int32" Name="SolidMask" format="appended" offset="', off_mask, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))
       write(line_buf, '(A,I0,A)') &
            '        <DataArray type="Float64" Name="Velocity" NumberOfComponents="3" format="appended" offset="', &
            off_vel, '"/>'
       call write_stream_line(u_vtr, trim(line_buf))

       if (has_mut) then
          write(line_buf, '(A,I0,A)') &
               '        <DataArray type="Float64" Name="TurbulentViscosity" format="appended" offset="', off_mut, '"/>'
          call write_stream_line(u_vtr, trim(line_buf))
       end if
       if (has_phi) then
          write(line_buf, '(A,I0,A)') &
               '        <DataArray type="Float64" Name="Scalar_Phi" format="appended" offset="', off_phi, '"/>'
          call write_stream_line(u_vtr, trim(line_buf))
       end if
       if (has_S) then
          write(line_buf, '(A,I0,A)') &
               '        <DataArray type="Float64" Name="Scalar_S" format="appended" offset="', off_S, '"/>'
          call write_stream_line(u_vtr, trim(line_buf))
       end if
       if (has_B) then
          write(line_buf, '(A,I0,A)') &
               '        <DataArray type="Float64" Name="Biofilm_B" format="appended" offset="', off_B, '"/>'
          call write_stream_line(u_vtr, trim(line_buf))
       end if

       call write_stream_line(u_vtr, '      </CellData>')
       call write_stream_line(u_vtr, '    </Piece>')
       call write_stream_line(u_vtr, '  </RectilinearGrid>')
       write(u_vtr) '  <AppendedData encoding="raw">' // new_line('a') // '_'

       ! Flux binaire brut dans l'ordre exact des offsets
       write(u_vtr) nbytes_x, x_coords
       write(u_vtr) nbytes_y, y_coords
       write(u_vtr) nbytes_z, z_coords

       buf_s = fields%C(1:nx, 1:ny, 1:nz);   write(u_vtr) nbytes_s, buf_s
       buf_s = fields%p(1:nx, 1:ny, 1:nz);   write(u_vtr) nbytes_s, buf_s
       buf_s = fields%rho(1:nx, 1:ny, 1:nz); write(u_vtr) nbytes_s, buf_s
       buf_s = fields%mu(1:nx, 1:ny, 1:nz);  write(u_vtr) nbytes_s, buf_s
       buf_s = fields%div(1:nx, 1:ny, 1:nz); write(u_vtr) nbytes_s, buf_s
       buf_s = fields%T(1:nx, 1:ny, 1:nz);   write(u_vtr) nbytes_s, buf_s
       buf_i = int(fields%solid_mask(1:nx, 1:ny, 1:nz), i4); write(u_vtr) nbytes_i, buf_i

       do k = 1_ip, nz
          do j = 1_ip, ny
             do i = 1_ip, nx
                buf_v(1, i, j, k) = 0.5_dp * (fields%u(i, j, k) + fields%u(i+1, j, k))
                buf_v(2, i, j, k) = 0.5_dp * (fields%v(i, j, k) + fields%v(i, j+1, k))
                buf_v(3, i, j, k) = 0.5_dp * (fields%w(i, j, k) + fields%w(i, j, k+1))
             end do
          end do
       end do
       write(u_vtr) nbytes_v, buf_v

       if (has_mut) then
          buf_s = fields%mu_t(1:nx, 1:ny, 1:nz); write(u_vtr) nbytes_s, buf_s
       end if
       if (has_phi) then
          buf_s = fields%phi(1:nx, 1:ny, 1:nz);  write(u_vtr) nbytes_s, buf_s
       end if
       if (has_S) then
          buf_s = fields%S(1:nx, 1:ny, 1:nz);    write(u_vtr) nbytes_s, buf_s
       end if
       if (has_B) then
          buf_s = fields%B(1:nx, 1:ny, 1:nz);    write(u_vtr) nbytes_s, buf_s
       end if

       write(u_vtr) new_line('a')
       call write_stream_line(u_vtr, '  </AppendedData>')
       call write_stream_line(u_vtr, '</VTKFile>')
       close(u_vtr)
    end if

    ! Rassemblement des étendues sur le rang 0 pour le fichier maître .pvtr
    allocate(ext_loc(6))
    ext_loc = [xs, xe, ys, ye, zs, ze]
    if (mesh%rank == 0_ip) then
       allocate(ext_all(6, mesh%size))
    else
       allocate(ext_all(1, 1))
    end if
    call MPI_Gather(ext_loc, 6_ip, MPI_INTEGER, ext_all, 6_ip, MPI_INTEGER, 0_ip, mesh%comm, ierr)

    if (mesh%rank == 0_ip) then
       write(pvtr_file, '(A,"/",A,"_",A,".pvtr")') trim(this%output_dir), trim(this%case_name), step_str
       open(newunit=u_pvtr, file=trim(pvtr_file), status="replace", action="write", iostat=io_stat)
       if (io_stat == 0_ip) then
          write(u_pvtr, '(A)') '<?xml version="1.0"?>'
          write(u_pvtr, '(A)') '<VTKFile type="PRectilinearGrid" version="1.0" byte_order="LittleEndian" header_type="UInt32">'
          write(u_pvtr, '(A,I0,A,I0,A,I0,A)') &
               '  <PRectilinearGrid WholeExtent="0 ', mesh%nx_global, ' 0 ', mesh%ny_global, &
               ' 0 ', mesh%nz_global, '" GhostLevel="0">'
          write(u_pvtr, '(A)') '    <PCoordinates>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="x_coords"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="y_coords"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="z_coords"/>'
          write(u_pvtr, '(A)') '    </PCoordinates>'
          write(u_pvtr, '(A)') '    <PCellData Scalars="PhaseIndicator" Vectors="Velocity">'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="PhaseIndicator"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Pressure"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Density"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Viscosity"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Divergence"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Temperature"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Int32" Name="SolidMask"/>'
          write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Velocity" NumberOfComponents="3"/>'
          if (has_mut) write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="TurbulentViscosity"/>'
          if (has_phi) write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Scalar_Phi"/>'
          if (has_S)   write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Scalar_S"/>'
          if (has_B)   write(u_pvtr, '(A)') '      <PDataArray type="Float64" Name="Biofilm_B"/>'
          write(u_pvtr, '(A)') '    </PCellData>'

          do p = 0_ip, mesh%size - 1_ip
             write(piece_rel, '(A,"_p",I0,"_",A,".vtr")') trim(this%case_name), p, step_str
             write(u_pvtr, '(A,5(I0," "),I0,A,A,A)') &
                  '    <Piece Extent="', ext_all(1, p+1), ext_all(2, p+1), ext_all(3, p+1), &
                  ext_all(4, p+1), ext_all(5, p+1), ext_all(6, p+1), '" Source="', trim(piece_rel), '"/>'
          end do
          write(u_pvtr, '(A)') '  </PRectilinearGrid>'
          write(u_pvtr, '(A)') '</VTKFile>'
          close(u_pvtr)
       end if
    end if
  end subroutine vtk3d_write_step

  !=============================================================================
  ! Routine : vtk3d_write_diagnostics
  !=============================================================================
  subroutine vtk3d_write_diagnostics(this, mesh, fields, step, time, dt)
    class(vtk_writer_3d_t), intent(in) :: this
    type(mesh_3d_t),        intent(in) :: mesh
    type(flow_fields_3d_t), intent(in) :: fields
    integer(ip),            intent(in) :: step
    real(dp),               intent(in) :: time, dt

    integer(ip) :: i, j, k, nx, ny, nz
    real(dp)    :: dv, uc, vc, wc, speed, gas_w
    real(dp)    :: vol_gas_loc, cx_loc, cy_loc, cz_loc, vy_gas_loc
    real(dp)    :: ke_loc, rho_gas_loc, p_gas_loc, max_u_loc, max_div_loc
    real(dp)    :: vol_gas, cx, cy, cz, v_rise, ke, max_u, max_div, avg_rho_gas, avg_p_gas

    nx = mesh%nx_local; ny = mesh%ny_local; nz = mesh%nz_local
    dv = cell_volume(mesh)

    vol_gas_loc = 0.0_dp; cx_loc = 0.0_dp; cy_loc = 0.0_dp; cz_loc = 0.0_dp
    vy_gas_loc  = 0.0_dp; ke_loc = 0.0_dp; rho_gas_loc = 0.0_dp; p_gas_loc = 0.0_dp
    max_u_loc   = 0.0_dp; max_div_loc = 0.0_dp

    do k = 1_ip, nz
       do j = 1_ip, ny
          do i = 1_ip, nx
             uc = 0.5_dp * (fields%u(i, j, k) + fields%u(i+1, j, k))
             vc = 0.5_dp * (fields%v(i, j, k) + fields%v(i, j+1, k))
             wc = 0.5_dp * (fields%w(i, j, k) + fields%w(i, j, k+1))
             speed = sqrt(uc*uc + vc*vc + wc*wc)
             max_u_loc   = max(max_u_loc, speed)
             max_div_loc = max(max_div_loc, abs(fields%div(i, j, k)))
             ke_loc      = ke_loc + 0.5_dp * fields%rho(i, j, k) * (uc*uc + vc*vc + wc*wc) * dv

             gas_w = max(0.0_dp, 1.0_dp - fields%C(i, j, k)) * dv
             if (gas_w > 0.0_dp) then
                vol_gas_loc = vol_gas_loc + gas_w
                cx_loc      = cx_loc + x_center(mesh, i) * gas_w
                cy_loc      = cy_loc + y_center(mesh, j) * gas_w
                cz_loc      = cz_loc + z_center(mesh, k) * gas_w
                vy_gas_loc  = vy_gas_loc  + vc * gas_w
                rho_gas_loc = rho_gas_loc + fields%rho(i, j, k) * gas_w
                p_gas_loc   = p_gas_loc   + fields%p(i, j, k)   * gas_w
             end if
          end do
       end do
    end do

    vol_gas = global_sum(vol_gas_loc, mesh%comm)
    cx      = global_sum(cx_loc,      mesh%comm)
    cy      = global_sum(cy_loc,      mesh%comm)
    cz      = global_sum(cz_loc,      mesh%comm)
    v_rise  = global_sum(vy_gas_loc,  mesh%comm)
    ke      = global_sum(ke_loc,      mesh%comm)
    max_u   = global_max(max_u_loc,   mesh%comm)
    max_div = global_max(max_div_loc, mesh%comm)
    avg_rho_gas = global_sum(rho_gas_loc, mesh%comm)
    avg_p_gas   = global_sum(p_gas_loc,   mesh%comm)

    if (vol_gas > 1.0e-30_dp) then
       cx          = cx / vol_gas
       cy          = cy / vol_gas
       cz          = cz / vol_gas
       v_rise      = v_rise / vol_gas
       avg_rho_gas = avg_rho_gas / vol_gas
       avg_p_gas   = avg_p_gas   / vol_gas
    end if

    if (mesh%rank == 0_ip .and. this%is_open) then
       write(this%csv_unit, '(I0,13(",",ES18.10E3))') &
            step, time, dt, cx, cy, cz, v_rise, vol_gas, ke, max_u, max_div, &
            avg_rho_gas, avg_p_gas, fields%mean_nusselt
       flush(this%csv_unit)
    end if
  end subroutine vtk3d_write_diagnostics

  !=============================================================================
  ! Routine : vtk3d_finalize
  !=============================================================================
  subroutine vtk3d_finalize(this)
    class(vtk_writer_3d_t), intent(inout) :: this
    if (this%is_open) then
       close(this%csv_unit)
       this%is_open  = .false.
       this%csv_unit = 0_ip
    end if
  end subroutine vtk3d_finalize

end module module_vtk_writer_3d
