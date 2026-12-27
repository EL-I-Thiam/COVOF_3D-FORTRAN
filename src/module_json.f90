!===============================================================================
! Module      : module_json
! Description : Parseur JSON autonome Fortran 2018 par chemin pointé
!               (ex. "mesh.nz", "boundary_conditions.front.w", "obstacles")
!               avec tolérance aux commentaires '//' et respect de la profondeur
!               des objets JSON (ne capture pas une clé imbriquée par erreur).
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018
!===============================================================================
module module_json
  use module_precision, only: dp, ip
  implicit none
  private

  public :: json_read_file
  public :: json_get_string
  public :: json_get_real
  public :: json_get_int
  public :: json_get_bool
  public :: json_find_array_slice
  public :: json_extract_objects
  public :: json_extract_real_array

contains

  !-----------------------------------------------------------------------------
  ! Lit un fichier JSON complet en ignorant les commentaires // hors chaînes
  !-----------------------------------------------------------------------------
  subroutine json_read_file(filename, buffer, ierr)
    character(len=*),              intent(in)  :: filename
    character(len=:), allocatable, intent(out) :: buffer
    integer(ip),                   intent(out) :: ierr

    integer(ip) :: u, io, i, nlen, comment_pos
    character(len=4096) :: line
    logical :: in_str

    ierr   = 0_ip
    buffer = ""

    open(newunit=u, file=trim(filename), status='old', action='read', iostat=io)
    if (io /= 0_ip) then
       ierr = io
       return
    end if

    do
       read(u, '(A)', iostat=io) line
       if (io /= 0_ip) exit

       ! Suppression des commentaires // uniquement hors guillemets
       in_str = .false.
       comment_pos = 0_ip
       nlen = len_trim(line)
       do i = 1_ip, nlen
          if (line(i:i) == '"') then
             if (i == 1_ip) then
                in_str = .not. in_str
             else if (line(i-1:i-1) /= '\') then
                in_str = .not. in_str
             end if
          else if (.not. in_str .and. i < nlen) then
             if (line(i:i+1) == '//') then
                comment_pos = i
                exit
             end if
          end if
       end do
       if (comment_pos > 0_ip) line = line(1:comment_pos-1)

       line = adjustl(line)
       if (len_trim(line) > 0_ip) then
          if (len(buffer) == 0_ip) then
             buffer = trim(line)
          else
             buffer = buffer // " " // trim(line)
          end if
       end if
    end do

    close(u)
  end subroutine json_read_file

  !-----------------------------------------------------------------------------
  ! Trouve la position d'une clé au niveau courant (profondeur 1) dans un objet
  !-----------------------------------------------------------------------------
  pure function find_key_at_top_level(obj_buf, key_name) result(pos_colon)
    character(len=*), intent(in) :: obj_buf, key_name
    integer(ip) :: pos_colon

    integer(ip) :: i, nlen, depth, klen, j, base_depth
    logical :: in_str, matched
    character(len=1) :: ch

    pos_colon = 0_ip
    nlen = len(obj_buf)
    klen = len_trim(key_name)
    if (nlen == 0_ip .or. klen == 0_ip) return

    ! Détermine la profondeur de référence : 1 si obj_buf commence par '{', 0 sinon
    base_depth = 0_ip
    do i = 1_ip, nlen
       ch = obj_buf(i:i)
       if (ch /= ' ' .and. ch /= char(9) .and. ch /= char(10) .and. ch /= char(13)) then
          if (ch == '{') base_depth = 1_ip
          exit
       end if
    end do

    depth  = 0_ip
    in_str = .false.
    i      = 1_ip
    do while (i <= nlen)
       ch = obj_buf(i:i)
       if (ch == '"') then
          if (.not. in_str .and. depth == base_depth) then
             ! Vérifie si la chaîne commençant en i+1 correspond exactement à key_name
             if (i + klen + 1_ip <= nlen) then
                if (obj_buf(i+1:i+klen) == key_name(1:klen) .and. &
                    obj_buf(i+klen+1:i+klen+1) == '"') then
                   j = i + klen + 2_ip
                   do while (j <= nlen .and. (obj_buf(j:j) == ' ' .or. obj_buf(j:j) == char(9) .or. &
                             obj_buf(j:j) == char(10) .or. obj_buf(j:j) == char(13)))
                      j = j + 1_ip
                   end do
                   matched = (j <= nlen)
                   if (matched) then
                      if (obj_buf(j:j) == ':') then
                         pos_colon = j
                         return
                      end if
                   end if
                end if
             end if
          end if
          if (i == 1_ip) then
             in_str = .not. in_str
          else if (obj_buf(i-1:i-1) /= '\') then
             in_str = .not. in_str
          end if
       else if (.not. in_str) then
          if (ch == '{' .or. ch == '[') then
             depth = depth + 1_ip
          else if (ch == '}' .or. ch == ']') then
             depth = depth - 1_ip
          end if
       end if
       i = i + 1_ip
    end do
  end function find_key_at_top_level

  !-----------------------------------------------------------------------------
  ! Résout un chemin pointé ("a.b.c") dans buffer et retourne la valeur brute
  !-----------------------------------------------------------------------------
  subroutine json_find_value_str(buffer, path, val_str, found)
    character(len=*),              intent(in)  :: buffer, path
    character(len=:), allocatable, intent(out) :: val_str
    logical,                       intent(out) :: found

    character(len=:), allocatable :: cur_buf
    character(len=128) :: key, sub_path
    integer(ip) :: p_dot, pos_colon, start_pos, end_pos, depth, nlen
    logical :: in_str

    found   = .false.
    val_str = ""
    cur_buf = buffer
    sub_path = adjustl(trim(path))

    do while (len_trim(sub_path) > 0_ip)
       p_dot = index(sub_path, ".")
       if (p_dot > 0_ip) then
          key      = sub_path(1:p_dot-1)
          sub_path = adjustl(sub_path(p_dot+1:))
       else
          key      = trim(sub_path)
          sub_path = ""
       end if

       pos_colon = find_key_at_top_level(cur_buf, trim(key))
       if (pos_colon <= 0_ip) then
          found = .false.
          return
       end if

       nlen = len(cur_buf)
       start_pos = pos_colon + 1_ip
       do while (start_pos <= nlen .and. (cur_buf(start_pos:start_pos) == ' ' .or. &
                 cur_buf(start_pos:start_pos) == char(9) .or. &
                 cur_buf(start_pos:start_pos) == char(10) .or. &
                 cur_buf(start_pos:start_pos) == char(13)))
          start_pos = start_pos + 1_ip
       end do
       if (start_pos > nlen) return

       if (len_trim(sub_path) > 0_ip) then
          if (cur_buf(start_pos:start_pos) /= '{' .and. cur_buf(start_pos:start_pos) /= '[') return
          depth   = 1_ip
          end_pos = start_pos + 1_ip
          in_str  = .false.
          do while (end_pos <= nlen .and. depth > 0_ip)
             if (cur_buf(end_pos:end_pos) == '"' .and. cur_buf(end_pos-1:end_pos-1) /= '\') then
                in_str = .not. in_str
             else if (.not. in_str) then
                if (cur_buf(end_pos:end_pos) == '{' .or. cur_buf(end_pos:end_pos) == '[') depth = depth + 1_ip
                if (cur_buf(end_pos:end_pos) == '}' .or. cur_buf(end_pos:end_pos) == ']') depth = depth - 1_ip
             end if
             end_pos = end_pos + 1_ip
          end do
          cur_buf = cur_buf(start_pos:end_pos-1)
       else
          if (cur_buf(start_pos:start_pos) == '"') then
             end_pos = start_pos + 1_ip
             do while (end_pos <= nlen)
                if (cur_buf(end_pos:end_pos) == '"' .and. cur_buf(end_pos-1:end_pos-1) /= '\') exit
                end_pos = end_pos + 1_ip
             end do
             if (end_pos > nlen) return
             val_str = cur_buf(start_pos+1:end_pos-1)
             found   = .true.
             return
          else
             end_pos = start_pos
             do while (end_pos <= nlen .and. &
                       cur_buf(end_pos:end_pos) /= ',' .and. &
                       cur_buf(end_pos:end_pos) /= '}' .and. &
                       cur_buf(end_pos:end_pos) /= ']' .and. &
                       cur_buf(end_pos:end_pos) /= ' ' .and. &
                       cur_buf(end_pos:end_pos) /= char(9) .and. &
                       cur_buf(end_pos:end_pos) /= char(10) .and. &
                       cur_buf(end_pos:end_pos) /= char(13))
                end_pos = end_pos + 1_ip
             end do
             val_str = trim(adjustl(cur_buf(start_pos:end_pos-1)))
             found   = .true.
             return
          end if
       end if
    end do
  end subroutine json_find_value_str

  subroutine json_get_string(buffer, path, val, default_val)
    character(len=*), intent(in)  :: buffer, path, default_val
    character(len=*), intent(out) :: val
    character(len=:), allocatable :: s
    logical :: found

    call json_find_value_str(buffer, path, s, found)
    if (found .and. allocated(s)) then
       val = trim(s)
    else
       val = trim(default_val)
    end if
  end subroutine json_get_string

  subroutine json_get_real(buffer, path, val, default_val)
    character(len=*), intent(in)  :: buffer, path
    real(dp),         intent(out) :: val
    real(dp),         intent(in)  :: default_val
    character(len=:), allocatable :: s
    logical :: found
    integer(ip) :: io

    call json_find_value_str(buffer, path, s, found)
    if (found .and. allocated(s)) then
       read(s, *, iostat=io) val
       if (io /= 0_ip) val = default_val
    else
       val = default_val
    end if
  end subroutine json_get_real

  subroutine json_get_int(buffer, path, val, default_val)
    character(len=*), intent(in)  :: buffer, path
    integer(ip),      intent(out) :: val
    integer(ip),      intent(in)  :: default_val
    character(len=:), allocatable :: s
    logical :: found
    integer(ip) :: io

    call json_find_value_str(buffer, path, s, found)
    if (found .and. allocated(s)) then
       read(s, *, iostat=io) val
       if (io /= 0_ip) val = default_val
    else
       val = default_val
    end if
  end subroutine json_get_int

  subroutine json_get_bool(buffer, path, val, default_val)
    character(len=*), intent(in)  :: buffer, path
    logical,          intent(out) :: val
    logical,          intent(in)  :: default_val
    character(len=:), allocatable :: s
    logical :: found

    call json_find_value_str(buffer, path, s, found)
    if (found .and. allocated(s)) then
       if (trim(s) == "true" .or. trim(s) == "TRUE" .or. trim(s) == "1") then
          val = .true.
       else
          val = .false.
       end if
    else
       val = default_val
    end if
  end subroutine json_get_bool

  !-----------------------------------------------------------------------------
  ! Extrait le bloc [...] correspondant au chemin JSON (ex. "obstacles")
  !-----------------------------------------------------------------------------
  subroutine json_find_array_slice(buffer, path, arr_str, found)
    character(len=*),              intent(in)  :: buffer, path
    character(len=:), allocatable, intent(out) :: arr_str
    logical,                       intent(out) :: found

    character(len=:), allocatable :: cur_buf
    character(len=128) :: key, sub_path
    integer(ip) :: p_dot, pos_colon, start_pos, end_pos, depth, nlen
    logical :: in_str

    found    = .false.
    arr_str  = ""
    cur_buf  = buffer
    sub_path = adjustl(trim(path))

    do while (len_trim(sub_path) > 0_ip)
       p_dot = index(sub_path, ".")
       if (p_dot > 0_ip) then
          key      = sub_path(1:p_dot-1)
          sub_path = adjustl(sub_path(p_dot+1:))
       else
          key      = trim(sub_path)
          sub_path = ""
       end if

       pos_colon = find_key_at_top_level(cur_buf, trim(key))
       if (pos_colon <= 0_ip) return

       nlen = len(cur_buf)
       start_pos = pos_colon + 1_ip
       do while (start_pos <= nlen .and. (cur_buf(start_pos:start_pos) == ' ' .or. &
                 cur_buf(start_pos:start_pos) == char(9) .or. &
                 cur_buf(start_pos:start_pos) == char(10) .or. &
                 cur_buf(start_pos:start_pos) == char(13)))
          start_pos = start_pos + 1_ip
       end do
       if (start_pos > nlen) return

       if (len_trim(sub_path) > 0_ip) then
          if (cur_buf(start_pos:start_pos) /= '{' .and. cur_buf(start_pos:start_pos) /= '[') return
          depth   = 1_ip
          end_pos = start_pos + 1_ip
          in_str  = .false.
          do while (end_pos <= nlen .and. depth > 0_ip)
             if (cur_buf(end_pos:end_pos) == '"' .and. cur_buf(end_pos-1:end_pos-1) /= '\') then
                in_str = .not. in_str
             else if (.not. in_str) then
                if (cur_buf(end_pos:end_pos) == '{' .or. cur_buf(end_pos:end_pos) == '[') depth = depth + 1_ip
                if (cur_buf(end_pos:end_pos) == '}' .or. cur_buf(end_pos:end_pos) == ']') depth = depth - 1_ip
             end if
             end_pos = end_pos + 1_ip
          end do
          cur_buf = cur_buf(start_pos:end_pos-1)
       else
          if (cur_buf(start_pos:start_pos) /= '[') return
          depth   = 1_ip
          end_pos = start_pos + 1_ip
          in_str  = .false.
          do while (end_pos <= nlen .and. depth > 0_ip)
             if (cur_buf(end_pos:end_pos) == '"' .and. cur_buf(end_pos-1:end_pos-1) /= '\') then
                in_str = .not. in_str
             else if (.not. in_str) then
                if (cur_buf(end_pos:end_pos) == '[') depth = depth + 1_ip
                if (cur_buf(end_pos:end_pos) == ']') depth = depth - 1_ip
             end if
             end_pos = end_pos + 1_ip
          end do
          arr_str = cur_buf(start_pos:end_pos-1)
          found   = .true.
          return
       end if
    end do
  end subroutine json_find_array_slice

  !-----------------------------------------------------------------------------
  ! Extrait les objets { ... } de premier niveau contenus dans arr_str ([ ... ])
  !-----------------------------------------------------------------------------
  subroutine json_extract_objects(arr_str, objs, n_objs)
    character(len=*),              intent(in)  :: arr_str
    character(len=:), allocatable, intent(out) :: objs(:)
    integer(ip),                   intent(out) :: n_objs

    integer(ip) :: i, depth, obj_start, max_len, count_pass, nlen
    logical :: in_str

    n_objs  = 0_ip
    max_len = 1_ip
    nlen    = len(arr_str)

    do count_pass = 1_ip, 2_ip
       if (count_pass == 2_ip) then
          if (n_objs == 0_ip) then
             allocate(character(len=1) :: objs(0))
             return
          end if
          allocate(character(len=max_len) :: objs(n_objs))
          objs = ""
       end if

       n_objs    = 0_ip
       depth     = 0_ip
       in_str    = .false.
       obj_start = 0_ip
       do i = 1_ip, nlen
          if (arr_str(i:i) == '"') then
             if (i == 1_ip) then
                in_str = .not. in_str
             else if (arr_str(i-1:i-1) /= '\') then
                in_str = .not. in_str
             end if
          else if (.not. in_str) then
             if (arr_str(i:i) == '{') then
                if (depth == 0_ip) obj_start = i
                depth = depth + 1_ip
             else if (arr_str(i:i) == '}') then
                depth = depth - 1_ip
                if (depth == 0_ip .and. obj_start > 0_ip) then
                   n_objs = n_objs + 1_ip
                   if (count_pass == 1_ip) then
                      max_len = max(max_len, i - obj_start + 1_ip)
                   else
                      objs(n_objs) = arr_str(obj_start:i)
                   end if
                   obj_start = 0_ip
                end if
             end if
          end if
       end do
    end do
  end subroutine json_extract_objects

  !-----------------------------------------------------------------------------
  ! Extrait un tableau de réels dp depuis arr_str ([ v1, v2, ... ])
  !-----------------------------------------------------------------------------
  subroutine json_extract_real_array(arr_str, vals, n_vals)
    character(len=*),      intent(in)  :: arr_str
    real(dp), allocatable, intent(out) :: vals(:)
    integer(ip),           intent(out) :: n_vals

    integer(ip) :: i, s_idx, tok_start, pass_idx, ios
    character(len=64) :: tok
    real(dp) :: tmp

    n_vals = 0_ip
    s_idx  = len_trim(arr_str)

    do pass_idx = 1_ip, 2_ip
       if (pass_idx == 2_ip) allocate(vals(n_vals))
       n_vals = 0_ip
       i = 1_ip
       do while (i <= s_idx)
          do while (i <= s_idx .and. (arr_str(i:i) == '[' .or. arr_str(i:i) == ']' .or. &
                    arr_str(i:i) == ',' .or. arr_str(i:i) == ' ' .or. arr_str(i:i) == char(9) .or. &
                    arr_str(i:i) == char(10) .or. arr_str(i:i) == char(13)))
             i = i + 1_ip
          end do
          if (i > s_idx) exit
          tok_start = i
          do while (i <= s_idx .and. arr_str(i:i) /= ',' .and. arr_str(i:i) /= ']' .and. &
                    arr_str(i:i) /= ' ' .and. arr_str(i:i) /= char(9) .and. &
                    arr_str(i:i) /= char(10) .and. arr_str(i:i) /= char(13))
             i = i + 1_ip
          end do
          tok = arr_str(tok_start:i-1)
          read(tok, *, iostat=ios) tmp
          if (ios == 0_ip) then
             n_vals = n_vals + 1_ip
             if (pass_idx == 2_ip) vals(n_vals) = tmp
          end if
       end do
       if (n_vals == 0_ip) then
          allocate(vals(0))
          return
       end if
    end do
  end subroutine json_extract_real_array

end module module_json
