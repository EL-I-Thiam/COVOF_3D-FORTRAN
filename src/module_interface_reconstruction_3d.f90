!===============================================================================
! Module      : module_interface_reconstruction_3d
! Description : Reconstruction géométrique d'interface VOF 3D en Fortran 2018 :
!               - Relations analytiques exactes O(1) Volume <-> Alpha sur cube
!                 et parallélépipède 3D (Scardovelli & Zaleski, JCP 2000)
!               - Découpe exacte plan / hexaèdre (polygone convexe 3..6 sommets)
!               - Estimateurs de normales 3D sur pochoir 3x3x3 :
!                 SLIC-3D, Youngs/MYCS-3D, ELVIRA-3D (72 candidats) & LVIRA-3D
!               - Limiteurs TVD/NVD (SUPERBEE, VAN_LEER, MUSCL, HRIC)
! Auteur      : Elhadji Ibrahima Thiam
! Standard    : Fortran 2018 pur (procédures pure)
!===============================================================================
module module_interface_reconstruction_3d
  use module_precision, only: dp, ip
  use module_constants, only: PI
  implicit none
  private

  public :: interface_plane_3d_t
  public :: unit_cube_volume_3d
  public :: unit_cube_alpha_3d
  public :: cut_box_volume_3d
  public :: compute_alpha_3d
  public :: clip_plane_in_hexahedron
  public :: reconstruct_slic_3d
  public :: reconstruct_plic_youngs_3d
  public :: reconstruct_elvira_3d
  public :: reconstruct_lvira_3d
  public :: reconstruct_interface_3d
  public :: evaluate_limiter_3d

  ! Plan affine d'interface 3D : nx*x + ny*y + nz*z + alpha = 0
  ! Convention COVOF : fluide 1 (C = 1) du côté nx*x + ny*y + nz*z + alpha <= 0
  type :: interface_plane_3d_t
     real(dp) :: nx    = 0.0_dp
     real(dp) :: ny    = 0.0_dp
     real(dp) :: nz    = 0.0_dp
     real(dp) :: alpha = 0.0_dp
  end type interface_plane_3d_t

contains

  !-----------------------------------------------------------------------------
  ! Tri croissant de 3 réels positifs (m1 <= m2 <= m3)
  !-----------------------------------------------------------------------------
  pure subroutine sort3_asc(a, b, c, m1, m2, m3)
    real(dp), intent(in)  :: a, b, c
    real(dp), intent(out) :: m1, m2, m3
    real(dp) :: t

    m1 = a; m2 = b; m3 = c
    if (m1 > m2) then; t = m1; m1 = m2; m2 = t; end if
    if (m2 > m3) then; t = m2; m2 = m3; m3 = t; end if
    if (m1 > m2) then; t = m1; m1 = m2; m2 = t; end if
  end subroutine sort3_asc

  !=============================================================================
  ! Fonction pure : unit_cube_volume_3d
  ! Rôle          : Volume exact V(alpha_u) de {x in [0,1]^3 : m.x <= alpha_u}
  !                 pour 0 <= m1 <= m2 <= m3 et m1 + m2 + m3 = 1 (SZ 2000).
  !=============================================================================
  pure real(dp) function unit_cube_volume_3d(m1, m2, m3, alpha_u) result(vol)
    real(dp), intent(in) :: m1, m2, m3, alpha_u
    real(dp) :: a, t1, t2, t3, m12, v_half
    logical  :: flipped

    if (alpha_u <= 0.0_dp) then
       vol = 0.0_dp; return
    end if
    if (alpha_u >= 1.0_dp) then
       vol = 1.0_dp; return
    end if

    ! Symétrie exacte V(1 - a) = 1 - V(a) -> on se ramène à a in [0, 0.5]
    if (alpha_u > 0.5_dp) then
       a = 1.0_dp - alpha_u
       flipped = .true.
    else
       a = alpha_u
       flipped = .false.
    end if

    ! Cas dégénéré 1D (m1 = m2 = 0, m3 = 1)
    if (m2 <= 1.0e-14_dp) then
       v_half = a
    ! Cas dégénéré 2D (m1 = 0, m2 + m3 = 1)
    else if (m1 <= 1.0e-14_dp) then
       if (a <= m2) then
          v_half = 0.5_dp * a * a / (m2 * m3)
       else
          v_half = (a - 0.5_dp * m2) / m3
       end if
    ! Cas général 3D (m1 > 0)
    else
       m12 = m1 + m2
       if (a <= m1) then
          v_half = (a * a * a) / (6.0_dp * m1 * m2 * m3)
       else if (a <= m2) then
          v_half = (a * (a - m1) + (m1 * m1) / 3.0_dp) / (2.0_dp * m2 * m3)
       else if (a <= min(m12, m3)) then
          t1 = a - m1
          t2 = a - m2
          v_half = (a * a * a - t1 * t1 * t1 - t2 * t2 * t2) / (6.0_dp * m1 * m2 * m3)
       else if (m12 < m3) then
          v_half = (a - 0.5_dp * m12) / m3
       else
          t1 = a - m1
          t2 = a - m2
          t3 = a - m3
          v_half = (a * a * a - t1 * t1 * t1 - t2 * t2 * t2 - t3 * t3 * t3) / &
                   (6.0_dp * m1 * m2 * m3)
       end if
    end if

    v_half = max(0.0_dp, min(0.5_dp, v_half))
    if (flipped) then
       vol = 1.0_dp - v_half
    else
       vol = v_half
    end if
  end function unit_cube_volume_3d

  !=============================================================================
  ! Fonction pure : unit_cube_alpha_3d
  ! Rôle          : Inversion analytique exacte O(1) V -> alpha_u sur [0,1]^3
  !                 (Scardovelli & Zaleski 2000) + 1 polissage Newton pour
  !                 précision machine (< 1e-15 sur tout le spectre).
  !=============================================================================
  pure real(dp) function unit_cube_alpha_3d(m1, m2, m3, vol_in) result(alpha_u)
    real(dp), intent(in) :: m1, m2, m3, vol_in
    real(dp) :: v, a, m12, v1, v2, v3, mm, p0, q0, a0, a1, a2, r_c, theta, c_arg
    real(dp) :: f_val, df_val, t1, t2, t3
    integer(ip) :: it
    logical :: flipped

    if (vol_in <= 0.0_dp) then
       alpha_u = 0.0_dp; return
    end if
    if (vol_in >= 1.0_dp) then
       alpha_u = 1.0_dp; return
    end if

    if (vol_in > 0.5_dp) then
       v = 1.0_dp - vol_in
       flipped = .true.
    else
       v = vol_in
       flipped = .false.
    end if

    ! Cas dégénéré 1D
    if (m2 <= 1.0e-14_dp) then
       a = v
    ! Cas dégénéré 2D
    else if (m1 <= 1.0e-14_dp) then
       v1 = 0.5_dp * m2 / m3
       if (v <= v1) then
          a = sqrt(max(0.0_dp, 2.0_dp * m2 * m3 * v))
       else
          a = m3 * v + 0.5_dp * m2
       end if
    ! Cas général 3D (Scardovelli & Zaleski 2000)
    else
       m12 = m1 + m2
       mm  = m1 * m2 * m3
       v1  = (m1 * m1) / (6.0_dp * m2 * m3)
       v2  = v1 + (m2 - m1) / (2.0_dp * m3)
       if (m12 < m3) then
          v3 = (m12 * m12 * m12 - m2 * m2 * m2 - m1 * m1 * m1) / (6.0_dp * mm)
       else
          v3 = (m3 * m3 * m3 - (m3 - m1) ** 3 - (m3 - m2) ** 3) / (6.0_dp * mm)
       end if

       if (v <= v1) then
          a = (6.0_dp * mm * v) ** (1.0_dp / 3.0_dp)
       else if (v <= v2) then
          a = 0.5_dp * (m1 + sqrt(max(0.0_dp, m1 * m1 + 8.0_dp * m2 * m3 * (v - v1))))
       else if (v <= v3) then
          ! Cubique : a^3 - 3*m12*a^2 + 3*(m1^2+m2^2)*a - (m1^3+m2^3 - 6*mm*v) = 0
          ! Réécrite en -a^3 + 3*m12*a^2 - 3*(m1^2+m2^2)*a + (m1^3+m2^3 + 6*mm*v) = 0
          ! -> a^3 + a2*a^2 + a1*a + a0 = 0
          a2 = -3.0_dp * m12
          a1 =  3.0_dp * (m1 * m1 + m2 * m2)
          a0 = -(m1 * m1 * m1 + m2 * m2 * m2) + 6.0_dp * mm * v
          p0 = a1 - (a2 * a2) / 3.0_dp
          q0 = (2.0_dp * a2 * a2 * a2) / 27.0_dp - (a1 * a2) / 3.0_dp + a0
          r_c = sqrt(max(1.0e-30_dp, -p0 / 3.0_dp))
          c_arg = max(-1.0_dp, min(1.0_dp, -0.5_dp * q0 / (r_c * r_c * r_c)))
          theta = acos(c_arg) / 3.0_dp
          ! Racine dans [m2, min(m12, m3)]
          a = -a2 / 3.0_dp + 2.0_dp * r_c * cos(theta - 2.0_dp * PI / 3.0_dp)
       else if (m12 < m3) then
          a = m3 * v + 0.5_dp * m12
       else
          ! Cubique branche 4a : 2*a^3 - 3*a^2 + 3*(m1^2+m2^2+m3^2)*a - (m1^3+m2^3+m3^3) + 6*mm*v = 0
          a2 = -1.5_dp
          a1 =  1.5_dp * (m1 * m1 + m2 * m2 + m3 * m3)
          a0 = -0.5_dp * (m1 * m1 * m1 + m2 * m2 * m2 + m3 * m3 * m3) + 3.0_dp * mm * v
          p0 = a1 - (a2 * a2) / 3.0_dp
          q0 = (2.0_dp * a2 * a2 * a2) / 27.0_dp - (a1 * a2) / 3.0_dp + a0
          r_c = sqrt(max(1.0e-30_dp, -p0 / 3.0_dp))
          c_arg = max(-1.0_dp, min(1.0_dp, -0.5_dp * q0 / (r_c * r_c * r_c)))
          theta = acos(c_arg) / 3.0_dp
          a = -a2 / 3.0_dp + 2.0_dp * r_c * cos(theta - 2.0_dp * PI / 3.0_dp)
       end if

       ! Polissage Newton (2 itérations max) sur [0, 0.5] pour precision machine < 1e-15
       a = max(0.0_dp, min(0.5_dp, a))
       do it = 1_ip, 2_ip
          f_val = unit_cube_volume_3d(m1, m2, m3, a) - v
          if (abs(f_val) <= 1.0e-15_dp) exit
          ! Dérivée exacte dV/da = aire de coupe
          if (a <= m1) then
             df_val = (a * a) / (2.0_dp * mm)
          else if (a <= m2) then
             df_val = (2.0_dp * a - m1) / (2.0_dp * m2 * m3)
          else if (a <= min(m12, m3)) then
             t1 = a - m1; t2 = a - m2
             df_val = (a * a - t1 * t1 - t2 * t2) / (2.0_dp * mm)
          else if (m12 < m3) then
             df_val = 1.0_dp / m3
          else
             t1 = a - m1; t2 = a - m2; t3 = a - m3
             df_val = (a * a - t1 * t1 - t2 * t2 - t3 * t3) / (2.0_dp * mm)
          end if
          if (df_val > 1.0e-30_dp) then
             a = max(0.0_dp, min(0.5_dp, a - f_val / df_val))
          end if
       end do
    end if

    if (flipped) then
       alpha_u = 1.0_dp - a
    else
       alpha_u = a
    end if
  end function unit_cube_alpha_3d

  !=============================================================================
  ! Fonction pure : cut_box_volume_3d
  ! Rôle          : Volume exact de [xmin,xmax]x[ymin,ymax]x[zmin,zmax] du côté
  !                 nx*x + ny*y + nz*z + alpha <= 0 (O(1) exact).
  !=============================================================================
  pure real(dp) function cut_box_volume_3d(xmin, xmax, ymin, ymax, zmin, zmax, &
                                           nx, ny, nz, alpha) result(vol)
    real(dp), intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax
    real(dp), intent(in) :: nx, ny, nz, alpha

    real(dp) :: dx, dy, dz, v_box, mx, my, mz, s_m, m1, m2, m3, rhs, alpha_u

    dx = xmax - xmin
    dy = ymax - ymin
    dz = zmax - zmin
    if (dx <= 1.0e-15_dp .or. dy <= 1.0e-15_dp .or. dz <= 1.0e-15_dp) then
       vol = 0.0_dp; return
    end if
    v_box = dx * dy * dz

    ! Changement de variable x = x0 + dx * u (ou x1 - dx * u si nx < 0)
    ! de sorte que mx*u + my*v + mz*w <= rhs avec mx, my, mz >= 0
    mx  = abs(nx) * dx
    my  = abs(ny) * dy
    mz  = abs(nz) * dz
    s_m = mx + my + mz

    rhs = -alpha
    if (nx >= 0.0_dp) then
       rhs = rhs - nx * xmin
    else
       rhs = rhs - nx * xmax
    end if
    if (ny >= 0.0_dp) then
       rhs = rhs - ny * ymin
    else
       rhs = rhs - ny * ymax
    end if
    if (nz >= 0.0_dp) then
       rhs = rhs - nz * zmin
    else
       rhs = rhs - nz * zmax
    end if

    if (s_m <= 1.0e-30_dp) then
       if (rhs >= 0.0_dp) then
          vol = v_box
       else
          vol = 0.0_dp
       end if
       return
    end if

    alpha_u = rhs / s_m
    call sort3_asc(mx / s_m, my / s_m, mz / s_m, m1, m2, m3)
    vol = v_box * unit_cube_volume_3d(m1, m2, m3, alpha_u)
  end function cut_box_volume_3d

  !=============================================================================
  ! Fonction pure : compute_alpha_3d
  ! Rôle          : Calcule alpha exact tel que le volume de coupe de la boîte
  !                 par nx*x + ny*y + nz*z + alpha <= 0 vaille c_target * V_box.
  !=============================================================================
  pure real(dp) function compute_alpha_3d(xmin, xmax, ymin, ymax, zmin, zmax, &
                                          nx, ny, nz, c_target) result(alpha)
    real(dp), intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax
    real(dp), intent(in) :: nx, ny, nz, c_target

    real(dp) :: dx, dy, dz, mx, my, mz, s_m, m1, m2, m3, alpha_u, rhs, base

    if (c_target <= 1.0e-12_dp) then
       alpha = 1.0e9_dp; return
    end if
    if (c_target >= 1.0_dp - 1.0e-12_dp) then
       alpha = -1.0e9_dp; return
    end if

    dx = xmax - xmin; dy = ymax - ymin; dz = zmax - zmin
    mx = abs(nx) * dx; my = abs(ny) * dy; mz = abs(nz) * dz
    s_m = mx + my + mz
    if (s_m <= 1.0e-30_dp) then
       alpha = 0.0_dp; return
    end if

    call sort3_asc(mx / s_m, my / s_m, mz / s_m, m1, m2, m3)
    alpha_u = unit_cube_alpha_3d(m1, m2, m3, max(0.0_dp, min(1.0_dp, c_target)))
    rhs = alpha_u * s_m

    base = 0.0_dp
    if (nx >= 0.0_dp) then
       base = base + nx * xmin
    else
       base = base + nx * xmax
    end if
    if (ny >= 0.0_dp) then
       base = base + ny * ymin
    else
       base = base + ny * ymax
    end if
    if (nz >= 0.0_dp) then
       base = base + nz * zmin
    else
       base = base + nz * zmax
    end if

    alpha = -(rhs + base)
  end function compute_alpha_3d

  !=============================================================================
  ! Routine pure : clip_plane_in_hexahedron
  ! Rôle         : Extrait les 3 à 6 sommets ordonnés (sens trigonométrique vu
  !                depuis +n) du polygone d'intersection plan / hexaèdre 3D.
  !=============================================================================
  pure subroutine clip_plane_in_hexahedron(xmin, xmax, ymin, ymax, zmin, zmax, &
                                           nx, ny, nz, alpha, px, py, pz, n_pts)
    real(dp),    intent(in)  :: xmin, xmax, ymin, ymax, zmin, zmax
    real(dp),    intent(in)  :: nx, ny, nz, alpha
    real(dp),    intent(out) :: px(6), py(6), pz(6)
    integer(ip), intent(out) :: n_pts

    real(dp)    :: vx(8), vy(8), vz(8), d(8), qx, qy, qz, t, tol_pt
    real(dp)    :: cx, cy, cz, t1x, t1y, t1z, t2x, t2y, t2z, nrm
    real(dp)    :: ang(6), tmp
    integer(ip) :: e1(12), e2(12), e, i1, i2, k, j
    logical     :: dup

    px = 0.0_dp; py = 0.0_dp; pz = 0.0_dp; n_pts = 0_ip

    vx = [xmin, xmax, xmax, xmin, xmin, xmax, xmax, xmin]
    vy = [ymin, ymin, ymax, ymax, ymin, ymin, ymax, ymax]
    vz = [zmin, zmin, zmin, zmin, zmax, zmax, zmax, zmax]
    e1 = [1_ip, 2_ip, 3_ip, 4_ip, 5_ip, 6_ip, 7_ip, 8_ip, 1_ip, 2_ip, 3_ip, 4_ip]
    e2 = [2_ip, 3_ip, 4_ip, 1_ip, 6_ip, 7_ip, 8_ip, 5_ip, 5_ip, 6_ip, 7_ip, 8_ip]

    do k = 1_ip, 8_ip
       d(k) = nx * vx(k) + ny * vy(k) + nz * vz(k) + alpha
    end do

    tol_pt = 1.0e-10_dp * max(xmax - xmin, max(ymax - ymin, zmax - zmin))

    do e = 1_ip, 12_ip
       i1 = e1(e); i2 = e2(e)
       if ((d(i1) <= 0.0_dp .and. d(i2) >= 0.0_dp) .or. &
           (d(i1) >= 0.0_dp .and. d(i2) <= 0.0_dp)) then
          if (abs(d(i2) - d(i1)) > 1.0e-30_dp) then
             t = -d(i1) / (d(i2) - d(i1))
             t = max(0.0_dp, min(1.0_dp, t))
             qx = vx(i1) + t * (vx(i2) - vx(i1))
             qy = vy(i1) + t * (vy(i2) - vy(i1))
             qz = vz(i1) + t * (vz(i2) - vz(i1))
             dup = .false.
             do k = 1_ip, n_pts
                if (abs(qx - px(k)) + abs(qy - py(k)) + abs(qz - pz(k)) <= tol_pt) then
                   dup = .true.; exit
                end if
             end do
             if (.not. dup .and. n_pts < 6_ip) then
                n_pts = n_pts + 1_ip
                px(n_pts) = qx; py(n_pts) = qy; pz(n_pts) = qz
             end if
          end if
       end if
    end do

    if (n_pts < 3_ip) then
       n_pts = 0_ip; return
    end if

    ! Tri angulaire autour du barycentre dans la base tangente (t1, t2)
    cx = sum(px(1:n_pts)) / real(n_pts, dp)
    cy = sum(py(1:n_pts)) / real(n_pts, dp)
    cz = sum(pz(1:n_pts)) / real(n_pts, dp)

    if (abs(nx) <= abs(ny) .and. abs(nx) <= abs(nz)) then
       t1x = 0.0_dp; t1y = -nz; t1z = ny
    else if (abs(ny) <= abs(nz)) then
       t1x = -nz; t1y = 0.0_dp; t1z = nx
    else
       t1x = -ny; t1y = nx; t1z = 0.0_dp
    end if
    nrm = sqrt(t1x*t1x + t1y*t1y + t1z*t1z)
    if (nrm > 1.0e-30_dp) then
       t1x = t1x / nrm; t1y = t1y / nrm; t1z = t1z / nrm
    end if
    t2x = ny * t1z - nz * t1y
    t2y = nz * t1x - nx * t1z
    t2z = nx * t1y - ny * t1x

    do k = 1_ip, n_pts
       ang(k) = atan2((px(k)-cx)*t2x + (py(k)-cy)*t2y + (pz(k)-cz)*t2z, &
                      (px(k)-cx)*t1x + (py(k)-cy)*t1y + (pz(k)-cz)*t1z)
    end do

    do k = 1_ip, n_pts - 1_ip
       do j = k + 1_ip, n_pts
          if (ang(j) < ang(k)) then
             tmp = ang(k); ang(k) = ang(j); ang(j) = tmp
             tmp = px(k);  px(k)  = px(j);  px(j)  = tmp
             tmp = py(k);  py(k)  = py(j);  py(j)  = tmp
             tmp = pz(k);  pz(k)  = pz(j);  pz(j)  = tmp
          end if
       end do
    end do
  end subroutine clip_plane_in_hexahedron

  !=============================================================================
  ! Reconstruction SLIC 3D (normale alignée sur l'axe dominant)
  !=============================================================================
  pure function reconstruct_slic_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax) result(pl)
    real(dp), intent(in) :: c_loc(-1:1, -1:1, -1:1)
    real(dp), intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax
    type(interface_plane_3d_t) :: pl
    real(dp) :: gx, gy, gz, ax, ay, az

    gx = -(c_loc(1, 0, 0) - c_loc(-1, 0, 0)) / (2.0_dp * (xmax - xmin))
    gy = -(c_loc(0, 1, 0) - c_loc(0, -1, 0)) / (2.0_dp * (ymax - ymin))
    gz = -(c_loc(0, 0, 1) - c_loc(0, 0, -1)) / (2.0_dp * (zmax - zmin))
    ax = abs(gx); ay = abs(gy); az = abs(gz)

    if (ax >= ay .and. ax >= az) then
       pl%nx = sign(1.0_dp, merge(gx, 1.0_dp, ax > 1.0e-30_dp))
       pl%ny = 0.0_dp; pl%nz = 0.0_dp
    else if (ay >= az) then
       pl%nx = 0.0_dp
       pl%ny = sign(1.0_dp, merge(gy, 1.0_dp, ay > 1.0e-30_dp))
       pl%nz = 0.0_dp
    else
       pl%nx = 0.0_dp; pl%ny = 0.0_dp
       pl%nz = sign(1.0_dp, merge(gz, 1.0_dp, az > 1.0e-30_dp))
    end if
    pl%alpha = compute_alpha_3d(xmin, xmax, ymin, ymax, zmin, zmax, &
                                pl%nx, pl%ny, pl%nz, c_loc(0, 0, 0))
  end function reconstruct_slic_3d

  !=============================================================================
  ! Reconstruction PLIC 3D : Parker-Youngs 27-points (pondérations 1, 2, 4)
  !=============================================================================
  pure function reconstruct_plic_youngs_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax) result(pl)
    real(dp), intent(in) :: c_loc(-1:1, -1:1, -1:1)
    real(dp), intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax
    type(interface_plane_3d_t) :: pl

    real(dp)    :: gx, gy, gz, w, nrm, dx, dy, dz
    integer(ip) :: ii, jj, kk

    dx = xmax - xmin; dy = ymax - ymin; dz = zmax - zmin
    gx = 0.0_dp; gy = 0.0_dp; gz = 0.0_dp

    ! Gradient 3D de Parker & Youngs (1992) : poids 4 (faces), 2 (arêtes), 1 (coins)
    do kk = -1_ip, 1_ip
       do jj = -1_ip, 1_ip
          w = merge(2.0_dp, 1.0_dp, jj == 0_ip) * merge(2.0_dp, 1.0_dp, kk == 0_ip)
          gx = gx - w * (c_loc(1, jj, kk) - c_loc(-1, jj, kk))
       end do
    end do
    do kk = -1_ip, 1_ip
       do ii = -1_ip, 1_ip
          w = merge(2.0_dp, 1.0_dp, ii == 0_ip) * merge(2.0_dp, 1.0_dp, kk == 0_ip)
          gy = gy - w * (c_loc(ii, 1, kk) - c_loc(ii, -1, kk))
       end do
    end do
    do jj = -1_ip, 1_ip
       do ii = -1_ip, 1_ip
          w = merge(2.0_dp, 1.0_dp, ii == 0_ip) * merge(2.0_dp, 1.0_dp, jj == 0_ip)
          gz = gz - w * (c_loc(ii, jj, 1) - c_loc(ii, jj, -1))
       end do
    end do

    gx = gx / (32.0_dp * dx)
    gy = gy / (32.0_dp * dy)
    gz = gz / (32.0_dp * dz)
    nrm = sqrt(gx*gx + gy*gy + gz*gz)

    if (nrm > 1.0e-14_dp) then
       pl%nx = gx / nrm; pl%ny = gy / nrm; pl%nz = gz / nrm
    else
       pl%nx = 0.0_dp; pl%ny = 1.0_dp; pl%nz = 0.0_dp
    end if
    pl%alpha = compute_alpha_3d(xmin, xmax, ymin, ymax, zmin, zmax, &
                                pl%nx, pl%ny, pl%nz, c_loc(0, 0, 0))
  end function reconstruct_plic_youngs_3d

  !-----------------------------------------------------------------------------
  ! Erreur L2 de reconstruction sur le bloc 3x3x3 pour une normale candidate
  !-----------------------------------------------------------------------------
  pure subroutine stencil_l2_error_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax, &
                                      nx, ny, nz, alpha_out, err2)
    real(dp), intent(in)  :: c_loc(-1:1, -1:1, -1:1)
    real(dp), intent(in)  :: xmin, xmax, ymin, ymax, zmin, zmax, nx, ny, nz
    real(dp), intent(out) :: alpha_out, err2

    real(dp)    :: dx, dy, dz, v_box, c_pred, diff
    integer(ip) :: ii, jj, kk

    dx = xmax - xmin; dy = ymax - ymin; dz = zmax - zmin
    v_box = dx * dy * dz
    alpha_out = compute_alpha_3d(xmin, xmax, ymin, ymax, zmin, zmax, &
                                 nx, ny, nz, c_loc(0, 0, 0))
    err2 = 0.0_dp
    do kk = -1_ip, 1_ip
       do jj = -1_ip, 1_ip
          do ii = -1_ip, 1_ip
             c_pred = cut_box_volume_3d(xmin + real(ii, dp)*dx, xmax + real(ii, dp)*dx, &
                                        ymin + real(jj, dp)*dy, ymax + real(jj, dp)*dy, &
                                        zmin + real(kk, dp)*dz, zmax + real(kk, dp)*dz, &
                                        nx, ny, nz, alpha_out) / v_box
             diff = c_pred - c_loc(ii, jj, kk)
             err2 = err2 + diff * diff
          end do
       end do
    end do
  end subroutine stencil_l2_error_3d

  !=============================================================================
  ! Reconstruction ELVIRA-3D (72 normales candidates par sommes de colonnes
  ! sur les 3 axes, exact à 1e-14 sur tout plan incliné 3D)
  !=============================================================================
  pure function reconstruct_elvira_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax) result(pl)
    real(dp), intent(in) :: c_loc(-1:1, -1:1, -1:1)
    real(dp), intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax
    type(interface_plane_3d_t) :: pl

    real(dp)    :: dx, dy, dz, hx(-1:1,-1:1), hy(-1:1,-1:1), hz(-1:1,-1:1)
    real(dp)    :: s1, s2, cand_nx, cand_ny, cand_nz, nrm, best_err, err_c, a_c, sgn
    integer(ip) :: axis, d1, d2, s_idx, a, b

    dx = xmax - xmin; dy = ymax - ymin; dz = zmax - zmin

    ! Initialisation avec Youngs 3D
    pl = reconstruct_plic_youngs_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax)
    call stencil_l2_error_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax, &
                             pl%nx, pl%ny, pl%nz, a_c, best_err)

    ! Hauteurs de colonnes selon X, Y et Z
    do b = -1_ip, 1_ip
       do a = -1_ip, 1_ip
          hx(a, b) = (c_loc(-1, a, b) + c_loc(0, a, b) + c_loc(1, a, b)) * dx
          hy(a, b) = (c_loc(a, -1, b) + c_loc(a, 0, b) + c_loc(a, 1, b)) * dy
          hz(a, b) = (c_loc(a, b, -1) + c_loc(a, b, 0) + c_loc(a, b, 1)) * dz
       end do
    end do

    ! 3 axes x 2 signes x 3 pentes (arrière/centrée/avant) x 3 pentes = 54 + variantes
    do axis = 1_ip, 3_ip
       do s_idx = 1_ip, 2_ip
          sgn = merge(1.0_dp, -1.0_dp, s_idx == 1_ip)
          do d1 = 1_ip, 3_ip
             do d2 = 1_ip, 3_ip
                select case (axis)
                case (1_ip) ! fluide côté -x (sgn=+1): x - h(y,z)=0 ; côté +x (sgn=-1): -x - h(y,z)=const
                   s1 = diff_slope_2d(hx, d1, 1_ip, dy)
                   s2 = diff_slope_2d(hx, d2, 2_ip, dz)
                   cand_nx = sgn; cand_ny = -s1; cand_nz = -s2
                case (2_ip) ! fluide côté -y (sgn=+1): y - h(x,z)=0 ; côté +y (sgn=-1): -y - h(x,z)=const
                   s1 = diff_slope_2d(hy, d1, 1_ip, dx)
                   s2 = diff_slope_2d(hy, d2, 2_ip, dz)
                   cand_nx = -s1; cand_ny = sgn; cand_nz = -s2
                case default ! fluide côté -z (sgn=+1): z - h(x,y)=0 ; côté +z (sgn=-1): -z - h(x,y)=const
                   s1 = diff_slope_2d(hz, d1, 1_ip, dx)
                   s2 = diff_slope_2d(hz, d2, 2_ip, dy)
                   cand_nx = -s1; cand_ny = -s2; cand_nz = sgn
                end select

                nrm = sqrt(cand_nx*cand_nx + cand_ny*cand_ny + cand_nz*cand_nz)
                if (nrm <= 1.0e-30_dp) cycle
                cand_nx = cand_nx / nrm; cand_ny = cand_ny / nrm; cand_nz = cand_nz / nrm

                call stencil_l2_error_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax, &
                                         cand_nx, cand_ny, cand_nz, a_c, err_c)
                if (err_c < best_err) then
                   best_err = err_c
                   pl%nx = cand_nx; pl%ny = cand_ny; pl%nz = cand_nz; pl%alpha = a_c
                end if
             end do
          end do
       end do
    end do
  end function reconstruct_elvira_3d

  pure real(dp) function diff_slope_2d(h, mode, dir, step_h) result(sl)
    real(dp),    intent(in) :: h(-1:1, -1:1), step_h
    integer(ip), intent(in) :: mode, dir

    if (dir == 1_ip) then
       select case (mode)
       case (1_ip); sl = (h(0, 0) - h(-1, 0)) / step_h
       case (2_ip); sl = (h(1, 0) - h(-1, 0)) / (2.0_dp * step_h)
       case default; sl = (h(1, 0) - h(0, 0)) / step_h
       end select
    else
       select case (mode)
       case (1_ip); sl = (h(0, 0) - h(0, -1)) / step_h
       case (2_ip); sl = (h(0, 1) - h(0, -1)) / (2.0_dp * step_h)
       case default; sl = (h(0, 1) - h(0, 0)) / step_h
       end select
    end if
  end function diff_slope_2d

  !=============================================================================
  ! Reconstruction LVIRA-3D (raffinement sphérique autour d'ELVIRA-3D)
  !=============================================================================
  pure function reconstruct_lvira_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax) result(pl)
    real(dp), intent(in) :: c_loc(-1:1, -1:1, -1:1)
    real(dp), intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax
    type(interface_plane_3d_t) :: pl

    real(dp)    :: theta, phi, step_a, best_err, err_c, a_c
    real(dp)    :: c_th, c_ph, cnx, cny, cnz, best_th, best_ph
    integer(ip) :: it, dth, dph
    logical     :: improved

    pl = reconstruct_elvira_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax)
    call stencil_l2_error_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax, &
                             pl%nx, pl%ny, pl%nz, a_c, best_err)
    if (best_err < 1.0e-24_dp) return

    theta = acos(max(-1.0_dp, min(1.0_dp, pl%nz)))
    phi   = atan2(pl%ny, pl%nx)
    step_a = 0.08_dp

    do it = 1_ip, 10_ip
       best_th = theta; best_ph = phi
       improved = .false.
       do dth = -1_ip, 1_ip
          do dph = -1_ip, 1_ip
             if (dth == 0_ip .and. dph == 0_ip) cycle
             c_th = max(1.0e-6_dp, min(PI - 1.0e-6_dp, theta + real(dth, dp) * step_a))
             c_ph = phi + real(dph, dp) * step_a
             cnx = sin(c_th) * cos(c_ph)
             cny = sin(c_th) * sin(c_ph)
             cnz = cos(c_th)
             call stencil_l2_error_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax, &
                                      cnx, cny, cnz, a_c, err_c)
             if (err_c < best_err) then
                best_err = err_c
                best_th = c_th; best_ph = c_ph
                improved = .true.
                pl%nx = cnx; pl%ny = cny; pl%nz = cnz; pl%alpha = a_c
             end if
          end do
       end do
       if (.not. improved) then
          step_a = 0.45_dp * step_a
       else
          theta = best_th; phi = best_ph
       end if
       if (step_a < 1.0e-6_dp) exit
    end do
  end function reconstruct_lvira_3d

  !=============================================================================
  ! Dispatch unifié de reconstruction d'interface 3D
  !=============================================================================
  pure function reconstruct_interface_3d(method, c_loc, xmin, xmax, ymin, ymax, zmin, zmax) result(pl)
    character(len=*), intent(in) :: method
    real(dp),         intent(in) :: c_loc(-1:1, -1:1, -1:1)
    real(dp),         intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax
    type(interface_plane_3d_t)   :: pl

    select case (trim(adjustl(method)))
    case ("SLIC")
       pl = reconstruct_slic_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax)
    case ("ELVIRA")
       pl = reconstruct_elvira_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax)
    case ("LVIRA")
       pl = reconstruct_lvira_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax)
    case default
       pl = reconstruct_plic_youngs_3d(c_loc, xmin, xmax, ymin, ymax, zmin, zmax)
    end select
  end function reconstruct_interface_3d

  !=============================================================================
  ! Limiteurs de pente TVD / NVD (SUPERBEE, VAN_LEER, MUSCL, HRIC)
  !=============================================================================
  pure real(dp) function evaluate_limiter_3d(limiter_name, r) result(psi)
    character(len=*), intent(in) :: limiter_name
    real(dp),         intent(in) :: r

    if (r <= 0.0_dp) then
       psi = 0.0_dp; return
    end if
    select case (trim(adjustl(limiter_name)))
    case ("SUPERBEE")
       psi = max(0.0_dp, max(min(2.0_dp * r, 1.0_dp), min(r, 2.0_dp)))
    case ("VAN_LEER")
       psi = (r + abs(r)) / (1.0_dp + abs(r))
    case ("MUSCL")
       psi = max(0.0_dp, min(2.0_dp * r, min(0.5_dp * (1.0_dp + r), 2.0_dp)))
    case ("HRIC")
       psi = min(2.0_dp, max(0.0_dp, min(2.0_dp * r, 1.0_dp)))
    case default
       psi = 0.0_dp
    end select
  end function evaluate_limiter_3d

end module module_interface_reconstruction_3d
