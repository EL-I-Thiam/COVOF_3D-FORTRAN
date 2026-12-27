# Feuille de Route d'Implémentation — COVOF-3D en Fortran 2018 Parallèle

**Dépôt cible** : `EL-I-Thiam/COVOF_3D-FORTRAN`  
**Standard & Parallélisme** : Fortran 2018 pur (`-std=f2018`, sans extensions) + MPI-3 (`use mpi_f08`)  
**Durée estimée** : 16 semaines (4 phases, 16 jalons hebdomadaires vérifiables)

---

## 1. Exigences de Conformité, Parallélisme et Efficience Fortran 2018

### 1.1 Conformité Stricte au Standard Fortran 2018 (`ISO/IEC 1539-1:2018`)
1. **Zéro extension compilateur** : compilation imposée avec `-std=f2018 -fimplicit-none -Wall -Wextra -Wimplicit-interface` (GCC `gfortran >= 11`) ou `-stand f18 -warn all` (Intel `ifx`).
2. **Précision et environnement normalisés** : usage exclusif de `iso_fortran_env` (`real64`, `real32`, `int32`, `int64`, `output_unit`, `error_unit`) et `ieee_arithmetic` (`ieee_is_finite`, `ieee_is_nan`).
3. **Interdiction de `include 'mpif.h'` et des interfaces implicites** : adoption exclusive de **`use mpi_f08`** garantissant le typage fort des descripteurs (`type(MPI_Comm)`, `type(MPI_Request)`, `type(MPI_Datatype)`, `type(MPI_Status)`).
4. **Encapsulation & Pureté** : `implicit none` et `private` par défaut dans tous les modules ; qualification systématique `pure` / `elemental` pour les noyaux géométriques (`EOS`, PLIC 3D, CVI 3D, rhéologie) et attributs `intent(in | out | inout)` + `contiguous` sur les buffers de calcul et de communication.
5. **Découplage par sous-modules (`submodule`)** : séparation interface/implémentation recommandée pour les modules volumineux (`module_navier_stokes_3d`, `module_scalar_vsm_3d`, `module_markers_3d`) afin de réduire les temps de recompilation incrémentale.

### 1.2 Architecture Parallèle 3D & Efficience Mémoire
1. **Décomposition cartésienne 3D (`px × py × pz`)** :
   - `MPI_Dims_create(size, 3, dims)` + `MPI_Cart_create(..., reorder=.true.)` + 6 voisins cardinaux (`west/east`, `south/north`, `back/front`).
   - Topologie de grille décalée **MAC 3D** indexée en ordre *column-major* `(i, j, k)` avec `i` contigu (`stride = 1`). Toutes les boucles spatiales respectent l'ordre `do k ... do j ... do i ...`.
   - **Viscosités de cisaillement aux 3 familles d'arêtes** : contrairement au 2D où $\mu_{\text{node}}$ vit aux sommets $(i+\frac{1}{2}, j+\frac{1}{2})$, les contraintes visqueuses 3D $\nabla \cdot [\mu(\nabla \mathbf{u} + \nabla \mathbf{u}^T)]$ requièrent des moyennes harmoniques aux 3 arêtes orthogonales :
     - $\mu_{xy}$ en $(i+\frac{1}{2}, j+\frac{1}{2}, k)$
     - $\mu_{xz}$ en $(i+\frac{1}{2}, j, k+\frac{1}{2})$
     - $\mu_{yz}$ en $(i, j+\frac{1}{2}, k+\frac{1}{2})$
2. **Politique *Zero-Allocation* dans la boucle temporelle** :
   - Pré-allocation de tous les champs `(0:nx+1, 0:ny+1, 0:nz+1)` (ou 2 couches fantômes `(-1:nx+2, ...)` si `TVD_SUPERBEE` actif), des tampons de halos 3D et des vecteurs de travail Krylov à l'initialisation.
   - Communications non bloquantes **en 3 passes séquentielles (X $\to$ Y $\to$ Z)** pour propager automatiquement les 6 faces, 12 arêtes et 8 coins (26 voisins) sans messages diagonaux dédiés, avec option de **requêtes MPI persistantes** (`MPI_Send_init` / `MPI_Recv_init` / `MPI_Startall`).
3. **Passage à l'échelle 3D des solveurs linéaires** :
   - En 3D ($N = n_x n_y n_z$), la factorisation directe LU est proscrite hors micro-cas tests ($N \le 2000$).
   - Remplacement du lisseur SSOR séquentiel par un lisseur **Red-Black Gauss-Seidel (RB-GS) 3D** vectorisable et invariant par décomposition de domaine, et intégration d'un **Multigrille Géométrique (GMG V-cycle)** dans le préconditionneur par blocs triangulaires **BT-SBP** pour le complément de Schur 7-points 3D.
4. **I/O Parallèle Binaire Natif Fortran 2018** :
   - Écriture des fichiers `.vtr` (et maître `.pvtr`) en **VTK XML `format="appended" encoding="raw"`** via `open(..., access='stream', form='unformatted')` : gain d'un facteur 5 à 10 sur le temps d'écriture et la taille disque par rapport à l'ASCII, sans aucune dépendance externe (HDF5/NetCDF non requis).

---

## 2. Cartographie Modulaire Cible (`src/`)

| Ordre | Fichier Fortran 2018 | Équivalent `COVOF_2D-FORTRAN` | Évolutions Architecturales 3D |
| :---: | :--- | :--- | :--- |
| 1 | `module_precision.f90` | `module_precision.f90` | Types `iso_fortran_env` (`real64`, `real32`, `int32`, `int64`) |
| 2 | `module_constants.f90` | `module_constants.f90` | Énumérations étendues 3D (6 bords, arêtes, `SUBOCTANT_2X2X2`, `SPHERE`, `CYLINDER_X/Y/Z`) |
| 3 | `module_eos.f90` | `module_eos.f90` | Pure `elemental` EOS (`INCOMPRESSIBLE`, `LINEAR`, `IDEAL_GAS`, `NASG`) |
| 4 | `module_json.f90` | `module_json.f90` | Parseur JSON étendu aux paramètres `nz`, `lz`, `w`, `front/back`, `obstacles 3D` |
| 5 | `module_config.f90` | `module_config.f90` | `config_t` avec 6 conditions aux limites, `bc_back`/`bc_front`, `ic_center_z` |
| 6 | `module_mesh_3d.f90` | `module_mesh.f90` | Topologie `MPI_Cart_create` 3D (`px,py,pz`), métriques 3D, géométries obstacles/lits 3D |
| 7 | `module_fields_3d.f90` | `module_fields.f90` | Tableaux 3D `u,v,w,p,C,T,rho,mu,mu_xy,mu_xz,mu_yz,...`, `contiguous` + buffers halos |
| 8 | `module_mpi_comm_3d.f90` | `module_mpi_comm.f90` | `mpi_f08`, halos 3 passes X/Y/Z, `accumulate_cell_halo_3d`, 2nd anneau TVD, CL 6 faces |
| 9 | `module_interface_reconstruction_3d.f90` | `module_interface_reconstruction.f90` | PLIC analytique exact (Scardovelli-Zaleski 2000), Youngs/MYCS, ELVIRA-3D, LVIRA-3D, SLIC-3D |
| 10 | `module_markers_3d.f90` | `module_markers.f90` | CVI 3D $H(\mathrm{div})$-conforme, RK2, migration MPI 3 passes, courbure parabolique 3D $(\tau_1,\tau_2,\eta)$ |
| 11 | `module_interface_vof_3d.f90` | `module_interface_vof.f90` | Weymouth-Yue 3D conservatif, CIAM XYZ permuté, VOF-TVD 3D, sVOF Helmholtz, CSF Height-Function $3\times 3\times 7$, LES 3D |
| 12 | `module_scalar_vsm_3d.f90` | `module_scalar_vsm.f90` | VSM-CVI 3D, P2G trilinéaire + FCT 3D, FLIP, `SUBOCTANT_2X2X2`, sédiments & lit 2D $(x,z)$ |
| 13 | `module_biofilm_3d.f90` | *(dans `vof` + `config`)* | Module dédié : DBS Kozeny-Carman, Monod/Thiele, croissance FCT 3D, Herschel-Bulkley 3D, von Mises 3D |
| 14 | `module_multigrid_3d.f90` | *(nouveau)* | Multigrille géométrique V-cycle 3D (RB-GS + restriction/prolongation 2×2×2) pour bloc Schur / Poisson |
| 15 | `module_navier_stokes_3d.f90` | `module_navier_stokes.f90` | Stencil MAC 3D 7-points, `MONOLITHIC`, `AAL`, `C-AAL`, `SP`, Gear/BDF2, Newton, SSP-RK3, énergie totale |
| 16 | `module_linear_solvers_3d.f90` | `module_linear_solvers.f90` | `BiCGSTAB2`, `BiCGSTAB`, `CG`, `GMRES(m)`, préconditionneurs `JACOBI`, `RB-SSOR`, `BT-SBP + GMG` |
| 17 | `module_vtk_writer_3d.f90` | `module_vtk_writer.f90` | Export binaire `appended` `.vtr`/`.pvtr` (`access='stream'`) + PolyData marqueurs/VSM + `_history.csv` |
| 18 | `module_simulation_3d.f90` | `module_simulation.f90` | Orchestration temporelle, `dt` adaptatif 3D (CFL + capillaire + gravité), pilotes de vérification |
| 19 | `covof3d_main.f90` | `covof2d_main.f90` | CLI Fortran 2018 / `mpi_f08` |

---

## 3. Plan d'Implémentation et de Vérification Semaine par Semaine

### Phase I — Socle Parallèle 3D, Elliptique & Navier-Stokes Monophasique (Semaines 1 à 4)

#### Semaine 1 : Socle Fortran 2018, Configuration, EOS, Maillage 3D & Champs MAC
- **Implémentation** :
  - Finaliser `module_constants.f90`, `module_eos.f90` (`pure elemental`), `module_json.f90` et `module_config.f90` (extension 3D : `nz`, `lz`, `w`, faces `back`/`front`, obstacles `BOX`, `SPHERE`, `CYLINDER_X/Y/Z`, `ROUGH_BED_SINUS_3D`).
  - Implémenter `module_mesh_3d.f90` (`MPI_Dims_create` 3D, `MPI_Cart_create`, 6 voisins, partitionnement `(nx_local, ny_local, nz_local)` avec distribution équilibrée du reste, fonctions `pure` `x_face/y_face/z_face`, `x_center/y_center/z_center`).
  - Implémenter `module_fields_3d.f90` avec allocation contiguë 3D et pré-allocation des tableaux de travail et tampons de communication.
- **Vérification (`CTest` S1)** :
  - Test `test_eos_f18` : parité exacte des lois `LINEAR`, `IDEAL_GAS`, `NASG` ($c_s, \chi_T, \rho, T$).
  - Test `test_mesh_3d_decomp` exécuté sous `mpirun -np 1, 3, 8, 12` sur grille impaire `33 × 35 × 37` : vérification de la partition exacte ($\sum n_{x,\text{loc}} n_{y,\text{loc}} n_{z,\text{loc}} = 33 \times 35 \times 37$), bijectivité des indices globaux et symétrie des rangs voisins.

#### Semaine 2 : Communications `mpi_f08` 3D & Export VTK XML Binaire (`access='stream'`)
- **Implémentation** :
  - `module_mpi_comm_3d.f90` : `sync_cell_scalar_3d`, `sync_u_3d`, `sync_v_3d`, `sync_w_3d` en **3 passes orthogonales (X $\to$ Y $\to$ Z)** avec buffers pré-alloués (`Zero-Allocation`), `accumulate_cell_halo_3d` (somme conservative des couches fantômes vers cellules intérieures pour P2G), échange du 2nd anneau pour `TVD_SUPERBEE`, application des CL sur les 6 faces (`DIRICHLET`, `NEUMANN`, `PERIODIC`, `FREE_SLIP`, `JET_INLET` circulaire/elliptique 3D), réductions globales (`global_sum`, `global_dot_product`, `global_norm2`, `global_max`, `global_min`).
  - `module_vtk_writer_3d.f90` : écriture parallèle `.vtr` + `.pvtr` en format XML `appended` binaire brut (`access='stream'`) et `_history.csv`.
- **Vérification (`CTest` S2)** :
  - Test `test_halo_3d` à `np=8` ($2\times 2\times 2$) et `np=12` ($2\times 2\times 3$) sur un champ polynomial $f(i,j,k) = i + 100 j + 10000 k$ : vérification de l'exactitude bit-à-bit sur les 6 faces, **12 arêtes** et **8 sommets** (avec et sans périodicité 3D).
  - Test `test_accumulate_halo_3d` : conservation de la somme globale avant/après accumulation à $10^{-15}$.
  - Test `test_vtk_binary_3d` : génération `.pvtr`/`.vtr` à `np=8` et relecture automatisée en Python (`struct` / `vtk` ou `pyvista`) vérifiant l'exactitude binaire des champs scalaires et vectoriels.

#### Semaine 3 : Opérateurs MAC 3D, Viscosités aux Arêtes, Solveurs Krylov & BT-SBP 3D
- **Implémentation** :
  - `module_navier_stokes_3d.f90` (noyau incompressible) : calcul des viscosités harmoniques aux 3 familles d'arêtes ($\mu_{xy}, \mu_{xz}, \mu_{yz}$), opérateur *matrix-free* 3D `apply_system_matrix_3d` (flux convectifs centrés/upwind/TVD, tenseur visqueux 3D complet, gradient de pression $-\nabla p$, pénalisation AL $-r\nabla(\nabla\cdot\mathbf{u})$, Darcy-Brinkman $-\frac{\mu}{K}\mathbf{u}$), `assemble_rhs_3d` et diagonales `diag_u/v/w/p`.
  - `module_linear_solvers_3d.f90` : `BiCGSTAB2`, `BiCGSTAB`, `CG`, `GMRES(m)`, préconditionneurs `JACOBI`, `RB-SSOR` (Red-Black colorié) et `BT-SBP` 3D (stencil Schur 7-points `aE, aW, aN, aS, aF, aB, aP` avec projection à moyenne nulle distribuée).
- **Vérification (`CTest` S3)** :
  - **Laplacien 3D analytique** (Dirichlet et Neumann homogène) sur $16^3, 32^3, 64^3$ : vérification de l'ordre de convergence spatial $p = 2.00 \pm 0.02$.
  - **Poiseuille plan 3D & Conduite rectangulaire 3D** (solution analytique en série de Fourier) : erreur $L_2 < 10^{-4}$ sur $32^3$.
  - **Parité MPI stricte** : écart maximal `np=1` vs `np=8` sur les champs $(u, v, w, p)$ inférieur à $10^{-11}$.

#### Semaine 4 : Couplages Vitesse-Pression Complets, BDF2/Newton, Énergie 3D & Multigrille GMG
- **Implémentation** :
  - `module_multigrid_3d.f90` : solveur/préconditionneur V-cycle géométrique 3D sur la hiérarchie de grilles (RB-GS pré/post-lissage, restriction par moyenne 8 cellules, prolongation trilinéaire/constante, gestion MPI multi-niveaux ou agglomération sur grille grossière).
  - Extension de `module_navier_stokes_3d.f90` : solveurs `MONOLITHIC`, `AAL` adaptatif 3D ($r_{\mathrm{eff},i,j,k}(t)$), `STANDARD_PROJECTION`, intégration `GEAR`/BDF2, linéarisations `PICARD`/`ADAMS_BASHFORTH`/`NEWTON`, équation d'énergie thermique 3D + flottabilité Boussinesq.
  - Squelette de boucle temporelle dans `module_simulation_3d.f90`.
- **Vérification (`CTest` S4)** :
  - **Cavité entraînée 3D (*Lid-Driven Cavity*)** à $Re = 100$ et $Re = 400$ ($64^3$) : comparaison des profils médians $u(0.5, y, 0.5)$ et $w(0.5, 0.5, z)$ contre les références Albensoeder & Kuhlmann (2005) (écart $< 1\%$).
  - **Cavité différentiellement chauffée 3D** ($Ra = 10^4, 10^5$, $Pr = 0.71$) : nombre de Nusselt moyen à la paroi chaude à $< 1.5\%$ de Tric et al. (2000).
  - **Sphère immergée Darcy-Brinkman 3D** ($Re = 20, 100$) : coefficient de traînée $C_d$ comparé à la corrélation de Schiller-Naumann ($\Delta < 3\%$).
  - **Benchmark préconditionneur** : mesure du gain de temps CPU de `BT-SBP + GMG` vs `BT-SBP + RB-SSOR` sur grille $64^3$ et $128^3$ à `np=8`.

---

### Phase II — VOF Géométrique 3D & Marqueurs Lagrangiens CVI 3D (Semaines 5 à 8)

#### Semaine 5 : Reconstruction Géométrique VOF 3D (`PLIC`, `SLIC`, `Youngs`, `ELVIRA-3D`, `LVIRA-3D`)
- **Implémentation** :
  - `module_interface_reconstruction_3d.f90` :
    - `cut_box_volume_3d` et `compute_alpha_3d` par **formule analytique exacte de Scardovelli & Zaleski (2000)** (inversée analytiquement, $O(1)$ sans itérations).
    - `clip_plane_in_hexahedron` : extraction ordonnée des 3 à 6 sommets du polygone d'interface $n_x x + n_y y + n_z z + \alpha = 0$ dans la cellule hexaédrique.
    - Normales : **Youngs / MYCS 3D** ($3\times 3\times 3$), **SLIC-3D**, **ELVIRA-3D** (optimisation sur les plans candidats $3\times 3\times 3$) et **LVIRA-3D** (moindres carrés non linéaires de volume).
- **Vérification (`CTest` S5)** :
  - **Test unitaire analytique (10 000 tirages)** : pour des normales aléatoires $\mathbf{n} \in S^2$ et $C_{\text{cible}} \in (0, 1)$, vérifier $|V(\mathbf{n}, \alpha_{\text{compute}}) / V_{\text{cell}} - C_{\text{cible}}| < 10^{-14}$.
  - **Plan incliné 3D** : erreur $L_1$ de reconstruction nulle ($< 10^{-13}$) pour `ELVIRA-3D` et `LVIRA-3D`.
  - **Sphère 3D** ($R=0.25$ sur $32^3, 64^3, 128^3$) : convergence d'ordre 2 sur l'erreur angulaire des normales et sur la surface reconstruite.

#### Semaine 6 : Advection VOF 3D (`WEYMOUTH_YUE`, `CIAM`, `VOF_TVD`), sVOF & Tension de Surface CSF 3D
- **Implémentation** :
  - `module_interface_vof_3d.f90` :
    - Initialisation sous-maillée 3D ($8\times 8\times 8$ ou $16\times 16\times 16$ sous-cellules sur les cellules mixtes).
    - Advection géométrique **Weymouth-Yue 3D** (unsplit avec terme de dilatation $C^n (\nabla\cdot\mathbf{u})\Delta t$ et bornage strict $C \in [0, 1]$), **CIAM 3D** avec permutations cycliques XYZ $\to$ YZX $\to$ ZXY, et **VOF-TVD 3D** (`SUPERBEE`, `VAN_LEER`, `MUSCL`, `HRIC`).
    - Lissage PDE **sVOF Helmholtz 3D** et lissage diffusif $\tilde{C}$.
    - Tension superficielle CSF 3D avec **Height-Function 3D ($3\times 3\times 7$)** selon la composante dominante de la normale et repli automatique sur CSF lissé.
- **Vérification (`CTest` S6)** :
  - **Sphère entaillée de Zalesak 3D** (rotation rigide d'un tour complet sur $64^3, 128^3$) : conservation de volume $|\Delta V|/V_0 < 10^{-13}$ pour `WEYMOUTH_YUE`, erreur géométrique $E_1$ décroissante à l'ordre ~2.
  - **Vortex cisaillé 3D de LeVeque (1996)** ($T=3.0$ avec inversion temporelle) : erreur $E_1$ et symétrie finale à $t=T$.
  - **Gouttelette statique 3D** ($\sigma > 0$, gravité nulle) : loi de Laplace $\Delta p = 2\sigma / R$ à $< 1\%$ et amplitude des courants parasites $\|\mathbf{u}\|_{\max}$ décroissante sous raffinement.

#### Semaine 7 : Interpolation CVI 3D ($H(\mathrm{div})$-Conforme) & Nuage de Marqueurs Non Connectés 3D
- **Implémentation** :
  - `module_markers_3d.f90` :
    - `interpolate_velocity_cvi_3d` (`pure`) : implémentation exacte de la **CVI 3D** (Wang et al. 2015 / Pusok et al. 2017) sur grille MAC 3D garantissant $\nabla \cdot \tilde{\mathbf{u}}(x,y,z) \equiv \nabla_h \cdot \mathbf{u}_{i,j,k}$ analytiquement en tout point continu.
    - `advect_markers_rk2_3d` (Heun ordre 2) avec gestion des déplacements trans-domaines.
    - `migrate_markers_mpi_3d` : migration MPI en **3 passes** (`X -> Y -> Z`) avec `MPI_Alltoall` / `MPI_Sendrecv` cardinal gérant les traversées d'arêtes et de coins 3D.
    - `prune_and_reseed_markers_3d` : triangulation du polygone PLIC de `clip_plane_in_hexahedron`, ensemencement barycentrique stratifié et fusion/élagage lorsque $N_p > N_{\max}$.
    - `write_markers_vtk_3d` : export VTK `POLYDATA` binaire/ASCII des marqueurs avec $(\mathbf{n}, \kappa)$.
- **Vérification (`CTest` S7)** :
  - **Test `R00_3D` de solénoïdalité analytique CVI 3D** : évaluation de $\partial_x \tilde{u} + \partial_y \tilde{v} + \partial_z \tilde{w}$ par différences finies centrées d'ordre 4 en $10^4$ points aléatoires dans un champ MAC 3D solénoïdal discret $\to \max |\nabla \cdot \tilde{\mathbf{u}}_{\text{CVI}}| < 10^{-12}$ (vs $\sim 10^{-1}$ pour trilinéaire Q1).
  - **Parité migration MPI 3 passes** : advection d'une sphère de marqueurs traversant les coins d'un découpage $2\times 2\times 2$ (`np=8`) : identité exacte du nombre de marqueurs et des positions vs `np=1` ($\Delta < 10^{-14}$).

#### Semaine 8 : Courbure Surfacique Parabolique 3D $(\tau_1, \tau_2, \eta)$ & Benchmarks Diphasiques 3D
- **Implémentation** :
  - `compute_curvature_from_markers_3d` : construction du repère orthonormé local $(\boldsymbol{\tau}_1, \boldsymbol{\tau}_2, \boldsymbol{\eta})$ aligné sur la normale moyenne filtrée (filtrage angulaire $\mathbf{n}_m \cdot \boldsymbol{\eta} > \cos\theta_{\max}$ pour ligaments/films minces), résolution du système normal $6\times 6$ pondéré ($z'(\tau_1,\tau_2) = a_0 + a_1 \tau_1 + a_2 \tau_2 + \frac{1}{2} c_{11}\tau_1^2 + c_{12}\tau_1\tau_2 + \frac{1}{2} c_{22}\tau_2^2$) via décomposition QR/Cholesky ou LAPACK `dgesvd`, et calcul de la courbure moyenne $\kappa = -\nabla \cdot \mathbf{n}$ injectée dans CSF 3D.
  - Option `marker_normals_plic` pour injecter les normales filtrées des marqueurs dans la reconstruction PLIC.
- **Vérification (`CTest` S8)** :
  - **Oscillation de goutte 3D de Lamb** (mode harmonique sphérique $l=2$) : période d'oscillation comparée à $\omega_2^2 = \frac{8\sigma}{\rho_l R^3}$ (erreur $< 3\%$).
  - **Bulle ascendante 3D** (régime ellipsoïdal / jupe, réf. Hua & Lou 2007 / Annigeri) : vitesse terminale et sphéricité $\Psi$ à `np=8`.
  - **Instabilité de Rayleigh-Taylor 3D** ($At = 0.5$) & **flambement de jet visqueux 3D** (extension 3D Cas 3.3 Fluids 2021) : symétrie 3D et dynamique hélicoïdale vérifiées.

---

### Phase III — Transport VSM-CVI 3D, Sédiments, Fonds Rugueux, LES & Biofilm (Semaines 9 à 13)

#### Semaine 9 : Solveur Hybride VSM-CVI 3D (`SUBOCTANT_2X2X2` & P2G/FLIP 3D)
- **Implémentation** :
  - `module_scalar_vsm_3d.f90` : particules volumiques `vsm_particle_3d_t(x,y,z,phi,wx,wy,wz)`, projection particule-vers-grille trilinéaire P2G avec `accumulate_cell_halo_3d`, résolution diffusion implicite 3D (Crank-Nicolson / Euler via `BiCGSTAB2`), mise à jour FLIP par recouvrement, ré-ensemencement conservatif par **8 sous-octants (`SUBOCTANT_2X2X2`)** et élagage `CELL_R1_R2`.
  - Solveurs eulériens 3D de comparaison (`EULERIAN_UPWIND`, `EULERIAN_TVD`).
- **Vérification (`CTest` S9)** :
  - **Rotation solide 3D (`SCALAR_ROTATION_3D`)** d'un pic conique/gaussien à grand Péclet ($Pe = 10^6$) : conservation intégrale $\int \phi\,\mathrm{d}V$ à $10^{-13}$, erreur $L_2$ nettement inférieure à `EULERIAN_TVD`, préservation de positivité sans oscillations parasites.
  - Parité stricte `np=1` vs `np=8`.

#### Semaine 10 : Polluant Fluvial Confiné 3D & Sédiments/Turbidité 3D
- **Implémentation** :
  - Confinement diphasique $C \ge C_{\text{thresh}}$ et masquage des obstacles 3D pour $\phi$ et $S$, injection par sources volumiques 3D et CL `JET_INLET` 3D.
  - Module sédimentaire 3D : vitesse de chute verticale $w_s(S)$ (Richardson-Zaki), splitting de Strang vertical, viscosité Krieger-Dougherty, flottabilité Boussinesq et `FULL_DENSITY`, érosion-dépôt Krone-Partheniades sur fond 2D `bed_mass(i, k)` (plan $(x,z)$ ou $(x,y)$ selon axe gravité) et sur obstacles immergés 3D `obstacle_bed_mass(i,j,k)`.
- **Vérification (`CTest` S10)** :
  - **Équilibre de Rouse 3D** en canal : correspondance analytique du profil vertical $S(y)/S_a$ à $< 2\%$.
  - **Lock-Exchange 3D** (*courant de gravité*) : vitesse de propagation du front (comparaison loi d'échelle de Huppert / Shin) et capture des instabilités transversales *lobe-and-cleft* en 3D.
  - **Transport sur déversoir 3D** avec VOF + Brinkman + VSM-CVI à `np=8`.

#### Semaine 11 : Turbulence LES 3D Native & Fonds Rugueux 3D
- **Implémentation** :
  - `update_turbulence_viscosity_3d` utilisant le tenseur complet $\partial u_i / \partial x_j$ ($3\times 3$) sur grille MAC 3D : modèles `WALE` 3D (Nicoud & Ducros 1999, sans artifice de plongement), `SMAGORINSKY` (+ Van Driest), `VREMAN` 3D, amortissement de flottabilité et confinement eau seule (`two_phase_water_only`).
  - Loi de paroi logarithmique rugueuse Nikuradse (`roughness_ks`) et générateurs de lits rugueux 3D (`ROUGH_BED_SINUS_3D` biaxial, `ROUGH_BED_PEBBLES_3D` empilement déterministe Park-Miller de sphères/ellipsoïdes).
- **Vérification (`CTest` S11)** :
  - **Annulation laminaire** : en Poiseuille 3D laminaire, $\max \nu_t / \nu < 10^{-12}$ pour `WALE` et `VREMAN`.
  - **Canal turbulent 3D** ($Re_\tau = 180$) : profil moyen $u^+(y^+)$ et contraintes de Reynolds résolues comparés à Moser et al. (1999).
  - **Écoulement sur lit de galets 3D** (`ROUGH_BED_PEBBLES_3D`) à `np=8` : déterminisme bit-à-bit du générateur Park-Miller et profil logarithmique Nikuradse.

#### Semaine 12 : Biofilm Poreux 3D — Paliers B0–B2 (Darcy-Brinkman-Stokes, Monod/Thiele & Croissance)
- **Implémentation** :
  - `module_biofilm_3d.f90` : champs 3D `(B, eps_f, inv_K)`, perméabilité Kozeny-Carman 3D, amortissement LES poreux (`POROSITY_POWER`), diffusivité effective Millington-Quirk, cinétique réactive de Monod couplée au nutriment VSM-CVI, croissance de biomasse et détachement par cisaillement avec advection FCT conservative 3D (`1/27` ou flux face-à-face limités).
- **Vérification (`CTest` S12)** :
  - **Test analytique Thiele 3D** (réaction-diffusion dans une plaque de biofilm poreuse) : profil de concentration nutriment vs solution $\cosh(\Phi_T y)/\cosh(\Phi_T)$ (erreur $L_2 < 1\%$).
  - **Croissance d'une colonie 3D sous cisaillement** (*biofilm streamer*) : bilan de masse biomasse + consommation substrat exact à $10^{-12}$.

#### Semaine 13 : Biofilm 3D — Paliers B3–B4 (Rhéologie Viscoplastique 3D, von Mises 3D & Couplage Sédiment)
- **Implémentation** :
  - Rhéologies non newtoniennes 3D (`VISC_HERSCHEL_BULKLEY` régularisée Papanastasiou, `VISC_CARREAU_YASUDA`) évaluées à partir de la norme complète $\dot{\gamma} = \sqrt{2 \mathbf{D}:\mathbf{D}}$ aux centres et aux 3 familles d'arêtes.
  - Contrainte équivalente de von Mises 3D $\sigma_{\mathrm{vM}} = \sqrt{\frac{3}{2} \boldsymbol{\tau} : \boldsymbol{\tau}}$ pour le critère de rupture/arrachement (*sloughing*).
  - Couplage bidirectionnel sédiment-biofilm VSM (piégeage/relargage) et diagnostics hydrauliques ($Re_K$, rugosité de Manning).
- **Vérification (`CTest` S13)** :
  - **Poiseuille / conduite viscoplastique 3D Herschel-Bulkley** : vérification analytique du rayon de zone bouchon (*plug core*).
  - **Rupture critique par von Mises 3D** et cas intégré **rivière rugueuse 3D + biofilm + sédiments** à `np=8`.

---

### Phase IV — Compressible All-Mach 3D, Optimisation HPC & Suite de Régression 3D (Semaines 14 à 16)

#### Semaine 14 : Formulation Compressible *All-Mach* 3D (`C-AAL`, `MONOLITHIC`, `SSP-RK3`, Énergie Totale)
- **Implémentation** :
  - Extension compressible 3D dans `module_navier_stokes_3d.f90` et `module_linear_solvers_3d.f90` : terme acoustique $-\frac{\chi_T}{\Delta t}\Delta V$ dans le bloc Schur `BT-SBP` 3D, pénalité adaptative compressible `C-AAL` 3D, advection quantité de mouvement `SSP-RK3` 3D et équation de conservation de l'énergie totale $(\rho e)$ avec lois d'état `LINEAR`, `IDEAL_GAS`, `NASG`.
- **Vérification (`CTest` S14)** :
  - **Piston compressible 3D** (compression isentropique avec `IDEAL_GAS` et `NASG`) : comparaison à la relation analytique isentropique $p \propto V^{-\gamma}$ (erreur $< 0.5\%$).
  - **Onde acoustique sphérique 3D** : vitesse de propagation $c_s = \sqrt{\gamma R T}$ et décroissance géométrique d'amplitude en $1/r$.
  - **Bulle compressible 3D** (oscillations radiales comparées à l'équation de Rayleigh-Plesset-Keller).

#### Semaine 15 : Optimisation HPC, Profilage & Scalabilité Parallèle
- **Implémentation & Audit** :
  - Profilage CPU/mémoire sur maillages $128^3$ et $256^3$ : optimisation du *cache-blocking* sur les boucles $(i, j, k)$, remplacement des échanges point-à-point restants par des requêtes persistantes (`MPI_Startall`) avec recouvrement calcul intérieur / communication halos sur l'opérateur *matrix-free*.
  - Audit complet en mode Debug strict (`-fcheck=all -ffpe-trap=invalid,zero,overflow`) + AddressSanitizer/Valgrind : zéro fuite mémoire, zéro NaN/Inf, zéro allocation dans la boucle en temps.
- **Vérification (Benchmarks HPC S15)** :
  - **Scalabilité forte** sur grille $128^3$ ($2.1\times 10^6$ mailles) pour $N_p \in \{1, 2, 4, 8, 16, 32\}$ : efficacité parallèle cible $\ge 75\%$ avec `BT-SBP + GMG`.
  - **Scalabilité faible** ($32^3$ puis $64^3$ mailles par cœur jusqu'à $N_p = 32$) : dérive du temps par pas de temps $< 15\%$.

#### Semaine 16 : Suite de Régression Automatisée 3D (`R00_3D`–`R25_3D`), CI/CD & Documentation
- **Implémentation** :
  - Création de `Regression_Suite_3D/` (`regression_cases_3d.py`, `run_regression_3d.py`, `baseline_metrics_3d.json`) transposant les 26 familles `R00`–`R25` de `COVOF_2D-FORTRAN` en 3D + les cas 3D canoniques (Zalesak 3D, LeVeque 3D, Cavité 3D, Canal turbulent $Re_\tau=180$, Lamb 3D).
  - Pipeline CI GitHub Actions (`.github/workflows/ci_f2018.yml`) : compilation stricte `-std=f2018 -Werror`, `ctest`, et exécution de la suite de régression `--quick`.
  - Rédaction finale du Guide Utilisateur & Développeur 3D et publication de la release `v1.0.0-alpha`.
- **Vérification Finale (Jalon S16)** :
  - 100 % des tests `CTest` et de la suite de régression `R00_3D`–`R25_3D` au vert (mode séquentiel + MPI `-np 8`), rapport `regression_report_3d.md` généré et archivé.

---

## 4. Matrice de Vérification Transverse (Critères Généraux par Jalon)

| Critère de Qualité | Seuil d'Acceptation Obligatoire | Outil de Vérification |
| :--- | :--- | :--- |
| Conformité Fortran 2018 | 0 erreur, 0 avertissement sous `-std=f2018 -Wall -Wextra -Werror` | Compilation CI GCC / Intel |
| Parité MPI `np=1` vs `np=8` ($2\times 2\times 2$) | $\max \|\Delta \phi\| < 10^{-11}$ (elliptique/NS) ; $< 10^{-13}$ (marqueurs/VOF) | Suite `CTest` & `run_regression_3d.py` |
| Conservation de masse VOF / Scalaire VSM | $\|\Delta V\| / V_0 < 10^{-13}$ (solénoïdal) | Diagnostics CSV automatisés |
| Solénoïdalité CVI 3D | $\max \|\nabla \cdot \tilde{\mathbf{u}}_{\text{CVI}}\| < 10^{-12}$ | Cas `R00_3D` |
| Intégrité mémoire boucle temporelle | 0 allocation dynamique dans `sim_run` ; 0 fuite ASan/Valgrind | Mode Debug `-fcheck=all` + profiling |
