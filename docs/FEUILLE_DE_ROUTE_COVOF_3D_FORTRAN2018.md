# Feuille de Route d'Implémentation — COVOF-3D en Fortran 2018 Parallèle (Plan 4 Semaines)

**Dépôt cible** : `EL-I-Thiam/COVOF_3D-FORTRAN`  
**Base de portage** : `COVOF_2D-FORTRAN` (~23 000 lignes Fortran 2018 déjà validées par la suite `R00`–`R25`)  
**Standard & Parallélisme** : Fortran 2018 pur (`-std=f2018`, sans extensions) + MPI-3 (`use mpi_f08`)  
**Durée cible** : **4 semaines intensives** (4 jalons hebdomadaires découpés en blocs de 1–2 jours, avec vérification continue `CTest` + `Regression_Suite_3D`)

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
     - $\mu_{xy}$ en $(i+\frac{1}{2}, j+\frac{1}{2}, k)$, $\mu_{xz}$ en $(i+\frac{1}{2}, j, k+\frac{1}{2})$, $\mu_{yz}$ en $(i, j+\frac{1}{2}, k+\frac{1}{2})$.
2. **Politique *Zero-Allocation* dans la boucle temporelle** :
   - Pré-allocation de tous les champs `(0:nx+1, 0:ny+1, 0:nz+1)` (et couches étendues pour le 2nd anneau `TVD_SUPERBEE`), des tampons de halos 3D et des vecteurs de travail Krylov à l'initialisation.
   - Communications non bloquantes **en 3 passes séquentielles (X $\to$ Y $\to$ Z)** propageant automatiquement les 6 faces, 12 arêtes et 8 coins (26 voisins), avec option de **requêtes MPI persistantes** (`MPI_Send_init` / `MPI_Recv_init` / `MPI_Startall`).
3. **Passage à l'échelle 3D des solveurs linéaires** :
   - Remplacement du lisseur SSOR séquentiel par **Red-Black Gauss-Seidel (RB-GS) 3D** vectorisable et invariant par décomposition de domaine, et intégration d'un **Multigrille Géométrique (GMG V-cycle)** dans le préconditionneur par blocs triangulaires **BT-SBP** pour le complément de Schur 7-points 3D.
4. **I/O Parallèle Binaire Natif Fortran 2018** :
   - Écriture des fichiers `.vtr` / `.pvtr` en **VTK XML `format="appended" encoding="raw"`** via `open(..., access='stream', form='unformatted')` (gain 5–10× vs ASCII, zéro dépendance externe).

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

## 3. Plan d'Implémentation et de Vérification Semaine par Semaine (4 Semaines)

> **Stratégie d'accélération** : Chaque module 2D de `COVOF_2D-FORTRAN` étant déjà écrit en Fortran 2018 et validé mathématiquement, le développement suit un rythme de **4 sprints hebdomadaires** ciblés sur la généralisation 3D, les optimisations structurelles 3D (PLIC analytique, arêtes $\mu$, CVI 3D, GMG, VTK binaire) et la vérification immédiate en fin de semaine.

---

### Semaine 1 — Socle `mpi_f08` 3D, VTK Binaire, Opérateurs MAC 3D & Navier-Stokes Incompressible + Multigrille

- **Jours 1–2 : Socle, Maillage 3D, Halos `mpi_f08` & VTK Binaire**
  - Porter et étendre `module_constants`, `module_eos` (`pure elemental`), `module_json`, `module_config` (6 bords, `nz`, `lz`, `w`, obstacles `BOX`, `SPHERE`, `CYLINDER_X/Y/Z`, `ROUGH_BED_*`).
  - Implémenter `module_mesh_3d` (`MPI_Dims_create` 3D `px×py×pz`, `MPI_Cart_create`, 6 voisins, répartition équilibrée avec reste) et `module_fields_3d` (champs MAC 3D `contiguous`, tampons pré-alloués).
  - Implémenter `module_mpi_comm_3d` : échanges non bloquants en **3 passes (`X → Y → Z`)**, `accumulate_cell_halo_3d`, 2nd anneau `TVD_SUPERBEE`, CL 6 faces (`DIRICHLET`, `NEUMANN`, `PERIODIC`, `FREE_SLIP`, `JET_INLET` circulaire/elliptique 3D), réductions globales.
  - Implémenter `module_vtk_writer_3d` : export `.vtr` + `.pvtr` XML binaire `appended` (`access='stream'`) + `_history.csv`.
- **Jours 3–4 : Navier-Stokes Incompressible 3D, Krylov & Multigrille GMG**
  - Implémenter `module_navier_stokes_3d` (noyau incompressible) : viscosités harmoniques aux **3 familles d'arêtes** ($\mu_{xy}, \mu_{xz}, \mu_{yz}$), opérateur *matrix-free* 7-points (convection centrée/upwind/TVD, tenseur visqueux 3D complet, Brinkman 3D), couplages `MONOLITHIC`, `AAL` adaptatif 3D, `STANDARD_PROJECTION`, intégration `GEAR`/BDF2, linéarisations `PICARD`/`ADAMS_BASHFORTH`/`NEWTON`, énergie + Boussinesq 3D.
  - Implémenter `module_linear_solvers_3d` (`BiCGSTAB2`, `BiCGSTAB`, `CG`, `GMRES(m)`, `JACOBI`, `RB-SSOR` colorié, `BT-SBP` 7-points) + `module_multigrid_3d` (V-cycle RB-GS pour le bloc Schur / Poisson).
  - Amorcer `module_simulation_3d` (boucle temporelle et modes analytiques elliptiques).
- **Jour 5 : Vérification Semaine 1 (`CTest` Lot G1_3D)**
  - `test_mesh_halo_3d` (`np=1, 3, 8, 12` sur grille `33×35×37`) : partition bijective, exactitude bit-à-bit des 6 faces, 12 arêtes et 8 sommets, conservation `accumulate_cell_halo_3d` à $10^{-15}$, relecture Python du `.pvtr` binaire.
  - **Laplacien 3D analytique** (Dirichlet & Neumann, $16^3 \to 64^3$) : ordre $p = 2.00 \pm 0.02$.
  - **Poiseuille plan & conduite carrée 3D** ($L_2 < 10^{-4}$), parité `np=1` vs `np=8` ($< 10^{-11}$).
  - **Cavité entraînée 3D** ($Re=100, 400$, écart $<1\%$ vs Albensoeder & Kuhlmann 2005), **cavité chauffée 3D** ($Ra=10^4$, $Nu$ à $<1.5\%$ vs Tric et al. 2000), **sphère Brinkman** ($C_d$ à $<3\%$ de Schiller-Naumann), mesure du speedup `BT-SBP + GMG` vs `RB-SSOR` sur $64^3$.

---

### Semaine 2 — Capture d'Interface VOF 3D & Marqueurs Lagrangiens CVI 3D

- **Jours 1–2 : Reconstruction & Advection VOF 3D, sVOF & CSF**
  - `module_interface_reconstruction_3d` : `cut_box_volume_3d` et `compute_alpha_3d` analytiques exacts (Scardovelli & Zaleski 2000, $O(1)$), `clip_plane_in_hexahedron` (polygone 3–6 sommets), normales `SLIC-3D`, `Youngs/MYCS`, `ELVIRA-3D` et `LVIRA-3D`.
  - `module_interface_vof_3d` : initialisation sous-maillée 3D ($8^3$ / $16^3$), advection **Weymouth-Yue 3D** unsplit conservative, `CIAM` XYZ permuté, `VOF-TVD` 3D (`SUPERBEE`, `VAN_LEER`, `MUSCL`, `HRIC`), lissage `sVOF` Helmholtz, tension superficielle CSF avec **Height-Function 3D ($3\times 3\times 7$)**.
- **Jours 3–4 : Interpolation CVI 3D & Nuage de Marqueurs Non Connectés 3D**
  - `module_markers_3d` : interpolation **CVI 3D** ($H(\mathrm{div})$-conforme, Wang et al. 2015 / Pusok et al. 2017) sur grille MAC 3D, advection `RK2-Heun`, migration MPI en **3 passes (`X → Y → Z`)** gérant arêtes et coins 3D, élagage & ré-ensemencement par triangulation du polygone PLIC.
  - Courbure parabolique locale 3D dans le repère orthonormé $(\boldsymbol{\tau}_1, \boldsymbol{\tau}_2, \boldsymbol{\eta})$ (système normal $6\times 6$ pondéré + filtrage angulaire pour films/ligaments minces), couplage CSF et `marker_normals_plic`, export VTK `POLYDATA`.
- **Jour 5 : Vérification Semaine 2 (`CTest` Lots G0_3D & G2_3D)**
  - **10 000 tirages aléatoires PLIC 3D** $(\mathbf{n}, C)$ : erreur de volume $< 10^{-14}$ ; erreur $L_1 < 10^{-13}$ sur plan incliné (`ELVIRA-3D`/`LVIRA-3D`) ; ordre 2 sur normales d'une sphère.
  - **Sphère entaillée de Zalesak 3D** & **vortex cisaillé 3D de LeVeque** ($T=3.0$) : $|\Delta V|/V_0 < 10^{-13}$ pour Weymouth-Yue 3D.
  - **Test analytique `R00_3D` (solénoïdalité CVI 3D)** : $\max |\nabla\cdot\tilde{\mathbf{u}}_{\text{CVI}}| < 10^{-12}$ en $10^4$ points aléatoires (vs trilinéaire Q1) ; parité migration MPI `np=1` vs `np=8` ($<10^{-14}$).
  - **Gouttelette statique 3D** ($\Delta p = 2\sigma/R$ à $<1\%$), **oscillation de goutte 3D de Lamb** (mode $l=2$, $\omega_2$ à $<3\%$), **bulle ascendante 3D** (Hua & Lou, `np=8`), **Rayleigh-Taylor 3D** & **jet visqueux 3D**.

---

### Semaine 3 — Transport VSM-CVI 3D, Sédiments, Fonds Rugueux, LES 3D & Biofilm (Paliers B0–B4)

- **Jours 1–2 : VSM-CVI 3D, Polluant Confiné & Sédiments/Turbidité 3D**
  - `module_scalar_vsm_3d` : particules volumiques 3D, projection P2G trilinéaire avec `accumulate_cell_halo_3d`, diffusion implicite `BiCGSTAB2`, mise à jour FLIP par recouvrement, ré-ensemencement conservatif **`SUBOCTANT_2X2X2`** (8 sous-octants) et `CELL_R1_R2`, schémas eulériens `EULERIAN_TVD`/`UPWIND`.
  - Confinement diphasique $C \ge 0.5$ & masquage obstacles 3D ; transport sédimentaire 3D : vitesse de chute $w_s(S)$ (Richardson-Zaki + Strang vertical), viscosité Krieger-Dougherty, flottabilité Boussinesq/`FULL_DENSITY`, érosion-dépôt Krone-Partheniades sur fond 2D `bed_mass(i,k)` et obstacles 3D.
- **Jours 3–4 : Turbulence LES 3D Native, Fonds Rugueux & Biofilm Poreux 3D**
  - `update_turbulence_viscosity_3d` sur tenseur complet $\nabla \mathbf{u}$ ($3\times 3$) : modèles `WALE`, `SMAGORINSKY` (+ Van Driest), `VREMAN` 3D, amortissement flottabilité et confinement eau seule.
  - Loi logarithmique rugueuse Nikuradse (`roughness_ks`) et lits `ROUGH_BED_SINUS_3D` & `ROUGH_BED_PEBBLES_3D` (Park-Miller 3D déterministe).
  - `module_biofilm_3d` (Paliers B0–B4) : Darcy-Brinkman-Stokes (Kozeny-Carman, amortissement LES poreux, Millington-Quirk), cinétique de Monod couplée VSM-CVI, croissance et détachement FCT 3D, rhéologies 3D `HERSCHEL_BULKLEY` & `CARREAU_YASUDA` ($\dot{\gamma} = \sqrt{2 \mathbf{D}:\mathbf{D}}$), critère *sloughing* von Mises 3D ($\sigma_{\mathrm{vM}}$), couplage bidirectionnel sédiment-biofilm & diagnostics $Re_K$/Manning.
- **Jour 5 : Vérification Semaine 3 (`CTest` Lot G3_3D & Biofilm)**
  - **`SCALAR_ROTATION_3D`** ($Pe = 10^6$) : conservation intégrale à $10^{-13}$, erreur $L_2$ inférieure à `EULERIAN_TVD`, parité `np=1` vs `np=8`.
  - **Équilibre de Rouse 3D** ($<2\%$), **Lock-Exchange 3D** (vitesse de front & structures *lobe-and-cleft*), **déversoir 3D** à `np=8`.
  - **Annulation LES laminaire** ($\max \nu_t/\nu < 10^{-12}$ pour `WALE`/`VREMAN`), **canal turbulent 3D** ($Re_\tau=180$ vs Moser et al. 1999), **lit de galets 3D** à `np=8`.
  - **Thiele 3D analytique** ($L_2 < 1\%$), **Poiseuille Herschel-Bulkley 3D** (rayon bouchon), *sloughing* von Mises 3D & cas couplé **rivière rugueuse + biofilm + sédiments 3D**.

---

### Semaine 4 — Compressible *All-Mach* 3D, Optimisation HPC, Régression Automatisée 3D & CI/CD

- **Jours 1–2 : Formulation Compressible *All-Mach* 3D**
  - Extension compressible de `module_navier_stokes_3d` et `BT-SBP` : terme acoustique $-\frac{\chi_T}{\Delta t}\Delta V$, pénalité adaptative compressible `C-AAL` 3D, advection quantité de mouvement `SSP-RK3` 3D, équation d'énergie totale $(\rho e)$ avec EOS `LINEAR`, `IDEAL_GAS` et `NASG`.
  - Vérification immédiate : **piston compressible 3D** (compression isentropique $<0.5\%$), **onde acoustique sphérique 3D** ($c_s$ & loi en $1/r$), **bulle compressible 3D** (Rayleigh-Plesset-Keller).
- **Jour 3 : Optimisation HPC, Requêtes Persistantes & Audit Mémoire**
  - Profilage sur $128^3$ : *cache-blocking* `(i,j,k)`, passage aux requêtes MPI persistantes (`MPI_Startall`) avec recouvrement calcul intérieur / halos.
  - Audit strict `-fcheck=all -ffpe-trap=invalid,zero,overflow` + AddressSanitizer/Valgrind : zéro fuite mémoire, zéro NaN/Inf, zéro allocation dynamique dans `sim_run`.
- **Jours 4–5 : Suite de Régression `R00_3D`–`R25_3D`, Scalabilité & Release**
  - Mise en place de `Regression_Suite_3D/` (`regression_cases_3d.py`, `run_regression_3d.py`, `baseline_metrics_3d.json`) couvrant les 26 familles `R00`–`R25` transposées en 3D + cas 3D canoniques.
  - Benchmarks de **scalabilité forte** ($128^3$ sur $1 \to 32$ cœurs, efficacité $\ge 75\%$) et **scalabilité faible** ($32^3$/cœur jusqu'à 32 cœurs, dérive $<15\%$).
  - Pipeline CI GitHub Actions (`.github/workflows/ci_f2018.yml`), finalisation documentation et tag `v1.0.0-alpha`.

---

## 4. Matrice de Vérification Transverse (Critères d'Acceptation)

| Critère de Qualité | Seuil d'Acceptation Obligatoire | Outil de Vérification |
| :--- | :--- | :--- |
| Conformité Fortran 2018 | 0 erreur, 0 avertissement sous `-std=f2018 -Wall -Wextra -Werror` | Compilation CI GCC / Intel |
| Parité MPI `np=1` vs `np=8` ($2\times 2\times 2$) | $\max \|\Delta \phi\| < 10^{-11}$ (elliptique/NS) ; $< 10^{-13}$ (marqueurs/VOF) | `CTest` & `run_regression_3d.py` |
| Conservation de masse VOF / Scalaire VSM | $\|\Delta V\| / V_0 < 10^{-13}$ (solénoïdal) | Diagnostics CSV automatisés |
| Solénoïdalité CVI 3D | $\max \|\nabla \cdot \tilde{\mathbf{u}}_{\text{CVI}}\| < 10^{-12}$ | Cas `R00_3D` |
| Intégrité mémoire boucle temporelle | 0 allocation dynamique dans `sim_run` ; 0 fuite ASan/Valgrind | Debug `-fcheck=all` + profiling |
