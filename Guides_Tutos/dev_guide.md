# Guide de Développement — COVOF-3D (Fortran 2018 / MPI-3)

> **Public cible** : Développeurs et chercheurs contribuant au noyau **COVOF-3D** au fil des 4 semaines de la feuille de route.  
> **État documenté** : **`v1.0.0-alpha` — Fin de Semaine 4 (21 modules `.f90`, Zero-Allocation boucle temporelle, `31/31` CTest, `20/20` Régression, CI GitHub Actions)**.

---

## 1. Principes Architecturaux & Standard Fortran 2018 Strict

COVOF-3D est intégralement écrit en **ISO Fortran 2018** et **MPI-3 (`use mpi_f08`)**, sans aucune dépendance C/C++ ni bibliothèque externe (PETSc/Hypre/HDF5) dans le cœur de calcul.

### Règles de Conformité Obligatoires (Porte CI / CMake)
Tout fichier `.f90` du dépôt doit compiler **sans le moindre avertissement** sous :
- **Debug** : `-std=f2018 -fimplicit-none -Wall -Wextra -Wimplicit-interface -Werror -g -O0 -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow`
- **Release** : `-std=f2018 -fimplicit-none -Wall -Wextra -Wimplicit-interface -Werror -O3 -march=native -funroll-loops`

### Pièges Fortran 2018 / `gfortran` à Éviter (Retours d'Expérience S1)
1. **Limite de 132 colonnes** : `-std=f2018 -Werror` rejette toute ligne dépassant 132 caractères (`-Werror=line-truncation`). Toujours couper avec `&`.
2. **Aliasing `INTENT(IN)` / `INTENT(OUT)` interdit** : ne jamais passer la même variable en entrée et en sortie (ex. `call json_get_real(buf, key, x, x)` → copier d'abord `def_r = x`).
3. **Évaluation stricte de `merge(a, b, mask)`** : Fortran évalue **toujours** `a` et `b` avant le test ; ne jamais utiliser `merge` pour protéger un indice hors bornes (utiliser `if/else`, sinon `-fcheck=all` échoue).
4. **Insensibilité à la casse des symboles** : ne jamais nommer une variable locale identiquement à une constante de module (ex. `obs_box` vs `OBS_BOX`, `ap` vs `aP`).
5. **Piège `SIGILL` sur Apple Silicon ARM64** : sous `-ffpe-trap=invalid,zero,overflow`, tout débordement numérique déclenche `SIGILL` (signal 4). Les récurrences Krylov (ex. MR(2) dans `BiCGSTAB(2)`) doivent être **normalisées** pour être invariantes d'échelle.
- **Politique Zero-Allocation vérifiée (S4)** : les vecteurs linéaires (`x_vec_buf, rhs_vec_buf` dans `simulation_3d_t`), les tampons GMG (`mg_aW..mg_aP` dans `navier_stokes_3d_t`), les 5 hiérarchies GMG et les tampons de halos MPI sont pré-alloués une seule fois à l'initialisation ; **zéro allocation dynamique par pas de temps**.
- **CI GitHub Actions (S4)** : `.github/workflows/ci_f2018.yml` vérifie à chaque push/PR/tag la limite 132 colonnes, le build Debug strict (`31/31` CTest) et la régression Release (`--mode quick`). Voir `docs/RAPPORT_VALIDATION_S4_HPC_RELEASE.md`.

---

## 2. Cartographie des Modules (`src/` — 21 fichiers `.f90` à fin S3 + El Ouafa)

| Ordre CMake | Fichier `.f90` | Types / Procédures Clés | Responsabilité |
|---:|---|---|---|
| 1 | `module_precision.f90` | `dp`, `sp`, `ip`, `i4`, `i8` | Kinds portables (`iso_fortran_env`, IEEE 754 `real64`). |
| 2 | `module_constants.f90` | `PI`, `BC_*`, `SOLVER_*`, `LINEAR_*`, `PRECOND_*`, `OBS_*`, `IC_*`, `EOS_*` | Constantes physiques et énumérations 3D entières. |
| 3 | `module_eos.f90` | `eos_parse_type`, `eos_compute_chi_T`, `eos_compute_density`, `eos_compute_temperature`, `eos_compute_sound_speed` | Lois d'état `pure elemental` (`INCOMPRESSIBLE`, `LINEAR`, `IDEAL_GAS`, `NASG`). |
| 4 | `module_json.f90` | `json_read_file`, `json_get_*`, `json_find_array_slice`, `json_extract_objects` | Parser JSON autonome avec suivi de profondeur et filtrage `//` respectant les chaînes. |
| 5 | `module_config.f90` | `config_t`, `bc_t`, `obstacle_3d_t`, `multigrid_config_t`, `load_config_from_json`, `eval_von_mises_stress_3d` | Conteneur complet de configuration 3D (S1 → S4) et rhéologie pure. |
| 6 | `module_mesh_3d.f90` | `mesh_3d_t`, `init_mesh_3d`, `x_center/y_center/z_center`, `is_in_obstacle_3d` | Topologie cartésienne MPI-3 `MPI_Cart_create(px,py,pz)`, équilibrage exact des restes, 6 voisins, prédicats géométriques 3D. |
| 7 | `module_fields_3d.f90` | `flow_fields_3d_t`, `halo_buffers_3d_t`, `allocate_optional_fields_3d`, `compute_face_densities_3d`, `compute_edge_viscosities_3d` | Stockage SoA contigu `(0:nx+1, 0:ny+1, 0:nz+1)` + 3 arêtes visqueuses `mu_xy, mu_xz, mu_yz` + tampons halos pré-alloués. |
| 8 | `module_mpi_comm_3d.f90` | `exchange_halos_scalar_3d` (3-passes), `exchange_halos_6faces_3d` (1 `Waitall`), `accumulate_cell_halo_3d`, `exchange_tvd_second_ring_3d`, `apply_*_bc_3d`, `global_*` | Toutes les primitives MPI-3 (`mpi_f08`) et les 6 faces de conditions aux limites. |
| 9 | `module_vtk_writer_3d.f90` | `vtk_writer_3d_t` (`init`, `write_step`, `write_diagnostics`, `finalize`) | Export parallèle binaire brut `.vtr`/`.pvtr` (`access='stream'`) + `_history.csv` (14 colonnes). |
| 10 | `module_multigrid_3d.f90` | `mg_3d_t`, `mg_init_3d`, `mg_update_operator_3d`, `mg_vcycle_3d`, `mg_destroy_3d` | Multigrille Géométrique 3D V-cycle, semi-grossissement par axe, RB-GS à parité globale `(i_g+j_g+k_g) mod 2`. |
| 11 | `module_navier_stokes_3d.f90` | `navier_stokes_3d_t` (`u_mg, v_mg, w_mg, schur_mg, pcd_mg`), `ns_apply_system_matrix_3d`, `ns_assemble_rhs_3d`, `ns_assemble_precond_blocks_3d`, `apply_Fvw/Fuw/Fuv_3d`, `apply_Np_3d`, `ns_solve_energy_3d` | Opérateur MAC 3D *matrix-free* (incompressible & compressible Éq. 2/12a–12b), convection `PICARD`/`ADAMS_BASHFORTH`/`NEWTON`, 4 GMG (`u/v/w` + Schur/PCD), Darcy-Brinkman 3D, Boussinesq. |
| 12 | `module_linear_solvers_3d.f90` | `solve_linear_system_3d`, `solve_bicgstab2_3d`, `solve_bicgstab_3d`, `solve_cg_3d`, `solve_gmres_3d`, `solve_poisson_3d`, `apply_preconditioner_3d` | Solveurs de Krylov distribués et préconditionneurs (`JACOBI`, `RB_SSOR`, `BT_SBP`, `BT_SBP_GMG`, `BT_PCD_GMG`) avec remontée Block Gauss-Seidel (BGS) sur les 3 blocs vitesse. |
| 13 | `module_interface_reconstruction_3d.f90` | `interface_plane_3d_t`, `unit_cube_volume_3d`, `unit_cube_alpha_3d`, `cut_box_volume_3d`, `compute_alpha_3d`, `clip_plane_in_hexahedron`, `reconstruct_slic/plic/elvira/lvira_3d` | Géométrie PLIC 3D analytique exacte $O(1)$ (Scardovelli & Zaleski 2000), polygone 3–6 sommets, normales 3D `pure`. |
| 14 | `module_markers_3d.f90` | `marker_3d_t`, `marker_cloud_3d_t`, `init_markers_from_vof_3d`, `interpolate_velocity_cvi_3d`, `advect_markers_rk2_3d`, `migrate_markers_mpi_3d`, `prune_and_reseed_markers_3d`, `compute_curvature_from_markers_3d`, `write_markers_vtk_3d` | CVI 3D $H(\mathrm{div})$-conforme, RK2-Heun routé MPI 6 passes, migration 3 passes, élagage $2\times 2\times 2$, quadrique $6\times 6$ pondérée, VTK PolyData. |
| 15 | `module_interface_vof_3d.f90` | `global_marker_cloud_3d`, `set_initial_conditions_vof_3d`, `advect_vof_3d`, `smooth_svof_helmholtz_3d`, `smooth_diffusion_3d`, `update_physical_properties_3d`, `compute_curvature_and_csf_3d`, `write_vof_markers_vtk_3d` | Initialisation PLIC $4^3$/$8^3$, advection Weymouth-Yue 3D / CIAM / VOF-TVD, sVOF Helmholtz (PCG+GMG), CSF Balanced-Force (`face_curvature_3d`) + couplage marqueurs CVI 3D & normales marqueurs PLIC. |
| 16 | `module_turbulence_3d.f90` | `compute_velocity_gradient_3d`, `update_turbulence_viscosity_3d`, `nikuradse_wall_stress_3d` | Tenseur $\nabla\mathbf{u}$ $3\times 3$ MAC, LES `WALE`, `VREMAN`, `SMAGORINSKY` (+ Van Driest, flottabilité, VOF, porosité biofilm), arêtes `mu_t_xy/xz/yz`, loi de paroi de Nikuradse. |
| 17 | `module_biofilm_3d.f90` | `biofilm3d_init_fields`, `biofilm3d_update_porous_fields`, `biofilm3d_apply_rheology_and_sloughing`, `biofilm3d_step_growth` | Biofilm poreux actif 3D Paliers B0–B4 : Kozeny-Carman `inv_K`, Monod/Thiele, redistribution conservative FCT 3D parallèle, Herschel-Bulkley / Carreau-Yasuda, sloughing von Mises 3D. |
| 18 | `module_scalar_vsm_3d.f90` | `scalar_vsm_3d_t`, `vsm3d_init_*`, `vsm3d_advect_rk2`, `vsm3d_migrate_mpi`, `vsm3d_project_p2g`, `vsm3d_solve_diffusion`, `vsm3d_update_flip`, `vsm3d_prune_and_reseed`, `vsm3d_solve_eulerian_ade`, `vsm3d_step_scalar`, `vsm3d_step_sediment` | Hybride lagrangien-eulérien VSM-CVI 3D (recouvrement 3D + `accumulate_cell_halo_3d`, fusion barycentrique `SUBOCTANT_2X2X2`, diffusion PCG+GMG), ADE TVD 2e anneau, sédiments Richardson-Zaki & Krone-Partheniades sur lit 2D. |
| 19 | `module_compressible_3d.f90` | `comp3d_init_fields`, `comp3d_update_thermo_properties`, `comp3d_mix_beta_thermal`, `comp3d_step_ssp_rk3_inertial`, `comp3d_update_total_energy`, `comp3d_update_density_from_eos` | Noyau compressible *All-Mach* 3D (El Ouafa *Fluids* 2024) : SSP-RK3 TVD `VANLEER` sur $(\rho, \rho\mathbf{v}, \rho e)$ (Éq. 7a–7c), propriétés mélange $(\chi_T, \beta_{\text{EOS}})$ (Éq. 9), énergie totale conservative (Éq. 13) & $T(e, \|\mathbf{v}\|^2)$ (Éq. 11). |
| 20 | `module_simulation_3d.f90` | `simulation_3d_t` (`init`, `init_from_config`, `step_navier_stokes`, `solve_standard_projection`, `run`, `sim3d_run_vortex_advection`, `sim3d_run_scalar_rotation`, `destroy`) | Chef d'orchestre multiphysique 3D : Incompressible & Compressible *All-Mach*, VOF+Marqueurs, LES 3D, Biofilm B0–B4, VSM-CVI 3D, Sédiments, modes cinématiques. |
| 21 | `covof3d_main.f90` | `program covof3d_main` | Point d'entrée CLI MPI-3. |

### Graphe de Dépendances (Semaine 1 → Extensions Semaines 2–3)

```text
module_precision -> module_constants -> module_eos
                                     -> module_json -> module_config
                                     -> module_mesh_3d -> module_fields_3d -> module_mpi_comm_3d
                                                                                 |
                         +-------------------------------+-----------------------+-------------------+
                         |                               |                                           |
                         v                               v                                           v
               module_vtk_writer_3d             module_multigrid_3d                       [S2] module_interface_*_3d
                                                         |                                [S3] module_scalar_vsm_3d
                                                         v                                [S3] module_turbulence_3d
                                              module_navier_stokes_3d                     [S3] module_biofilm_3d
                                                         |                                [S3] module_compressible_3d
                                                         v
                                              module_linear_solvers_3d
                                                         |
                                                         v
                                              module_simulation_3d -> covof3d_main
```

---

## 3. Conventions Numériques MAC 3D et Parallélisme MPI

### 3.1 Indexation Uniforme `(0:nx+1, 0:ny+1, 0:nz+1)`
Tous les tableaux 3D (`p`, `C`, `u`, `v`, `w`, `mu_xy`, `mu_xz`, `mu_yz`) partagent la même enveloppe mémoire *column-major* `(0:nx_local+1, 0:ny_local+1, 0:nz_local+1)` afin de simplifier la vectorisation et les échanges de halos :
- **Cellule `(i, j, k)`** : centrée en $(x_i^c, y_j^c, z_k^c)$ pour $i \in [1, n_x]$, $j \in [1, n_y]$, $k \in [1, n_z]$.
- **Faces vitesse décalées** :
  - `u(i, j, k)` : face Ouest de la cellule `(i, j, k)` ; les DDLs propres d'un rang vont jusqu'à `u_nx = nx_local + 1` sur le bord Est physique (sinon `nx_local`).
  - `v(i, j, k)` : face Sud ; `v_ny = ny_local + 1` sur le bord Nord physique.
  - `w(i, j, k)` : face Arrière ; `w_nz = nz_local + 1` sur le bord Avant physique.
- **Arêtes visqueuses harmoniques** (nécessaires pour les termes croisés $\partial_y(\mu \partial_x v)$, $\partial_z(\mu \partial_x w)$, $\partial_z(\mu \partial_y w)$ du tenseur visqueux 3D) :
  - `mu_xy(i, j, k)` : moyenne harmonique 4-cellules à $(i-\frac{1}{2}, j-\frac{1}{2}, k)$.
  - `mu_xz(i, j, k)` : moyenne harmonique 4-cellules à $(i-\frac{1}{2}, j, k-\frac{1}{2})$.
  - `mu_yz(i, j, k)` : moyenne harmonique 4-cellules à $(i, j-\frac{1}{2}, k-\frac{1}{2})$.

### 3.2 Stratégie de Halos MPI : 3-Passes vs 6-Faces
- **`exchange_halos_scalar_3d`** (3 passes séquentielles `X -> Y -> Z`) : propage exactement les **6 faces, 12 arêtes et 8 coins**. Obligatoire pour tout pochoir $3\times 3\times 3$ (viscosités d'arêtes, VOF PLIC, courbure, gradients croisés).
- **`exchange_halos_6faces_3d`** (1 seul `MPI_Waitall` pour 12 requêtes non bloquantes max) : propage simultanément les **6 faces cardinales**. Utilisé dans les pochoirs 7-points purs (`module_multigrid_3d`, `rb_gs_7pt_block`, `matvec_poisson`), divisant par ~2× à 2,3× la latence MPI sur 8 rangs.
- **`accumulate_cell_halo_3d`** (3 passes inverses `Z -> Y -> X`) : prêt pour la projection conservative particule-vers-grille P2G 3D (Semaine 3).

### 3.3 Invariance MPI des Lisseurs Red-Black et du Multigrille 3D
Le lisseur Red-Black Gauss-Seidel 3D utilise la **parité globale** :
$$\text{couleur}(i, j, k) = \bigl((i_{\text{start}}-1 + i) + (j_{\text{start}}-1 + j) + (k_{\text{start}}-1 + k)\bigr) \bmod 2$$
Garantie mathématique : l'ordre de mise à jour rouge/noir est **strictement invariant** au découpage `(px, py, pz)`, d'où une parité numérique à $\le 10^{-8}$ entre `np=1`, `np=4` et `np=8`.

### 3.4 Conventions VOF 3D PLIC & Parité MPI Bit-à-Bit (Semaine 2)
- **Plan PLIC affine** : $n_x x + n_y y + n_z z + \alpha = 0$, fluide 1 ($C=1$) du côté $\le 0$ (normale $\mathbf{n}$ sortante du liquide vers le gaz).
- **Invariance MPI des flux PLIC** : dans `sweep_plic_1d_3d`, l'ordonnée $\alpha$ est convertie en coordonnée **relative au coin local $(x_0, y_0, z_0)$ de la cellule** (`al_p = alpha + nx*x0 + ny*y0 + nz*z0`) avant `exchange_halos_scalar_3d`, assurant une parité **bit-à-bit exacte (`0.00e+00`)** entre `np=1`, `np=4` et `np=8`, y compris sur les frontières périodiques.
- **Signe de courbure CSF / Height-Function 3D & Règle Balanced-Force** : $\nabla C$ pointant vers le liquide ($C=1$), $\kappa = -\nabla\cdot(\nabla \tilde{C}/|\nabla\tilde{C}|) > 0$ pour une goutte convexe ($C=1$). Sur toute face MAC, `face_curvature_3d(k1, k2)` ne moyenne **jamais** une courbure définie avec `0.0` (cellule hors bande) : cette règle divise les courants parasites par **~57×** sur goutte statique 3D (`4.02e-04` vs `2.29e-02`).
- **CVI 3D $H(\mathrm{div})$-conforme & Routage MPI 6 passes** : `interpolate_velocity_cvi_3d` ajoute la correction quadratique exacte sur les 3 boîtes MAC décalées (garantissant $\nabla\cdot\tilde{\mathbf{u}}_{\text{CVI}} \equiv D_{i,j,k}$ dans les 8 sous-octants dans le halo unique `0:n+1`). `advect_markers_rk2_3d` route les points prédits $X \to Y \to Z$ vers le rang propriétaire pour évaluer $\mathbf{u}_2$, puis retourne $Z \to Y \to X$, et `migrate_markers_mpi_3d` migre en 3 passes $X \to Y \to Z$.
- **Pièges Fortran 2018 supplémentaires (S2)** : ne pas déclarer d'argument `intent(out)` dans une `pure function` (utiliser `pure subroutine`), éviter les égalités `==` entre `real(dp)` (`-Werror=compare-reals`), et écrire `label: block` (sans `do`).

### 3.5 Conventions VSM-CVI 3D, LES 3D & Biofilm B0–B4 (Semaine 3)
- **Invariance MPI de la fusion VSM (`SUBOCTANT_2X2X2`)** : lors de l'élagage d'un sous-octant dépassant `max_per_octant`, la particule fusionnée reçoit le **barycentre volumique** `(oct_x/vp, oct_y/vp, oct_z/vp)` et la moyenne pondérée `oct_mass/vp`, assurant une fusion invariante par permutation des particules après migration MPI.
- **Flux de chute sédimentaire aux frontières MPI en $Y$** : la boucle verticale de `vsm3d_step_sediment` parcourt `j = 1 .. ny + 1` (excluant uniquement les bords physiques bas/haut) afin que les faces MPI internes en $Y$ échangent exactement le flux amont `-w_s S` entre sous-domaines (parité exacte `Rouse_L2 = 3.104e-03` sur `np=1` et `np=8`, conservation `|dM_tot|/M0 = 1.23e-13`).
- **Ordre de mise à jour des viscosités effectives** : à chaque pas Navier-Stokes, `fields%mu` est réinitialisé à la viscosité moléculaire, puis enrichi par (1) Krieger-Dougherty (sédiments), (2) rhéologie EPS biofilm (`HERSCHEL_BULKLEY` / `CARREAU_YASUDA`), (3) `update_turbulence_viscosity_3d` (utilisant $\mu_{\text{mol}}$ pour Van Driest), et enfin (4) `compute_edge_viscosities_3d` qui calcule les arêtes harmoniques de $\mu_{\text{mol+bio}}$ et additionne `mu_t` / `mu_t_xy,xz,yz`.
- **Piège collectif MPI sous `-O3 -Werror=function-elimination` (S3)** : ne jamais placer une réduction MPI collective (`global_max`, `global_sum`) en opérande droite d'un `.or.` / `.and.` : le court-circuit logique risque un interblocage MPI si les rangs prennent des branches différentes ; toujours évaluer la réduction avant le `if`.

### 3.6 Séparation Architecturale Monolithique Incompressible vs Compressible (El Ouafa *et al.*)
- **4 Multigrilles Géométriques 3D (`navier_stokes_3d_t`)** : `u_mg`, `v_mg`, `w_mg` (blocs vitesse 7-points avec convection amont hors-diagonale et facteur normal visqueux `2.0` en incompressible vs `4/3` en compressible) + `pcd_mg` ($A_p^{(1/\rho)}$ pour `BT_PCD_GMG`) / `schur_mg` ($\hat{S}_{\text{SBP}}$ ou $\hat{S}_{\text{comp}}$ avec diagonal acoustique $+\frac{\chi_T}{\Delta t}\Delta V$).
- **Remontée Block Gauss-Seidel supérieure (`apply_preconditioner_3d`)** : résout $w$ (`w_mg`), soustrait les couplages croisés exacts *matrix-free* `apply_Fvw_3d` et `apply_Fuw_3d`, résout $v$ (`v_mg`), soustrait `apply_Fuv_3d`, puis résout $u$ (`u_mg`). Les opérateurs croisés incluent automatiquement le terme $+\frac{2}{3}\mu$ lorsque `cfg%compressible == .true.`.
- **Pipeline Compressible *All-Mach* (`module_compressible_3d.f90`)** : lorsque `cfg%compressible .and. cfg%enable_ssp_rk3_momentum`, `step_navier_stokes` exécute dans l'ordre exact d'El Ouafa (*Fluids* 2024) : (1) `comp3d_step_ssp_rk3_inertial` ($\rho, \rho\mathbf{v}, \rho e \to \star$), (2) `comp3d_update_thermo_properties` ($\chi_T$), (3) résolution monolithique $(\mathbf{v}^{n+1}, p^{n+1})$ (Éq. 12a–12b, convection désactivée dans $F_u$), (4) `comp3d_update_total_energy` (Éq. 13 & 11).
- **Décomposition Tensorielle 4-Viscosités SVP (`compute_tensorial_viscosities_3d`) & AAL/3AL (`ns_compute_adaptative_r_al_3d`)** : option `viscous_model = VISCOUS_TENSORIAL` allouant `lambda_v, kappa_v` (centres) et `zeta_xy/xz/yz, eta_xy/xz/yz` (arêtes duales via $C_\mu$ Éq. 22, lois `NVL1..NVL4`) en gardant `VISCOUS_NEWTONIAN` en défaut zéro-surcoût ; `AAL_PHYSICAL` (Vincent *C&F* 2004 Éq. 14, sans plancher `cfg%r_al`) et `AAL_ALGEBRAIC` (`3AL`, *JCP* 2014 Éq. 10) + projection correctrice optionnelle étape 3. Voir `docs/CONFORMITE_EL_OUAFA_FC_BT.md`.
- **Optimisations Production HPC `v1.0.0`** :
  - `module_multigrid_3d.f90` (`mg_coarse_agglom_t`) : agglomération rang-0 du niveau grossier (`MPI_Gatherv`/`MPI_Scatterv`) lorsque `n_glob <= 512` et `num_procs > 1` (zéro barrière MPI interne sur grille grossière, parité Red-Black globale conservée).
  - `module_navier_stokes_3d.f90` + `module_linear_solvers_3d.f90` : pré-allocation intégrale des 12 tableaux 3D du préconditionneur (`pre_*`) et du tampon Krylov persistant `kry_buf(n, 9)` (zéro allocation dynamique par itération ou pas de temps, sans aliasing Fortran 2018).
  - `module_checkpoint_3d.f90` : sauvegarde/reprise binaire collective MPI-IO (`MPI_Type_create_subarray` + `MPI_File_set_view` + `MPI_File_write_all`/`read_all`), topologie-indépendante et validée `np=4 -> np=8` à `~10^-14` (`tests/test_checkpoint_restart_3d.f90`).

---

## 4. Protocole de Contribution (Workflow Semaine par Semaine)

Lors de l'ajout de chaque nouvelle fonctionnalité (Semaines 2, 3, 4), respecter systématiquement les **5 étapes** :

1. **Implémentation Fortran 2018 pur** : ajouter le module dans `src/` et l'enregistrer dans `covof3d_core` de `CMakeLists.txt`.
2. **Test unitaire CTest dédié** : ajouter `tests/test_<feature>_3d.f90` couvrant :
   - convergence d'ordre spatial / propriété analytique exacte,
   - invariance MPI (`np=1` vs `np=4` ou `np=8`),
   - compilation Debug stricte (`-std=f2018 -Werror -fcheck=all -ffpe-trap=invalid,zero,overflow`).
3. **Cas de régression end-to-end JSON** : ajouter une entrée `Rxx` (`week=2`, `3` ou `4`) dans `Guides_Tutos/Regression_Suite/regression_cases.py` + validateur dans `run_regression.py`.
4. **Mise à jour des guides vivants** :
   - documenter les nouvelles clés JSON dans `Guides_Tutos/user_guide.md`,
   - mettre à jour la cartographie dans `Guides_Tutos/dev_guide.md`,
   - compléter le(s) tutoriel(s) correspondant(s) dans `Guides_Tutos/tutorials_guide.md`.
5. **Double Porte de Validation avant `git push`** :
   ```bash
   ctest --test-dir build --output-on-failure
   cd Guides_Tutos/Regression_Suite && ./run_regression.sh --build --mode full --update-baseline
   ```
