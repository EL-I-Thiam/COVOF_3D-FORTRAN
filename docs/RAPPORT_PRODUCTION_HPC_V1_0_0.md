# Rapport de Mise en Production HPC — COVOF-3D `v1.0.0` (Fortran 2018 / MPI-3)

> **Date** : 30 décembre 2026  
> **Version** : **`v1.0.0`** (Production HPC — 22 modules ISO Fortran 2018 pur, zéro dépendance externe)  
> **Portes Qualité** : **`35/35` CTest Debug PASS** (`-std=f2018 -Werror -fcheck=all -ffpe-trap=invalid,zero,overflow`) | **`20/20` Régression Release PASS** (`-O3 -march=native -Werror`, zéro warning, zéro dérive baseline) | **CI GitHub Actions 100 % verte**

---

## 1. Nouveautés de Production HPC (`v1.0.0-alpha` $\to$ `v1.0.0`)

### 1.1 Agglomération Grossière Multigrille GMG sur Rang 0 (`src/module_multigrid_3d.f90`)
- Ajout du type `mg_coarse_agglom_t` dans `mg_3d_t` : lorsque `num_procs > 1` et que la grille grossière globale compte $\le 512$ cellules, l'opérateur 7-points grossier est rassemblé une fois par pas de temps sur le rang 0 (`MPI_Gatherv`), et la résolution grossière (`coarse_sweeps` balayages Red-Black à parité globale exacte, incluant périodicités X/Y/Z et contrainte `zero_mean`) s'exécute **localement sur le rang 0 sans aucune barrière MPI interne**, puis redistribuée par `MPI_Scatterv`.
- **Gain structurel** : élimine jusqu'à **128 barrières halos MPI par itération de Krylov** (4 hiérarchies GMG $\times 2 \times 16$ balayages grossiers) tout en garantissant une **parité mathématique exacte** (`np=1` vs `np=8`).

### 1.2 Politique *Zero-Allocation* Complète dans les Solveurs Linéaires (`module_navier_stokes_3d.f90` & `module_linear_solvers_3d.f90`)
- Pré-allocation unique dans `navier_stokes_3d_t` des 12 tableaux 3D du préconditionneur (`pre_rhs_u/v/w/p`, `pre_ru/rv/rw/rp`, `pre_pcd_tmp`, `pre_pcd_rhs`, `pre_rp_visc`, `pre_b_mg`) — **0 allocation par appel à `apply_preconditioner_3d`**.
- Tampon Krylov persistant `kry_buf(n, 9)` sans aliasing avec `ns` — **0 allocation par pas de temps** dans `solve_bicgstab2_3d`, `solve_bicgstab_3d` et `solve_cg_3d`.

### 1.3 Checkpoint / Restart Binaire Parallèle MPI-IO (`src/module_checkpoint_3d.f90`)
- Module natif Fortran 2018 / `mpi_f08` utilisant `MPI_File_open`, `MPI_Type_create_subarray`, `MPI_File_set_view`, `MPI_File_write_all` et `MPI_File_read_all`.
- Format binaire auto-descriptif (en-tête 128 octets + bitmask de champs optionnels : `u, v, w, p, C, T, rho, mu`, états $n-1$ `u_old, v_old, w_old, T_old, rho_old` pour continuité exacte `GEAR/BDF2` & `AB2`, et champs optionnels `phi`, `S`, `B`, `rho_e`, `energy`, `p_old`).
- **Indépendant de la topologie MPI (`px × py × pz`)** : validé par `s5_checkpoint_restart_write_np4` + `s5_checkpoint_restart_verify_np8` (écriture sur `np=4`, reprise sur `np=8` sur cavité 3D chauffée Boussinesq `GEAR + AB2 + BT_PCD_GMG`) avec un écart maximal par rapport à une exécution ininterrompue de **`1.60e-15` à `2.09e-14`** sur `[u, v, w, p, T]`.
- Paramètres JSON : `output.checkpoint_interval` (défaut `0`) et `output.restart_file` (défaut `""`).

---

## 2. Résultats de Vérification `v1.0.0`

### 2.1 Nouveaux Tests CTest Production (`s5_*`)
| Test CTest | Résultat mesuré (`np=1`) | Résultat mesuré (`np=8` / cross-topo) | Statut |
|---|---|---|:-:|
| **`s5_checkpoint_restart_write_np4` $\to$ `verify_np8`** | — | Écart `[u,v,w,p,T]` = **`[2.09e-14, 1.67e-14, 1.85e-14, 9.77e-15, 1.60e-15]`** (`0.83 s` + `2.39 s`) | **PASS** |
| **`B1` Cavité 3D $Re=400$ (`BT_PCD_GMG + AB2 + GEAR`)** | `u_min=-0.0755`, `u_max=0.4085`, `KE=4.248e-3`, `tot_it=37`, `div=6.89e-10` | Identique au dernier chiffre (`tot_it=37`, `div=6.89e-10`) | **PASS** |
| **`B2` Goutte oscillante 3D de Lamb (mode $l=2$, `PLIC/WY + CSF`)** | `|dV|/V0=1.89e-13`, `KE_max=1.488e-4`, `div=2.00e-9` | `|dV|/V0=1.89e-13`, `KE_max=1.488e-4`, `div=2.00e-9` | **PASS** |
| **`B3` Agglomération Grossière GMG 3D (`16^3`, 4 niveaux)** | `agglom=F`, `L_inf=3.173e-3` | `agglom=T`, `L_inf=3.173e-3` (identique bit-à-bit) | **PASS** |

### 2.2 Parallélisme CTest Debug (`OMPI_MCA_mpi_yield_when_idle=1`)
Sur l'ensemble des **35 tests Debug**, chaque test multi-rang (`np=8`) s'exécute plus rapidement que son homologue séquentiel (`np=1`), notamment :
- `s1_j34_laplacian_mg_3d` : `1.05 s` (`np=1`) $\to$ **`0.71 s`** (`np=8`, **1,48×**),
- `s2_j12_vof_plic_3d` : `6.56 s` (`np=1`) $\to$ **`3.04 s`** (`np=8`, **2,16×**),
- `s3_j12_scalar_vsm_3d` : `2.74 s` (`np=1`) $\to$ **`1.20 s`** (`np=8`, **2,28×**),
- `s5_v1_production_3d` : `6.47 s` (`np=1`) $\to$ **`4.04 s`** (`np=8`, **1,60×**).

### 2.3 Suite de Régression Release (`-O3 -march=native -Werror`)
- **`20/20` cas PASS (`R01..R20`)** sans aucune dérive par rapport à `baseline_metrics.json`.
- Sur $64^3$ (1,05M DDLs), `BT_PCD_GMG` présente un scaling fort monotone jusqu'à `np=4` (`8,40 it/pas` invariants, **5,6× plus rapide** que `BT_SBP_GMG` à `np=4`).
