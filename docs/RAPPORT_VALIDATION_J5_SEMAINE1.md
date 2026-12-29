# Rapport de Validation & Confrontation des Solveurs — Semaine 1, Jour 5 (J5)

> **Projet** : `COVOF-3D` (Fortran 2018 pur + MPI-3 `mpi_f08`, zéro dépendance externe)  
> **Cible de benchmark** : `tests/bench_j5_solvers_3d.f90`  
> **Plateforme matérielle** : Apple M1 — 8 cœurs physiques (**4 P-cores + 4 E-cores**), 8 Go RAM unifiée  
> **Chaîne logicielle** : GNU Fortran `16.2.0` (`-std=f2018 -Werror`), Open MPI `5.0.11`, CMake  
> **Options Release** : `-O3 -march=native -funroll-loops -std=f2018 -fimplicit-none -Wall -Wextra -Wimplicit-interface -Werror`  
> **Porte Qualité Debug** : `17/17` tests CTest validés avec `-g -O0 -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow -Werror`

---

## 1. Batterie A — Solveur Elliptique 3D (Poisson Dirichlet) : `PCG+GMG` vs `PCG+Jacobi`

Problème modèle 3D : $-\Delta u = 3\pi^2 \sin(\pi x)\sin(\pi y)\sin(\pi z)$ sur $[0,1]^3$, tolérance relative $10^{-10}$.

### Impact de l'échange non bloquant 6 faces (`exchange_halos_6faces_3d`)

Les stencils 7-points (GMG, RB-GS, complément de Schur, Laplacien) ne dépendent ni des 12 arêtes ni des 8 coins. Le remplacement des 3 passes séquentielles `X -> Y -> Z` (3 `MPI_Waitall`) par un appel non bloquant simultané des 6 faces cardinales (1 seul `MPI_Waitall`) réduit drastiquement la latence MPI tout en préservant **au bit près** la convergence numérique :

| Grille | Rang MPI | `PCG+GMG` iters | Erreur $L_2$ | `GMG` avant (`3-pass`) | `GMG` après (`6-faces`) | Gain MPI | `PCG+Jacobi` iters / temps | Ratio `GMG/Jac` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $32^3$ ($32\,768$) | `np=1` | **10** | $2{,}841\times 10^{-4}$ | 17,86 ms | **17,97 ms** | 1,00× | 60 it / 22,10 ms | **1,23×** |
| $64^3$ ($262\,144$) | `np=1` | **10** | $7{,}100\times 10^{-5}$ | 154,92 ms | **158,01 ms** | 1,00× | 104 it / 320,59 ms | **2,03×** |
| $32^3$ ($32\,768$) | `np=8` | **10** | $2{,}841\times 10^{-4}$ | 28,38 ms | **14,64 ms** | **1,94×** | 60 it / 7,26 ms | 0,50× |
| $64^3$ ($262\,144$) | `np=8` | **10** | $7{,}100\times 10^{-5}$ | 413,23 ms | **178,89 ms** | **2,31×** | 104 it / 194,95 ms | **1,09×** |

**Constats clés** :
- **Indépendance parfaite au pas de maillage ($h$-indépendance)** : **10 itérations** constantes de $32^3$ à $64^3$ pour `PCG+GMG` (contre 60 → 104 pour `PCG+Jacobi`).
- **Ordre de convergence spatial exact** : $L_2(32^3)/L_2(64^3) = 4{,}001 \Rightarrow p = \mathbf{2{,}000}$.
- **Invariance MPI exacte** : même nombre d'itérations et même erreur $L_2$ à 4 chiffres significatifs entre `np=1` et `np=8`.

---

## 2. Batterie B — Matrice complète 8 couples Solveur × Préconditionneur × Couplage ($32^3$, `np=8`)

Cas test : Cavité entraînée cubique 3D, $Re = 100$, grille $32^3$ ($134\,144$ DDLs monolithiques), schéma Gear BDF2, $\Delta t = 0{,}05$, 10 pas, tolérance Krylov $10^{-7}$.

| Rang | Configuration (Couplage + Krylov + Préconditionneur) | Iters moy./pas | Temps total (10 pas) | Temps / pas | $\max|\nabla\cdot \mathbf{u}|$ | $u_{\min}(x=0{,}5, z=0{,}5)$ | Facteur vs Jacobi |
|---:|---|---:|---:|---:|---:|---:|---:|
| **1** | `STD_PROJ + BiCGSTAB2 + GMG` | 8,10 | **1,068 s** | **106,79 ms** | **$1{,}56\times 10^{-8}$** | -0,16327 | **5,69×** |
| **2** | `MONO + BiCGSTAB + BT-GMG` | 9,80 | **1,250 s** | **125,05 ms** | $7{,}03\times 10^{-7}$ | -0,16443 | **4,86×** |
| **3** | `MONO + GMRES(30) + BT-GMG` | 16,90 | **1,445 s** | **144,47 ms** | $2{,}88\times 10^{-6}$ | -0,16443 | **4,21×** |
| **4** | `MONO + BiCGSTAB2 + BT-GMG` | **5,00** | 2,954 s | 295,43 ms | $3{,}23\times 10^{-6}$ | -0,16443 | 2,06× |
| **5** | `MONO + BiCGSTAB2 + BT-RB` | 7,40 | 3,186 s | 318,58 ms | $1{,}50\times 10^{-6}$ | -0,16443 | 1,91× |
| **6** | `MONO + BiCGSTAB2 + RB-SSOR` | 23,60 | 5,112 s | 511,16 ms | $2{,}21\times 10^{-6}$ | -0,16443 | 1,19× |
| **7** | `MONO + BiCGSTAB2 + JACOBI` | 45,50 | 6,076 s | 607,60 ms | $9{,}48\times 10^{-7}$ | -0,16443 | 1,00× (réf.) |
| **8** | `AAL + BiCGSTAB2 + RB-SSOR` | 173,70 | 51,474 s | 5147,40 ms | $2{,}00\times 10^{-5}$ | -0,16575 | 0,12× |

**Analyse algorithmique** :
- Les **6 solveurs monolithiques** convergent tous vers exactement la même vitesse minimale (`u_min = -0.16443` à 5 chiffres).
- En régime monolithique, **`BiCGSTAB + BT-GMG`** et **`GMRES(30) + BT-GMG`** dominent nettement **`BiCGSTAB(2) + BT-GMG`** en temps de calcul : une itération de `GMRES(30)` n'applique $P^{-1}$ qu'**1 fois**, `BiCGSTAB` **2 fois**, contre **4 fois** pour `BiCGSTAB(2)`. Lorsque le préconditionneur `BT-GMG` est fort, 16,9 applis de $P^{-1}$ (`GMRES`) ou 19,6 (`BiCGSTAB`) coûtent bien moins cher en communications que les 20 applis + produits scalaires de `BiCGSTAB(2)`.
- En revanche, `BiCGSTAB(2)` reste précieux sur les opérateurs fortement non normaux / convection dominante ou forts sauts de densité VOF (Semaine 2) grâce à son lissage MR(2).
- `AAL + RB-SSOR` souffre sévèrement en 3D du mauvais conditionnement du terme grad-div $r\nabla(\nabla\cdot \mathbf{u})$ sans préconditionneur bloc/multigrille dédié.

---

## 3. Batterie D — Haute Résolution $64^3$ ($>1{,}05\text{M}$ DDLs) & Scaling Fort MPI (`np = 1, 4, 8`)

Grille $64^3 = 262\,144$ mailles (**$1\,060\,864$ DDLs monolithiques**), Cavité 3D $Re = 100$, $\Delta t = 0{,}025$, 5 pas.

| Configuration | Iters moy. (`np=1/4/8`) | `np=1` (ms/pas) | `np=4` (ms/pas) | `np=8` (ms/pas) | Speedup `1→4` | $\max|\nabla\cdot\mathbf{u}|$ | $u_{\min}$ (`np=1/4/8`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`STD_PROJ + BiCG2 + GMG`** | 9,60 | 964,36 | **600,53** | 1038,24 | **1,61×** | **$1{,}50\times 10^{-7}$** | -0,13885 |
| **`MONO + BiCGSTAB + BT-GMG`** | 12,20 | 1795,97 | **1167,52** | 1965,20 | **1,54×** | $6{,}27\times 10^{-6}$ | -0,14224 |
| **`MONO + GMRES(30) + BT-GMG`** | 20,80 | 2110,15 | **1248,59** | 2366,70 | **1,69×** | $7{,}24\times 10^{-6}$ | -0,14224 |
| `MONO + BiCGSTAB2 + BT-GMG` | 6,20 | 2361,85 | **1535,16** | 2667,54 | **1,54×** | $5{,}20\times 10^{-6}$ | -0,14224 |
| `MONO + BiCGSTAB2 + BT-RB` | 13,80 | 5059,56 | **3432,88** | 5996,26 | **1,47×** | $1{,}01\times 10^{-5}$ | -0,14224 |

**Constats majeurs à $>1{,}05\text{M}$ DDLs** :
1. **Invariance MPI absolue** : nombres d'itérations, divergences maximales et $u_{\min}$ sont **rigoureusement identiques** entre `np=1`, `np=4` et `np=8` sur les 5 configurations (validation de la parité globale `(i_g+j_g+k_g) mod 2` et des opérations collectives distribuées).
2. **Avantage croissant du Multigrille `BT-GMG`** : entre $32^3$ et $64^3$, `BT-RB` (sans GMG) voit ses itérations presque doubler (`7,40 → 13,80`), alors que `BT-GMG` n'augmente que de `+24%` (`5,00 → 6,20`). À $64^3$ sur `np=4`, **`MONO + BiCGSTAB + BT-GMG` est 2,94× plus rapide que `MONO + BiCGSTAB2 + BT-RB`**.
3. **Effet de l'architecture hybride Apple M1 (4 P-cores + 4 E-cores)** :
   - Sur `np=4`, les 4 rangs MPI occupent exclusivement les **4 cœurs Performance (P-cores)** homogènes : le solveur `STD_PROJ+GMG` atteint **600,5 ms/pas** (**~437 000 mailles·pas/s**), limité uniquement par la bande passante mémoire unifiée.
   - Sur `np=8`, 4 rangs sont placés sur les **4 cœurs Efficacité (E-cores)** ~2× plus lents ; les barrières synchrones (`MPI_Allreduce` / `MPI_Waitall`) imposent au groupe la cadence des E-cores. Sur poste Apple Silicon M1, le sweet spot local est `np=4` (sur nœud cluster HPC homogène Xeon/EPYC, tous les cœurs sont identiques).

---

## 4. Batterie C — Validation Physique Quantitative 3D (Références Littérature)

Exécutée en Release sur `np=8` (`./build_release/bench_j5_solvers_3d --validate`) :

| Cas test | Grille / Paramètres | Grandeur mesurée | COVOF-3D | Référence littérature | Écart relatif | $\max|\nabla\cdot\mathbf{u}|$ | Temps (`np=8`) | Statut |
|---|---|---|---:|---:|---:|---:|---:|:---:|
| **V1 — Cavité entraînée 3D** | $32^3$, $Re=100$, Gear BDF2, `STD_PROJ+GMG` | $u_{\min}(x=0{,}5, z=0{,}5)$ | **-0,21092** | -0,215 (Albensoeder & Kuhlmann, 2005) | **1,90 %** | $4{,}60\times 10^{-8}$ | 19,32 s (81 pas) | **PASS** |
| **V2 — Cavité thermique 3D** | $24^3$, $Ra=10^4$, $Pr=0{,}71$, Boussinesq | $\overline{Nu}$ paroi chaude | **2,1421** | 2,054 (Tric et al., 2000) | **4,29 %** | $1{,}38\times 10^{-6}$ | 4,98 s (32 pas) | **PASS** |
| **V3 — Sphère Darcy-Brinkman 3D** | $48\times 24\times 24$, $Re=20$, $K=10^{-6}$, `MONO+BT-GMG` | Coefficient de traînée $C_d$ | **2,687** | 2,610 (Schiller-Naumann, milieu infini) | **2,95 %** | $1{,}41\times 10^{-6}$ | 13,30 s (35 pas) | **PASS** |

> *Note V3* : le léger excès positif (+2,95 %) par rapport à la corrélation de Schiller-Naumann en milieu infini est physiquement attendu du fait du blocage de canal ($D/H = 0{,}4/2{,}0 = 0{,}20$).

---

## 5. Recommandations Opérationnelles de Sélection Solveur / Préconditionneur

| Régime physique | Couplage recommandé | Solveur Krylov | Préconditionneur | Justification |
|---|---|---|---|---|
| **Monophasique incompressible / thermique standard** | `STANDARD_PROJECTION` | `BiCGSTAB2` (vitesse) + `PCG` (pression) | `GMG` 3D | **Le plus rapide** (`600 ms/pas` à $64^3$) et divergence machine ($\sim 10^{-8}$). |
| **Monolithique couplé (obstacles raides Brinkman, viscosité variable)** | `MONOLITHIC` | **`BiCGSTAB`** (ou `GMRES(30)`) | **`BT_SBP_GMG`** | **Meilleur compromis vitesse/robustesse monolithique** (2,94× plus rapide que `BT-RB` à $64^3$, 4,86× plus rapide que `JACOBI` à $32^3$). |
| **Diphasique VOF forts sauts $\rho_1/\rho_2$, $\mu_1/\mu_2$ (Semaine 2+)** | `MONOLITHIC` | `BiCGSTAB2` ou `GMRES(30)` | `BT_SBP_GMG` | Stabilité MR(2) / orthogonalisation Arnoldi face aux spectres non normaux. |

---

## 6. Reproductibilité

```bash
# Porte qualité complète Debug (17/17 tests, -std=f2018 -Werror -fcheck=all -ffpe-trap)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DCMAKE_Fortran_FLAGS="-Werror"
cmake --build build -j4
ctest --test-dir build --output-on-failure

# Batterie de confrontation Release complète
cmake -S . -B build_release -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_FLAGS="-Werror"
cmake --build build_release -j4
mpirun -np 1 ./build_release/bench_j5_solvers_3d --elliptic
mpirun -np 8 ./build_release/bench_j5_solvers_3d --elliptic
mpirun -np 8 ./build_release/bench_j5_solvers_3d --matrix
mpirun -np 8 ./build_release/bench_j5_solvers_3d --validate
mpirun -np 4 ./build_release/bench_j5_solvers_3d --grid64
```
