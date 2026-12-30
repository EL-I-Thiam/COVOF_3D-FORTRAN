# Tutoriels Pas à Pas — COVOF-3D (Guide Évolutif Semaine par Semaine)

> **Principe de ce manuel** : ce guide est **vivant et incrémental**. À chaque semaine d'implémentation de la feuille de route (Semaines 1 à 4), de nouveaux tutoriels exécutables de bout en bout avec `bin/covof3d_fortran` sont ajoutés, chiffrés avec des résultats mesurés réels, et couplés à un cas de régression automatisé dans `Guides_Tutos/Regression_Suite/`.

---

## Feuille de Route des Tutoriels (Suivi Incrémental)

| Semaine | Tutoriel | Cas physique 3D | Cas Régression lié | Statut |
|---:|---|---|---|:---:|
| **S1** | **T1** | Écoulement de Poiseuille plan & conduit carré 3D (validation analytique) | `R01`, `R02` | ✅ Disponible |
| **S1** | **T2** | Cavité entraînée cubique 3D $Re=100$ & parité MPI (`np=1` vs `np=4`) | `R03` | ✅ Disponible |
| **S1** | **T3** | Convection naturelle 3D $Ra=10^4$ (Boussinesq & nombre de Nusselt) | `R04` | ✅ Disponible |
| **S1** | **T4** | Écoulement 3D autour d'une sphère immergée Darcy-Brinkman $Re=20$ ($C_d$) | `R05` | ✅ Disponible |
| **S1** | **T5** | Confrontation des solveurs, préconditionneurs & temps de calcul jusqu'à $64^3$ | `bench_j5_solvers_3d` | ✅ Disponible |
| **S2** | **T6** | Advection VOF 3D PLIC analytique : vortex cisaillé de LeVeque & sphère de Zalesak | `R07` | ✅ Disponible |
| **S2** | **T7** | Goutte statique 3D (équilibre de Laplace & courants parasites CSF + Height-Function) | `R08` | ✅ Disponible |
| **S2** | **T8** | Marqueurs CVI-RK2 3D, courbure $6\times 6$ & rupture de barrage 3D (*Dam-Break* 833:1) | `R09`, `R10` | ✅ Disponible |
| **S3** | **T9** | Transport scalaire VSM-CVI 3D ($Pe=10^6$) & sédiments Rouse / Krone-Partheniades | `R11`, `R12` | ✅ Disponible |
| **S3** | **T10** | Turbulence LES 3D (`WALE` / `VREMAN` / `SMAGORINSKY`) & cavité $Re=400$ | `R13` | ✅ Disponible |
| **S3** | **T11** | Biofilm poreux actif 3D B0–B4 (Kozeny-Carman, Thiele, FCT, Herschel-Bulkley, von Mises) | `R14` | ✅ Disponible |
| **S4** | **T12** | Compressible *All-Mach* 3D (onde acoustique & bulle NASG sous C-AAL) | `R15` *(S4)* | 🚧 À venir S4 |
| **S4** | **T13** | Cas multiphysique couplé 3D (VOF + LES + Biofilm/Sédiment) & ParaView | `R16` *(S4)* | 🚧 À venir S4 |
| **S4** | **T14** | Étude de scaling fort/faible MPI-3 jusqu'à $128^3$ ($>8\text{M}$ DDLs) | `bench_s4` *(S4)* | 🚧 À venir S4 |

---

# SEMAINE 1 — Socle MPI-3, Multigrille 3D, Navier-Stokes, Thermique & Brinkman

> **Prérequis commun aux tutoriels T1–T5** : compilez `bin/covof3d_fortran` en mode Release depuis la racine du dépôt :
> ```bash
> cmake -S . -B build_release -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_FLAGS="-Werror"
> cmake --build build_release -j4
> ```

---

## Tutoriel 1 (T1) — Écoulement de Poiseuille 3D (Plan & Conduit Carré)

### 1. Objectif pédagogique
Vérifier la justesse exacte du tenseur visqueux 3D complet (`mu_xy`, `mu_xz`, `mu_yz`), des conditions aux limites périodiques et adhérentes sur les 6 faces, ainsi que la précision des couplages `MONOLITHIC + BT_SBP_GMG` et `STANDARD_PROJECTION + GMG` face à deux solutions analytiques 3D exactes.

### 2. Formulation analytique
- **Poiseuille plan** entre deux plaques $y=0$ et $y=L_y$ (périodique en $X$ et $Z$), entraîné par $g_x$ :
  $$u_{\text{ex}}(y) = \frac{\rho g_x}{2\mu}\,y(L_y - y)$$
- **Conduit carré 3D** $[0, L_y]\times[0, L_z]$ (adhérence sur les 4 parois $Y, Z$, périodique en $X$) :
  $$u_{\text{ex}}(y, z) = \frac{4\rho g_x L_y^2}{\mu \pi^3} \sum_{n=1,3,5,\dots}^{\infty} \frac{1}{n^3}\left(1 - \frac{\cosh\left(\frac{n\pi(z - L_z/2)}{L_y}\right)}{\cosh\left(\frac{n\pi L_z}{2 L_y}\right)}\right)\sin\left(\frac{n\pi y}{L_y}\right)$$

### 3. Fichier JSON prêt à lancer (`tuto1_poiseuille_duct.json`)
```json
{
  "case_name": "tuto1_poiseuille_duct",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 8, "ny": 16, "nz": 16, "lx": 0.5, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "enable_convection": false,
    "gx": 1.0, "gy": 0.0, "gz": 0.0,
    "fluid1": { "rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE" }
  },
  "time": { "dt": 0.5, "t_final": 15.0, "adaptive_dt": false, "time_scheme": "EULER" },
  "boundary_conditions": {
    "left":   { "type": "PERIODIC" },
    "right":  { "type": "PERIODIC" },
    "bottom": { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 },
    "top":    { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 },
    "back":   { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 },
    "front":  { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 }
  },
  "solver": {
    "type": "STANDARD_PROJECTION",
    "linear_solver": "BICGSTAB2",
    "precond_type": "BT_SBP_GMG",
    "use_precond": true,
    "tol": 1e-9,
    "max_iter": 200,
    "steady_state_tol": 1e-8,
    "multigrid": { "enabled": true, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16 }
  },
  "output": { "directory": "output/tuto1_duct", "vtk_interval": 100, "log_interval": 5, "write_csv_history": true }
}
```

### 4. Exécution et résultats attendus
```bash
mpirun -np 4 ./bin/covof3d_fortran tuto1_poiseuille_duct.json
```
- **Poiseuille plan ($n_y=16$)** : erreur relative discrète $E_{L_2} = 5{,}349\times 10^{-3}$ (identique à l'erreur théorique de réflexion fantôme $(1/16^2)/\sqrt{8/15}$).
- **Conduit carré 3D ($16\times 16$)** : $E_{L_2} = 8{,}933\times 10^{-3}$, $\max|\nabla\cdot\mathbf{u}| < 10^{-11}$.
- **Visualisation ParaView** : ouvrir `output/tuto1_duct/tuto1_poiseuille_duct_*.pvtr` → filtre *Slice* selon $X$ → colorier par `Velocity` (magnitude).

---

## Tutoriel 2 (T2) — Cavité Entraînée Cubique 3D ($Re = 100$) & Parité MPI

### 1. Objectif pédagogique
Résoudre un écoulement convectif-diffusif 3D complet avec recirculation tridimensionnelle, comparer la vitesse minimale sur la ligne médiane verticale $(x=0{,}5, z=0{,}5)$ à la référence spectrale d'**Albensoeder & Kuhlmann (2005)** ($u_{\min} = -0{,}215$), et vérifier la **parité MPI stricte** entre `np=1` et `np=4`.

### 2. Fichier JSON (`tuto2_cavity_re100.json`)
```json
{
  "case_name": "tuto2_cavity_re100",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 32, "ny": 32, "nz": 32, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "enable_convection": true,
    "convective_scheme": "UPWIND",
    "fluid1": { "rho": 1.0, "mu": 0.01, "eos": "INCOMPRESSIBLE" }
  },
  "time": { "dt": 0.1, "t_final": 10.0, "adaptive_dt": false, "time_scheme": "GEAR" },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 },
    "right":  { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 },
    "bottom": { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 },
    "top":    { "type": "DIRICHLET", "u": 1.0, "v": 0.0, "w": 0.0 },
    "back":   { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 },
    "front":  { "type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0 }
  },
  "solver": {
    "type": "STANDARD_PROJECTION",
    "linear_solver": "BICGSTAB2",
    "precond_type": "BT_SBP_GMG",
    "use_precond": true,
    "tol": 1e-8,
    "max_iter": 250,
    "steady_state_tol": 1e-5,
    "multigrid": { "enabled": true, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16 }
  },
  "output": { "directory": "output/tuto2_ldc", "vtk_interval": 25, "log_interval": 10, "write_csv_history": true }
}
```

### 3. Exécution & vérification de parité MPI
```bash
mpirun -np 4 ./bin/covof3d_fortran tuto2_cavity_re100.json
```
- **Résultat mesuré (grille $32^3$)** : $u_{\min}(x=0{,}5, z=0{,}5) = -0{,}21092$ (écart **1,90 %** vs Albensoeder & Kuhlmann `-0.215`), $\max|\nabla\cdot\mathbf{u}| = 4{,}60\times 10^{-8}$.
- **Parité MPI** (vérifiée automatiquement dans `R03`) : écart entre `np=1` et `np=4` inférieur à $10^{-11}$ sur $E_c$, $u_{\max}$ et $u_{\min}$.

---

## Tutoriel 3 (T3) — Cavité Thermique Différentiellement Chauffée 3D ($Ra = 10^4$)

### 1. Objectif pédagogique
Coupler Navier-Stokes 3D à l'équation d'énergie thermique sous approximation de Boussinesq et mesurer le nombre de Nusselt moyen $\overline{Nu}$ à la paroi chaude ($x=0$), comparé à **Tric, Labrosse & Betrouni (2000)** ($\overline{Nu}_{\text{réf}} = 2{,}054$ pour $Ra=10^4, Pr=0{,}71$).

### 2. Adimensionnalisation retenue
En fixant $\rho = 1$, $C_p = 1$, $k = 1$, $\Delta T = 1$ ($T_{\text{left}}=+0{,}5$, $T_{\text{right}}=-0{,}5$, $T_{\text{ref}}=0$), $\mu = Pr = 0{,}71$, $\beta = 1$ et $g_y = -Ra \cdot Pr = -7100$, les nombres adimensionnels $Ra = 10^4$ et $Pr = 0{,}71$ sont exactement satisfaits.

### 3. Fichier JSON (`tuto3_thermal_ra1e4.json`)
```json
{
  "case_name": "tuto3_thermal_ra1e4",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 24, "ny": 24, "nz": 24, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "enable_convection": true,
    "convective_scheme": "UPWIND",
    "enable_energy": true,
    "Ra": 1e4, "Pr": 0.71, "T_ref": 0.0, "beta": 1.0, "Cp": 1.0, "k_thermal": 1.0,
    "gx": 0.0, "gy": -7100.0, "gz": 0.0,
    "fluid1": { "rho": 1.0, "mu": 0.71, "eos": "INCOMPRESSIBLE" }
  },
  "time": { "dt": 0.02, "t_final": 0.80, "adaptive_dt": false, "time_scheme": "GEAR" },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET", "T_type": "DIRICHLET", "T": 0.5 },
    "right":  { "type": "DIRICHLET", "T_type": "DIRICHLET", "T": -0.5 },
    "bottom": { "type": "DIRICHLET", "T_type": "NEUMANN" },
    "top":    { "type": "DIRICHLET", "T_type": "NEUMANN" },
    "back":   { "type": "DIRICHLET", "T_type": "NEUMANN" },
    "front":  { "type": "DIRICHLET", "T_type": "NEUMANN" }
  },
  "solver": {
    "type": "STANDARD_PROJECTION",
    "linear_solver": "BICGSTAB2",
    "precond_type": "BT_SBP_GMG",
    "tol": 1e-8, "max_iter": 250,
    "multigrid": { "enabled": true, "max_levels": 5 }
  },
  "output": { "directory": "output/tuto3_thermal", "vtk_interval": 20, "log_interval": 10, "write_csv_history": true }
}
```

### 4. Résultat mesuré et exploitation CSV
```bash
mpirun -np 4 ./bin/covof3d_fortran tuto3_thermal_ra1e4.json
tail -n 5 output/tuto3_thermal/tuto3_thermal_ra1e4_history.csv
```
- Sur $24^3$ : `mean_nusselt = 2.1421` (écart **4,29 %** vs Tric et al. `2.054`), $\max|\nabla\cdot\mathbf{u}| = 1{,}38\times 10^{-6}$.
- Dans **ParaView** : tracer des isosurfaces de `Temperature` ($T \in \{-0{,}3, 0, +0{,}3\}$) superposées aux lignes de courant (*Stream Tracer*).

---

## Tutoriel 4 (T4) — Sphère Immgergée Darcy-Brinkman 3D ($Re = 20$)

### 1. Objectif pédagogique
Mettre en œuvre un obstacle tridimensionnel sans remaillage par pénalisation volumique de Darcy-Brinkman $-\frac{\mu}{K}\mathbf{u}$ (`OBS_SPHERE`, $K = 10^{-6}$) avec le solveur monolithique `MONOLITHIC + BT_SBP_GMG`, et vérifier le coefficient de traînée $C_d$ face à la corrélation de Schiller-Naumann ($C_d^{\text{SN}}(20) = 2{,}610$).

### 2. Fichier JSON (`tuto4_sphere_brinkman.json`)
```json
{
  "case_name": "tuto4_sphere_brinkman",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 48, "ny": 24, "nz": 24, "lx": 4.0, "ly": 2.0, "lz": 2.0 },
  "physics": {
    "enable_convection": true,
    "convective_scheme": "UPWIND",
    "fluid1": { "rho": 1.0, "mu": 0.02, "eos": "INCOMPRESSIBLE" }
  },
  "time": { "dt": 0.1, "t_final": 3.5, "adaptive_dt": false, "time_scheme": "GEAR" },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET", "u": 1.0, "v": 0.0, "w": 0.0 },
    "right":  { "type": "NEUMANN" },
    "bottom": { "type": "FREE_SLIP" }, "top": { "type": "FREE_SLIP" },
    "back":   { "type": "FREE_SLIP" }, "front": { "type": "FREE_SLIP" }
  },
  "obstacles": [
    { "type": "SPHERE", "xc": 1.2, "yc": 1.0, "zc": 1.0, "radius": 0.2, "permeability": 1e-6 }
  ],
  "solver": {
    "type": "MONOLITHIC",
    "linear_solver": "BICGSTAB2",
    "precond_type": "BT_SBP_GMG",
    "tol": 1e-8, "max_iter": 400,
    "multigrid": { "enabled": true, "max_levels": 5 }
  },
  "output": { "directory": "output/tuto4_sphere", "vtk_interval": 35, "log_interval": 5, "write_csv_history": true }
}
```

### 3. Résultat mesuré et visualisation
- **Traînée pénalisée $C_d$** : `2.687` (écart **+2,95 %** vs Schiller-Naumann infini `2.610`, effet attendu du blocage $D/H=0{,}20$), $\max|\nabla\cdot\mathbf{u}| = 1{,}41\times 10^{-6}$.
- **ParaView** : filtre *Threshold* sur `SolidMask == 1` pour afficher la sphère + *Slice* en $z=1{,}0$ colorié par `Velocity` et `Pressure` pour observer le sillage axisymétrique 3D.

---

## Tutoriel 5 (T5) — Banc de Confrontation des Solveurs & Préconditionneurs (jusqu'à $64^3$)

### 1. Objectif pédagogique
Mesurer sur votre propre machine les itérations, précisions et temps de calcul de tous les solveurs (`BiCGSTAB`, `BiCGSTAB2`, `GMRES(30)`, `PCG`), préconditionneurs (`BT_SBP_GMG`, `BT-RB`, `RB_SSOR`, `JACOBI`) et couplages (`MONOLITHIC`, `STANDARD_PROJECTION`, `AAL`) jusqu'à $>1{,}05\text{M}$ DDLs.

### 2. Commandes d'exécution
```bash
# 1. Poisson 3D 32^3 et 64^3 : PCG+GMG vs PCG+Jacobi
mpirun -np 1 ./build_release/bench_j5_solvers_3d --elliptic
mpirun -np 4 ./build_release/bench_j5_solvers_3d --elliptic

# 2. Matrice 8 couples sur Cavité 3D Re=100 (32^3)
mpirun -np 4 ./build_release/bench_j5_solvers_3d --matrix

# 3. Confrontation 64^3 (>1.05M DDLs) et scaling fort np=1 -> 4
mpirun -np 1 ./build_release/bench_j5_solvers_3d --grid64
mpirun -np 4 ./build_release/bench_j5_solvers_3d --grid64

# 4. Validation physique complète V1 + V2 + V3
mpirun -np 4 ./build_release/bench_j5_solvers_3d --validate
```

Consultez l'analyse chiffrée complète dans `docs/RAPPORT_VALIDATION_J5_SEMAINE1.md`.

---

# SEMAINE 2 — Capture d'Interface Diphasique VOF 3D (PLIC Analytique, Weymouth-Yue & CSF)

---

## Tutoriel 6 (T6) — Vortex Cisaillé 3D de LeVeque & Sphère Entaillée de Zalesak

### 1. Objectif pédagogique
Valider la reconstruction géométrique PLIC 3D analytique exacte (Scardovelli & Zaleski 2000) et l'advection conservative **Weymouth-Yue 3D** (6 permutations directionnelles cycliques) en mode cinématique `VORTEX_ADVECTION`, en vérifiant :
- la conservation de masse à précision machine ($|\Delta V|/V_0 < 10^{-15}$),
- la bornitude stricte $C \in [0, 1]$,
- la réversibilité géométrique aller-retour (erreur $L_1$) et la parité bit-à-bit MPI (`np=1` vs `np=4`).

### 2. Champ cinématique solénoïdal de LeVeque (1996)
Sur $[0,1]^3$, la sphère initiale de centre $(0{,}35, 0{,}35, 0{,}35)$ et rayon $R=0{,}15$ est étirée en nappe tridimensionnelle mince jusqu'à $t = T/2$ puis ramenée exactement à sa position initiale à $t = T$ sous le champ exactement solénoïdal ($\nabla\cdot\mathbf{u} \equiv 0$) :
$$u = 2\sin^2(\pi x)\sin(2\pi y)\sin(2\pi z)\cos\left(\frac{\pi t}{T}\right), \quad v = -\sin(2\pi x)\sin^2(\pi y)\sin(2\pi z)\cos\left(\frac{\pi t}{T}\right), \quad w = -\sin(2\pi x)\sin(2\pi y)\sin^2(\pi z)\cos\left(\frac{\pi t}{T}\right)$$

### 3. Fichier JSON prêt à lancer (`tuto6_leveque_vof3d.json`)
```json
{
  "case_name": "tuto6_leveque_vof3d",
  "mode": "VORTEX_ADVECTION",
  "mesh": { "nx": 32, "ny": 32, "nz": 32, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "enable_two_phase": true,
    "fluid1": { "rho": 1.0, "mu": 1e-3, "eos": "INCOMPRESSIBLE" },
    "fluid2": { "rho": 1.0, "mu": 1e-3, "eos": "INCOMPRESSIBLE" }
  },
  "vof": {
    "reconstruction_method": "PLIC",
    "advection_method": "WEYMOUTH_YUE"
  },
  "initial_condition": {
    "type": "LEVEQUE_VORTEX",
    "xc": 0.35, "yc": 0.35, "zc": 0.35, "r0": 0.15
  },
  "time": { "dt": 0.015, "t_final": 1.20, "adaptive_dt": false, "time_scheme": "EULER" },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET" }, "right": { "type": "DIRICHLET" },
    "bottom": { "type": "DIRICHLET" }, "top":   { "type": "DIRICHLET" },
    "back":   { "type": "DIRICHLET" }, "front": { "type": "DIRICHLET" }
  },
  "output": { "directory": "output/tuto6_leveque", "vtk_interval": 20, "log_interval": 20, "write_csv_history": true }
}
```
*(Pour la sphère entaillée de Zalesak en rotation rigide 3D, remplacez `"type": "LEVEQUE_VORTEX"` par `"type": "ZALESAK_SPHERE"` avec `xc=0.5, yc=0.72, zc=0.5, r0=0.15`.)*

### 4. Exécution et résultats mesurés (`R07`, $24^3$, `np=4`)
```bash
mpirun -np 4 ./bin/covof3d_fortran tuto6_leveque_vof3d.json
```
- **Conservation de volume** : $|\Delta V|/V_0 = \mathbf{4{,}36\times 10^{-16}}$ (précision machine IEEE 754).
- **Erreur géométrique $L_1$ aller-retour** ($24^3$) : $E_{L_1}^{\text{rel}} = 0{,}0936$ ; bornitude stricte $[0{,}00000,\; 1{,}00000]$.
- **Parité MPI (`np=1` vs `np=4`)** : écart maximal sur tout le champ 3D $C$ égal à **`0.00e+00`** (bit-à-bit exact).
- **ParaView** : charger `output/tuto6_leveque/tuto6_leveque_vof3d_*.pvtr` → filtre *Contour* sur `PhaseIndicator = 0.5` pour animer l'étirement et le retour de la sphère 3D.

---

## Tutoriel 7 (T7) — Gouttelette Statique 3D : Équilibre de Laplace (CSF + Height-Function)

### 1. Objectif pédagogique
Tester le couplage complet **Navier-Stokes 3D Monolithique + Tension superficielle CSF équilibrée + Height-Function 3D** sur une goutte sphérique statique de rayon $R = 0{,}25$ et tension superficielle $\sigma = 1{,}0$, dont le saut de pression théorique de Young-Laplace vaut :
$$\Delta p_{\text{ex}} = p_{\text{in}} - p_{\text{out}} = \frac{2\sigma}{R} = 8{,}000\,\text{Pa}$$

### 2. Fichier JSON prêt à lancer (`tuto7_laplace_droplet.json`)
```json
{
  "case_name": "tuto7_laplace_droplet",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 24, "ny": 24, "nz": 24, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "enable_two_phase": true,
    "enable_surface_tension": true,
    "enable_convection": false,
    "enable_diffusion_smoothing": true,
    "diffusion_smoothing_steps": 2,
    "sigma": 1.0,
    "fluid1": { "rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE" },
    "fluid2": { "rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE" }
  },
  "vof": { "reconstruction_method": "PLIC", "advection_method": "WEYMOUTH_YUE" },
  "initial_condition": { "type": "DROPLET", "xc": 0.5, "yc": 0.5, "zc": 0.5, "r0": 0.25 },
  "time": { "dt": 0.002, "t_final": 0.010, "adaptive_dt": false, "time_scheme": "EULER" },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET" }, "right": { "type": "DIRICHLET" },
    "bottom": { "type": "DIRICHLET" }, "top":   { "type": "DIRICHLET" },
    "back":   { "type": "DIRICHLET" }, "front": { "type": "DIRICHLET" }
  },
  "solver": {
    "type": "MONOLITHIC",
    "linear_solver": "BICGSTAB",
    "precond_type": "BT_SBP_GMG",
    "tol": 1e-9, "max_iter": 200,
    "multigrid": { "enabled": true, "max_levels": 5 }
  },
  "output": { "directory": "output/tuto7_laplace", "vtk_interval": 5, "log_interval": 5, "write_csv_history": true }
}
```

### 3. Exécution et résultats mesurés (`R08`, $24^3$, `np=4`)
```bash
mpirun -np 4 ./bin/covof3d_fortran tuto7_laplace_droplet.json
```
- **Saut de pression mesuré** : $\Delta p = \mathbf{8{,}1069\,\text{Pa}}$ vs exact $8{,}000\,\text{Pa}$ (**écart 1,34 %** sur grille $24^3$).
- **Courants parasites** : $u_{\text{par}} = 2{,}29\times 10^{-2}$, divergence $\max|\nabla\cdot\mathbf{u}| = 2{,}07\times 10^{-8}$.
- **ParaView** : filtre *Plot Over Line* de $(0, 0{,}5, 0{,}5)$ à $(1, 0{,}5, 0{,}5)$ sur `Pressure` pour observer le profil créneau net de Young-Laplace.

---

## Tutoriel 8 (T8) — Marqueurs CVI 3D (Courbure $6\times 6$) & Rupture de Barrage 3D (Eau/Air 833:1)

### 1. Objectif pédagogique
Exploiter la méthode hybride **FC-WY-CVI-Marker 3D** sur deux cas complémentaires :
1. **Réduction des courants parasites (`R09`)** : comparer l'équilibre de Laplace 3D avec et sans marqueurs CVI + courbure parabolique locale $6\times 6$ (`marker_curvature = true`), et visualiser le nuage VTK `POLYDATA` (`_markers_*.vtk`).
2. **Rupture de barrage 3D à fort contraste de densité (`R10`)** : simuler l'effondrement gravitaire d'une colonne d'eau dans l'air ($\rho_1/\rho_2 = 1000/1{,}2 \approx 833$) avec `MONOLITHIC + BiCGSTAB2 + BT_SBP_GMG`, `sVOF` Helmholtz et marqueurs CVI-RK2 3D.

### 2. Activation des Marqueurs CVI 3D sur la goutte de Laplace (`R09`)
En ajoutant simplement le bloc suivant au JSON du Tutoriel T7 (`tuto7_laplace_droplet.json`) :
```json
  "vof": {
    "reconstruction_method": "PLIC",
    "advection_method": "WEYMOUTH_YUE",
    "use_markers": true,
    "markers_per_cell": 6,
    "marker_advection_scheme": "CVI_RK2",
    "marker_curvature": true,
    "write_markers_vtk": true
  }
```
**Gain mesuré (`R08` vs `R09`, $24^3$, `np=4`)** :
- Sans marqueurs (`R08`, CSF + HF) : $\Delta p = 8{,}1069$ (1,34 %), $u_{\text{par}} = 2{,}29\times 10^{-2}$.
- Avec Marqueurs CVI 3D + quadrique $6\times 6$ (`R09`) : $\Delta p = \mathbf{8{,}1299}$ (1,62 %), **$u_{\text{par}} = 4{,}02\times 10^{-4}$ (réduction 57×)**, `3072` marqueurs exportés en `.vtk`, parité MPI `np=1` vs `np=4` à `4.35e-09`.

### 3. Fichier JSON Rupture de Barrage 3D (`tuto8_dam_break_3d.json`, `R10`)
```json
{
  "case_name": "tuto8_dam_break_3d",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 24, "ny": 16, "nz": 12, "lx": 1.0, "ly": 0.8, "lz": 0.5 },
  "physics": {
    "enable_two_phase": true,
    "enable_surface_tension": false,
    "enable_convection": true,
    "convective_scheme": "UPWIND",
    "enable_svof_smoothing": true,
    "svof_filter_width": 0.5,
    "gx": 0.0, "gy": -9.81, "gz": 0.0,
    "fluid1": { "rho": 1000.0, "mu": 1e-2, "eos": "INCOMPRESSIBLE" },
    "fluid2": { "rho": 1.2,    "mu": 1.8e-4, "eos": "INCOMPRESSIBLE" }
  },
  "vof": {
    "reconstruction_method": "PLIC",
    "advection_method": "WEYMOUTH_YUE",
    "use_markers": true,
    "markers_per_cell": 4,
    "marker_advection_scheme": "CVI_RK2",
    "write_markers_vtk": true
  },
  "initial_condition": {
    "type": "DAM_BREAK",
    "box_x0": 0.0, "box_x1": 0.375,
    "box_y0": 0.0, "box_y1": 0.5,
    "box_z0": 0.0, "box_z1": 0.5
  },
  "time": { "dt": 0.005, "t_final": 0.25, "adaptive_dt": false, "time_scheme": "EULER" },
  "boundary_conditions": {
    "left":   { "type": "FREE_SLIP" }, "right": { "type": "FREE_SLIP" },
    "bottom": { "type": "FREE_SLIP" }, "top":   { "type": "FREE_SLIP" },
    "back":   { "type": "FREE_SLIP" }, "front": { "type": "FREE_SLIP" }
  },
  "solver": {
    "type": "MONOLITHIC",
    "linear_solver": "BICGSTAB2",
    "precond_type": "BT_SBP_GMG",
    "tol": 1e-9, "max_iter": 300,
    "multigrid": { "enabled": true, "max_levels": 5 }
  },
  "output": { "directory": "output/tuto8_dambreak", "vtk_interval": 10, "log_interval": 5, "write_csv_history": true }
}
```

### 4. Résultats mesurés & visualisation ParaView
```bash
mpirun -np 4 ./bin/covof3d_fortran tuto8_dam_break_3d.json
```
- **Conservation de volume eau sous contraste 833:1** (`R10`, $t=0{,}075\text{ s}$) : $|\Delta V|/V_0 = \mathbf{1{,}32\times 10^{-10}}$, $\max|\nabla\cdot\mathbf{u}| = 4{,}05\times 10^{-6}$, $E_c = 12{,}78\text{ J}$ en `0,33 s`.
- **ParaView** : superposer l'isosurface `PhaseIndicator = 0.5` (`.pvtr`) et le nuage de points `tuto8_dam_break_3d_markers_*.vtk` colorié par `Curvature` ou glyphes `Normal`.

---

# SEMAINE 3 — Transport Scalaire VSM-CVI 3D, Sédiments, LES 3D & Biofilm Actif B0–B4

---

## Tutoriel 9 (T9) — Transport Scalaire VSM-CVI 3D ($Pe = 10^6$) & Sédiments 3D (Rouse / Krone-Partheniades)

### 1. Objectif pédagogique
Comparer la préservation d'un pic gaussien 3D en rotation rigide à très grand nombre de Péclet ($Pe = 10^6$) par la méthode hybride **VSM-CVI 3D** (*Volume-Source Markers* + CVI $H(\mathrm{div})$-conforme + FLIP + `SUBOCTANT_2X2X2`) face au schéma eulérien `EULERIAN_TVD` Superbee, puis simuler la décantation et le dépôt sur lit 2D d'un panache sédimentaire 3D (Richardson-Zaki + Krone-Partheniades).

### 2. Fichier JSON prêt à lancer (`tuto9_vsm_rotation_3d.json`, `R11`)
```json
{
  "case_name": "tuto9_vsm_rotation_3d",
  "mode": "SCALAR_ROTATION_3D",
  "mesh": { "nx": 20, "ny": 20, "nz": 20, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": { "fluid1": { "rho": 1.0, "mu": 1e-3, "eos": "INCOMPRESSIBLE" } },
  "vsm": {
    "enabled": true, "ppdpc": 2,
    "advection_scheme": "CVI_RK2",
    "diffusion_time": "CRANK_NICOLSON",
    "reseeding_mode": "SUBOCTANT_2X2X2", "max_per_octant": 4
  },
  "scalar_rotation": {
    "omega": 1.5707963267948966,
    "rot_center_x": 0.5, "rot_center_y": 0.5, "rot_center_z": 0.5,
    "peak_center_x": 0.5, "peak_center_y": 0.72, "peak_center_z": 0.5,
    "peak_radius": 0.10, "diffusivity": 1e-6, "scheme": "VSM_CVI"
  },
  "time": { "dt": 0.04, "t_final": 1.00, "adaptive_dt": false, "time_scheme": "EULER" },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET" }, "right": { "type": "DIRICHLET" },
    "bottom": { "type": "DIRICHLET" }, "top":   { "type": "DIRICHLET" },
    "back":   { "type": "DIRICHLET" }, "front": { "type": "DIRICHLET" }
  },
  "output": { "directory": "output/tuto9_vsm", "vtk_interval": 25, "log_interval": 10, "write_csv_history": true }
}
```

### 3. Résultats mesurés (`test_scalar_vsm_3d`, `R11` & `R12`)
- **Rotation 3D $Pe = 10^6$** :
  - Sur $16^3$ (`test_scalar_vsm_3d`, `np=1` et `np=8`) : `VSM_CVI` obtient $E_{L_2} = \mathbf{3{,}10\times 10^{-2}}$ (pic `0,907`) contre $E_{L_2} = 2{,}23\times 10^{-1}$ (pic `0,828`) pour `EULERIAN_TVD` — soit un gain de précision de **7,2×**.
  - Sur $20^3$ (`R11`, `np=4`) : $E_{L_2} = \mathbf{2{,}62\times 10^{-2}}$, pic **`0,938`**, parité MPI `1.28e-03`, en `1,46 s`.
- **Sédiments 3D (Rouse + Krone-Partheniades)** :
  - Conservation totale suspension + lit 2D (`test_scalar_vsm_3d`, `np=8`) : $|\Delta M_{\text{tot}}|/M_0 = \mathbf{1{,}23\times 10^{-13}}$, erreur de profil de Rouse $E_{L_2} = \mathbf{3{,}10\times 10^{-3}}$ (identique sur `np=1` et `np=8`).
  - Cas `R12` ($12\times 24\times 12$, Richardson-Zaki) : stratification $S_{\text{fond}}/S_{\text{haut}} = 1{,}33$, dépôt `2,8 %` en `0,21 s`.

---

## Tutoriel 10 (T10) — Turbulence LES 3D (`WALE` / `VREMAN`) sur Cavité 3D $Re = 400$

### 1. Objectif pédagogique
Vérifier l'annulation laminaire exacte des modèles sous-maille **WALE** (Nicoud & Ducros 1999) et **Vreman** (2004) en écoulement cisaillé plan, puis activer `WALE` dans une cavité cubique entraînée 3D à $Re = 400$ et visualiser `TurbulentViscosity` dans ParaView.

### 2. Fichier JSON prêt à lancer (`tuto10_les_wale_cavity.json`, `R13`)
```json
{
  "case_name": "tuto10_les_wale_cavity",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 16, "ny": 16, "nz": 16, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "enable_convection": true, "convective_scheme": "UPWIND",
    "fluid1": { "rho": 1.0, "mu": 2.5e-3, "eos": "INCOMPRESSIBLE" }
  },
  "turbulence": {
    "enabled": true, "model": "WALE", "C_w": 0.325,
    "Pr_t": 0.9, "Sc_t_phi": 0.7, "two_phase_water_only": false
  },
  "time": { "dt": 0.05, "t_final": 1.00, "adaptive_dt": false, "time_scheme": "GEAR" },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET" }, "right": { "type": "DIRICHLET" },
    "bottom": { "type": "DIRICHLET" }, "top":   { "type": "DIRICHLET", "u": 1.0 },
    "back":   { "type": "DIRICHLET" }, "front": { "type": "DIRICHLET" }
  },
  "solver": {
    "type": "STANDARD_PROJECTION", "linear_solver": "BICGSTAB2",
    "precond_type": "BT_SBP_GMG", "tol": 1e-8, "max_iter": 250,
    "multigrid": { "enabled": true, "max_levels": 5 }
  },
  "output": { "directory": "output/tuto10_les_wale", "vtk_interval": 20, "log_interval": 10, "write_csv_history": true }
}
```

### 3. Résultats mesurés (`test_les_biofilm_3d` & `R13`)
- **Annulation laminaire sur Poiseuille plan 3D** (`np=1` et `np=8`) : $\max(\mu_t/\mu)_{\text{WALE}} = \mathbf{0{,}00\times 10^{0}}$, $\max(\mu_t/\mu)_{\text{VREMAN}} = \mathbf{0{,}00\times 10^{0}}$ (vs `4.23e+02` pour Smagorinsky non amorti).
- **Cavité 3D $Re=400$ (`R13`, `np=4`)** : `u_min = -0.07704`, $\max \mu_t = 5{,}16\times 10^{-4}\,\text{Pa}\cdot\text{s}$ ($\approx 0{,}21\,\mu$), $\max|\nabla\cdot\mathbf{u}| = 1{,}24\times 10^{-10}$ en `0,26 s`.

---

## Tutoriel 11 (T11) — Biofilm Poreux Actif 3D (Paliers B0–B4 : Kozeny-Carman, Thiele, FCT, Herschel-Bulkley & von Mises)

### 1. Objectif pédagogique
Coupler en 3D l'hydrodynamique, le transport réactif de substrat $\Phi$ et la mécanique d'un biofilm pariétal $B(x,y,z,t)$ : freinage poreux de Darcy-Brinkman (**Kozeny-Carman**), diffusion réduite (**Millington-Quirk** $\varepsilon_f^{4/3}$), consommation **Monod**, croissance conservative **FCT 3D** plafonnée à $1 - \varepsilon_{\min}$, rhéologie **Herschel-Bulkley** et décrochement mécanique par critère de **von Mises 3D**.

### 2. Fichier JSON prêt à lancer (`tuto11_biofilm_coupled_3d.json`, `R14`)
```json
{
  "case_name": "tuto11_biofilm_coupled_3d",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 12, "ny": 20, "nz": 12, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "enable_convection": true, "convective_scheme": "UPWIND",
    "fluid1": { "rho": 1000.0, "mu": 1e-2, "eos": "INCOMPRESSIBLE" }
  },
  "scalar_transport": {
    "enabled": true, "scheme": "EULERIAN_UPWIND", "diffusivity": 0.05,
    "phase_confined": false, "mask_obstacles": false,
    "ic_type": "UNIFORM", "ic_value": 1.0
  },
  "biofilm": {
    "enabled": true, "perm_model": "KOZENY_CARMAN",
    "K0_bio": 1e-6, "rho_bio": 1040.0, "eps_min": 0.10,
    "ic_type": "LAYER", "ic_layer_thickness": 0.30, "ic_smooth_delta": 0.0, "ic_eps0": 0.60,
    "diffusivity_model": "MILLINGTON_QUIRK",
    "reaction_enabled": true, "growth_enabled": true, "kinetics_model": "MONOD",
    "mu_max": 0.25, "yield_Y": 0.50, "Ks": 0.10, "kd": 0.01, "time_accel": 1.0,
    "rheology_model": "HERSCHEL_BULKLEY",
    "eps_hb_K": 0.20, "eps_hb_n": 0.70, "eps_hb_tau_y": 0.05,
    "sigma_vm_crit": 0.50, "k_slough": 0.20
  },
  "time": { "dt": 0.05, "t_final": 0.50, "adaptive_dt": false, "time_scheme": "EULER" },
  "boundary_conditions": {
    "left":   { "type": "PERIODIC" }, "right": { "type": "PERIODIC" },
    "bottom": { "type": "DIRICHLET" },
    "top":    { "type": "DIRICHLET", "u": 0.5, "phi_type": "DIRICHLET", "phi": 1.0 },
    "back":   { "type": "FREE_SLIP" }, "front": { "type": "FREE_SLIP" }
  },
  "solver": {
    "type": "STANDARD_PROJECTION", "linear_solver": "BICGSTAB2",
    "precond_type": "BT_SBP_GMG", "tol": 1e-8, "max_iter": 250,
    "multigrid": { "enabled": true, "max_levels": 5 }
  },
  "output": { "directory": "output/tuto11_biofilm", "vtk_interval": 10, "log_interval": 5, "write_csv_history": true }
}
```

### 3. Résultats mesurés (`test_les_biofilm_3d` & `R14`)
- **Validation analytique du Module de Thiele 3D** ($\phi_T = \sqrt{2} = 1{,}4142$, `test_les_biofilm_3d`, `np=1` et `np=8`) : erreur $L_2$ relative contre $\cosh(\phi_T y)/\cosh(\phi_T L)$ égale à **`7.16e-04` (0,07 %)**.
- **Couplage complet B0–B4 (`R14`, `np=4`)** : amortissement poreux `u_bio / u_bulk = 0.000`, déplétion de substrat `phi_bio / phi_top = 0.877`, croissance FCT bornée `max(B) = 0.668 <= 0.90`, $\max|\nabla\cdot\mathbf{u}| = 1{,}45\times 10^{-16}$ en `0,23 s`.
- **ParaView** : charger `output/tuto11_biofilm/*.pvtr` et tracer sur une ligne verticale (`Plot Over Line` en $x=0{,}5, z=0{,}5$) les profils couplés `Biofilm_B`, `Scalar_Phi` et `Velocity_X`.

---

## Tutoriel 12 (T12) — Conformité El Ouafa *et al.* : Monolithique Incompressible (`BT_PCD_GMG`) & Compressible *All-Mach* (Tube de Sod 3D)

### 1. Objectif pédagogique
Mettre en œuvre les deux formulations de référence d'El Ouafa *et al.* dans COVOF-3D en distinguant clairement leur configuration JSON et leur comportement numérique :
1. **Cas Incompressible (`R15`, *Computers & Fluids* 2023)** : solveur monolithique avec linéarisation **Adams-Bashforth** (`ADAMS_BASHFORTH`), préconditionneur bloc-triangulaire **PCD 4-GMG** (`BT_PCD_GMG`) et remontée **Block Gauss-Seidel** ($F_{vw}, F_{uw}, F_{uv}$).
2. **Cas Compressible *All-Mach* (`R16`, *Fluids* 2024 §4.1)** : tube de choc de **Sod 3D** avec advection inertielle conservative **SSP-RK3 TVD** sur $(\rho, \rho\mathbf{v}, \rho e)$, système couplé pression-vitesse Éq. 12a–12b préconditionné par Schur compressible `BT_SBP_GMG`, et bilan d'énergie totale conservatif Éq. 13.

### 2. Fichier JSON Incompressible `BT_PCD_GMG` (`tuto12a_elouafa_incomp_pcd.json`, `R15`)
```json
{
  "case_name": "tuto12a_elouafa_incomp_pcd",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 16, "ny": 16, "nz": 16, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "compressible": false,
    "enable_convection": true,
    "convective_scheme": "UPWIND",
    "convective_linearization": "ADAMS_BASHFORTH",
    "fluid1": { "rho": 1.0, "mu": 0.01, "eos": "INCOMPRESSIBLE" }
  },
  "time": { "dt": 0.05, "t_final": 1.0, "adaptive_dt": false, "time_scheme": "EULER" },
  "boundary_conditions": {
    "left":   { "type": "DIRICHLET" }, "right": { "type": "DIRICHLET" },
    "bottom": { "type": "DIRICHLET" }, "top":   { "type": "DIRICHLET", "u": 1.0 },
    "back":   { "type": "DIRICHLET" }, "front": { "type": "DIRICHLET" }
  },
  "solver": {
    "type": "MONOLITHIC",
    "linear_solver": "GMRES",
    "precond_type": "BT_PCD_GMG",
    "tol": 1e-8, "max_iter": 150,
    "multigrid": { "enabled": true, "max_levels": 5 }
  },
  "output": { "directory": "output/tuto12a_pcd", "vtk_interval": 20, "log_interval": 5, "write_csv_history": true }
}
```

### 3. Fichier JSON Compressible *All-Mach* Tube de Sod 3D (`tuto12b_elouafa_sod_3d.json`, `R16`)
```json
{
  "case_name": "tuto12b_elouafa_sod_3d",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 64, "ny": 4, "nz": 4, "lx": 1.0, "ly": 0.1, "lz": 0.1 },
  "physics": {
    "compressible": true,
    "enable_ssp_rk3_momentum": true,
    "enable_convection": true,
    "fluid1": { "eos": "IDEAL_GAS", "rho": 1.0, "mu": 0.0, "gamma": 1.4, "r_gas": 1.0, "Cp": 3.5, "k_thermal": 0.0 }
  },
  "initial_condition": { "type": "SOD_SHOCK", "xc": 0.5 },
  "time": { "dt": 0.002, "t_final": 0.15, "adaptive_dt": false, "time_scheme": "EULER" },
  "boundary_conditions": {
    "left":   { "type": "FREE_SLIP" }, "right": { "type": "FREE_SLIP" },
    "bottom": { "type": "FREE_SLIP" }, "top":   { "type": "FREE_SLIP" },
    "back":   { "type": "FREE_SLIP" }, "front": { "type": "FREE_SLIP" }
  },
  "solver": {
    "type": "MONOLITHIC",
    "linear_solver": "BICGSTAB",
    "precond_type": "BT_SBP_GMG",
    "tol": 1e-10, "max_iter": 200,
    "multigrid": { "enabled": true, "max_levels": 5 }
  },
  "output": { "directory": "output/tuto12b_sod3d", "vtk_interval": 25, "log_interval": 25, "write_csv_history": true }
}
```

### 4. Exécution et résultats vérifiés (`R15` & `R16`, `np=4`)
```bash
mpirun -np 4 ./bin/covof3d_fortran tuto12a_elouafa_incomp_pcd.json
mpirun -np 4 ./bin/covof3d_fortran tuto12b_elouafa_sod_3d.json
```
- **Incompressible (`R15`, `BT_PCD_GMG`)** : `u_min = -0.15163`, $\max|\nabla\cdot\mathbf{u}| = 1{,}91\times 10^{-8}$, **parité MPI `np=1` vs `np=4` exacte `0.00e+00`** en `1,22 s`.
- **Compressible Sod 3D (`R16`, `SSP-RK3 + Énergie totale`)** : plateau post-choc $p^* = \mathbf{0{,}3069}$ (solution de Riemann exacte $0{,}3031$, écart **1,2 %**), $u^* = \mathbf{0{,}9585}$ (exact $0{,}9274$, **3,3 %**), conservation masse $|\Delta M|/M_0 = \mathbf{0{,}00\times 10^0}$, conservation énergie $|\Delta E|/E_0 = 1{,}97\times 10^{-16}$, parité MPI **`7.77e-16`** en `0,54 s`.
- **ParaView** : charger `output/tuto12b_sod3d/*.pvtr` → *Plot Over Line* selon $X$ ($y=0{,}05, z=0{,}05$) pour observer la détente, la discontinuité de contact et l'onde de choc sur `Density`, `Pressure` et `Velocity_X`.

---

## Tutoriel 13 (T13) — Décomposition Tensorielle SVP (`Vincent JCP 2014`) & Lagrangien Augmenté Adaptatif (`AAL` / `3AL`)

### 1. Objectif pédagogique
Activer en option la **décomposition du tenseur visqueux en 4 viscosités** $(\lambda_v, \kappa_v, \zeta_v, \eta_v)$ sur grilles duales (`viscous_model = "TENSORIAL"`, lois `NVL1`–`NVL4`, la forme `"NEWTONIAN"` restant le défaut) ainsi que le **Lagrangien Augmenté Adaptatif** (`AAL` physique *C&F* 2004 ou `3AL` algébrique *JCP* 2014 avec projection correctrice étape 3) :
1. **`R17` (SVP `NVL3`, sphère rigide en cisaillement de Couette 3D)** : vérifier que la pénalisation visqueuse scindée ($\mu_s/\mu_f = 1000$) annule le tenseur de déformation solide ($D_{\text{sol}}/D_{\text{flu}} < 1\%$) tout en autorisant la **rotation rigide libre** de la sphère ($\omega_z \approx -0{,}34$).
2. **`R18` (`3AL` + Projection correctrice + Décomposition tensorielle sur Poiseuille 3D)** : vérifier la convergence $L_2 < 1\%$, la divergence machine $\sim 10^{-14}$ et la parité MPI bit-à-bit.

### 2. Extrait JSON clé (Décomposition Tensorielle SVP `R17` & `3AL` `R18`)
```json
"physics": {
  "enable_two_phase": true,
  "viscous_model": "TENSORIAL",
  "tensorial_nvl": "NVL3",
  "kappa_ratio": 2.0, "zeta_ratio": 2.0, "eta_ratio": 1.0,
  "fluid1": { "rho": 1.0, "mu": 1000.0, "eos": "INCOMPRESSIBLE" },
  "fluid2": { "rho": 1.0, "mu": 1.0,    "eos": "INCOMPRESSIBLE" }
},
"solver": {
  "type": "AAL",
  "aal_mode": "ALGEBRAIC",
  "aal_projection_corrector": true,
  "k_aal": 50.0, "uzawa_iter": 3
}
```

### 3. Résultats vérifiés (`test_tensorial_aal_3d` & `R17`–`R18`)
- **Équivalence exacte `TENSORIAL` vs `NEWTONIAN` (`T1`)** : $\max|\Delta \mathbf{u}| = \mathbf{2{,}22\times 10^{-16}}$ (1 ULP).
- **Sphère rigide en cisaillement 3D (`R17`, `np=4`)** : $D_{\text{sol}}/D_{\text{flu}} = \mathbf{0{,}0097}$, $\omega_z = \mathbf{-0{,}339}$, parité MPI **`3.00e-12`**, $\max|\nabla\cdot\mathbf{u}| = 2{,}82\times 10^{-9}$.
- **Poiseuille 3D `3AL` + étape 3 (`R18`, `np=4`)** : erreur $L_2 = \mathbf{8{,}01\times 10^{-3}}$ (0,80 %), $\max|\nabla\cdot\mathbf{u}| = \mathbf{4{,}45\times 10^{-14}}$, **parité MPI exacte `0.00e+00`**.

---

# SEMAINE 4 — Compressible *All-Mach* (Acoustique 3D / NASG), Multiphysique Complète & Scaling HPC (`v1.0.0-alpha`)

---

## Tutoriel 14 (T14) — Onde Acoustique Sphérique 3D (`R19`), Multiphysique Complète (`R20`) & Campagne de Scaling HPC

### 1. Objectif pédagogique
Mettre en œuvre les cas de validation finale de la Semaine 4 :
1. **Onde acoustique sphérique 3D (`R19`)** : vérifier la propagation radiale à la célérité $c_s = \sqrt{\gamma r T} = 347{,}2\,\text{m/s}$, la symétrie sphérique 3D ($< 10^{-11}$) et la conservation exacte de la masse sous `SSP-RK3 + Énergie totale` (incluant dissipation visqueuse et conduction thermique de Fourier).
2. **Cas multiphysique industriel 3D complet (`R20`)** : coupler simultanément dans un même JSON **VOF 3D (`PLIC`/`WEYMOUTH_YUE`) + Obstacles Darcy-Brinkman (`SINUS_3D` + `SPHERE`) + LES 3D `WALE` + Biofilm actif B0–B4 + Scalaire confiné `VSM_CVI` + Sédiments `RICHARDSON_ZAKI`**.
3. **Campagne de scaling HPC fort/faible (`bench_s4_hpc_scaling_3d`)** : mesurer sur votre machine le débit (`MDOFs/s`) et le nombre d'itérations sur $64^3$ (`>1,05M` DDLs) en comparant `BT_PCD_GMG` et `BT_SBP_GMG`.

### 2. Extrait JSON — Onde Acoustique Sphérique 3D (`R19`)
```json
{
  "case_name": "tuto14_acoustic_pulse_3d",
  "mode": "NAVIER_STOKES",
  "mesh": { "nx": 16, "ny": 16, "nz": 16, "lx": 1.0, "ly": 1.0, "lz": 1.0 },
  "physics": {
    "compressible": true, "enable_ssp_rk3_momentum": true, "enable_energy": true,
    "T_ref": 300.0, "Cp": 1004.675, "k_thermal": 0.026,
    "fluid1": { "rho": 1.16, "mu": 1.8e-5, "eos": "IDEAL_GAS", "gamma": 1.4, "r_gas": 287.05, "cv": 717.625 }
  },
  "initial_condition": {
    "type": "ACOUSTIC_PULSE", "p_init": 1.0e5, "pert_amp": 200.0,
    "xc": 0.5, "yc": 0.5, "zc": 0.5, "r0": 0.10
  },
  "time": { "dt": 5.0e-5, "t_final": 5.0e-4, "adaptive_dt": false, "time_scheme": "EULER" },
  "solver": { "type": "MONOLITHIC", "linear_solver": "BICGSTAB2", "precond_type": "BT_SBP_GMG", "tol": 1e-10 }
}
```

### 3. Lancer la campagne de scaling HPC Release (`bench_s4_hpc_scaling_3d`)
```bash
cmake -S . -B build_release -DCMAKE_BUILD_TYPE=Release
cmake --build build_release --target bench_s4_hpc_scaling_3d -j4

# Scaling fort 64^3 (1,05M DDLs) : BT_PCD_GMG vs BT_SBP_GMG
for P in 1 2 4; do mpirun -np $P ./build_release/bench_s4_hpc_scaling_3d --strong --pcd; done
for P in 1 2 4; do mpirun -np $P ./build_release/bench_s4_hpc_scaling_3d --strong; done

# Scaling faible 24^3/rang
for P in 1 2 4; do mpirun -np $P ./build_release/bench_s4_hpc_scaling_3d --weak; done
```

### 4. Résultats vérifiés (`v1.0.0-alpha`)
- **`R19` (Onde acoustique 3D, `np=4`)** : `dp_ring = 12.3 Pa`, asymétrie sphérique **`4.0e-12`**, parité MPI **`3.25e-08`** en `0,57 s`.
- **`R20` (Multiphysique 3D complète, `np=4`)** : `maxB = 0.561`, `max_mut = 1.0e-01`, `div = 1.96e-07`, parité MPI **`7.81e-04`** en `0,47 s`.
- **Scaling fort $64^3$ (Apple M1 P-cores)** : `BT_PCD_GMG` converge en **`8,40 it/pas`** (invariants `np=1, 2, 4`), soit **2,67× moins d'itérations** et **2,35× à 3,05× plus rapide** que `BT_SBP_GMG` (`4,43 s/pas` à `np=2`). Voir `docs/RAPPORT_VALIDATION_S4_HPC_RELEASE.md`.

---

## Tutoriel T15 — Production HPC `v1.0.0` : Checkpoint / Restart Cross-Topologie MPI-IO

Ce tutoriel montre comment découper un calcul 3D long en deux soumissions HPC avec changement du nombre de cœurs (`np=4` $\to$ `np=8`) sans aucune perte de précision (y compris avec les schémas multi-pas `GEAR/BDF2` et `AB2`).

### 1. Première soumission (`np=4`) avec sauvegarde MPI-IO
Ajoutez dans le bloc `"output"` du fichier JSON :
```json
{
  "output": {
    "directory": "out_prod_3d",
    "case_name": "cavity_re400_3d",
    "vtk_interval": 100,
    "checkpoint_interval": 50
  }
}
```
```bash
mpirun -np 4 ./bin/covof3d_fortran run_part1.json
# Produit : out_prod_3d/cavity_re400_3d_ckpt_000050.bin
```

### 2. Reprise sur une topologie différente (`np=8`)
Conservez le même maillage `(nx, ny, nz)`, augmentez `"time.t_final"` et pointez `"output.restart_file"` vers le fichier binaire :
```json
{
  "time": { "dt": 0.01, "t_final": 1.0, "time_scheme": "GEAR" },
  "output": {
    "directory": "out_prod_3d",
    "case_name": "cavity_re400_3d",
    "vtk_interval": 100,
    "checkpoint_interval": 50,
    "restart_file": "out_prod_3d/cavity_re400_3d_ckpt_000050.bin"
  }
}
```
```bash
mpirun -np 8 ./bin/covof3d_fortran run_part2.json
```

### 3. Vérification automatisée (`CTest`)
```bash
ctest --test-dir build -R "s5_" --output-on-failure -V
# Vérifie np=4 -> np=8 exact à 1.6e-15..2.1e-14 sur [u,v,w,p,T] + B1/B2/B3 production
```
