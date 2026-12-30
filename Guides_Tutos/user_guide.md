# Guide d'Utilisation — COVOF-3D (Fortran 2018 / MPI-3)

> **Version documentaire** : **`v1.0.0-alpha` — Feuille de route 4 semaines complète (Semaines 1 à 4 validées : `31/31` CTest & `20/20` Régression)**  
> **Standard** : ISO Fortran 2018 pur (`-std=f2018 -Werror`), parallélisme distribué MPI-3 (`use mpi_f08`), zéro dépendance externe.

---

## 1. Présentation Générale et Matrice d'Avancement

**COVOF-3D** (*Coupled Volume-Of-Fluid 3D*) est le solveur tridimensionnel haute fidélité en **Fortran 2018 parallèle pur**, conçu dans le prolongement direct de `COVOF_2D-FORTRAN` sur maillage cartésien décalé MAC 3D (*Marker-and-Cell*) et décomposition de domaine 3D `(px, py, pz)`.

### État des Capacités par Semaine

| Semaine | Domaine fonctionnel | Statut | Modules / Binaire |
|---|---|---:|---|
| **Semaine 1** | Socle MPI 3D, EOS, JSON, Halos 3-passes & 6-faces, VTK binaire `.pvtr`/`.vtr`, Multigrille Géométrique 3D (GMG), Navier-Stokes 3D (`MONOLITHIC`, `STANDARD_PROJECTION`, `AL`, `AAL`), Boussinesq thermique, Darcy-Brinkman 3D (`BOX`, `SPHERE`, `CYLINDER_X/Y/Z`, `SINUS_3D`, `ELLIPSOID`) | ✅ **Opérationnel & validé** | `bin/covof3d_fortran` (`17/17` CTest S1 + `R01..R06`) |
| **Semaine 2** | Diphasique VOF 3D PLIC analytique (Scardovelli & Zaleski 2000), `SLIC`/`PLIC`/`ELVIRA-3D`/`LVIRA-3D`, advection `WEYMOUTH_YUE` / `CIAM` / `VOF_TVD` 3D, `sVOF` Helmholtz, tension superficielle CSF équilibrée + Height-Function 3D, **Marqueurs CVI 3D $H(\mathrm{div})$-conformes + RK2-Heun + courbure parabolique $6\times 6$ + VTK PolyData** | ✅ **Opérationnel & validé** | `module_interface_reconstruction_3d`, `module_markers_3d`, `module_interface_vof_3d` (`21/21` CTest + `R07..R10`) |
| **Semaine 3** | Transport scalaire hybride **VSM-CVI 3D**, sédiments 3D, **LES 3D**, **Biofilm poreux actif 3D** B0–B4, **Conformité El Ouafa FC/BT** (`BT_PCD_GMG`, `AB2`/`NEWTON`, **Compressible *All-Mach* 3D** SSP-RK3), **Décomposition tensorielle 4-viscosités SVP** (`NVL1`–`NVL4`, *Vincent JCP 2014*) & **AAL/3AL** (*Vincent C&F 2004*) | ✅ **Opérationnel & validé** | `module_scalar_vsm_3d`, `module_turbulence_3d`, `module_biofilm_3d`, `module_compressible_3d` (`29/29` CTest + `R11..R18`) |
| **Semaine 4** | **Compressible *All-Mach* 3D complet** (NASG diphasique eau/air, onde acoustique sphérique `ACOUSTIC_PULSE`, travail visqueux & conduction Fourier énergie totale, `C-AAL`), **Zero-Allocation boucle temporelle**, **Multiphysique industrielle 3D complète (`R20`)**, **Campagne de scaling HPC**, **CI GitHub Actions** & **Release `v1.0.0-alpha`** | ✅ **Opérationnel & validé** | `module_compressible_3d`, `bench_s4_hpc_scaling_3d`, `.github/workflows/ci_f2018.yml` (`31/31` CTest + `R19..R20`) |

---

## 2. Prérequis, Compilation et Exécution

### 2.1 Prérequis Système
- **Compilateur Fortran 2018** : GNU Fortran `gfortran >= 11` (testé avec GCC `16.2.0`), Intel `ifx` ou LLVM `flang`.
- **MPI-3 avec bindings `mpi_f08`** : Open MPI `>= 4.1` (testé avec Open MPI `5.0.11`) ou MPICH `>= 4.0`.
- **Build & vérification** : `CMake >= 3.20`, `Python >= 3.10` (pour la suite de régression et la vérification VTK binaire).

### 2.2 Compilation (Debug strict vs Release haute performance)

```bash
# 1. Mode Debug strict (développement & vérification : détecte dépassements, FPE, warnings)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DCMAKE_Fortran_FLAGS="-Werror"
cmake --build build -j4
ctest --test-dir build --output-on-failure

# 2. Mode Release optimisé (production & benchmarks)
cmake -S . -B build_release -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_FLAGS="-Werror"
cmake --build build_release -j4
```

Le binaire principal est produit dans `bin/covof3d_fortran`.

### 2.3 Lancer une Simulation 3D

```bash
# Exécution parallèle MPI 3D (ex. 4 rangs MPI : partitionnement automatique 2x2x1 ou explicite px,py,pz)
mpirun -np 4 ./bin/covof3d_fortran mon_cas_3d.json
```

> **Conseil matériel (Apple Silicon M1/M2/M3 hybride P-cores / E-cores)** :
> Sur une machine Apple M1 (4 P-cores + 4 E-cores), le meilleur débit MPI synchrone est obtenu avec **`mpirun -np 4`** (4 P-cores homogènes). Sur un nœud cluster Xeon/EPYC homogène, utilisez tous les cœurs physiques disponibles.

---

## 3. Référence Complète du Fichier JSON 3D

COVOF-3D lit un fichier JSON standard (tolérant les commentaires `//` en ligne) via `src/module_json.f90` et `src/module_config.f90`. Les clés de la Semaine 1 sont détaillées ci-dessous.

### 3.1 Structure Générale et Maillage (`mesh`)

```json
{
  "case_name": "mon_cas_3d",
  "mode": "NAVIER_STOKES",
  "mesh": {
    "nx": 32, "ny": 32, "nz": 32,
    "lx": 1.0, "ly": 1.0, "lz": 1.0,
    "px": 0, "py": 0, "pz": 0
  }
}
```

- `nx, ny, nz` : nombre global de cellules selon $X, Y, Z$. Pour une efficacité maximale du Multigrille Géométrique 3D (GMG), privilégiez des dimensions divisibles par $2^k$ (ex. $16, 24, 32, 48, 64, 128$).
- `px, py, pz` : décomposition cartésienne MPI explicite (`0` = choix automatique optimal par `MPI_Dims_create`).

### 3.2 Physique, Fluides et Thermique (`physics`)

| Clé JSON | Valeurs / Défaut | Description |
|---|---|---|
| `physics.enable_convection` | `true` / `false` (`true`) | Active le terme convectif $(\mathbf{u}\cdot\nabla)\mathbf{u}$ |
| `physics.convective_scheme` | `"UPWIND"`, `"CENTERED"`, `"TVD_SUPERBEE"` | Schéma spatial de convection 3D |
| `physics.convective_linearization` | `"PICARD"`, `"ADAMS_BASHFORTH"`, `"NEWTON"` | Linéarisation temporelle de la convection |
| `physics.gx`, `gy`, `gz` | réels (`0.0`) | Accélération volumique / gravité $(g_x, g_y, g_z)$ |
| `physics.fluid1.rho`, `mu`, `eos` | `1.0`, `1e-3`, `"INCOMPRESSIBLE"` | Masse volumique, viscosité dynamique et EOS (`INCOMPRESSIBLE`, `LINEAR`, `IDEAL_GAS`, `NASG`) |
| `physics.viscous_model` | `"NEWTONIAN"` *(défaut)*, `"TENSORIAL"` | Forme newtonienne classique ou décomposition 4-viscosités $(\lambda_v, \kappa_v, \zeta_v, \eta_v)$ (Vincent *JCP* 2014) |
| `physics.tensorial_nvl` | `"NVL1"`, `"NVL2"`, `"NVL3"` *(défaut)*, `"NVL4"` | Loi visqueuse numérique SVP sur grilles duales $C_\mu$ (`DISCONTINUOUS`, `ARITHMETIC`, `HARMONIC`, `MIXED`) |
| `physics.kappa_ratio`, `zeta_ratio`, `eta_ratio`, `lambda_ratio` | `2.0`, `2.0`, `1.0`, `0.0` (ou `-2/3` comp.) | Ratios multiplicatifs des 4 viscosités tensorielles par rapport à $\mu$ |
| `solver.aal_mode`, `aal_projection_corrector` | `"PHYSICAL"` / `"ALGEBRAIC"` (`3AL`), `false` | AAL physique (Vincent *C&F* 2004 Éq. 14) ou algébrique 3AL (*JCP* 2014 Éq. 10) + projection correctrice étape 3 |
| `physics.enable_energy` | `true` / `false` (`false`) | Active l'équation de température 3D + flottabilité Boussinesq |
| `physics.Ra`, `Pr`, `T_ref`, `beta`, `Cp`, `k_thermal` | réels | Paramètres thermiques Boussinesq : force $-\rho\beta(T-T_{\text{ref}})\mathbf{g}$ |

### 3.3 Conditions aux Limites sur les 6 Faces (`boundary_conditions`)

Les 6 faces sont : `left` ($x=0$), `right` ($x=L_x$), `bottom` ($y=0$), `top` ($y=L_y$), `back` ($z=0$), `front` ($z=L_z$).

| Clé par face | Valeurs supportées | Description |
|---|---|---|
| `type` | `"DIRICHLET"`, `"NEUMANN"`, `"PERIODIC"`, `"FREE_SLIP"` (alias `"SYMMETRY"`) | Condition hydrodynamique |
| `u`, `v`, `w` | réels (`0.0`) | Composantes imposées en `DIRICHLET` |
| `T_type` | `"DIRICHLET"`, `"NEUMANN"`, `"PERIODIC"` | Condition thermique (`enable_energy=true`) |
| `T` | réel (`0.0`) | Température imposée si `T_type = "DIRICHLET"` |

### 3.4 Obstacles Immgergés Darcy-Brinkman 3D (`obstacles`)

Tableau JSON d'objets géométriques pénalisés par $-\frac{\mu}{K}\mathbf{u}$ (avec $K \le 10^{-12}$ pour un solide rigide imperméable, ou $K \sim 10^{-6}$ pour une pénalisation Brinkman douce) :

```json
"obstacles": [
  { "type": "SPHERE",     "xc": 1.2, "yc": 1.0, "zc": 1.0, "radius": 0.2, "permeability": 1e-6 },
  { "type": "BOX",        "x0": 0.2, "y0": 0.0, "z0": 0.2, "x1": 0.4, "y1": 0.5, "z1": 0.8, "permeability": 1e-12 },
  { "type": "CYLINDER_Z", "xc": 0.5, "yc": 0.5, "radius": 0.15, "permeability": 1e-12 },
  { "type": "ELLIPSOID",  "xc": 0.5, "yc": 0.5, "zc": 0.5, "rx": 0.2, "ry": 0.1, "rz": 0.15, "permeability": 1e-12 },
  { "type": "SINUS_3D",   "y0": 0.08, "amplitude": 0.04, "wavelength_x": 0.25, "wavelength_z": 0.25, "permeability": 1e-12 }
]
```
*(Sont également supportés `CYLINDER_X` et `CYLINDER_Y`.)*

### 3.5 Intégration Temporelle (`time`) et Solveurs (`solver`)

```json
"time": {
  "dt": 0.05,
  "t_final": 5.0,
  "adaptive_dt": false,
  "cfl_max": 0.5,
  "time_scheme": "GEAR"
},
"solver": {
  "type": "MONOLITHIC",
  "linear_solver": "BICGSTAB",
  "precond_type": "BT_SBP_GMG",
  "use_precond": true,
  "tol": 1e-8,
  "max_iter": 300,
  "steady_state_tol": 0.0,
  "multigrid": {
    "enabled": true,
    "max_levels": 6,
    "nu_pre": 2,
    "nu_post": 2,
    "coarse_sweeps": 16,
    "omega_smooth": 1.0
  }
}
```

#### Guide de choix rapide du couple Solveur / Préconditionneur (issu des benchmarks J5)

| Cas d'usage | `solver.type` | `linear_solver` | `precond_type` | Performance observée ($64^3$, `np=4`) |
|---|---|---|---|---|
| **Monophasique / Thermique rapide** | `"STANDARD_PROJECTION"` | `"BICGSTAB2"` | `"BT_SBP_GMG"` | **600 ms/pas** ($\max|\nabla\cdot\mathbf{u}| \sim 10^{-7}$) |
| **Monolithique incompressible (El Ouafa *C&F* 2023)** | `"MONOLITHIC"` | `"GMRES"` ou `"BICGSTAB"` | `"BT_PCD_GMG"` | BGS 4-GMG + Schur PCD Éq. 20–21 (`3,2 it/pas`, parité MPI `0.00e+00`) |
| **Monolithique Brinkman / forts contrastes / Compressible** | `"MONOLITHIC"` | `"BICGSTAB"` (ou `"GMRES"`) | `"BT_SBP_GMG"` | BGS 4-GMG + Schur diagonal ($\rho_1/\rho_2=10^4$, $\chi_T/\Delta t$ compressible) |
| **Systèmes raides / futurs sauts VOF (S2+)** | `"MONOLITHIC"` | `"BICGSTAB2"` ou `"GMRES"` | `"BT_SBP_GMG"` | Stabilité accrue (MR(2) / Arnoldi) |
| **Lagrangien augmenté classique** | `"AUGMENTED_LAGRANGIAN"` | `"BICGSTAB2"` | `"RB_SSOR"` | Utile sur petites grilles ou tests de comparaison |

### 3.6 Suivi d'Interface Diphasique VOF 3D (`vof` & `initial_condition`, Semaine 2)

```json
"mode": "NAVIER_STOKES",
"physics": {
  "enable_two_phase": true,
  "enable_surface_tension": true,
  "sigma": 0.0728,
  "enable_svof_smoothing": false,
  "svof_filter_width": 1.0,
  "enable_diffusion_smoothing": true,
  "diffusion_smoothing_steps": 2,
  "fluid1": { "rho": 1000.0, "mu": 1e-3, "eos": "INCOMPRESSIBLE" },
  "fluid2": { "rho": 1.2,    "mu": 1.8e-5, "eos": "INCOMPRESSIBLE" }
},
"vof": {
  "reconstruction_method": "PLIC",
  "advection_method": "WEYMOUTH_YUE",
  "tvd_limiter": "SUPERBEE",
  "use_markers": true,
  "markers_per_cell": 6,
  "marker_advection_scheme": "CVI_RK2",
  "marker_curvature": true,
  "marker_max_per_cell": 16,
  "write_markers_vtk": true
},
"initial_condition": {
  "type": "DROPLET",
  "xc": 0.5, "yc": 0.5, "zc": 0.5, "r0": 0.25
}
```

| Clé JSON | Valeurs supportées | Description |
|---|---|---|
| `mode` | `"NAVIER_STOKES"`, `"VORTEX_ADVECTION"` | Mode dynamique complet ou cinématique pure (LeVeque 3D / Zalesak 3D) |
| `vof.reconstruction_method` | `"PLIC"` (Youngs 27-pts), `"ELVIRA"`, `"LVIRA"`, `"SLIC"` | Estimateur de normale 3D + inversion analytique $O(1)$ Scardovelli & Zaleski (2000) |
| `vof.advection_method` | `"WEYMOUTH_YUE"`, `"CIAM"`, `"VOF_TVD"` | Advection 3D conservative (`WEYMOUTH_YUE` : $|\Delta V|/V_0 \sim 10^{-16}$) |
| `vof.tvd_limiter` | `"SUPERBEE"`, `"VAN_LEER"`, `"MUSCL"`, `"HRIC"` | Limiteur de flux si `advection_method = "VOF_TVD"` |
| `initial_condition.type` | `"DROPLET"`, `"BUBBLE"`, `"DAM_BREAK"`, `"RAYLEIGH_TAYLOR"`, `"ZALESAK_SPHERE"`, `"LEVEQUE_VORTEX"`, `"LIQUID_SHEET"`, `"VISCOUS_JET"` | Géométrie initiale 3D (quadrature PLIC $4^3$ pour sphères/ellipsoïdes, $8^3$ pour formes générales) |
| `physics.enable_svof_smoothing` | `true` / `false` | Filtre de Helmholtz 3D $(I - D\Delta)C_s = C$ résolu par PCG+GMG pour $\rho(C_s), \mu(C_s)$ |
| `physics.enable_surface_tension` | `true` / `false` | Force capillaire CSF équilibrée (*Balanced-Force*) avec courbure Height-Function $3\times 3$ ou Marqueurs CVI |
| `vof.use_markers` | `true` / `false` | Active le nuage lagrangien de marqueurs d'interface 3D non connectés |
| `vof.markers_per_cell` / `marker_max_per_cell` | entiers (`6`, `16`) | Densité initiale par cellule PLIC et seuil d'élagage par sous-octants $2\times 2\times 2$ |
| `vof.marker_advection_scheme` | `"CVI_RK2"`, `"TRILINEAR_RK2"` | Interpolation conservative $H(\mathrm{div})$-conforme (div exacte à $10^{-9}$) ou trilinéaire Q1 |
| `vof.marker_curvature` | `true` / `false` | Injecte la courbure parabolique locale $6\times 6$ dans le terme CSF (réduit $u_{\text{par}}$ d'un facteur **~57×**) |
| `vof.write_markers_vtk` | `true` / `false` | Exporte le nuage 3D `<case>_markers_<step:06d>.vtk` (`POLYDATA` avec `Curvature` et `Normal`) |

### 3.7 Transport Scalaire VSM-CVI 3D & Sédiments (`vsm`, `scalar_transport`, `scalar_rotation`, `sediment`)

```json
"vsm": {
  "enabled": true,
  "ppdpc": 2,
  "advection_scheme": "CVI_RK2",
  "diffusion_time": "CRANK_NICOLSON",
  "reseeding_mode": "SUBOCTANT_2X2X2",
  "max_per_octant": 4
},
"scalar_transport": {
  "enabled": true,
  "scheme": "VSM_CVI",
  "diffusivity": 1e-5,
  "phase_confined": true,
  "water_threshold": 0.5,
  "mask_obstacles": true,
  "ic_type": "UNIFORM",
  "ic_value": 1.0
},
"sediment": {
  "enabled": true,
  "scheme": "VSM_CVI",
  "buoyancy_mode": "BOUSSINESQ",
  "settling_model": "RICHARDSON_ZAKI",
  "viscosity_model": "CONSTANT",
  "rho_s": 2650.0,
  "S_max": 0.65,
  "rz_exponent": 4.65,
  "w_s0": 0.05,
  "diffusivity": 0.02,
  "bed_flux_enabled": true,
  "tau_cd": -1.0,
  "tau_ce": 0.2,
  "M_e": 0.0
}
```
- **Schémas scalaires** : `"VSM_CVI"` (recommandé à grand $Pe$), `"VSM_BILINEAR"`, `"EULERIAN_TVD"` (Superbee 2e anneau MPI), `"EULERIAN_UPWIND"`.
- **Mode de vérification dédié** : `"mode": "SCALAR_ROTATION_3D"` avec la section `"scalar_rotation"` (`omega`, `rot_center_x/y/z`, `peak_center_x/y/z`, `peak_radius`, `diffusivity`, `scheme`).
- **Couplages sédiments** : flottabilité `"BOUSSINESQ"` ou `"FULL_DENSITY"`, chute `"CONSTANT"` ou `"RICHARDSON_ZAKI"`, viscosité `"CONSTANT"` ou `"KRIEGER_DOUGHERTY"`, dépôt/érosion Krone-Partheniades sur lit 2D `bed_mass(i,k)`.

### 3.8 Turbulence LES 3D (`turbulence`)

```json
"turbulence": {
  "enabled": true,
  "model": "WALE",
  "C_w": 0.325,
  "C_s": 0.17,
  "C_v": 0.07,
  "Pr_t": 0.9,
  "Sc_t_phi": 0.7,
  "Sc_t_S": 0.7,
  "wall_damping": "NONE",
  "two_phase_water_only": true,
  "buoyancy_damping": false,
  "wall_stress_model": "LOG_LAW",
  "roughness_ks": 1e-3
}
```
- **Modèles** : `"WALE"` (Nicoud & Ducros 1999, annulation laminaire exacte), `"VREMAN"` (2004, annulation laminaire exacte), `"SMAGORINSKY"` (option `wall_damping: "VAN_DRIEST"`).
- **Couplages automatiques** : $\mu_{\text{eff}} = \mu + \mu_t$ aux centres et aux 3 familles d'arêtes (`xy, xz, yz`), conductivité thermique $k_{\text{eff}} = k + \mu_t C_p / Pr_t$, diffusivité scalaire $D_{\text{eff}} = D + \mu_t / (\rho Sc_t)$, amortissement poreux en biofilm.

### 3.9 Biofilm Poreux Actif 3D — Paliers B0 à B4 (`biofilm`)

```json
"biofilm": {
  "enabled": true,
  "perm_model": "KOZENY_CARMAN",
  "K0_bio": 1e-6,
  "rho_bio": 1040.0,
  "eps_min": 0.10,
  "ic_type": "LAYER",
  "ic_layer_thickness": 0.30,
  "ic_eps0": 0.60,
  "diffusivity_model": "MILLINGTON_QUIRK",
  "reaction_enabled": true,
  "growth_enabled": true,
  "kinetics_model": "MONOD",
  "mu_max": 0.25,
  "yield_Y": 0.50,
  "Ks": 0.10,
  "kd": 0.01,
  "rheology_model": "HERSCHEL_BULKLEY",
  "eps_hb_K": 0.20,
  "eps_hb_n": 0.70,
  "eps_hb_tau_y": 0.05,
  "sigma_vm_crit": 0.50,
  "k_slough": 0.20
}
```
- **Initialisations (`ic_type`)** : `"UNIFORM"`, `"LAYER"`, `"BOX"`, `"HEMISPHERE"` / `"SPHERE"`.
- **Rhéologie EPS (`rheology_model`)** : `"NONE"`, `"HERSCHEL_BULKLEY"` (régularisation Papanastasiou), `"CARREAU_YASUDA"`.
- **Décrochement mécanique** : critère de contrainte équivalente de **von Mises 3D complet** ($\sigma_{\mathrm{vM}} > \sigma_{\mathrm{vM,crit}}$) avec transfert optionnel vers `Scalar_S` (`couple_detachment_to_sediment`).

### 3.10 Régime Compressible *All-Mach* 3D (El Ouafa *et al.*, *Fluids* 2024)

Pour activer la formulation compressible tous nombres de Mach (*One-Fluid* + SSP-RK3 inertiel + bilan d'énergie totale + contrainte visqueuse complète $-\frac{2}{3}\mu(\nabla\cdot\mathbf{v})\mathbf{I}$), basculez `physics.compressible = true` et choisissez une loi d'état compressible (`IDEAL_GAS`, `NASG` ou `LINEAR`) :

```json
"physics": {
  "compressible": true,
  "enable_ssp_rk3_momentum": true,
  "enable_convection": true,
  "fluid1": {
    "eos": "IDEAL_GAS", "rho": 1.0, "mu": 0.0,
    "gamma": 1.4, "r_gas": 1.0, "Cp": 3.5, "k_thermal": 0.0
  }
},
"initial_condition": {
  "type": "SOD_SHOCK",
  "xc": 0.5
},
"solver": {
  "type": "MONOLITHIC",
  "linear_solver": "BICGSTAB",
  "precond_type": "BT_SBP_GMG",
  "tol": 1e-10, "max_iter": 200,
  "multigrid": { "enabled": true, "max_levels": 5 }
}
```

| Clé JSON | Valeurs / Défaut | Description |
|---|---|---|
| `physics.compressible` | `true` / `false` (`false`) | Active les termes compressibles : $-\frac{2}{3}\mu(\nabla\cdot\mathbf{v})\mathbf{I}$, continuité Éq. 12a ($\chi_T/\Delta t$, $\chi_T\mathbf{v}\cdot\nabla p^n$, $\beta_{\text{EOS}}$) et Schur compressible $\frac{\chi_T}{\Delta t}\Delta V I + B_u\mathrm{diag}(F_u)^{-1}B_p^T$ |
| `physics.enable_ssp_rk3_momentum` | `true` / `false` (`false`) | `true` : schéma *All-Mach* complet d'El Ouafa (*Fluids* 2024 : SSP-RK3 TVD sur $\rho, \rho\mathbf{v}, \rho e$ + énergie totale Éq. 13). `false` : régime bas-Mach implicite avec mise à jour $\rho_{\text{EOS}}(p, T)$ |
| `initial_condition.type` | `"SOD_SHOCK"`, `"CAVITY_COMPRESSION"`, `"ACOUSTIC_PULSE"` | Cas canoniques compressibles 3D (tube de Sod, compression isotherme, impulsion acoustique sphérique 3D) |
| `solver.precond_type` | `"BT_PCD_GMG"` (incomp.) / `"BT_SBP_GMG"` (comp. & Brinkman) | Préconditionneurs bloc-triangulaires supérieurs 4-GMG avec remontée Block Gauss-Seidel (`BGS`) |

*(Voir l'analyse complète Incompressible vs Compressible dans `docs/CONFORMITE_EL_OUAFA_FC_BT.md`.)*

### 3.11 Sorties (`output`)

```json
"output": {
  "directory": "output/mon_cas",
  "vtk_interval": 10,
  "log_interval": 5,
  "write_csv_history": true
}
```
*(L'alias `"output_dir"` de COVOF-2D est également reconnu.)*

---

## 4. Formats de Sortie et Visualisation (ParaView & Python)

1. **Champs 3D binaires parallèles (`.pvtr` + `.vtr`)** :
   - Chaque rang MPI `r` écrit un fichier rectiligne XML VTK **binaire brut** (`access='stream'`, *AppendedData raw* IEEE 754 LittleEndian) `<case>_p<r>_<step:06d>.vtr`.
   - Le rang 0 assemble le fichier maître `<case>_<step:06d>.pvtr`.
   - Ouvrez directement les fichiers `*.pvtr` dans **ParaView** (série temporelle reconnue automatiquement).
   - Champs exportés : `PhaseIndicator`, `Pressure`, `Density`, `Viscosity`, `Divergence`, `Temperature`, `SolidMask`, `Velocity` (vecteur 3 composantes), et champs optionnels lorsqu'activés (`TurbulentViscosity`, `Scalar_Phi`, `Scalar_S`, `Biofilm_B`).
   - Un export VTK final est automatiquement garanti si la simulation s'arrête par `steady_state_tol`.

2. **Historique temporel CSV (`<case>_history.csv`)** :
   - 14 colonnes : `step, time, dt, com_x, com_y, com_z, rise_velocity, bubble_volume, kinetic_energy, max_u, max_div, avg_rho_gas, avg_p_gas, mean_nusselt`.

3. **Checkpoint / Restart binaire parallèle MPI-IO (`v1.0.0`)** :
   - `"output.checkpoint_interval"` (entier, défaut `0` = désactivé) : écrit périodiquement `<output_dir>/<case_name>_ckpt_<step:06d>.bin` (plus un checkpoint garanti au pas final) via MPI-IO collectif indépendant de la topologie `px × py × pz`.
   - `"output.restart_file"` (chaîne, défaut `""`) : recharge un fichier checkpoint MPI-IO sur un nombre quelconque de processus MPI (`np=4 -> np=8` ou `np=1`) avec continuité exacte (`GEAR/BDF2`, `AB2`, VOF, thermique, scalaire, sédiments, biofilm, compressible).
   - **Astuce HPC (sur-souscription / machines hybrides)** : en cas de sur-souscription MPI locale, définir `OMPI_MCA_mpi_yield_when_idle=1` pour éviter toute contention de spin-lock Open MPI.

---

## 5. Vérification et Régression Utilisateur

Avant toute campagne de calcul, vérifiez votre installation avec la suite de régression intégrée :

```bash
cd Guides_Tutos/Regression_Suite
./run_regression.sh --quick       # Contrôle rapide (< 15 s : R01..R03, R07, R09, R11, R13, R15..R19)
./run_regression.sh --mode full   # Suite complète S1..S4 (20 cas end-to-end + parités MPI)
```
