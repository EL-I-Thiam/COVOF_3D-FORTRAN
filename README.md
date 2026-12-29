# COVOF 3D Fortran 2018 — Solveur CFD Multiphasique Parallèle Haute Performance

[![Standard](https://img.shields.io/badge/Fortran-2018%20(-std%3Df2018)-blue.svg)](https://en.wikipedia.org/wiki/Fortran)
[![MPI](https://img.shields.io/badge/MPI-MPI--3%20(mpi__f08)-green.svg)](https://www.open-mpi.org/)
[![Build](https://img.shields.io/badge/Build-CMake%20%2B%20CTest-informational.svg)](https://cmake.org/)

**COVOF 3D Fortran 2018** est la transposition et l'extension tridimensionnelle native de **COVOF 2D Fortran 2018**, développée exclusivement en **Fortran 2018 standard** (`-std=f2018 -Werror`, `mpi_f08`, `iso_fortran_env`, `ieee_arithmetic`) avec parallélisme distribué **MPI-3** sur décomposition cartésienne 3D (`px × py × pz`).

## État d'Avancement (Feuille de Route 4 Semaines)

- **Semaine 1 ✅ (Socle MPI 3D, GMG 3D, Navier-Stokes 3D, Thermique & Brinkman)** : `17/17` tests CTest S1 + `R01..R06` + validation physique & benchmark $64^3$ ($>1{,}05\text{M}$ DDLs).
- **Semaine 2 ✅ (VOF 3D PLIC analytique + Weymouth-Yue 3D + CSF + Marqueurs CVI 3D)** : `21/21` tests CTest Debug + `10/10` cas de régression (`R01..R10`) incluant LeVeque 3D (`|dV|/V0=4.36e-16`, parité MPI `0.00e+00`), Laplace CVI 3D (`u_par=4.02e-04`, réduction **57×**) et Dam-Break 3D eau/air 833:1 (`|dV|/V0=1.32e-10`).
- **Semaine 3 ✅ (VSM-CVI 3D, Sédiments, LES 3D, Biofilm actif B0–B4 & Conformité El Ouafa FC/BT Incompressible/Compressible)** : `27/27` tests CTest Debug + `16/16` cas de régression (`R01..R16` en `~14 s`) incluant Rotation scalaire VSM-CVI 3D $Pe=10^6$ (`R11`, **7,2×** plus précis que TVD), Sédiments Rouse + Krone-Partheniades (`R12`, conservation `1.23e-13`), LES 3D `WALE`/`VREMAN` à annulation laminaire exacte `0.00e+00` (`R13`), Biofilm B0–B4 Thiele (`0,07 %`), FCT 3D, Herschel-Bulkley & sloughing von Mises 3D (`R14`), **El Ouafa Incompressible `BT_PCD_GMG` BGS 4-GMG + AB2** (`R15`, parité MPI `0.00e+00`) et **El Ouafa Compressible *All-Mach* Tube de Sod 3D `SSP-RK3 + Énergie totale`** (`R16`, $|\Delta M|/M_0 = 0.00$, parité MPI `7.77e-16`).
- **Semaine 4 🚧** : Validation multiphysique industrielle (diphasique compressible NASG 3D, couplages complets), profilage et scaling HPC (`v1.0.0-alpha`).

## Documentation, Guides & Suite de Régression (`Guides_Tutos/` & `docs/`)

- **Guide d'Utilisation** : [`Guides_Tutos/user_guide.md`](Guides_Tutos/user_guide.md)
- **Guide de Développement** : [`Guides_Tutos/dev_guide.md`](Guides_Tutos/dev_guide.md)
- **Tutoriels Pas à Pas (évolutifs S1 → S4)** : [`Guides_Tutos/tutorials_guide.md`](Guides_Tutos/tutorials_guide.md)
- **Suite de Régression Automatisée** : [`Guides_Tutos/Regression_Suite/README.md`](Guides_Tutos/Regression_Suite/README.md) (`./run_regression.sh`)
- **Feuille de Route 4 Semaines** : [`docs/FEUILLE_DE_ROUTE_COVOF_3D_FORTRAN2018.md`](docs/FEUILLE_DE_ROUTE_COVOF_3D_FORTRAN2018.md)
- **Rapport de Validation & Benchmarks S1-J5** : [`docs/RAPPORT_VALIDATION_J5_SEMAINE1.md`](docs/RAPPORT_VALIDATION_J5_SEMAINE1.md)
- **Audit de Conformité Méthodologique S1–S2** : [`docs/AUDIT_CONFORMITE_S1_S2.md`](docs/AUDIT_CONFORMITE_S1_S2.md)
- **Conformité Monolithique `FC` & Préconditionneur `BT` (Incompressible vs Compressible, El Ouafa *et al.*)** : [`docs/CONFORMITE_EL_OUAFA_FC_BT.md`](docs/CONFORMITE_EL_OUAFA_FC_BT.md)

## Compilation, CTest & Suite de Régression

```bash
# 1. Compilation Debug stricte + porte qualité unitaire CTest (27/27)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DCMAKE_Fortran_FLAGS="-Werror"
cmake --build build -j4
ctest --test-dir build --output-on-failure

# 2. Suite de régression end-to-end en Release (compile bin/covof3d_fortran et vérifie R01..R16)
cd Guides_Tutos/Regression_Suite
./run_regression.sh --build --mode full
```
