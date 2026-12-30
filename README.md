# COVOF 3D Fortran 2018 — Solveur CFD Multiphasique Parallèle Haute Performance

[![Standard](https://img.shields.io/badge/Fortran-2018%20(-std%3Df2018)-blue.svg)](https://en.wikipedia.org/wiki/Fortran)
[![MPI](https://img.shields.io/badge/MPI-MPI--3%20(mpi__f08)-green.svg)](https://www.open-mpi.org/)
[![Build](https://img.shields.io/badge/Build-CMake%20%2B%20CTest%20(35%2F35)-informational.svg)](https://cmake.org/)
[![Release](https://img.shields.io/badge/Release-v1.0.0-brightgreen.svg)](docs/RAPPORT_PRODUCTION_HPC_V1_0_0.md)

**COVOF 3D Fortran 2018** est la transposition et l'extension tridimensionnelle native de **COVOF 2D Fortran 2018**, développée exclusivement en **Fortran 2018 standard** (`-std=f2018 -Werror`, `mpi_f08`, `iso_fortran_env`, `ieee_arithmetic`) avec parallélisme distribué **MPI-3** sur décomposition cartésienne 3D (`px × py × pz`).

## État d'Avancement (Feuille de Route 4 Semaines)

- **Semaine 1 ✅ (Socle MPI 3D, GMG 3D, Navier-Stokes 3D, Thermique & Brinkman)** : `17/17` tests CTest S1 + `R01..R06` + validation physique & benchmark $64^3$ ($>1{,}05\text{M}$ DDLs).
- **Semaine 2 ✅ (VOF 3D PLIC analytique + Weymouth-Yue 3D + CSF + Marqueurs CVI 3D)** : `21/21` tests CTest Debug + `10/10` cas de régression (`R01..R10`) incluant LeVeque 3D (`|dV|/V0=4.36e-16`, parité MPI `0.00e+00`), Laplace CVI 3D (`u_par=4.02e-04`, réduction **57×**) et Dam-Break 3D eau/air 833:1 (`|dV|/V0=1.32e-10`).
- **Semaine 3 ✅ (VSM-CVI 3D, Sédiments, LES 3D, Biofilm B0–B4, El Ouafa FC/BT & Vincent SVP/AAL)** : `29/29` tests CTest Debug + `18/18` cas de régression (`R01..R18` en `~25 s`) incluant VSM-CVI 3D (`R11`), Sédiments (`R12`), LES `WALE`/`VREMAN` (`R13`), Biofilm B0–B4 (`R14`), El Ouafa `BT_PCD_GMG` (`R15`) & Sod 3D `SSP-RK3` (`R16`), **Décomposition tensorielle 4-viscosités SVP `NVL1..4`** (*Vincent JCP 2014*, `R17`, $D_s/D_f=0.0097$, $\omega_z=-0.339$) et **AAL / 3AL + projection correctrice** (*Vincent C&F 2004*, `R18`, div `4.45e-14`, MPI `0.00e+00`).
- **Semaine 4 ✅ (Compressible *All-Mach* NASG/Acoustique 3D, Zero-Allocation, Multiphysique Complète, Scaling HPC, CI & `v1.0.0-alpha`)** : `31/31` tests CTest Debug + `20/20` cas de régression Release (`R01..R20`) incluant onde acoustique sphérique 3D (`R19`, asymétrie `4.0e-12`, `|dM|/M0 = 1.15e-15`), bulle air dans eau NASG ($p_\infty = 7{,}028\times 10^8\,\text{Pa}$), compression `C-AAL` (`0,46 %`), cas multiphysique complet VOF+Brinkman+LES+Biofilm+VSM+Sédiments (`R20`, `div = 1.96e-07`), benchmark HPC fort/faible (`bench_s4_hpc_scaling_3d`) et CI GitHub Actions (`.github/workflows/ci_f2018.yml`).
- **Mise en Production HPC ✅ (`v1.0.0`)** : **`35/35` tests CTest Debug** + **`20/20` régressions Release** — ajout de l'**agglomération grossière GMG 3D sur rang 0** (`MPI_Gatherv`/`MPI_Scatterv`, éliminant jusqu'à 128 barrières halos/itération), du **Zero-Allocation intégral** dans les solveurs/préconditionneurs Krylov, du **Checkpoint/Restart binaire parallèle MPI-IO** indépendant de la topologie (`np=4 -> np=8` exact à `1.6e-15`–`2.1e-14`), et des benchmarks de production 3D (`Re=400`, goutte oscillante de Lamb, GMG grossier). Voir [`docs/RAPPORT_PRODUCTION_HPC_V1_0_0.md`](docs/RAPPORT_PRODUCTION_HPC_V1_0_0.md).

## Documentation, Guides & Suite de Régression (`Guides_Tutos/` & `docs/`)

- **Guide d'Utilisation** : [`Guides_Tutos/user_guide.md`](Guides_Tutos/user_guide.md)
- **Guide de Développement** : [`Guides_Tutos/dev_guide.md`](Guides_Tutos/dev_guide.md)
- **Tutoriels Pas à Pas (évolutifs S1 → S4)** : [`Guides_Tutos/tutorials_guide.md`](Guides_Tutos/tutorials_guide.md)
- **Suite de Régression Automatisée** : [`Guides_Tutos/Regression_Suite/README.md`](Guides_Tutos/Regression_Suite/README.md) (`./run_regression.sh`)
- **Feuille de Route 4 Semaines** : [`docs/FEUILLE_DE_ROUTE_COVOF_3D_FORTRAN2018.md`](docs/FEUILLE_DE_ROUTE_COVOF_3D_FORTRAN2018.md)
- **Rapport de Validation & Benchmarks S1-J5** : [`docs/RAPPORT_VALIDATION_J5_SEMAINE1.md`](docs/RAPPORT_VALIDATION_J5_SEMAINE1.md)
- **Audit de Conformité Méthodologique S1–S2** : [`docs/AUDIT_CONFORMITE_S1_S2.md`](docs/AUDIT_CONFORMITE_S1_S2.md)
- **Conformité Monolithique `FC` & Préconditionneur `BT` (Incompressible vs Compressible, El Ouafa *et al.*)** : [`docs/CONFORMITE_EL_OUAFA_FC_BT.md`](docs/CONFORMITE_EL_OUAFA_FC_BT.md)
- **Rapport de Validation Semaine 4, Scaling HPC & Release `v1.0.0-alpha`** : [`docs/RAPPORT_VALIDATION_S4_HPC_RELEASE.md`](docs/RAPPORT_VALIDATION_S4_HPC_RELEASE.md)
- **Rapport de Mise en Production HPC (`v1.0.0`)** : [`docs/RAPPORT_PRODUCTION_HPC_V1_0_0.md`](docs/RAPPORT_PRODUCTION_HPC_V1_0_0.md)

## Compilation, CTest & Suite de Régression

```bash
# 1. Compilation Debug stricte + porte qualité unitaire CTest (35/35)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DCMAKE_Fortran_FLAGS="-Werror"
cmake --build build -j4
OMPI_MCA_mpi_yield_when_idle=1 ctest --test-dir build --output-on-failure

# 2. Suite de régression end-to-end en Release (compile bin/covof3d_fortran et vérifie R01..R20)
cd Guides_Tutos/Regression_Suite
./run_regression.sh --build --mode full
```
