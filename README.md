# COVOF 3D Fortran 2018 — Solveur CFD Multiphasique Parallèle Haute Performance

[![Standard](https://img.shields.io/badge/Fortran-2018%20(-std%3Df2018)-blue.svg)](https://en.wikipedia.org/wiki/Fortran)
[![MPI](https://img.shields.io/badge/MPI-MPI--3%20(mpi__f08)-green.svg)](https://www.open-mpi.org/)
[![Build](https://img.shields.io/badge/Build-CMake%20%2B%20CTest-informational.svg)](https://cmake.org/)

**COVOF 3D Fortran 2018** est la transposition et l'extension tridimensionnelle native de **COVOF 2D Fortran 2018**, développée exclusivement en **Fortran 2018 standard** (`-std=f2018`, `mpi_f08`, `iso_fortran_env`, `ieee_arithmetic`) avec parallélisme distribué **MPI-3** sur décomposition cartésienne 3D (`px × py × pz`).

## Capacités Cibles

- **Navier-Stokes 3D sur grille MAC décalée** : Incompressible & faiblement compressible *All-Mach* (`MONOLITHIC`, `AAL`, `C-AAL`, `STANDARD_PROJECTION`), Gear/BDF2, Newton/AB2/Picard, pénalisation Darcy-Brinkman 3D.
- **Capture d'interface VOF 3D & Marqueurs CVI 3D** : PLIC analytique exact (Scardovelli & Zaleski 2000), Youngs/ELVIRA-3D/LVIRA-3D, Weymouth-Yue 3D conservatif, sVOF Helmholtz, CSF Height-Function $3\times 3\times 7$, marqueurs lagrangiens CVI 3D ($H(\mathrm{div})$-conforme) et courbure parabolique locale 3D.
- **Transport Scalaire VSM-CVI 3D, Sédiments, LES & Biofilm** : Particules volumiques VSM-CVI (`SUBOCTANT_2X2X2`), FCT conservatif 3D, sédiments & lits rugueux 3D (`ROUGH_BED_PEBBLES_3D`), LES 3D natif (`WALE`, `SMAGORINSKY`, `VREMAN`), biofilm poreux Darcy-Brinkman-Stokes + Monod + rhéologie viscoplastique 3D.
- **Algèbre Linéaire & HPC** : Solveurs de Krylov *matrix-free* (`BiCGSTAB2`, `GMRES(m)`, `PCG`), préconditionneur par blocs triangulaires `BT-SBP` 3D avec **Multigrille Géométrique (GMG)** sur le complément de Schur, et exports parallèles VTK XML **binaire `access='stream'`**.

## Feuille de Route et Plan Semaine par Semaine

Consulter la feuille de route complète et le calendrier de vérification sur 16 semaines dans :
- [`docs/FEUILLE_DE_ROUTE_COVOF_3D_FORTRAN2018.md`](docs/FEUILLE_DE_ROUTE_COVOF_3D_FORTRAN2018.md)

## Compilation et Test Rapide (Socle Semaine 0)

```bash
mkdir -p build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . -j4
ctest --output-on-failure
mpirun -np 4 ../bin/covof3d_fortran
```
