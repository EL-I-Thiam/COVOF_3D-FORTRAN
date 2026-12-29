# Rapport de Régression Automatisée — COVOF-3D (Fortran 2018 / MPI-3)

- **Date** : 2026-12-29 16:34 UTC
- **Binaire** : `bin/covof3d_fortran`
- **Statut global** : **14/14 cas PASS** (temps cumulé : `12.05 s`)

| ID | Sem. | Groupe | `np` | Temps | Statut | Métriques clés |
|---:|:---:|---|---:|---:|:---:|---|
| **R01** | S1 | `G1_NS_MONO` | 4 | 0.68 s | **PASS** | rel_L2=5.349e-03, div=1.59e-09 |
| **R02** | S1 | `G1_NS_PROJ` | 4 | 0.35 s | **PASS** | rel_L2=8.877e-03, div=1.26e-14 |
| **R03** | S1 | `G1_NS_MPI_PARITY` | 4 | 1.94 s | **PASS** | u_min=-0.17514, MPI_diff=4.95e-10, div=1.66e-07 |
| **R04** | S1 | `G1_THERMAL` | 4 | 1.85 s | **PASS** | Nu=2.1321, div=3.84e-08 |
| **R05** | S1 | `G1_BRINKMAN` | 4 | 1.37 s | **PASS** | u_sol=1.97e-04 (96 cells), div=8.45e-07 |
| **R06** | S1 | `G1_SOLVERS_ALT` | 4 | 1.63 s | **PASS** | u_min=-0.14368, div=5.52e-06 |
| **R07** | S2 | `G2_VOF_PLIC_WY` | 4 | 0.54 s | **PASS** | |dV|/V0=4.36e-16, L1=0.0936, MPI_diff=0.00e+00, div=0.00e+00 |
| **R08** | S2 | `G2_VOF_CSF_LAPLACE` | 4 | 0.30 s | **PASS** | dP=8.1069 (1.34%), u_par=2.29e-02, div=2.07e-08 |
| **R09** | S2 | `G2_MARKERS_CVI` | 4 | 0.89 s | **PASS** | dP=8.1299 (1.62%), u_par=4.02e-04, mk=3072, MPI_diff=4.35e-09, div=1.82e-08 |
| **R10** | S2 | `G2_DAM_BREAK_3D` | 4 | 0.33 s | **PASS** | |dV|/V0=1.32e-10, KE=12.78, div=4.05e-06 |
| **R11** | S3 | `G3_VSM_ROTATION_3D` | 4 | 1.46 s | **PASS** | L2_phi=0.0262, pk=0.938, |dM|/M0=6.25e-03, MPI_diff=1.28e-03, div=0.00e+00 |
| **R12** | S3 | `G3_SEDIMENT_ROUSE_3D` | 4 | 0.21 s | **PASS** | S_bot/top=1.33, dep=2.8%, div=0.00e+00 |
| **R13** | S3 | `G3_LES_WALE_3D` | 4 | 0.26 s | **PASS** | u_min=-0.07704, max_mut=5.16e-04, div=1.24e-10 |
| **R14** | S3 | `G3_BIOFILM_COUPLED_3D` | 4 | 0.23 s | **PASS** | u_bio/u=0.000, phi_b/t=0.877, maxB=0.668, div=1.45e-16 |
