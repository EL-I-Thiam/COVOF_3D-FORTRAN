# Rapport de Régression Automatisée — COVOF-3D (Fortran 2018 / MPI-3)

- **Date** : 2026-12-29 17:08 UTC
- **Binaire** : `bin/covof3d_fortran`
- **Statut global** : **16/16 cas PASS** (temps cumulé : `14.17 s`)

| ID | Sem. | Groupe | `np` | Temps | Statut | Métriques clés |
|---:|:---:|---|---:|---:|:---:|---|
| **R01** | S1 | `G1_NS_MONO` | 4 | 1.27 s | **PASS** | rel_L2=5.349e-03, div=1.62e-09 |
| **R02** | S1 | `G1_NS_PROJ` | 4 | 0.30 s | **PASS** | rel_L2=8.877e-03, div=1.27e-14 |
| **R03** | S1 | `G1_NS_MPI_PARITY` | 4 | 2.87 s | **PASS** | u_min=-0.17514, MPI_diff=1.98e-09, div=1.37e-07 |
| **R04** | S1 | `G1_THERMAL` | 4 | 1.15 s | **PASS** | Nu=2.1321, div=3.84e-08 |
| **R05** | S1 | `G1_BRINKMAN` | 4 | 1.48 s | **PASS** | u_sol=1.97e-04 (96 cells), div=9.44e-08 |
| **R06** | S1 | `G1_SOLVERS_ALT` | 4 | 1.34 s | **PASS** | u_min=-0.14368, div=5.52e-06 |
| **R07** | S2 | `G2_VOF_PLIC_WY` | 4 | 0.59 s | **PASS** | |dV|/V0=4.36e-16, L1=0.0936, MPI_diff=0.00e+00, div=0.00e+00 |
| **R08** | S2 | `G2_VOF_CSF_LAPLACE` | 4 | 0.34 s | **PASS** | dP=8.1069 (1.34%), u_par=2.29e-02, div=1.56e-08 |
| **R09** | S2 | `G2_MARKERS_CVI` | 4 | 0.92 s | **PASS** | dP=8.1299 (1.62%), u_par=4.02e-04, mk=3072, MPI_diff=2.97e-09, div=2.96e-08 |
| **R10** | S2 | `G2_DAM_BREAK_3D` | 4 | 0.30 s | **PASS** | |dV|/V0=1.13e-09, KE=12.78, div=4.99e-05 |
| **R11** | S3 | `G3_VSM_ROTATION_3D` | 4 | 1.20 s | **PASS** | L2_phi=0.0262, pk=0.938, |dM|/M0=6.25e-03, MPI_diff=1.28e-03, div=0.00e+00 |
| **R12** | S3 | `G3_SEDIMENT_ROUSE_3D` | 4 | 0.20 s | **PASS** | S_bot/top=1.33, dep=2.8%, div=0.00e+00 |
| **R13** | S3 | `G3_LES_WALE_3D` | 4 | 0.25 s | **PASS** | u_min=-0.07704, max_mut=5.16e-04, div=1.24e-10 |
| **R14** | S3 | `G3_BIOFILM_COUPLED_3D` | 4 | 0.20 s | **PASS** | u_bio/u=0.000, phi_b/t=0.877, maxB=0.668, div=5.00e-17 |
| **R15** | S3 | `G3_ELOUAFA_INCOMP_BT_PCD` | 4 | 1.22 s | **PASS** | u_min=-0.15163, MPI_diff=0.00e+00, div=1.91e-08 |
| **R16** | S3 | `G3_ELOUAFA_COMP_SOD_3D` | 4 | 0.54 s | **PASS** | p*=0.3069, u*=0.9585, |dM|/M0=0.00e+00, MPI_diff=7.77e-16, div=2.68e+01 |
