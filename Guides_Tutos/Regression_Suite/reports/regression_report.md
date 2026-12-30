# Rapport de Régression Automatisée — COVOF-3D (Fortran 2018 / MPI-3)

- **Date** : 2026-12-30 01:12 UTC
- **Binaire** : `bin/covof3d_fortran`
- **Statut global** : **20/20 cas PASS** (temps cumulé : `176.31 s`)

| ID | Sem. | Groupe | `np` | Temps | Statut | Métriques clés |
|---:|:---:|---|---:|---:|:---:|---|
| **R01** | S1 | `G1_NS_MONO` | 4 | 25.79 s | **PASS** | rel_L2=5.349e-03, div=6.49e-10 |
| **R02** | S1 | `G1_NS_PROJ` | 4 | 1.73 s | **PASS** | rel_L2=8.877e-03, div=1.27e-14 |
| **R03** | S1 | `G1_NS_MPI_PARITY` | 4 | 15.28 s | **PASS** | u_min=-0.17514, MPI_diff=1.98e-09, div=1.37e-07 |
| **R04** | S1 | `G1_THERMAL` | 4 | 18.25 s | **PASS** | Nu=2.1321, div=3.84e-08 |
| **R05** | S1 | `G1_BRINKMAN` | 4 | 15.43 s | **PASS** | u_sol=1.97e-04 (96 cells), div=9.44e-08 |
| **R06** | S1 | `G1_SOLVERS_ALT` | 4 | 20.03 s | **PASS** | u_min=-0.14368, div=5.52e-06 |
| **R07** | S2 | `G2_VOF_PLIC_WY` | 4 | 1.40 s | **PASS** | |dV|/V0=4.36e-16, L1=0.0936, MPI_diff=0.00e+00, div=0.00e+00 |
| **R08** | S2 | `G2_VOF_CSF_LAPLACE` | 4 | 3.57 s | **PASS** | dP=8.1069 (1.34%), u_par=2.29e-02, div=1.56e-08 |
| **R09** | S2 | `G2_MARKERS_CVI` | 4 | 3.62 s | **PASS** | dP=8.1299 (1.62%), u_par=4.02e-04, mk=3072, MPI_diff=2.97e-09, div=2.96e-08 |
| **R10** | S2 | `G2_DAM_BREAK_3D` | 4 | 1.90 s | **PASS** | |dV|/V0=1.13e-09, KE=12.78, div=4.99e-05 |
| **R11** | S3 | `G3_VSM_ROTATION_3D` | 4 | 3.75 s | **PASS** | L2_phi=0.0262, pk=0.938, |dM|/M0=6.25e-03, MPI_diff=1.28e-03, div=0.00e+00 |
| **R12** | S3 | `G3_SEDIMENT_ROUSE_3D` | 4 | 0.48 s | **PASS** | S_bot/top=1.33, dep=2.8%, div=0.00e+00 |
| **R13** | S3 | `G3_LES_WALE_3D` | 4 | 1.40 s | **PASS** | u_min=-0.07704, max_mut=5.16e-04, div=1.24e-10 |
| **R14** | S3 | `G3_BIOFILM_COUPLED_3D` | 4 | 0.67 s | **PASS** | u_bio/u=0.000, phi_b/t=0.877, maxB=0.668, div=5.00e-17 |
| **R15** | S3 | `G3_ELOUAFA_INCOMP_BT_PCD` | 4 | 6.03 s | **PASS** | u_min=-0.15163, MPI_diff=2.78e-17, div=1.91e-08 |
| **R16** | S3 | `G3_ELOUAFA_COMP_SOD_3D` | 4 | 1.80 s | **PASS** | p*=0.3105, u*=0.9797, |dM|/M0=0.00e+00, MPI_diff=2.00e-10, div=1.92e+01 |
| **R17** | S3 | `G3_VINCENT_TENSORIAL_SVP` | 4 | 40.93 s | **PASS** | D_s/f=0.0097, om_z=-0.339, MPI_diff=1.00e-11, div=5.15e-09 |
| **R18** | S3 | `G3_VINCENT_AAL_3AL_3D` | 4 | 12.04 s | **PASS** | MPI_diff=0.00e+00, div=4.64e-14 |
| **R19** | S4 | `G4_COMP_ACOUSTIC_3D` | 4 | 1.15 s | **PASS** | dp_ring=12.3Pa, asym=4.0e-12, MPI_diff=3.25e-08, div=1.01e+00 |
| **R20** | S4 | `G4_MULTIPHYSICS_COUPLED_3D` | 4 | 1.06 s | **PASS** | maxB=0.561, mut=1.0e-01, <S>=0.000, MPI_diff=7.81e-04, div=1.96e-07 |
