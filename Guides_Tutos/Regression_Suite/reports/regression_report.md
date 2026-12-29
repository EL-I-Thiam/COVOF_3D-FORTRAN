# Rapport de Régression Automatisée — COVOF-3D (Fortran 2018 / MPI-3)

- **Date** : 2026-12-29 15:45 UTC
- **Binaire** : `bin/covof3d_fortran`
- **Statut global** : **8/8 cas PASS** (temps cumulé : `6.85 s`)

| ID | Sem. | Groupe | `np` | Temps | Statut | Métriques clés |
|---:|:---:|---|---:|---:|:---:|---|
| **R01** | S1 | `G1_NS_MONO` | 4 | 0.43 s | **PASS** | rel_L2=5.349e-03, div=1.59e-09 |
| **R02** | S1 | `G1_NS_PROJ` | 4 | 0.46 s | **PASS** | rel_L2=8.877e-03, div=1.26e-14 |
| **R03** | S1 | `G1_NS_MPI_PARITY` | 4 | 1.85 s | **PASS** | u_min=-0.17514, MPI_diff=4.95e-10, div=1.66e-07 |
| **R04** | S1 | `G1_THERMAL` | 4 | 1.23 s | **PASS** | Nu=2.1321, div=3.84e-08 |
| **R05** | S1 | `G1_BRINKMAN` | 4 | 0.95 s | **PASS** | u_sol=1.97e-04 (96 cells), div=8.45e-07 |
| **R06** | S1 | `G1_SOLVERS_ALT` | 4 | 1.16 s | **PASS** | u_min=-0.14368, div=5.52e-06 |
| **R07** | S2 | `G2_VOF_PLIC_WY` | 4 | 0.49 s | **PASS** | |dV|/V0=4.36e-16, L1=0.0936, MPI_diff=0.00e+00, div=0.00e+00 |
| **R08** | S2 | `G2_VOF_CSF_LAPLACE` | 4 | 0.28 s | **PASS** | dP=8.1069 (1.34%), u_par=2.29e-02, div=2.07e-08 |
