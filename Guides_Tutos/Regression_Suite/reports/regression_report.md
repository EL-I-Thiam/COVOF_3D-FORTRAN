# Rapport de Régression Automatisée — COVOF-3D (Fortran 2018 / MPI-3)

- **Date** : 2026-12-29 01:31 UTC
- **Binaire** : `bin/covof3d_fortran`
- **Statut global** : **6/6 cas PASS** (temps cumulé : `5.96 s`)

| ID | Sem. | Groupe | `np` | Temps | Statut | Métriques clés |
|---:|:---:|---|---:|---:|:---:|---|
| **R01** | S1 | `G1_NS_MONO` | 4 | 0.41 s | **PASS** | rel_L2=5.349e-03, div=1.59e-09 |
| **R02** | S1 | `G1_NS_PROJ` | 4 | 0.31 s | **PASS** | rel_L2=8.877e-03, div=1.26e-14 |
| **R03** | S1 | `G1_NS_MPI_PARITY` | 4 | 1.73 s | **PASS** | u_min=-0.17514, MPI_diff=4.95e-10, div=1.66e-07 |
| **R04** | S1 | `G1_THERMAL` | 4 | 1.22 s | **PASS** | Nu=2.1321, div=3.84e-08 |
| **R05** | S1 | `G1_BRINKMAN` | 4 | 1.03 s | **PASS** | u_sol=1.97e-04 (96 cells), div=8.45e-07 |
| **R06** | S1 | `G1_SOLVERS_ALT` | 4 | 1.25 s | **PASS** | u_min=-0.14368, div=5.52e-06 |
