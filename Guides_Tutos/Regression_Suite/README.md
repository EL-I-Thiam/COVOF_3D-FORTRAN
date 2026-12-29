# Suite de Régression Automatisée COVOF-3D (Fortran 2018 / MPI-3)

Sur le modèle de `COVOF_2D-FORTRAN/Guides_Tutos/Regression_Suite`, cette suite exécute **de bout en bout** le binaire `bin/covof3d_fortran` sur un catalogue de cas JSON 3D validés, afin de garantir la **non-régression physique, numérique, binaire VTK et parallèle MPI** à chaque étape du développement (Semaines 1 à 4).

## Architecture de la Suite
- `regression_cases.py` : catalogue structuré des cas de régression étiquetés par semaine (`week=1..4`) et profil (`quick` / `full`).
- `run_regression.py` : exécuteur Python autonome :
  - génère des JSON isolés dans `cases/` et lance `mpirun -np <N> bin/covof3d_fortran`,
  - décode directement les fichiers binaires `.pvtr`/`.vtr` (`access='stream'`) et `_history.csv`,
  - vérifie les critères analytiques/physiques (Poiseuille plan, conduit carré 3D, cavité $Re=100$, cavité thermique $Ra=10^4$, sphère Darcy-Brinkman $Re=20$, couplages AL/AAL/Monolithique/Projection),
  - contrôle la **parité stricte MPI** (`np=1` vs `np=4`),
  - compare chaque métrique à `baseline_metrics.json` (détection de dérive silencieuse),
  - génère `reports/regression_report.md` et `reports/regression_results.json`.
- `run_regression.sh` : script lanceur shell.
- `baseline_metrics.json` : métriques de référence enregistrées sur la version saine.

## Commandes usuelles

```bash
cd Guides_Tutos/Regression_Suite

# Suite complète (Semaine 1 active : ~15-30 s en Release)
./run_regression.sh

# Suite rapide (sous-ensemble smoke end-to-end)
./run_regression.sh --quick

# Recompiler en Release (-O3 -march=native -Werror) puis lancer la suite
./run_regression.sh --build --mode full

# Filtrer par semaine ou par identifiants de cas
./run_regression.sh --week 1
./run_regression.sh --cases R01,R03,R04

# Exécuter également la batterie CTest unitaire Fortran Debug/Release
./run_regression.sh --with-ctest

# Mettre à jour baseline_metrics.json après une amélioration volontaire validée
./run_regression.sh --mode full --update-baseline
```

## Couverture Incrémentale par Semaine

| Semaine | Groupe | Cas actifs / prévus | Méthodes couvertes |
|---|---|---|---|
| **S1** ✅ | `G1` — Socle MPI 3D, GMG, NS & Thermique | `R01` à `R06` (**6 cas actifs**) | `MONOLITHIC`, `STANDARD_PROJECTION`, `AL`, `AAL`, `BiCGSTAB`, `BiCGSTAB2`, `GMRES`, `BT_SBP_GMG`, `RB_SSOR`, `GEAR`/`EULER`, Poiseuille plan & conduit carré 3D, Cavité $Re=100$ (parité `np=1` vs `np=4`), Boussinesq $Ra=10^4$ (`mean_nusselt`), Brinkman `SPHERE` $K=10^{-6}$, VTK binaire `.pvtr`/`.vtr`. |
| **S2** ✅ | `G2` — Diphasique VOF 3D PLIC & Marqueurs CVI 3D | `R07` à `R10` (**4 cas actifs**) | PLIC analytique 3D (Scardovelli & Zaleski 2000), `ELVIRA-3D`/`LVIRA-3D`, Weymouth-Yue 3D (vortex LeVeque `R07`, parité MPI `0.00e+00`), CSF + Height-Function (`R08`), Marqueurs CVI 3D $H(\mathrm{div})$-conformes + courbure parabolique $6\times 6$ + VTK PolyData (`R09`, $u_{\text{par}} = 4.76\times 10^{-4}$), Dam-Break 3D eau/air $833:1$ + sVOF Helmholtz (`R10`). |
| **S3** ✅ | `G3` — VSM-CVI 3D, Sédiments, LES 3D, Biofilm B0–B4, El Ouafa FC/BT & Vincent SVP/AAL | `R11` à `R18` (**8 cas actifs**) | Rotation scalaire VSM-CVI 3D $Pe=10^6$ (`R11`), Sédiments (`R12`), LES 3D `WALE` (`R13`), Biofilm B0–B4 (`R14`), El Ouafa Incomp `BT_PCD_GMG` (`R15`) & Comp Sod 3D `SSP-RK3` (`R16`), **Vincent *JCP* 2014 Tenseur 4-viscosités SVP `NVL3`** (`R17`, $D_s/D_f=0.0097$, $\omega_z=-0.339$, MPI `3.00e-12`), **Vincent *C&F* 2004 / *JCP* 2014 `AAL`/`3AL` + projection correctrice** (`R18`, div `4.45e-14`, MPI `0.00e+00`). |
| **S4** ✅ | `G4` — Compressible *All-Mach* (Acoustique/NASG), Multiphysique complète & HPC | `R19` à `R20` (**2 cas actifs**) | Onde acoustique sphérique 3D `ACOUSTIC_PULSE` (`R19`, asymétrie `4.0e-12`, MPI `3.25e-08`), Cas industriel multiphysique complet 3D VOF+Brinkman+LES `WALE`+Biofilm B0–B4+`VSM_CVI`+Sédiments (`R20`, `div=1.96e-07`, `maxB=0.561`). |
