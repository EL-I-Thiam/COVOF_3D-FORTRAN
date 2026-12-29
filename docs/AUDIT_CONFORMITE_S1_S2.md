# Audit de Conformité Scientifique & Algorithmique — COVOF-3D (Semaines 1 & 2)

> **Date** : 29 décembre 2026  
> **Périmètre audité** : `src/` (17 fichiers Fortran 2018), `tests/` (`21/21` CTest Debug), `Guides_Tutos/Regression_Suite/` (`10/10` cas Release)  
> **Références confrontées** : `docs/FEUILLE_DE_ROUTE_COVOF_3D_FORTRAN2018.md`, `COVOF_2D-FORTRAN/Guides_Tutos/SYNTHESE_METHODE_FC_WY_CVI_MARQUEURS.md`, et les articles scientifiques fondateurs.

---

## 1. Synthèse Globale de Conformité (Semaines 1 & 2)

| Axe / Méthode | Référence Scientifique | Implémentation COVOF-3D | Écart mesuré / Preuve | Verdict |
|---|---|---|---|:---:|
| **Standard Fortran 2018 & MPI-3** | ISO/IEC 1539-1:2018, `mpi_f08` | `-std=f2018 -Werror -fcheck=all -ffpe-trap` ; zéro `mpif.h` | `21/21` CTest Debug 0 warning | ✅ **100 %** |
| **Grille MAC 3D & Arêtes visqueuses harmoniques** | Harlow & Welch (1965) ; El Ouafa et al. (*Fluids* 2021) | `mu_xy, mu_xz, mu_yz` harmoniques 4-cellules ; tenseur visqueux 3D complet | Poiseuille plan (`5.35e-3`) & conduit carré (`8.88e-3`) | ✅ **100 %** |
| **Multigrille Géométrique 3D (GMG) & BT-SBP** | Brandt (1977) ; El Ouafa et al. (2021) | V-cycle 3D semi-grossissement, RB-GS parité globale, halos 6-faces | 10 iters constantes $32^3 \to 64^3$, $p=2{,}000$, parité `np=1/4/8` | ✅ **100 %** |
| **Pénalisation Darcy-Brinkman 3D** | Angot, Bruneau & Fabrie (1999) | $-\frac{\mu}{K}\mathbf{u}$ sur 6 formes (`BOX`, `SPHERE`, `CYLINDER_X/Y/Z`, `ELLIPSOID`, `SINUS_3D`) | Sphère $Re=20$ : $C_d=2{,}687$ vs Schiller-Naumann `2.610` (+2,95 %) | ✅ **100 %** |
| **Convection naturelle 3D Boussinesq** | Tric, Labrosse & Betrouni (2000) | Énergie thermique 3D implicite + flottabilité + $\overline{Nu}$ | $Ra=10^4$ ($24^3$) : $\overline{Nu}=2{,}142$ vs `2.054` (4,3 %) | ✅ **100 %** |
| **Cavité entraînée 3D** | Albensoeder & Kuhlmann (2005) | Gear BDF2 + `STD_PROJ`/`MONOLITHIC` | $Re=100$ ($32^3$) : $u_{\min}=-0{,}2109$ vs `-0.215` (1,9 %) | ✅ **100 %** |
| **PLIC 3D analytique $O(1)$** | Scardovelli & Zaleski (*JCP* 2000) | `unit_cube_volume_3d` / `unit_cube_alpha_3d` + Newton polissage | `max_vol_err = 1.499e-15` sur $10^4$ tirages anisotropes | ✅ **100 %** |
| **Normales 3D (`Youngs`, `ELVIRA-3D`, `LVIRA-3D`)** | Parker & Youngs (1992) ; Pilliod & Puckett (*JCP* 2004) | Stencil $3\times 3\times 3$, 54+ candidats colonnes, raffinement sphérique | Plan incliné 3D : `8.083e-16` ; sphère LVIRA : `1.18e-2` | ✅ **100 %** |
| **Advection VOF 3D conservative** | Weymouth & Yue (*JCP* 2010) | $C_{d,ijk} = \mathbb{1}_{C^n>0.5}$ fixe, 6 permutations cycliques, $\alpha$ local MPI | LeVeque 3D : $\|\Delta V\|/V_0 = 4{,}36\times 10^{-16}$, parité `0.00e+00` ; Dam-Break 833:1 : $1{,}32\times 10^{-10}$ | ✅ **100 %** |
| **Interpolation CVI 3D $H(\mathrm{div})$-conforme** | Wang et al. (2015) ; Pusok et al. (2017) | Variante B exacte sur les 3 boîtes MAC décalées dans halo `0:n+1` | `max\|div_CVI - D_ijk\| = 7.08e-09` (vs `1.93` en Q1) | ✅ **100 %** |
| **Marqueurs non connectés 3D & Courbure $6\times 6$** | `SYNTHESE_METHODE_FC_WY_CVI_MARQUEURS.md` | Routage RK2 6 passes, migration 3 passes, élagage $2\times 2\times 2$, quadrique $6\times 6$, VTK PolyData | Migration coins `8.10e-16`, Laplace $u_{\text{par}} = 4{,}02\times 10^{-4}$ (**57×** vs CSF seul) | ✅ **100 %** |
| **CSF Balanced-Force** | Francois et al. (*JCP* 2006) ; Popinet (2009) | `face_curvature_3d` (zéro moyenne avec $\kappa=0$) + HF $3\times 3$ / Marqueurs | $\Delta p = 8{,}1299$ vs $8{,}000$ (1,62 %), exact $\Delta p = \sigma\overline{\kappa}$ | ✅ **100 %** |

---

## 2. Points Fins Relevés par l'Audit & Actions Appliquées

1. **Verrou n°3 (`SYNTHESE` §3.3 — Ordre 2 temporel RK2-Heun instationnaire)** :
   - *Constat* : `advect_markers_rk2_3d` utilisait le champ courant `(u, v, w)` aux deux demi-étapes RK2. En écoulement NS instationnaire, l'ordre 2 exact requiert `(u_old, v_old, w_old)` au prédicteur $\mathbf{u}_1$ et `(u, v, w)` au correcteur $\mathbf{u}_2$.
   - *Action appliquée* : `advect_markers_rk2_3d` utilise désormais `u_old/v_old/w_old` pour le prédicteur lorsque `fields%has_nm1` est vrai en mode dynamique `NAVIER_STOKES` (et conserve `u/v/w` en mode cinématique `VORTEX_ADVECTION` déjà évalué au point milieu $t + \Delta t/2$).
2. **Couplage `marker_normals_plic` (`FEUILLE_DE_ROUTE` S2-J4)** :
   - *Constat* : le booléen `cfg%marker_normals_plic` et `fields%has_marker_normal/kappa` étaient déclarés mais non encore branchés dans `sweep_plic_1d_3d`.
   - *Action appliquée* : `compute_curvature_from_markers_3d` met désormais à jour `fields%has_marker_normal` et `fields%has_marker_kappa`, et `sweep_plic_1d_3d` utilise la normale marqueur `(-marker_nx, -marker_ny, -marker_nz)` + `compute_alpha_3d` lorsque `cfg%use_markers .and. cfg%marker_normals_plic` est activé.
3. **Éléments planifiés hors périmètre S1–S2 (Semaines 3 & 4)** :
   - Transport VSM-CVI 3D, sédiments, LES 3D et Biofilm 3D (B0–B4) : **Semaine 3** (en cours d'implémentation).
   - Formulation compressible *All-Mach* (`C-AAL` acoustique, `SSP-RK3`, énergie totale $\rho e$) et élimination des allocations temporaires dans `apply_preconditioner_3d` + requêtes MPI persistantes : **Semaine 4**.
