# Conformité Monolithique (`FC`) & Préconditionneur Bloc-Triangulaire (`BT`) — Incompressible vs Compressible (El Ouafa *et al.*)

> **Date** : 29 décembre 2026  
> **Standard vérifié** : ISO Fortran 2018 pur (`-std=f2018 -Werror`, `use mpi_f08`, zéro dépendance externe)  
> **Validation** : `27/27` CTest Debug PASS (`np=1, 3, 4, 8, 12`) & `16/16` Régression Release PASS (`R01..R16`)

---

## 1. Références Bibliographiques de Référence

Les implémentations monolithiques et préconditionnées de **COVOF-3D** séparent désormais explicitement deux régimes physiques conformes aux articles de S. El Ouafa, S. Vincent, V. Le Chenadec, B. Trouette *et al.* :

1. **Régime Incompressible 2D/3D (FC + BT : BGS + PCD + 4 GMG)** :
   - **El Ouafa, Vincent, Le Chenadec**, *Fluids* **2021**, 6(1), 23 (`DOCUMENTATIONS/fluids-06-00023.pdf`) : formulation monolithique diphasique `FC`, linéarisation convective d'Adams-Bashforth $(2\mathbf{u}^n - \mathbf{u}^{n-1})\otimes\mathbf{u}^{n+1}$, `sVOF`, pénalisation visqueuse à forts contrastes ($\rho_1/\rho_2 = 10^4$, $\mu_1/\mu_2 = 10^5$).
   - **El Ouafa, Vincent, Le Chenadec, Trouette**, *Computers & Fluids* **2023**, 265, 105995 (`DOCUMENTATIONS/article_rev.pdf`) : solveur `FC` 3D parallèle, préconditionneur bloc-triangulaire supérieur **Algorithmes 1 & 2** avec **Block Gauss-Seidel** (`BGS`) de remontée vitesse ($F_{vw}, F_{uw}, F_{uv}$), **4 multigrilles géométriques** ($A_p^{(1/\rho)}$/Schur, $F_{ww}, F_{vv}, F_{uu}$) et complément de Schur **PCD** (Éq. 20–21).
2. **Régime Compressible *All-Mach* 3D (FC + SSP-RK3 + Énergie totale + BT)** :
   - **El Ouafa, Vincent, Le Chenadec, Trouette, Fereka, Chadil**, *Fluids* **2024**, 9(4), 90 (`DOCUMENTATIONS/fluids-09-00090-v2.pdf`) : formulation *One-Fluid* compressible tous nombres de Mach, contrainte visqueuse avec $-\frac{2}{3}\mu(\nabla\cdot\mathbf{v})\mathbf{I}$ (Éq. 2), advection inertielle conservative **SSP-RK3** sur $(\rho, \rho\mathbf{v}, \rho e)$ (Éq. 7a–7c), propriétés thermodynamiques mélange $(\chi_T, \beta_{\text{EOS}})$ (Éq. 9, 11), système couplé monolithique $(\mathbf{v}^{n+1}, p^{n+1})$ (Éq. 12a–12b), bilan d'énergie totale conservatif (Éq. 13).

---

## 2. Architecture Comparée : Incompressible vs Compressible dans COVOF-3D

| Composant numérique | **Cas Incompressible** (`compressible = false`) — *El Ouafa 2021 / 2023* | **Cas Compressible *All-Mach*** (`compressible = true`) — *El Ouafa 2024* | Localisation Fortran 2018 |
|---|---|---|---|
| **Sélection du régime** | `cfg%compressible == .false.` (EOS `INCOMPRESSIBLE`) | `cfg%compressible == .true.` (EOS `IDEAL_GAS`, `NASG`, `LINEAR`) | `src/module_config.f90` (`load_config_from_json`) |
| **Advection inertielle** | Implicite dans le bloc $F_u$ : `PICARD` ($\mathbf{u}^n$), `ADAMS_BASHFORTH` ($2\mathbf{u}^n - \mathbf{u}^{n-1}$), ou `NEWTON` (Jacobienne tangente 3D complète) | **Étape 1 (`enable_ssp_rk3_momentum = true`)** : SSP-RK3 TVD `VANLEER` conservatif sur $(\rho, \rho\mathbf{v}, \rho e) \to (\rho^\star, (\rho\mathbf{v})^\star, (\rho e)^\star)$ (Éq. 7a–7c), convection retirée de $F_u$. Option bas-Mach implicite (`enable_ssp_rk3_momentum = false`). | `src/module_compressible_3d.f90` (`comp3d_step_ssp_rk3_inertial`) & `src/module_navier_stokes_3d.f90` (`compute_u/v/w_conv_fluxes_3d`) |
| **Tenseur visqueux $\boldsymbol{\tau}$** | $\boldsymbol{\tau} = \mu(\nabla\mathbf{u} + \nabla\mathbf{u}^T)$ (contraintes normales $2\mu\partial_\alpha u_\alpha$) | $\boldsymbol{\tau} = \mu(\nabla\mathbf{v} + \nabla\mathbf{v}^T) - \frac{2}{3}\mu(\nabla\cdot\mathbf{v})\mathbf{I}$ (contraintes normales $\frac{4}{3}\mu\partial_\alpha v_\alpha - \frac{2}{3}\mu(\partial_\beta v_\beta + \partial_\gamma v_\gamma)$, Éq. 2) | `src/module_navier_stokes_3d.f90` (`ns_apply_system_matrix_3d`, `ns_assemble_precond_blocks_3d`, `apply_Fvw/Fuw/Fuv_3d`) |
| **Équation de continuité / pression** | $\nabla\cdot\mathbf{u}^{n+1} = 0$ | **Éq. 12a** : $\chi_T\left(\frac{p^{n+1}-p^n}{\Delta t} + \mathbf{v}^{n+1}\cdot\nabla p^n\right) + \beta_{\text{EOS}}\left(\frac{T^n-T^{n-1}}{\Delta t} + \mathbf{v}^{n+1}\cdot\nabla T^n\right) + \nabla\cdot\mathbf{v}^{n+1} = 0$ | `src/module_navier_stokes_3d.f90` (`ns_apply_system_matrix_3d`, `ns_assemble_rhs_3d`) |
| **Second membre q.d.m.** | $\frac{c_{\text{time}}}{\Delta t}\rho\mathbf{u}^* + \mathbf{f}_{\text{grav}} + \mathbf{f}_{\text{CSF}} + \mathbf{f}_{\text{Bouss}}$ (+ terme Newton si `NEWTON`) | **Éq. 12b** : $\frac{(\rho\mathbf{v})^\star}{\Delta t} + \mathbf{f}_{\text{grav}} + \mathbf{f}_{\text{CSF}}$ (si SSP-RK3 actif) | `src/module_navier_stokes_3d.f90` (`ns_assemble_rhs_3d`) |
| **Complément de Schur $\hat{S}^{-1}$** | **Deux choix** :<br>1. `BT_PCD_GMG` (*El Ouafa 2023* Éq. 20–21) : $\hat{S}_{\text{PCD}}^{-1} = (M_p^{(1/\mu)})^{-1} + (A_p^{(1/\rho)})^{-1}(N_p^{(1)} + \frac{c_t}{\Delta t}M_p^{(1)})(M_p^{(1)})^{-1}$ via `pcd_mg` + `apply_Np_3d`.<br>2. `BT_SBP_GMG` (Darcy-Brinkman / Biofilm / forts contrastes $\rho,\mu$) : $\hat{S}_{\text{SBP}} = B_u\,\mathrm{diag}(F_u)^{-1} B_p^T$ via `schur_mg`. | **`BT_SBP_GMG` compressible** (*El Ouafa 2024*) : $\hat{S}_{\text{comp}} = \frac{\chi_T}{\Delta t}\Delta V\, I + B_u\,\mathrm{diag}(F_u)^{-1} B_p^T$, SPD avec diagonal acoustique $\frac{\chi_T}{\Delta t}\Delta V$ résolu par `schur_mg` (V-cycle GMG 3D). | `src/module_navier_stokes_3d.f90` (`ns_assemble_precond_blocks_3d`, `apply_Np_3d`) & `src/module_linear_solvers_3d.f90` (`apply_preconditioner_3d`) |
| **Remontée vitesse $\tilde{F}_u^{-1}$** | **Block Gauss-Seidel supérieur (`BGS`)** (*El Ouafa 2023* Alg. 2 lignes 12–18) : $w$ (`w_mg`) $\to$ couplages $F_{vw}, F_{uw}$ $\to$ $v$ (`v_mg`) $\to$ couplage $F_{uv}$ $\to$ $u$ (`u_mg`), avec convection amont hors-diagonale incluse dans les 3 GMG. | **Même BGS supérieur 3-GMG** (`w_mg`, `v_mg`, `u_mg`) avec facteur normal `4/3` sur diagonale et couplage croisé compressible $+\frac{2}{3}\mu$ dans `apply_Fvw_3d`, `apply_Fuw_3d`, `apply_Fuv_3d`. | `src/module_linear_solvers_3d.f90` (`solve_vel_block_u/v/w`, `apply_preconditioner_3d`) |
| **Mise à jour thermodynamique post-solve** | Sans objet ($\rho, \mu$ mis à jour depuis $C$ / sVOF / Biofilm / LES) | **Étape 7 (`enable_ssp_rk3_momentum`)** : bilan d'énergie totale conservatif $(\rho e)^{n+1}$ (Éq. 13) + $T^{n+1} = \frac{\gamma-1}{r}(e - \frac{1}{2}\|\mathbf{v}\|^2)$ (Éq. 11) + $\chi_T, \beta_{\text{EOS}}$ (Éq. 9). Sinon $\rho^{n+1} = \rho_{\text{EOS}}(p^{n+1}, T^{n+1})$. | `src/module_compressible_3d.f90` (`comp3d_update_total_energy`, `comp3d_update_thermo_properties`, `comp3d_update_density_from_eos`) |

> **Remarque technique sur l'Algorithme 2 d'El Ouafa *et al.* (*Computers & Fluids* 2023)** :  
> L'Équation (20) du papier écrit exactement $\hat{S}^{-1} = M_p^{(1/\mu)^{-1}} + A_p^{(1/\rho)^{-1}}(N_p^{(1)} + \Delta t^{-1} M_p^{(1)})M_p^{(1)^{-1}}$, alors que les lignes 3–7 de l'Algorithme 2 comportent une coquille typographique inversant les symboles `rp1`/`rp2`. COVOF-3D implémente la forme mathématiquement exacte de l'Équation (20).

---

## 3. Résultats de Validation Vérifiés (`test_elouafa_fc_bt_3d` & Régression `R15`–`R16`)

### 3.1 Tests Unitaires CTest Debug (`s3_elouafa_fc_bt_incomp_comp_np{1,8}`)

| Test | Régime & Papier | Métriques vérifiées (`np=1`) | Métriques vérifiées (`np=8`) | Statut |
|---|---|---|---|---|
| **T1a** — Cavité 3D `AB2 + BT_PCD_GMG` | Incompressible (*C&F* 2023 Alg. 2 + Éq. 20) | `16` itérations / 5 pas (`3,2 it/pas`), $\max|\nabla\cdot\mathbf{u}| = 2{,}46\times 10^{-9}$ | `16` itérations / 5 pas (`3,2 it/pas`), $\max|\nabla\cdot\mathbf{u}| = 1{,}04\times 10^{-7}$ | **PASS** |
| **T1b** — Sphère dense ($\rho_1/\rho_2 = 10^4$, $\mu_1/\mu_2 = 10^5$) | Incompressible (*Fluids* 2021) | `20` itérations, $v_{\text{sp}} = -0{,}0978$ vs $-0{,}0981$ (**0,30 %**), $\max|\nabla\cdot\mathbf{u}| = 2{,}44\times 10^{-7}$ | `20` itérations, $v_{\text{sp}} = -0{,}0978$, $\max|\nabla\cdot\mathbf{u}| = 2{,}44\times 10^{-7}$ | **PASS** |
| **T2** — Compression isotherme d'air 3D | Compressible (*Fluids* 2024 §4.2 Cas 1) | $p_{\text{num}} = 110\,259{,}5\,\text{Pa}$ vs $111\,111{,}1\,\text{Pa}$ (**0,77 %**), $\text{err}_\rho = 0{,}77\%$ | Identique (`0,77 %` sur $p$ et $\rho$) | **PASS** |
| **T3** — Tube de choc de Sod 3D (SSP-RK3 + Énergie totale) | Compressible (*Fluids* 2024 §4.1 Éq. 14) | $|\Delta M|/M_0 = \mathbf{0{,}00\times 10^0}$, $|\Delta E|/E_0 = \mathbf{2{,}76\times 10^{-15}}$, $p^* = 0{,}307$ (ex. $0{,}303$), $u^* = 0{,}958$ | $|\Delta M|/M_0 = \mathbf{0{,}00\times 10^0}$, $|\Delta E|/E_0 = \mathbf{1{,}97\times 10^{-16}}$, $p^* = 0{,}307$, $u^* = 0{,}958$ | **PASS** |

### 3.2 Cas de Régression End-to-End Release (`R15` & `R16`, `np=4` + Parité `np=1`)

- **`R15` (`G3_ELOUAFA_INCOMP_BT_PCD`)** : Cavité 3D `MONOLITHIC + GMRES + AB2 + BT_PCD_GMG` (BGS 4-GMG) — `u_min = -0.15163`, parité MPI `np=1` vs `np=4` exacte à **`0.00e+00`**, $\max|\nabla\cdot\mathbf{u}| = 1{,}91\times 10^{-8}$ en `1,22 s`.
- **`R16` (`G3_ELOUAFA_COMP_SOD_3D`)** : Tube de Sod 3D `MONOLITHIC + BiCGSTAB + BT_SBP_GMG + SSP-RK3 + Énergie totale` — plateau $p^* = 0{,}3069$ (exact $0{,}3031$, **1,2 %**), $u^* = 0{,}9585$ (exact $0{,}9274$, **3,3 %**), conservation masse $|\Delta M|/M_0 = \mathbf{0{,}00\times 10^0}$, parité MPI `np=1` vs `np=4` à **`7.77e-16`** en `0,53 s`.

---

## 4. Décomposition Tensorielle (Vincent *et al.*, *JCP* 2014) & Conformité AAL / 3AL (Vincent *et al.*, *C&F* 2004)

### 4.1 Décomposition Optionnelle du Tenseur Visqueux en 4 Viscosités (`VISCOUS_TENSORIAL`, défaut = `VISCOUS_NEWTONIAN`)
Conformément à **Caltagirone & Vincent (2001)** et **Vincent *et al.*** (*J. Comput. Phys.* **256**, 2014, §2.3.1 & §2.3.3, Éq. 5–7 & Éq. 22) :
$$\sigma_{ij} = \bigl(-p + \lambda_v\,\nabla\cdot\mathbf{u}\bigr)\delta_{ij} + \kappa_v\,\Lambda_{ij} + \zeta_v\,\Theta_{ij} - \eta_v\,\Gamma_{ij}$$
- **Option par défaut** : `physics.viscous_model = "NEWTONIAN"` (chemin rapide inchangé, zéro allocation supplémentaire).
- **Option tensorielle** : `physics.viscous_model = "TENSORIAL"` alloue `lambda_v, kappa_v` aux centres de cellules et `zeta_xy/xz/yz, eta_xy/xz/yz` sur les **3 grilles duales d'arêtes** via $C_\mu = \frac{1}{4}\sum_{N=1}^4 C_N$ (Éq. 22), avec les **4 lois visqueuses numériques** (`NVL1` discontinue, `NVL2` arithmétique, `NVL3` harmonique [défaut], `NVL4` mixte Benkenida-Magnaudet).
- **Cohérence complète** : opérateur *matrix-free* (`ns_apply_system_matrix_3d`), parois Dirichlet tangentielles (`ns_assemble_rhs_3d`), 3 GMG vitesse (`ns_assemble_precond_blocks_3d`), et blocs croisés BGS (`apply_Fvw/Fuw/Fuv_3d`).

### 4.2 Audit et Corrections de Conformité AAL (*C&F* 2004) & 3AL (*JCP* 2014)
1. **Activation automatique** : `solver.type = "AAL"` ou `"CAAL"` active désormais automatiquement `adaptative_al = true` (y compris en API Fortran directe).
2. **Suppression du plancher `max(cfg%r_al, r_val)`** : le plancher constant `r_al = 500` écrasait la phase légère (air) en reproduisant le défaut SAL d'Éq. (11) de Vincent *et al.* (2004). Désormais $r_{\text{heavy}}/r_{\text{light}} = \mathbf{1000{,}0}$ sur contraste $1000:1$.
3. **Équation (14) complète (`aal_mode = "PHYSICAL"`)** : intègre les **6 échelles physiques** (inertie $\rho L_0^2/t_0$, convection $\rho u_0 L_0$, gravité $\rho L_0^2\|\mathbf{g}\|/u_0$, pression $|\nabla p|L_0^2/u_0$ ou $p_0 L_0/u_0$, viscosité $\mu_{\text{eff}}$ / tensorielle, tension superficielle $\sigma/u_0$ sur la bande d'interface) + Darcy-Brinkman $\mu_{\text{eff}}L_0^2/K_{\text{perm}}$.
4. **Variante algébrique `3AL` (`aal_mode = "ALGEBRAIC"`, *JCP* 2014 Éq. 10)** : $r_i = K\max_j|A_{ij}|/(\Delta V/h_{\min}^2)$ scannant les coefficients locaux sans paramètre d'échelle *a priori*.
5. **Étape 3 optionnelle (`solver.aal_projection_corrector = true`)** : projection correctrice post-Uzawa (*C&F* 2004 §2.2) portant $\max|\nabla\cdot\mathbf{u}|$ à $\sim 10^{-14}$.

### 4.3 Résultats Vérifiés (`test_tensorial_aal_3d` `np=1, 8` & `R17`–`R18`)
- **T1 (Équivalence exacte `TENSORIAL` vs `NEWTONIAN`)** : $\max|\Delta \mathbf{u}| = \mathbf{2{,}22\times 10^{-16}}$, $\max|\Delta p| = \mathbf{2{,}22\times 10^{-16}}$ (1 ULP).
- **T2 / `R17` (SVP `NVL3`, sphère solide $\mu_s/\mu_f = 1000$ en Couette 3D)** : $D_{\text{sol}}/D_{\text{flu}} = \mathbf{0{,}0097}$ ($<1\%$), rotation rigide libre $\omega_z = \mathbf{-0{,}339}$, parité MPI **`3.00e-12`**, $\max|\nabla\cdot\mathbf{u}| = 2{,}82\times 10^{-9}$.
- **T3 / `R18` (AAL physique & 3AL algébrique + projection correctrice + tenseur)** : $r_{\text{heavy}}/r_{\text{light}} = \mathbf{1000{,}0}$ (physique et 3AL), sensibilité capillaire $r_{\text{if}}: 6{,}27\times 10^4 \to 1{,}20\times 10^6$, erreur $L_2$ Poiseuille **`8.01e-03`** (0,80 %), $\max|\nabla\cdot\mathbf{u}| = \mathbf{4{,}45\times 10^{-14}}$, parité MPI **`0.00e+00`**.
