#!/usr/bin/env python3
"""Catalogue des cas de régression end-to-end COVOF-3D (Fortran 2018 / MPI-3).

Chaque cas définit :
- id          : identifiant court (R01, R02, ...)
- week        : semaine de la feuille de route (1..4)
- group       : famille thématique (G1..G4)
- quick       : inclus dans le profil --quick
- title       : intitulé lisible pour le rapport Markdown
- np          : nombre de processus MPI par défaut (4 sur Apple M1 / cluster)
- parity_np1  : si True, exécute aussi à np=1 et vérifie la parité MPI exacte
- timeout_s   : délai maximal d'exécution
- config      : dictionnaire JSON complet lu par bin/covof3d_fortran
- check       : nom du validateur dans run_regression.py
- params      : paramètres de référence analytiques / seuils
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List

REPO_ROOT = Path(__file__).resolve().parents[2]


def _base_bc_noslip() -> Dict[str, Any]:
    return {
        "left":   {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "right":  {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "top":    {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "back":   {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "front":  {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
    }


def build_regression_cases() -> List[Dict[str, Any]]:
    cases: List[Dict[str, Any]] = []

    # -------------------------------------------------------------------------
    # R01 : Poiseuille plan 3D (MONOLITHIC + BiCGSTAB + BT_SBP_GMG + GEAR)
    # -------------------------------------------------------------------------
    bc_pois_plan = _base_bc_noslip()
    bc_pois_plan["left"]  = {"type": "PERIODIC"}
    bc_pois_plan["right"] = {"type": "PERIODIC"}
    bc_pois_plan["back"]  = {"type": "PERIODIC"}
    bc_pois_plan["front"] = {"type": "PERIODIC"}

    cases.append({
        "id": "R01",
        "week": 1,
        "group": "G1_NS_MONO",
        "quick": True,
        "title": "Poiseuille plan 3D (MONOLITHIC + BiCGSTAB + BT-GMG + GEAR)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 90,
        "check": "poiseuille_planar",
        "params": {
            "gx": 0.8,
            "mu": 0.1,
            "ly": 1.0,
            "max_rel_l2": 1.0e-2,
            "max_div": 1.0e-6,
        },
        "config": {
            "case_name": "R01_poiseuille_planar_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 16, "ny": 16, "nz": 8, "lx": 1.0, "ly": 1.0, "lz": 0.5},
            "physics": {
                "enable_convection": False,
                "gx": 0.8, "gy": 0.0, "gz": 0.0,
                "fluid1": {"rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE"},
            },
            "time": {"dt": 0.5, "t_final": 15.0, "adaptive_dt": False, "time_scheme": "GEAR"},
            "boundary_conditions": bc_pois_plan,
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-9,
                "max_iter": 200,
                "steady_state_tol": 1.0e-8,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 1000, "log_interval": 10, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # R02 : Poiseuille conduit carré 3D (STANDARD_PROJECTION + BiCGSTAB2 + GMG)
    # -------------------------------------------------------------------------
    bc_duct = _base_bc_noslip()
    bc_duct["left"]  = {"type": "PERIODIC"}
    bc_duct["right"] = {"type": "PERIODIC"}

    cases.append({
        "id": "R02",
        "week": 1,
        "group": "G1_NS_PROJ",
        "quick": True,
        "title": "Poiseuille conduit carre 3D (STD_PROJ + BiCGSTAB2 + GMG + EULER)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 90,
        "check": "poiseuille_duct",
        "params": {
            "gx": 1.0,
            "mu": 0.1,
            "ly": 1.0,
            "lz": 1.0,
            "max_rel_l2": 1.5e-2,
            "max_div": 1.0e-7,
        },
        "config": {
            "case_name": "R02_poiseuille_duct_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 8, "ny": 16, "nz": 16, "lx": 0.5, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_convection": False,
                "gx": 1.0, "gy": 0.0, "gz": 0.0,
                "fluid1": {"rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE"},
            },
            "time": {"dt": 0.5, "t_final": 15.0, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_duct,
            "solver": {
                "type": "STANDARD_PROJECTION",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-9,
                "max_iter": 200,
                "steady_state_tol": 1.0e-8,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 1000, "log_interval": 10, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # R03 : Cavité entraînée 3D Re=100 + Parité stricte MPI np=1 vs np=4
    # -------------------------------------------------------------------------
    bc_ldc = _base_bc_noslip()
    bc_ldc["top"] = {"type": "DIRICHLET", "u": 1.0, "v": 0.0, "w": 0.0}

    cases.append({
        "id": "R03",
        "week": 1,
        "group": "G1_NS_MPI_PARITY",
        "quick": True,
        "title": "Cavite 3D Re=100 (MONOLITHIC + GMRES + BT-GMG) & Parite MPI np=1/4",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "cavity_3d",
        "params": {
            "umin_range": [-0.26, -0.14],
            "max_div": 5.0e-5,
            "parity_tol": 1.0e-8,
        },
        "config": {
            "case_name": "R03_cavity_3d_re100",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 20, "ny": 20, "nz": 20, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_convection": True,
                "convective_scheme": "UPWIND",
                "fluid1": {"rho": 1.0, "mu": 0.01, "eos": "INCOMPRESSIBLE"},
            },
            "time": {"dt": 0.1, "t_final": 1.5, "adaptive_dt": False, "time_scheme": "GEAR"},
            "boundary_conditions": bc_ldc,
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "GMRES",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-8,
                "max_iter": 200,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 15, "log_interval": 5, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # R04 : Cavité thermique 3D Ra=1e4 (Boussinesq + Nusselt Tric et al. 2000)
    # -------------------------------------------------------------------------
    bc_th = _base_bc_noslip()
    bc_th["left"]   = {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0, "T_type": "DIRICHLET", "T": 0.5}
    bc_th["right"]  = {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0, "T_type": "DIRICHLET", "T": -0.5}
    bc_th["bottom"] = {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0, "T_type": "NEUMANN"}
    bc_th["top"]    = {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0, "T_type": "NEUMANN"}
    bc_th["back"]   = {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0, "T_type": "NEUMANN"}
    bc_th["front"]  = {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0, "T_type": "NEUMANN"}

    cases.append({
        "id": "R04",
        "week": 1,
        "group": "G1_THERMAL",
        "quick": False,
        "title": "Cavite thermique 3D Ra=1e4 Pr=0.71 (Boussinesq, Nu ref Tric00=2.054)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 120,
        "check": "thermal_cavity_3d",
        "params": {
            "nu_ref": 2.054,
            "nu_rel_tol": 0.12,
            "max_div": 5.0e-6,
        },
        "config": {
            "case_name": "R04_thermal_3d_ra1e4",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 20, "ny": 20, "nz": 20, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_convection": True,
                "convective_scheme": "UPWIND",
                "enable_energy": True,
                "Ra": 1.0e4,
                "Pr": 0.71,
                "T_ref": 0.0,
                "beta": 1.0,
                "Cp": 1.0,
                "k_thermal": 1.0,
                "gx": 0.0, "gy": -7100.0, "gz": 0.0,
                "fluid1": {"rho": 1.0, "mu": 0.71, "eos": "INCOMPRESSIBLE"},
            },
            "time": {"dt": 0.02, "t_final": 0.60, "adaptive_dt": False, "time_scheme": "GEAR"},
            "boundary_conditions": bc_th,
            "solver": {
                "type": "STANDARD_PROJECTION",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-8,
                "max_iter": 250,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 30, "log_interval": 10, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # R05 : Sphère immergée Darcy-Brinkman 3D Re=20 (K=1e-6, MONO + BT-GMG)
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R05",
        "week": 1,
        "group": "G1_BRINKMAN",
        "quick": False,
        "title": "Sphere Darcy-Brinkman 3D Re=20 (OBS_SPHERE K=1e-6, MONO+BT-GMG)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 120,
        "check": "brinkman_sphere_3d",
        "params": {
            "max_solid_speed": 1.0e-3,
            "max_div": 5.0e-5,
            "min_solid_cells": 30,
            "min_interior_cells": 5,
        },
        "config": {
            "case_name": "R05_brinkman_sphere_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 32, "ny": 16, "nz": 16, "lx": 4.0, "ly": 2.0, "lz": 2.0},
            "physics": {
                "enable_convection": True,
                "convective_scheme": "UPWIND",
                "fluid1": {"rho": 1.0, "mu": 0.02, "eos": "INCOMPRESSIBLE"},
            },
            "time": {"dt": 0.1, "t_final": 1.5, "adaptive_dt": False, "time_scheme": "GEAR"},
            "boundary_conditions": {
                "left":   {"type": "DIRICHLET", "u": 1.0, "v": 0.0, "w": 0.0},
                "right":  {"type": "NEUMANN"},
                "bottom": {"type": "FREE_SLIP"},
                "top":    {"type": "FREE_SLIP"},
                "back":   {"type": "FREE_SLIP"},
                "front":  {"type": "FREE_SLIP"},
            },
            "obstacles": [
                {
                    "type": "SPHERE",
                    "xc": 1.2, "yc": 1.0, "zc": 1.0,
                    "radius": 0.35,
                    "permeability": 1.0e-6,
                }
            ],
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-8,
                "max_iter": 300,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 15, "log_interval": 5, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # R06 : Couverture couplages alternatifs (AL + RB_SSOR + CENTERED)
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R06",
        "week": 1,
        "group": "G1_SOLVERS_ALT",
        "quick": False,
        "title": "Couplage Lagrangien Augmente (AL + BiCGSTAB2 + RB_SSOR + CENTERED)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 120,
        "check": "cavity_3d",
        "params": {
            "umin_range": [-0.24, -0.08],
            "max_div": 5.0e-4,
        },
        "config": {
            "case_name": "R06_al_rbssor_centered_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 12, "ny": 12, "nz": 12, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_convection": True,
                "convective_scheme": "CENTERED",
                "fluid1": {"rho": 1.0, "mu": 0.02, "eos": "INCOMPRESSIBLE"},
            },
            "time": {"dt": 0.05, "t_final": 0.50, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_ldc,
            "solver": {
                "type": "AUGMENTED_LAGRANGIAN",
                "linear_solver": "BICGSTAB2",
                "precond_type": "RB_SSOR",
                "use_precond": True,
                "r_al": 20.0,
                "uzawa_iter": 4,
                "uzawa_tol": 1.0e-5,
                "tol": 1.0e-7,
                "max_iter": 300,
            },
            "output": {"vtk_interval": 10, "log_interval": 5, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 2 — R07 : Vortex cisaillé 3D de LeVeque (PLIC + Weymouth-Yue 3D)
    #                   + Parité MPI stricte np=1 vs np=4
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R07",
        "week": 2,
        "group": "G2_VOF_PLIC_WY",
        "quick": True,
        "title": "Vortex 3D LeVeque (VOF PLIC + Weymouth-Yue 3D) & Parite MPI np=1/4",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "leveque_vortex_3d",
        "params": {
            "max_rel_dv": 1.0e-12,
            "max_rel_l1": 0.15,
            "parity_tol": 1.0e-12,
        },
        "config": {
            "case_name": "R07_vof3d_leveque_wy",
            "mode": "VORTEX_ADVECTION",
            "mesh": {"nx": 24, "ny": 24, "nz": 24, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_two_phase": True,
                "fluid1": {"rho": 1.0, "mu": 1.0e-3, "eos": "INCOMPRESSIBLE"},
                "fluid2": {"rho": 1.0, "mu": 1.0e-3, "eos": "INCOMPRESSIBLE"},
            },
            "vof": {
                "reconstruction_method": "PLIC",
                "advection_method": "WEYMOUTH_YUE",
            },
            "initial_condition": {
                "type": "LEVEQUE_VORTEX",
                "xc": 0.35, "yc": 0.35, "zc": 0.35, "r0": 0.15,
            },
            "time": {"dt": 0.015, "t_final": 1.20, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": _base_bc_noslip(),
            "output": {"vtk_interval": 80, "log_interval": 20, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 2 — R08 : Équilibre statique de Laplace 3D (Goutte CSF + HF 3D)
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R08",
        "week": 2,
        "group": "G2_VOF_CSF_LAPLACE",
        "quick": False,
        "title": "Equilibre de Laplace 3D (Goutte R=0.25, CSF+HF 3D, MONO+BT-GMG)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 120,
        "check": "laplace_droplet_3d",
        "params": {
            "xc": 0.5, "yc": 0.5, "zc": 0.5,
            "r_in": 0.14, "r_out": 0.38,
            "dp_exact": 8.0,
            "max_dp_rel_err": 0.05,
            "max_u_parasitic": 0.05,
            "max_div": 1.0e-6,
        },
        "config": {
            "case_name": "R08_laplace_droplet_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 24, "ny": 24, "nz": 24, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_two_phase": True,
                "enable_surface_tension": True,
                "enable_convection": False,
                "enable_diffusion_smoothing": True,
                "diffusion_smoothing_steps": 2,
                "sigma": 1.0,
                "fluid1": {"rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE"},
                "fluid2": {"rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE"},
            },
            "vof": {
                "reconstruction_method": "PLIC",
                "advection_method": "WEYMOUTH_YUE",
            },
            "initial_condition": {
                "type": "DROPLET",
                "xc": 0.5, "yc": 0.5, "zc": 0.5, "r0": 0.25,
            },
            "time": {"dt": 0.002, "t_final": 0.010, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": _base_bc_noslip(),
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-9,
                "max_iter": 200,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 5, "log_interval": 5, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 2 J3-J4 — R09 : Laplace 3D avec Marqueurs CVI 3D + Courbure 6x6
    #                         + Export VTK PolyData + Parité MPI np=1 vs np=4
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R09",
        "week": 2,
        "group": "G2_MARKERS_CVI",
        "quick": True,
        "title": "Laplace 3D Marqueurs CVI + Courbure 6x6 + VTK PolyData & Parite MPI",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "laplace_markers_cvi_3d",
        "params": {
            "xc": 0.5, "yc": 0.5, "zc": 0.5,
            "r_in": 0.14, "r_out": 0.38,
            "dp_exact": 8.0,
            "max_dp_rel_err": 0.025,
            "max_u_parasitic": 1.0e-3,
            "max_div": 1.0e-6,
            "min_markers": 2000,
            "parity_tol": 1.0e-8,
        },
        "config": {
            "case_name": "R09_laplace_markers_cvi_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 24, "ny": 24, "nz": 24, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_two_phase": True,
                "enable_surface_tension": True,
                "enable_convection": False,
                "sigma": 1.0,
                "fluid1": {"rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE"},
                "fluid2": {"rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE"},
            },
            "vof": {
                "reconstruction_method": "PLIC",
                "advection_method": "WEYMOUTH_YUE",
                "use_markers": True,
                "markers_per_cell": 6,
                "marker_advection_scheme": "CVI_RK2",
                "marker_curvature": True,
                "write_markers_vtk": True,
            },
            "initial_condition": {
                "type": "DROPLET",
                "xc": 0.5, "yc": 0.5, "zc": 0.5, "r0": 0.25,
            },
            "time": {"dt": 0.002, "t_final": 0.010, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": _base_bc_noslip(),
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-9,
                "max_iter": 200,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 5, "log_interval": 5, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 2 J3-J4 — R10 : Rupture de barrage 3D (Dam-Break, eau/air 833:1)
    #                         Weymouth-Yue + sVOF Helmholtz + Marqueurs CVI 3D
    # -------------------------------------------------------------------------
    bc_dam = {
        "left":   {"type": "FREE_SLIP"}, "right": {"type": "FREE_SLIP"},
        "bottom": {"type": "FREE_SLIP"}, "top":   {"type": "FREE_SLIP"},
        "back":   {"type": "FREE_SLIP"}, "front": {"type": "FREE_SLIP"},
    }
    cases.append({
        "id": "R10",
        "week": 2,
        "group": "G2_DAM_BREAK_3D",
        "quick": False,
        "title": "Rupture de barrage 3D (eau/air 833:1, WY+sVOF+CVI, MONO+BT-GMG)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 120,
        "check": "dam_break_3d",
        "params": {
            "vol_exact": 0.375 * 0.5 * 0.5,
            "max_rel_dv": 1.0e-4,
            "max_div": 5.0e-5,
            "min_ke": 1.0e-2,
        },
        "config": {
            "case_name": "R10_dam_break_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 24, "ny": 16, "nz": 12, "lx": 1.0, "ly": 0.8, "lz": 0.5},
            "physics": {
                "enable_two_phase": True,
                "enable_surface_tension": False,
                "enable_convection": True,
                "convective_scheme": "UPWIND",
                "enable_svof_smoothing": True,
                "svof_filter_width": 0.5,
                "gx": 0.0, "gy": -9.81, "gz": 0.0,
                "fluid1": {"rho": 1000.0, "mu": 1.0e-2, "eos": "INCOMPRESSIBLE"},
                "fluid2": {"rho": 1.2,    "mu": 1.8e-4, "eos": "INCOMPRESSIBLE"},
            },
            "vof": {
                "reconstruction_method": "PLIC",
                "advection_method": "WEYMOUTH_YUE",
                "use_markers": True,
                "markers_per_cell": 4,
                "marker_advection_scheme": "CVI_RK2",
                "marker_curvature": False,
                "write_markers_vtk": True,
            },
            "initial_condition": {
                "type": "DAM_BREAK",
                "box_x0": 0.0, "box_x1": 0.375,
                "box_y0": 0.0, "box_y1": 0.5,
                "box_z0": 0.0, "box_z1": 0.5,
            },
            "time": {"dt": 0.005, "t_final": 0.075, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_dam,
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-9,
                "max_iter": 300,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 15, "log_interval": 5, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 3 J1-J2 — R11 : Rotation rigide 3D d'un pic gaussien (VSM-CVI 3D)
    #                         Pe = 10^6 + Parité MPI np=1 vs np=4
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R11",
        "week": 3,
        "group": "G3_VSM_ROTATION_3D",
        "quick": True,
        "title": "Rotation 3D pic gaussien Pe=1e6 (VSM-CVI 3D) & Parite MPI np=1/4",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "vsm_rotation_3d",
        "params": {
            "omega": 0.5 * 3.141592653589793,
            "xc": 0.5, "yc": 0.5, "zc": 0.5,
            "x0": 0.5, "y0": 0.72, "z0": 0.5,
            "r0": 0.10, "diff": 1.0e-6, "t_final": 1.0,
            "max_rel_l2": 0.06,
            "min_peak": 0.88,
            "max_rel_dm": 1.5e-2,
            "parity_tol": 2.0e-3,
        },
        "config": {
            "case_name": "R11_vsm_rotation_3d",
            "mode": "SCALAR_ROTATION_3D",
            "mesh": {"nx": 20, "ny": 20, "nz": 20, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "fluid1": {"rho": 1.0, "mu": 1.0e-3, "eos": "INCOMPRESSIBLE"},
            },
            "vsm": {
                "enabled": True,
                "ppdpc": 2,
                "advection_scheme": "CVI_RK2",
                "diffusion_time": "CRANK_NICOLSON",
                "reseeding_mode": "SUBOCTANT_2X2X2",
                "max_per_octant": 4,
            },
            "scalar_rotation": {
                "omega": 1.5707963267948966,
                "rot_center_x": 0.5, "rot_center_y": 0.5, "rot_center_z": 0.5,
                "peak_center_x": 0.5, "peak_center_y": 0.72, "peak_center_z": 0.5,
                "peak_radius": 0.10,
                "diffusivity": 1.0e-6,
                "scheme": "VSM_CVI",
            },
            "time": {"dt": 0.04, "t_final": 1.00, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": _base_bc_noslip(),
            "output": {"vtk_interval": 25, "log_interval": 10, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 3 J1-J2 — R12 : Sédiments 3D (Richardson-Zaki + Krone-Partheniades)
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R12",
        "week": 3,
        "group": "G3_SEDIMENT_ROUSE_3D",
        "quick": False,
        "title": "Sediments 3D (Chute Richardson-Zaki + Depot Krone-Partheniades)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 120,
        "check": "sediment_rouse_3d",
        "params": {
            "s0": 0.05,
            "s_max": 0.65,
            "min_strat_ratio": 1.25,
            "max_div": 1.0e-6,
        },
        "config": {
            "case_name": "R12_sediment_rouse_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 12, "ny": 24, "nz": 12, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_convection": False,
                "gx": 0.0, "gy": 0.0, "gz": 0.0,
                "fluid1": {"rho": 1000.0, "mu": 1.0e-3, "eos": "INCOMPRESSIBLE"},
            },
            "sediment": {
                "enabled": True,
                "scheme": "EULERIAN_UPWIND",
                "buoyancy_mode": "BOUSSINESQ",
                "settling_model": "RICHARDSON_ZAKI",
                "rho_s": 2650.0,
                "S_max": 0.65,
                "rz_exponent": 4.65,
                "w_s0": 0.08,
                "diffusivity": 0.02,
                "bed_flux_enabled": True,
                "tau_cd": -1.0,
                "M_e": 0.0,
                "phase_confined": False,
                "mask_obstacles": False,
                "ic_type": "UNIFORM",
                "ic_value": 0.05,
            },
            "time": {"dt": 0.025, "t_final": 0.50, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": _base_bc_noslip(),
            "solver": {
                "type": "STANDARD_PROJECTION",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-8,
                "max_iter": 200,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 20, "log_interval": 10, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 3 J3 — R13 : Turbulence LES 3D WALE sur Cavité 3D Re=400
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R13",
        "week": 3,
        "group": "G3_LES_WALE_3D",
        "quick": True,
        "title": "Turbulence LES 3D WALE sur cavite entrainee 3D Re=400 (STD_PROJ+GMG)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 120,
        "check": "les_wale_3d",
        "params": {
            "umin_range": [-0.35, -0.04],
            "min_max_mut": 1.0e-5,
            "max_div": 5.0e-5,
        },
        "config": {
            "case_name": "R13_les_wale_cavity_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 16, "ny": 16, "nz": 16, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_convection": True,
                "convective_scheme": "UPWIND",
                "fluid1": {"rho": 1.0, "mu": 2.5e-3, "eos": "INCOMPRESSIBLE"},
            },
            "turbulence": {
                "enabled": True,
                "model": "WALE",
                "C_w": 0.325,
                "Pr_t": 0.9,
                "Sc_t_phi": 0.7,
                "two_phase_water_only": False,
            },
            "time": {"dt": 0.05, "t_final": 1.00, "adaptive_dt": False, "time_scheme": "GEAR"},
            "boundary_conditions": bc_ldc,
            "solver": {
                "type": "STANDARD_PROJECTION",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-8,
                "max_iter": 250,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 20, "log_interval": 10, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 3 J4 — R14 : Biofilm Poreux Actif 3D (B0-B4 : Kozeny-Carman +
    #                      Monod + FCT 3D + Herschel-Bulkley + von Mises)
    # -------------------------------------------------------------------------
    bc_bio = {
        "left":   {"type": "PERIODIC"},
        "right":  {"type": "PERIODIC"},
        "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "top":    {"type": "DIRICHLET", "u": 0.5, "v": 0.0, "w": 0.0, "phi_type": "DIRICHLET", "phi": 1.0},
        "back":   {"type": "FREE_SLIP"},
        "front":  {"type": "FREE_SLIP"},
    }
    cases.append({
        "id": "R14",
        "week": 3,
        "group": "G3_BIOFILM_COUPLED_3D",
        "quick": False,
        "title": "Biofilm actif 3D B0-B4 (Kozeny-Carman + Monod + FCT + HB + von Mises)",
        "np": 4,
        "parity_np1": False,
        "timeout_s": 120,
        "check": "biofilm_coupled_3d",
        "params": {
            "layer_y": 0.30,
            "b_ceiling": 0.90,
            "max_bio_vel_ratio": 0.25,
            "max_phi_bio_ratio": 0.98,
            "max_div": 5.0e-5,
        },
        "config": {
            "case_name": "R14_biofilm_coupled_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 12, "ny": 20, "nz": 12, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_convection": True,
                "convective_scheme": "UPWIND",
                "fluid1": {"rho": 1000.0, "mu": 1.0e-2, "eos": "INCOMPRESSIBLE"},
            },
            "scalar_transport": {
                "enabled": True,
                "scheme": "EULERIAN_UPWIND",
                "diffusivity": 0.05,
                "phase_confined": False,
                "mask_obstacles": False,
                "ic_type": "UNIFORM",
                "ic_value": 1.0,
            },
            "biofilm": {
                "enabled": True,
                "perm_model": "KOZENY_CARMAN",
                "K0_bio": 1.0e-6,
                "rho_bio": 1040.0,
                "eps_min": 0.10,
                "ic_type": "LAYER",
                "ic_layer_thickness": 0.30,
                "ic_smooth_delta": 0.0,
                "ic_eps0": 0.60,
                "diffusivity_model": "MILLINGTON_QUIRK",
                "reaction_enabled": True,
                "growth_enabled": True,
                "kinetics_model": "MONOD",
                "mu_max": 0.25,
                "yield_Y": 0.50,
                "Ks": 0.10,
                "kd": 0.01,
                "time_accel": 1.0,
                "rheology_model": "HERSCHEL_BULKLEY",
                "eps_hb_K": 0.20,
                "eps_hb_n": 0.70,
                "eps_hb_tau_y": 0.05,
                "sigma_vm_crit": 0.50,
                "k_slough": 0.20,
            },
            "time": {"dt": 0.05, "t_final": 0.50, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_bio,
            "solver": {
                "type": "STANDARD_PROJECTION",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-8,
                "max_iter": 250,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 10, "log_interval": 5, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # EL OUAFA (2021, 2023) — R15 : Incompressible Monolithique + AB2 +
    #                         BT_PCD_GMG (Block Gauss-Seidel Fvw/Fuw/Fuv + 4 GMG)
    # -------------------------------------------------------------------------
    cases.append({
        "id": "R15",
        "week": 3,
        "group": "G3_ELOUAFA_INCOMP_BT_PCD",
        "quick": True,
        "title": "El Ouafa Incomp (MONOLITHIC + AB2 + BT_PCD_GMG + BGS 4-GMG) & Parite MPI",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "cavity_3d",
        "params": {
            "umin_range": [-0.25, -0.10],
            "max_div": 5.0e-6,
            "parity_tol": 1.0e-7,
        },
        "config": {
            "case_name": "R15_elouafa_incomp_bt_pcd_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 16, "ny": 16, "nz": 16, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_convection": True,
                "convective_scheme": "UPWIND",
                "convective_linearization": "ADAMS_BASHFORTH",
                "fluid1": {"rho": 1.0, "mu": 0.01, "eos": "INCOMPRESSIBLE"},
            },
            "time": {"dt": 0.05, "t_final": 1.00, "adaptive_dt": False, "time_scheme": "GEAR"},
            "boundary_conditions": bc_ldc,
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_PCD_GMG",
                "use_precond": True,
                "tol": 1.0e-8,
                "max_iter": 200,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 20, "log_interval": 10, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # EL OUAFA (2024) — R16 : Compressible All-Mach Monolithique (Tube à choc
    #                   de Sod 3D, SSP-RK3 + Énergie totale + Éq. 12a-b)
    # -------------------------------------------------------------------------
    bc_sod = {
        "left":   {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "right":  {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "bottom": {"type": "FREE_SLIP"}, "top":   {"type": "FREE_SLIP"},
        "back":   {"type": "FREE_SLIP"}, "front": {"type": "FREE_SLIP"},
    }
    cases.append({
        "id": "R16",
        "week": 3,
        "group": "G3_ELOUAFA_COMP_SOD_3D",
        "quick": True,
        "title": "El Ouafa Comp Fluids24 (Tube de Sod 3D, SSP-RK3 + Energie totale) & MPI",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "sod_shock_3d",
        "params": {
            "p_star_ref": 0.30313,
            "u_star_ref": 0.92745,
            "max_rel_err": 0.15,
            "max_rel_dm": 1.0e-11,
            "parity_tol": 1.0e-8,
        },
        "config": {
            "case_name": "R16_elouafa_comp_sod_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 64, "ny": 4, "nz": 4, "lx": 1.0, "ly": 0.08, "lz": 0.08},
            "physics": {
                "compressible": True,
                "enable_ssp_rk3_momentum": True,
                "enable_energy": True,
                "enable_convection": True,
                "fluid1": {"rho": 1.0, "mu": 0.0, "eos": "IDEAL_GAS", "gamma": 1.4, "r_gas": 1.0, "cv": 2.5},
            },
            "initial_condition": {"type": "SOD_SHOCK"},
            "time": {"dt": 0.002, "t_final": 0.10, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_sod,
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-9,
                "max_iter": 200,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 50, "log_interval": 25, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # VINCENT JCP (2014) — R17 : Décomposition tensorielle 4-viscosités (SVP,
    #                            NVL3) sur sphère rigide en cisaillement Couette
    # -------------------------------------------------------------------------
    bc_couette = {
        "left":   {"type": "PERIODIC"}, "right": {"type": "PERIODIC"},
        "bottom": {"type": "DIRICHLET", "u": -0.5, "v": 0.0, "w": 0.0},
        "top":    {"type": "DIRICHLET", "u":  0.5, "v": 0.0, "w": 0.0},
        "back":   {"type": "FREE_SLIP"}, "front": {"type": "FREE_SLIP"},
    }
    cases.append({
        "id": "R17",
        "week": 3,
        "group": "G3_VINCENT_TENSORIAL_SVP",
        "quick": True,
        "title": "Vincent JCP14 Tenseur 4-visc SVP (NVL3, rotation rigide sphere) & MPI",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "tensorial_rigid_sphere",
        "params": {
            "max_d_ratio": 0.05,
            "omega_range": [-0.75, -0.25],
            "max_div": 5.0e-5,
            "parity_tol": 1.0e-7,
        },
        "config": {
            "case_name": "R17_vincent_tensorial_svp_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 16, "ny": 16, "nz": 16, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "enable_two_phase": True,
                "enable_convection": False,
                "viscous_model": "TENSORIAL",
                "tensorial_nvl": "NVL3",
                "kappa_ratio": 2.0, "zeta_ratio": 2.0, "eta_ratio": 1.0,
                "fluid1": {"rho": 1.0, "mu": 1000.0, "eos": "INCOMPRESSIBLE"},
                "fluid2": {"rho": 1.0, "mu": 1.0, "eos": "INCOMPRESSIBLE"},
            },
            "initial_condition": {"type": "DROPLET", "xc": 0.5, "yc": 0.5, "zc": 0.5, "r0": 0.22},
            "time": {"dt": 1.0, "t_final": 4.0, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_couette,
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-9,
                "max_iter": 300,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 4, "log_interval": 2, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # VINCENT C&F (2004) / JCP (2014) — R18 : AAL / 3AL + Projection correctrice
    #                                         + Décomposition tensorielle (Poiseuille)
    # -------------------------------------------------------------------------
    bc_pois_aal = {
        "left":   {"type": "PERIODIC"}, "right": {"type": "PERIODIC"},
        "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "top":    {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "back":   {"type": "FREE_SLIP"}, "front": {"type": "FREE_SLIP"},
    }
    cases.append({
        "id": "R18",
        "week": 3,
        "group": "G3_VINCENT_AAL_3AL_3D",
        "quick": True,
        "title": "Vincent C&F04/JCP14 3AL + Proj correctrice + Tenseur (Poiseuille) & MPI",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "poiseuille_plane",
        "params": {
            "gx": 0.8,
            "mu": 0.1,
            "ly": 1.0,
            "max_rel_l2": 0.03,
            "max_div": 1.0e-11,
            "parity_tol": 1.0e-8,
        },
        "config": {
            "case_name": "R18_vincent_aal_3al_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 12, "ny": 16, "nz": 8, "lx": 1.0, "ly": 1.0, "lz": 0.5},
            "physics": {
                "enable_convection": False,
                "viscous_model": "TENSORIAL",
                "gx": 0.8, "gy": 0.0, "gz": 0.0,
                "fluid1": {"rho": 1.0, "mu": 0.1, "eos": "INCOMPRESSIBLE"},
            },
            "time": {"dt": 0.5, "t_final": 8.0, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_pois_aal,
            "solver": {
                "type": "AAL",
                "aal_mode": "ALGEBRAIC",
                "aal_projection_corrector": True,
                "k_aal": 50.0,
                "uzawa_iter": 3,
                "linear_solver": "BICGSTAB2",
                "precond_type": "RB_SSOR",
                "use_precond": True,
                "tol": 1.0e-9,
                "max_iter": 300,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 16, "log_interval": 8, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 4 — R19 : Onde acoustique sphérique 3D (Compressible All-Mach)
    # -------------------------------------------------------------------------
    bc_ac = {
        "left":   {"type": "FREE_SLIP"}, "right": {"type": "FREE_SLIP"},
        "bottom": {"type": "FREE_SLIP"}, "top":   {"type": "FREE_SLIP"},
        "back":   {"type": "FREE_SLIP"}, "front": {"type": "FREE_SLIP"},
    }
    cases.append({
        "id": "R19",
        "week": 4,
        "group": "G4_COMP_ACOUSTIC_3D",
        "quick": True,
        "title": "Onde acoustique spherique 3D (All-Mach SSP-RK3 + Energie) & Parite MPI",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "acoustic_pulse_3d",
        "params": {
            "p0": 1.0e5,
            "dp0": 200.0,
            "max_rel_dm": 1.0e-9,
            "max_asym": 1.0e-5,
            "parity_tol": 1.0e-6,
        },
        "config": {
            "case_name": "R19_acoustic_pulse_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 16, "ny": 16, "nz": 16, "lx": 1.0, "ly": 1.0, "lz": 1.0},
            "physics": {
                "compressible": True,
                "enable_ssp_rk3_momentum": True,
                "enable_energy": True,
                "enable_convection": True,
                "T_ref": 300.0,
                "Cp": 1004.675,
                "k_thermal": 0.026,
                "fluid1": {
                    "rho": 1.16, "mu": 1.8e-5, "eos": "IDEAL_GAS",
                    "gamma": 1.4, "r_gas": 287.05, "cv": 717.625,
                },
            },
            "initial_condition": {
                "type": "ACOUSTIC_PULSE",
                "p_init": 1.0e5, "pert_amp": 200.0,
                "xc": 0.5, "yc": 0.5, "zc": 0.5, "r0": 0.10,
            },
            "time": {"dt": 5.0e-5, "t_final": 5.0e-4, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_ac,
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-10,
                "max_iter": 200,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 10, "log_interval": 5, "write_csv_history": True},
        },
    })

    # -------------------------------------------------------------------------
    # SEMAINE 4 — R20 : Cas industriel multiphysique complet 3D (VOF PLIC/WY +
    #                   Brinkman SINUS_3D + LES WALE + Biofilm + VSM + Sediments)
    # -------------------------------------------------------------------------
    bc_multi = {
        "left":   {"type": "PERIODIC"},
        "right":  {"type": "PERIODIC"},
        "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "w": 0.0},
        "top":    {"type": "DIRICHLET", "u": 0.5, "v": 0.0, "w": 0.0, "phi_type": "DIRICHLET", "phi": 1.0},
        "back":   {"type": "FREE_SLIP"},
        "front":  {"type": "FREE_SLIP"},
    }
    cases.append({
        "id": "R20",
        "week": 4,
        "group": "G4_MULTIPHYSICS_COUPLED_3D",
        "quick": False,
        "title": "Multiphysique 3D complete (VOF+Brinkman+LES WALE+Biofilm+VSM+Sediments)",
        "np": 4,
        "parity_np1": True,
        "timeout_s": 120,
        "check": "multiphysics_3d",
        "params": {
            "max_div": 5.0e-6,
            "parity_tol": 5.0e-3,
        },
        "config": {
            "case_name": "R20_multiphysics_coupled_3d",
            "mode": "NAVIER_STOKES",
            "mesh": {"nx": 12, "ny": 16, "nz": 8, "lx": 1.0, "ly": 1.0, "lz": 0.5},
            "physics": {
                "enable_two_phase": True,
                "enable_convection": True,
                "convective_scheme": "UPWIND",
                "gx": 4.0, "gy": -0.5, "gz": 0.0,
                "fluid1": {"rho": 1000.0, "mu": 1.0e-2, "eos": "INCOMPRESSIBLE"},
                "fluid2": {"rho": 1.2,    "mu": 1.8e-4, "eos": "INCOMPRESSIBLE"},
            },
            "vof": {"reconstruction_method": "PLIC", "advection_method": "WEYMOUTH_YUE"},
            "initial_condition": {
                "type": "DAM_BREAK",
                "box_x0": 0.0, "box_x1": 1.0,
                "box_y0": 0.0, "box_y1": 0.75,
                "box_z0": 0.0, "box_z1": 0.5,
            },
            "obstacles": [
                {"type": "SINUS_3D", "y0": 0.08, "amplitude": 0.03,
                 "wavelength_x": 0.5, "wavelength_z": 0.5, "permeability": 1.0e-6},
                {"type": "SPHERE", "xc": 0.5, "yc": 0.45, "zc": 0.25,
                 "radius": 0.12, "permeability": 1.0e-6},
            ],
            "turbulence": {
                "enabled": True, "model": "WALE", "C_w": 0.325,
                "two_phase_water_only": True,
            },
            "biofilm": {
                "enabled": True, "perm_model": "KOZENY_CARMAN",
                "K0_bio": 1.0e-5, "rho_bio": 1040.0, "eps_min": 0.15,
                "ic_type": "LAYER", "ic_layer_thickness": 0.22, "ic_eps0": 0.55,
                "diffusivity_model": "MILLINGTON_QUIRK",
                "reaction_enabled": True, "growth_enabled": True,
                "kinetics_model": "MONOD", "mu_max": 0.20, "yield_Y": 0.5, "Ks": 0.1, "kd": 0.01,
                "rheology_model": "HERSCHEL_BULKLEY",
                "eps_hb_K": 0.05, "eps_hb_n": 0.8, "eps_hb_tau_y": 0.02,
            },
            "scalar_transport": {
                "enabled": True, "scheme": "VSM_CVI", "diffusivity": 0.02,
                "phase_confined": True, "water_threshold": 0.5, "mask_obstacles": True,
                "ic_type": "UNIFORM", "ic_value": 1.0,
            },
            "sediment": {
                "enabled": True, "scheme": "EULERIAN_UPWIND",
                "buoyancy_mode": "BOUSSINESQ", "settling_model": "RICHARDSON_ZAKI",
                "rho_s": 2650.0, "S_max": 0.65, "w_s0": 0.05, "diffusivity": 0.02,
                "ic_value": 0.05, "bed_flux_enabled": True, "tau_cd": -1.0,
            },
            "time": {"dt": 0.02, "t_final": 0.12, "adaptive_dt": False, "time_scheme": "EULER"},
            "boundary_conditions": bc_multi,
            "solver": {
                "type": "MONOLITHIC",
                "linear_solver": "BICGSTAB2",
                "precond_type": "BT_SBP_GMG",
                "use_precond": True,
                "tol": 1.0e-10,
                "max_iter": 250,
                "multigrid": {"enabled": True, "max_levels": 5, "nu_pre": 2, "nu_post": 2, "coarse_sweeps": 16},
            },
            "output": {"vtk_interval": 6, "log_interval": 3, "write_csv_history": True},
        },
    })

    return cases
