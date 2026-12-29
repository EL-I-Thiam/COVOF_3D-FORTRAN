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

    return cases
