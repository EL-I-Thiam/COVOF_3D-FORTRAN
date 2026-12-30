#!/usr/bin/env python3
"""Exécuteur automatisé de la suite de régression COVOF-3D (Fortran 2018 / MPI-3).

Vérifie de bout en bout l'exécutable bin/covof3d_fortran sur tous les cas
JSON de regression_cases.py :
- Intégrité des exports binaires parallèles .pvtr/.vtr (access='stream')
- Vérifications analytiques & physiques (Poiseuille plan & conduit, Cavité 3D,
  Thermique Boussinesq Ra=1e4, Sphère Darcy-Brinkman, AL/RB-SSOR)
- Contrôle de parité stricte MPI (np=1 vs np=4)
- Comparaison automatique à baseline_metrics.json (détection de dérive)
- Génération de reports/regression_report.md et reports/regression_results.json
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import struct
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from regression_cases import REPO_ROOT, build_regression_cases

SUITE_DIR = Path(__file__).resolve().parent
CASES_DIR = SUITE_DIR / "cases"
OUTPUT_DIR = SUITE_DIR / "output"
REPORTS_DIR = SUITE_DIR / "reports"
BASELINE_PATH = SUITE_DIR / "baseline_metrics.json"
BINARY_PATH = REPO_ROOT / "bin" / "covof3d_fortran"


# ---------------------------------------------------------------------------
# Compilation optionnelle & lecture binaire .pvtr/.vtr / CSV
# ---------------------------------------------------------------------------

def rebuild_release() -> None:
    build_dir = REPO_ROOT / "build_reg"
    print(f"[BUILD] Compilation Release stricte dans {build_dir} ...", flush=True)
    subprocess.run(
        [
            "cmake", "-S", str(REPO_ROOT), "-B", str(build_dir),
            "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_Fortran_FLAGS=-Werror",
        ],
        check=True,
    )
    subprocess.run(["cmake", "--build", str(build_dir), "--target", "covof3d_fortran", "-j4"], check=True)


def run_ctest_gate() -> Tuple[bool, float, str]:
    build_dir = REPO_ROOT / "build"
    if not (build_dir / "CTestTestfile.cmake").exists():
        return False, 0.0, "Repertoire build/ absent (configurez d'abord CMake Debug)"
    t0 = time.perf_counter()
    proc = subprocess.run(
        ["ctest", "--test-dir", str(build_dir), "--output-on-failure"],
        capture_output=True,
        text=True,
    )
    dt = time.perf_counter() - t0
    ok = proc.returncode == 0
    summary = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else "no output"
    return ok, dt, summary


def parse_vtr_binary(vtr_path: Path) -> Tuple[Tuple[int, ...], Dict[str, List[Any]]]:
    raw = vtr_path.read_bytes()
    marker = b'<AppendedData encoding="raw">\n_'
    idx = raw.find(marker)
    if idx < 0:
        raise ValueError(f"Balise AppendedData raw introuvable dans {vtr_path}")
    xml_head = raw[:idx].decode("ascii") + "</VTKFile>"
    root = ET.fromstring(xml_head)
    appended = raw[idx + len(marker):]
    piece = root.find("RectilinearGrid/Piece")
    if piece is None:
        raise ValueError(f"Piece VTR manquante dans {vtr_path}")
    ext = tuple(int(v) for v in piece.attrib["Extent"].split())
    arrays: Dict[str, List[Any]] = {}
    for parent_tag in ("Coordinates", "CellData"):
        node = piece.find(parent_tag)
        if node is None:
            continue
        for da in node.findall("DataArray"):
            name = da.attrib["Name"]
            dtype = da.attrib["type"]
            offset = int(da.attrib["offset"])
            (nbytes,) = struct.unpack_from("<I", appended, offset)
            start = offset + 4
            if dtype == "Float64":
                vals = list(struct.unpack_from(f"<{nbytes // 8}d", appended, start))
            elif dtype == "Int32":
                vals = list(struct.unpack_from(f"<{nbytes // 4}i", appended, start))
            else:
                raise ValueError(f"Type VTK non gere: {dtype}")
            arrays[name] = vals
    return ext, arrays


def load_pvtr_file(pvtr_path: Path) -> Tuple[Tuple[int, int, int], Dict[str, Any]]:
    out_dir = pvtr_path.parent
    root = ET.parse(pvtr_path).getroot()
    pgrid = root.find("PRectilinearGrid")
    if pgrid is None:
        raise ValueError(f"PRectilinearGrid manquant dans {pvtr_path}")
    whole = tuple(int(v) for v in pgrid.attrib["WholeExtent"].split())
    nx_g, ny_g, nz_g = whole[1] - whole[0], whole[3] - whole[2], whole[5] - whole[4]

    n_tot = nx_g * ny_g * nz_g
    c_g = [0.0] * n_tot
    u_g = [0.0] * n_tot
    v_g = [0.0] * n_tot
    w_g = [0.0] * n_tot
    p_g = [0.0] * n_tot
    t_g = [0.0] * n_tot
    mask_g = [0] * n_tot
    opt_names = ("Density", "Scalar_Phi", "Scalar_S", "TurbulentViscosity", "Biofilm_B")
    opt_g: Dict[str, Optional[List[float]]] = {k: None for k in opt_names}
    dx = dy = dz = 0.0
    n_pieces = 0

    for piece in pgrid.findall("Piece"):
        n_pieces += 1
        src = out_dir / piece.attrib["Source"]
        ext, arr = parse_vtr_binary(src)
        xs, xe, ys, ye, zs, ze = ext
        nx, ny, nz = xe - xs, ye - ys, ze - zs
        if dx == 0.0 and len(arr["x_coords"]) > 1:
            dx = arr["x_coords"][1] - arr["x_coords"][0]
            dy = arr["y_coords"][1] - arr["y_coords"][0]
            dz = arr["z_coords"][1] - arr["z_coords"][0]
        c_arr = arr["PhaseIndicator"]
        vel = arr["Velocity"]
        pres = arr["Pressure"]
        temp = arr["Temperature"]
        smask = arr["SolidMask"]
        for opt_k in opt_names:
            if opt_k in arr and opt_g[opt_k] is None:
                opt_g[opt_k] = [0.0] * n_tot
        loc_idx = 0
        for k in range(nz):
            kg = zs + k
            for j in range(ny):
                jg = ys + j
                for i in range(nx):
                    ig = xs + i
                    g_idx = ig + nx_g * (jg + ny_g * kg)
                    c_g[g_idx] = c_arr[loc_idx]
                    u_g[g_idx] = vel[3 * loc_idx]
                    v_g[g_idx] = vel[3 * loc_idx + 1]
                    w_g[g_idx] = vel[3 * loc_idx + 2]
                    p_g[g_idx] = pres[loc_idx]
                    t_g[g_idx] = temp[loc_idx]
                    mask_g[g_idx] = smask[loc_idx]
                    for opt_k in opt_names:
                        if opt_k in arr and opt_g[opt_k] is not None:
                            opt_g[opt_k][g_idx] = arr[opt_k][loc_idx]
                    loc_idx += 1

    res_dict: Dict[str, Any] = {
        "pvtr": pvtr_path.name,
        "n_pieces": n_pieces,
        "dx": dx, "dy": dy, "dz": dz,
        "C": c_g, "u": u_g, "v": v_g, "w": w_g, "p": p_g, "T": t_g, "mask": mask_g,
    }
    for opt_k in opt_names:
        if opt_g[opt_k] is not None:
            res_dict[opt_k] = opt_g[opt_k]
    return (nx_g, ny_g, nz_g), res_dict


def load_latest_pvtr(out_dir: Path) -> Tuple[Tuple[int, int, int], Dict[str, Any]]:
    pvtrs = sorted(out_dir.glob("*.pvtr"))
    if not pvtrs:
        raise FileNotFoundError(f"Aucun fichier .pvtr trouve dans {out_dir}")
    return load_pvtr_file(pvtrs[-1])


def load_history_csv(out_dir: Path) -> List[Dict[str, float]]:
    csvs = sorted(out_dir.glob("*_history.csv"))
    if not csvs:
        raise FileNotFoundError(f"Aucun *_history.csv dans {out_dir}")
    rows: List[Dict[str, float]] = []
    with csvs[0].open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            rows.append({k: float(v) for k, v in row.items() if v is not None and v != ""})
    if not rows:
        raise ValueError(f"CSV vide : {csvs[0]}")
    return rows


# ---------------------------------------------------------------------------
# Exécution d'un cas
# ---------------------------------------------------------------------------

def run_one_execution(
    cfg: Dict[str, Any],
    case_id: str,
    tag: str,
    np_procs: int,
    timeout_s: int,
) -> Tuple[bool, float, Path, str]:
    if not BINARY_PATH.exists():
        raise FileNotFoundError(f"Binaire introuvable : {BINARY_PATH} (lancez avec --build)")

    CASES_DIR.mkdir(parents=True, exist_ok=True)
    out_dir = OUTPUT_DIR / f"{case_id}_{tag}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    run_cfg = json.loads(json.dumps(cfg))
    out_blk = run_cfg.setdefault("output", {})
    out_blk["directory"] = str(out_dir)
    out_blk["case_name"] = f"{case_id}_{tag}"
    # S'assurer qu'au moins un export VTK final est produit
    t_final = float(run_cfg["time"]["t_final"])
    dt = float(run_cfg["time"]["dt"])
    n_steps = max(1, int(round(t_final / dt)))
    if int(out_blk.get("vtk_interval", 0)) > n_steps:
        out_blk["vtk_interval"] = n_steps

    cfg_path = CASES_DIR / f"{case_id}_{tag}.json"
    cfg_path.write_text(json.dumps(run_cfg, indent=2), encoding="utf-8")

    cmd = ["mpirun", "--oversubscribe", "-np", str(np_procs), str(BINARY_PATH), str(cfg_path)]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s)
    except subprocess.TimeoutExpired:
        return False, time.perf_counter() - t0, out_dir, f"TIMEOUT ({timeout_s}s)"
    elapsed = time.perf_counter() - t0
    log = proc.stdout + ("\n" + proc.stderr if proc.stderr else "")
    (out_dir / "run.log").write_text(log, encoding="utf-8")
    return proc.returncode == 0, elapsed, out_dir, log


# ---------------------------------------------------------------------------
# Validateurs analytiques et physiques
# ---------------------------------------------------------------------------

def _idx(i: int, j: int, k: int, nx: int, ny: int) -> int:
    return i + nx * (j + ny * k)


def evaluate_case(case: Dict[str, Any], out_dir: Path, np_procs: int) -> Tuple[bool, Dict[str, float], List[str]]:
    check = case["check"]
    params = case["params"]
    reasons: List[str] = []
    rows = load_history_csv(out_dir)
    last = rows[-1]

    metrics: Dict[str, float] = {
        "steps": float(int(round(last["step"]))),
        "time": last["time"],
        "kinetic_energy": last["kinetic_energy"],
        "max_u": last["max_u"],
        "max_div": last["max_div"],
    }
    if "mean_nusselt" in last:
        metrics["mean_nusselt"] = last["mean_nusselt"]

    # Tous les champs doivent être finis
    for k, val in metrics.items():
        if not math.isfinite(val):
            reasons.append(f"Metrique non finie {k}={val}")

    # Vérifier le VTK binaire si présent
    pvtrs = sorted(out_dir.glob("*.pvtr"))
    field_data: Optional[Dict[str, Any]] = None
    dims: Optional[Tuple[int, int, int]] = None
    if pvtrs:
        dims, field_data = load_latest_pvtr(out_dir)
        if field_data["n_pieces"] != np_procs:
            reasons.append(f"PVTR pieces={field_data['n_pieces']} != np={np_procs}")

    if "max_div" in params and metrics["max_div"] > params["max_div"]:
        reasons.append(f"max_div={metrics['max_div']:.3e} > {params['max_div']:.3e}")

    if check == "poiseuille_planar":
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        gx, mu, ly = params["gx"], params["mu"], params["ly"]
        dy = field_data["dy"]
        err2 = 0.0
        ref2 = 0.0
        for k in range(nz):
            for j in range(ny):
                yc = (j + 0.5) * dy
                u_ex = (gx / (2.0 * mu)) * yc * (ly - yc)
                for i in range(nx):
                    u_num = field_data["u"][_idx(i, j, k, nx, ny)]
                    err2 += (u_num - u_ex) ** 2
                    ref2 += u_ex ** 2
        rel_l2 = math.sqrt(err2 / max(1.0e-30, ref2))
        metrics["rel_l2_u"] = rel_l2
        if rel_l2 > params["max_rel_l2"]:
            reasons.append(f"rel_l2_u={rel_l2:.4e} > {params['max_rel_l2']:.4e}")

    elif check == "poiseuille_duct":
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        gx, mu, ly, lz = params["gx"], params["mu"], params["ly"], params["lz"]
        dy, dz = field_data["dy"], field_data["dz"]
        err2 = 0.0
        ref2 = 0.0
        for k in range(nz):
            zc = (k + 0.5) * dz
            for j in range(ny):
                yc = (j + 0.5) * dy
                # Série de Fourier 3D exacte en conduit rectangulaire [0,ly] x [0,lz]
                s_val = 0.0
                for n_odd in range(1, 30, 2):
                    kn = n_odd * math.pi / ly
                    arg_num = kn * (zc - 0.5 * lz)
                    arg_den = 0.5 * kn * lz
                    if arg_den < 50.0:
                        ratio = math.cosh(arg_num) / math.cosh(arg_den)
                    else:
                        ratio = math.exp(abs(arg_num) - arg_den)
                    s_val += (1.0 / (n_odd ** 3)) * (1.0 - ratio) * math.sin(kn * yc)
                u_ex = (4.0 * gx * ly * ly / (mu * (math.pi ** 3))) * s_val
                for i in range(nx):
                    u_num = field_data["u"][_idx(i, j, k, nx, ny)]
                    err2 += (u_num - u_ex) ** 2
                    ref2 += u_ex ** 2
        rel_l2 = math.sqrt(err2 / max(1.0e-30, ref2))
        metrics["rel_l2_u"] = rel_l2
        if rel_l2 > params["max_rel_l2"]:
            reasons.append(f"rel_l2_u={rel_l2:.4e} > {params['max_rel_l2']:.4e}")

    elif check == "cavity_3d":
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        ic, kc = nx // 2, nz // 2
        u_min = min(field_data["u"][_idx(ic, j, kc, nx, ny)] for j in range(ny))
        metrics["u_min_centerline"] = u_min
        lo, hi = params["umin_range"]
        if not (lo <= u_min <= hi):
            reasons.append(f"u_min={u_min:.5f} hors [{lo}, {hi}]")

    elif check == "thermal_cavity_3d":
        nu_val = metrics.get("mean_nusselt", 0.0)
        nu_ref = params["nu_ref"]
        rel_err = abs(nu_val - nu_ref) / nu_ref
        metrics["nu_rel_err"] = rel_err
        if rel_err > params["nu_rel_tol"]:
            reasons.append(f"Nu={nu_val:.4f} (ecart {100.0*rel_err:.2f}% > {100.0*params['nu_rel_tol']:.1f}%)")

    elif check == "brinkman_sphere_3d":
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        mask = field_data["mask"]
        solid_cells = 0
        interior_cells = 0
        max_u_solid = 0.0
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    idx = _idx(i, j, k, nx, ny)
                    if mask[idx] != 0:
                        solid_cells += 1
                        # Cellule strictement intérieure : toutes les 6 faces MAC sont solides
                        if 0 < i < nx - 1 and 0 < j < ny - 1 and 0 < k < nz - 1:
                            is_int = (
                                mask[_idx(i - 1, j, k, nx, ny)] != 0
                                and mask[_idx(i + 1, j, k, nx, ny)] != 0
                                and mask[_idx(i, j - 1, k, nx, ny)] != 0
                                and mask[_idx(i, j + 1, k, nx, ny)] != 0
                                and mask[_idx(i, j, k - 1, nx, ny)] != 0
                                and mask[_idx(i, j, k + 1, nx, ny)] != 0
                            )
                            if is_int:
                                interior_cells += 1
                                spd = math.sqrt(
                                    field_data["u"][idx] ** 2
                                    + field_data["v"][idx] ** 2
                                    + field_data["w"][idx] ** 2
                                )
                                max_u_solid = max(max_u_solid, spd)
        metrics["solid_cells"] = float(solid_cells)
        metrics["interior_solid_cells"] = float(interior_cells)
        metrics["max_u_solid"] = max_u_solid
        if solid_cells < params["min_solid_cells"]:
            reasons.append(f"solid_cells={solid_cells} < {params['min_solid_cells']}")
        if interior_cells < params.get("min_interior_cells", 1):
            reasons.append(f"interior_solid_cells={interior_cells} < {params.get('min_interior_cells', 1)}")
        if max_u_solid > params["max_solid_speed"]:
            reasons.append(f"max_u_solid_interior={max_u_solid:.3e} > {params['max_solid_speed']:.3e}")

    elif check == "leveque_vortex_3d":
        pvtrs = sorted(out_dir.glob("*.pvtr"))
        if len(pvtrs) < 2:
            reasons.append(f"Attendu >= 2 fichiers .pvtr (t=0 et t=T), trouve {len(pvtrs)}")
        else:
            _, d0 = load_pvtr_file(pvtrs[0])
            _, d1 = load_pvtr_file(pvtrs[-1])
            c0 = d0["C"]
            c1 = d1["C"]
            v0 = sum(c0)
            v1 = sum(c1)
            rel_dv = abs(v1 - v0) / max(1.0e-30, v0)
            rel_l1 = sum(abs(a - b) for a, b in zip(c1, c0)) / max(1.0e-30, v0)
            c_min = min(c1)
            c_max = max(c1)
            metrics["rel_dv"] = rel_dv
            metrics["rel_l1_vof"] = rel_l1
            metrics["c_min"] = c_min
            metrics["c_max"] = c_max
            if rel_dv > params["max_rel_dv"]:
                reasons.append(f"rel_dv={rel_dv:.3e} > {params['max_rel_dv']:.3e}")
            if rel_l1 > params["max_rel_l1"]:
                reasons.append(f"rel_l1_vof={rel_l1:.4f} > {params['max_rel_l1']:.4f}")
            if c_min < -1.0e-14 or c_max > 1.0 + 1.0e-14:
                reasons.append(f"Bornitude violee: [{c_min:.3e}, {c_max:.3e}]")

    elif check in ("laplace_droplet_3d", "laplace_markers_cvi_3d"):
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        dx, dy, dz = field_data["dx"], field_data["dy"], field_data["dz"]
        xc0, yc0, zc0 = params["xc"], params["yc"], params["zc"]
        r_in, r_out = params["r_in"], params["r_out"]
        p_in_s = p_out_s = 0.0
        n_in = n_out = 0
        u_par = 0.0
        for k in range(nz):
            zc = (k + 0.5) * dz
            for j in range(ny):
                yc = (j + 0.5) * dy
                for i in range(nx):
                    xc = (i + 0.5) * dx
                    idx = _idx(i, j, k, nx, ny)
                    r = math.sqrt((xc - xc0) ** 2 + (yc - yc0) ** 2 + (zc - zc0) ** 2)
                    if r < r_in:
                        p_in_s += field_data["p"][idx]
                        n_in += 1
                    elif r > r_out:
                        p_out_s += field_data["p"][idx]
                        n_out += 1
                    spd = math.sqrt(
                        field_data["u"][idx] ** 2
                        + field_data["v"][idx] ** 2
                        + field_data["w"][idx] ** 2
                    )
                    u_par = max(u_par, spd)
        dp_num = (p_in_s / max(1, n_in)) - (p_out_s / max(1, n_out))
        dp_ex = params["dp_exact"]
        dp_rel_err = abs(dp_num - dp_ex) / dp_ex
        metrics["laplace_dp"] = dp_num
        metrics["laplace_rel_err"] = dp_rel_err
        metrics["u_parasitic"] = u_par
        if dp_rel_err > params["max_dp_rel_err"]:
            reasons.append(f"laplace_dp={dp_num:.4f} (ecart {100.0*dp_rel_err:.2f}% > {100.0*params['max_dp_rel_err']:.1f}%)")
        if u_par > params["max_u_parasitic"]:
            reasons.append(f"u_parasitic={u_par:.3e} > {params['max_u_parasitic']:.3e}")
        if check == "laplace_markers_cvi_3d":
            m_vtks = sorted(out_dir.glob("*_markers_*.vtk"))
            if not m_vtks:
                reasons.append("Aucun fichier VTK PolyData marqueurs trouve")
            else:
                txt = m_vtks[-1].read_text(encoding="utf-8")
                n_pts = 0
                for line in txt.splitlines():
                    if line.startswith("POINTS "):
                        n_pts = int(line.split()[1])
                        break
                metrics["n_markers"] = float(n_pts)
                if n_pts < params["min_markers"]:
                    reasons.append(f"n_markers={n_pts} < {params['min_markers']}")

    elif check == "dam_break_3d":
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        dvol = field_data["dx"] * field_data["dy"] * field_data["dz"]
        vol_liq = sum(field_data["C"]) * dvol
        rel_dv = abs(vol_liq - params["vol_exact"]) / params["vol_exact"]
        metrics["vol_liq"] = vol_liq
        metrics["rel_dv"] = rel_dv
        if rel_dv > params["max_rel_dv"]:
            reasons.append(f"rel_dv={rel_dv:.3e} > {params['max_rel_dv']:.3e}")
        if metrics["kinetic_energy"] < params["min_ke"]:
            reasons.append(f"kinetic_energy={metrics['kinetic_energy']:.3e} < {params['min_ke']:.3e}")
        m_vtks = sorted(out_dir.glob("*_markers_*.vtk"))
        if not m_vtks:
            reasons.append("Aucun fichier VTK marqueurs produit pour dam_break_3d")

    elif check == "vsm_rotation_3d":
        assert dims is not None and field_data is not None
        if "Scalar_Phi" not in field_data:
            reasons.append("Champ Scalar_Phi absent du VTK")
        else:
            nx, ny, nz = dims
            dx, dy, dz = field_data["dx"], field_data["dy"], field_data["dz"]
            phi = field_data["Scalar_Phi"]
            om = params["omega"]
            tf = params["t_final"]
            xc, yc, zc = params["xc"], params["yc"], params["zc"]
            dx0, dy0 = params["x0"] - xc, params["y0"] - yc
            xr = xc + dx0 * math.cos(om * tf) - dy0 * math.sin(om * tf)
            yr = yc + dx0 * math.sin(om * tf) + dy0 * math.cos(om * tf)
            r0 = params["r0"]
            sig2 = r0 * r0 + 2.0 * params["diff"] * tf
            amp = ((r0 * r0) / sig2) ** 1.5
            err2 = ref2 = m_num = m_ex = 0.0
            for k in range(nz):
                z = (k + 0.5) * dz
                for j in range(ny):
                    y = (j + 0.5) * dy
                    for i in range(nx):
                        x = (i + 0.5) * dx
                        r2 = (x - xr) ** 2 + (y - yr) ** 2 + (z - zc) ** 2
                        pe = amp * math.exp(-0.5 * r2 / sig2)
                        pn = phi[_idx(i, j, k, nx, ny)]
                        err2 += (pn - pe) ** 2
                        ref2 += pe * pe
                        m_num += pn
                        m_ex += pe
            rel_l2 = math.sqrt(err2 / max(1.0e-30, ref2))
            rel_dm = abs(m_num - m_ex) / max(1.0e-30, m_ex)
            peak_phi = max(phi)
            metrics["rel_l2_phi"] = rel_l2
            metrics["rel_dm_phi"] = rel_dm
            metrics["peak_phi"] = peak_phi
            if rel_l2 > params["max_rel_l2"]:
                reasons.append(f"rel_l2_phi={rel_l2:.4e} > {params['max_rel_l2']:.4e}")
            if peak_phi < params["min_peak"]:
                reasons.append(f"peak_phi={peak_phi:.4f} < {params['min_peak']:.4f}")
            if rel_dm > params["max_rel_dm"]:
                reasons.append(f"rel_dm_phi={rel_dm:.4e} > {params['max_rel_dm']:.4e}")

    elif check == "sediment_rouse_3d":
        assert dims is not None and field_data is not None
        if "Scalar_S" not in field_data:
            reasons.append("Champ Scalar_S absent du VTK")
        else:
            nx, ny, nz = dims
            s_arr = field_data["Scalar_S"]
            s_bot = sum(s_arr[_idx(i, 0, k, nx, ny)] for k in range(nz) for i in range(nx)) / (nx * nz)
            s_top = sum(s_arr[_idx(i, ny - 1, k, nx, ny)] for k in range(nz) for i in range(nx)) / (nx * nz)
            s_mean = sum(s_arr) / len(s_arr)
            strat_ratio = s_bot / max(1.0e-12, s_top)
            dep_frac = 1.0 - s_mean / max(1.0e-12, params["s0"])
            metrics["s_strat_ratio"] = strat_ratio
            metrics["s_dep_frac"] = dep_frac
            if strat_ratio < params["min_strat_ratio"]:
                reasons.append(f"strat_ratio={strat_ratio:.3f} < {params['min_strat_ratio']:.3f}")
            if not (0.01 < dep_frac < 0.60):
                reasons.append(f"dep_frac={dep_frac:.4f} hors (0.01, 0.60)")
            if min(s_arr) < -1.0e-12 or max(s_arr) > params["s_max"] + 1.0e-9:
                reasons.append(f"Bornitude Scalar_S violee: [{min(s_arr):.3e}, {max(s_arr):.3e}]")

    elif check == "les_wale_3d":
        assert dims is not None and field_data is not None
        if "TurbulentViscosity" not in field_data:
            reasons.append("Champ TurbulentViscosity absent du VTK")
        else:
            nx, ny, nz = dims
            mut = field_data["TurbulentViscosity"]
            ic, kc = nx // 2, nz // 2
            u_min = min(field_data["u"][_idx(ic, j, kc, nx, ny)] for j in range(ny))
            max_mut = max(mut)
            min_mut = min(mut)
            metrics["u_min_centerline"] = u_min
            metrics["max_mu_t"] = max_mut
            lo, hi = params["umin_range"]
            if not (lo <= u_min <= hi):
                reasons.append(f"u_min={u_min:.5f} hors [{lo}, {hi}]")
            if min_mut < -1.0e-15:
                reasons.append(f"min_mu_t={min_mut:.3e} < 0")
            if max_mut < params["min_max_mut"]:
                reasons.append(f"max_mu_t={max_mut:.3e} < {params['min_max_mut']:.3e}")

    elif check == "biofilm_coupled_3d":
        assert dims is not None and field_data is not None
        if "Biofilm_B" not in field_data or "Scalar_Phi" not in field_data:
            reasons.append("Champs Biofilm_B ou Scalar_Phi absents du VTK")
        else:
            nx, ny, nz = dims
            dy = field_data["dy"]
            b_arr = field_data["Biofilm_B"]
            phi_arr = field_data["Scalar_Phi"]
            u_arr = field_data["u"]
            u_bio = u_bulk = phi_bio = phi_top = 0.0
            n_bio = n_bulk = n_top = 0
            for k in range(nz):
                for j in range(ny):
                    yc = (j + 0.5) * dy
                    for i in range(nx):
                        idx = _idx(i, j, k, nx, ny)
                        if yc <= params["layer_y"]:
                            u_bio += abs(u_arr[idx])
                            phi_bio += phi_arr[idx]
                            n_bio += 1
                        else:
                            u_bulk += abs(u_arr[idx])
                            n_bulk += 1
                        if j == ny - 1:
                            phi_top += phi_arr[idx]
                            n_top += 1
            vel_ratio = (u_bio / max(1, n_bio)) / max(1.0e-12, u_bulk / max(1, n_bulk))
            phi_ratio = (phi_bio / max(1, n_bio)) / max(1.0e-12, phi_top / max(1, n_top))
            max_b = max(b_arr)
            metrics["bio_vel_ratio"] = vel_ratio
            metrics["bio_phi_ratio"] = phi_ratio
            metrics["bio_max_B"] = max_b
            if vel_ratio > params["max_bio_vel_ratio"]:
                reasons.append(f"bio_vel_ratio={vel_ratio:.3f} > {params['max_bio_vel_ratio']:.3f}")
            if phi_ratio > params["max_phi_bio_ratio"]:
                reasons.append(f"bio_phi_ratio={phi_ratio:.4f} > {params['max_phi_bio_ratio']:.4f}")
            if max_b > params["b_ceiling"] + 1.0e-5 or min(b_arr) < -1.0e-12:
                reasons.append(f"Bornitude Biofilm_B violee: [{min(b_arr):.3e}, {max_b:.5f}]")

    elif check == "sod_shock_3d":
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        dx = field_data["dx"]
        p_arr = field_data["p"]
        u_arr = field_data["u"]
        rho_arr = field_data["Density"]
        m_num = sum(rho_arr) / len(rho_arr)
        m_ex = 0.5 * (1.0 + 0.125)
        rel_dm = abs(m_num - m_ex) / m_ex
        p_s = u_s = 0.0
        cnt = 0
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    xc = (i + 0.5) * dx
                    if 0.54 <= xc <= 0.62:
                        idx = _idx(i, j, k, nx, ny)
                        p_s += p_arr[idx]
                        u_s += u_arr[idx]
                        cnt += 1
        p_star = p_s / max(1, cnt)
        u_star = u_s / max(1, cnt)
        err_p = abs(p_star - params["p_star_ref"]) / params["p_star_ref"]
        err_u = abs(u_star - params["u_star_ref"]) / params["u_star_ref"]
        metrics["sod_p_star"] = p_star
        metrics["sod_u_star"] = u_star
        metrics["sod_rel_dm"] = rel_dm
        if rel_dm > params["max_rel_dm"]:
            reasons.append(f"sod_rel_dm={rel_dm:.3e} > {params['max_rel_dm']:.3e}")
        if err_p > params["max_rel_err"]:
            reasons.append(f"sod_p_star={p_star:.4f} (ecart {100.0*err_p:.1f}% > {100.0*params['max_rel_err']:.1f}%)")
        if err_u > params["max_rel_err"]:
            reasons.append(f"sod_u_star={u_star:.4f} (ecart {100.0*err_u:.1f}% > {100.0*params['max_rel_err']:.1f}%)")

    elif check == "tensorial_rigid_sphere":
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        dx, dy = field_data["dx"], field_data["dy"]
        u_arr, v_arr, c_arr = field_data["u"], field_data["v"], field_data["C"]
        d_sol = d_flu = om_sol = 0.0
        n_sol = n_flu = 0
        for k in range(nz):
            for j in range(1, ny - 1):
                for i in range(nx):
                    ip1 = (i + 1) % nx
                    im1 = (i - 1) % nx
                    dudx = (u_arr[_idx(ip1, j, k, nx, ny)] - u_arr[_idx(im1, j, k, nx, ny)]) / (2.0 * dx)
                    dvdy = (v_arr[_idx(i, j + 1, k, nx, ny)] - v_arr[_idx(i, j - 1, k, nx, ny)]) / (2.0 * dy)
                    dudy = (u_arr[_idx(i, j + 1, k, nx, ny)] - u_arr[_idx(i, j - 1, k, nx, ny)]) / (2.0 * dy)
                    dvdx = (v_arr[_idx(ip1, j, k, nx, ny)] - v_arr[_idx(im1, j, k, nx, ny)]) / (2.0 * dx)
                    d_norm = math.sqrt(dudx * dudx + dvdy * dvdy + 0.5 * (dudy + dvdx) ** 2)
                    om_z = 0.5 * (dvdx - dudy)
                    cv = c_arr[_idx(i, j, k, nx, ny)]
                    c_nb = min(
                        c_arr[_idx(ip1, j, k, nx, ny)],
                        c_arr[_idx(im1, j, k, nx, ny)],
                        c_arr[_idx(i, j + 1, k, nx, ny)],
                        c_arr[_idx(i, j - 1, k, nx, ny)],
                    )
                    if cv > 0.99 and c_nb > 0.99:
                        d_sol += d_norm
                        om_sol += om_z
                        n_sol += 1
                    elif cv < 0.01:
                        d_flu += d_norm
                        n_flu += 1
        d_ratio = (d_sol / max(1, n_sol)) / max(1.0e-12, d_flu / max(1, n_flu))
        om_mean = om_sol / max(1, n_sol)
        metrics["svp_d_ratio"] = d_ratio
        metrics["svp_omega_z"] = om_mean
        if d_ratio > params["max_d_ratio"]:
            reasons.append(f"svp_d_ratio={d_ratio:.4f} > {params['max_d_ratio']:.4f}")
        om_lo, om_hi = params["omega_range"]
        if not (om_lo <= om_mean <= om_hi):
            reasons.append(f"svp_omega_z={om_mean:.4f} hors [{om_lo}, {om_hi}]")

    elif check == "acoustic_pulse_3d":
        assert dims is not None and field_data is not None
        nx, ny, nz = dims
        dx, dy, dz = field_data["dx"], field_data["dy"], field_data["dz"]
        p_arr = field_data["p"]
        rho_arr = field_data["Density"]
        p0 = params["p0"]
        dp_c = dp_ring = dp_x = dp_y = dp_z = 0.0
        for k in range(nz):
            z = (k + 0.5) * dz
            for j in range(ny):
                y = (j + 0.5) * dy
                for i in range(nx):
                    x = (i + 0.5) * dx
                    r_d = math.sqrt((x - 0.5) ** 2 + (y - 0.5) ** 2 + (z - 0.5) ** 2)
                    dpv = p_arr[_idx(i, j, k, nx, ny)] - p0
                    if r_d < 0.09:
                        dp_c = max(dp_c, abs(dpv))
                    if 0.14 < r_d < 0.28:
                        dp_ring = max(dp_ring, dpv)
                    if abs(y - 0.5) < 0.05 and abs(z - 0.5) < 0.05 and abs(x - 0.68) < 0.05:
                        dp_x = max(dp_x, dpv)
                    if abs(x - 0.5) < 0.05 and abs(z - 0.5) < 0.05 and abs(y - 0.68) < 0.05:
                        dp_y = max(dp_y, dpv)
                    if abs(x - 0.5) < 0.05 and abs(y - 0.5) < 0.05 and abs(z - 0.68) < 0.05:
                        dp_z = max(dp_z, dpv)
        asym = max(abs(dp_x - dp_y), abs(dp_x - dp_z)) / max(1.0, abs(dp_x))
        metrics["ac_dp_ring"] = dp_ring
        metrics["ac_asym"] = asym
        metrics["ac_rho_min"] = min(rho_arr)
        if dp_c >= 0.7 * params["dp0"] or dp_ring < 5.0:
            reasons.append(f"Propagation acoustique invalide: dp_c={dp_c:.1f}, dp_ring={dp_ring:.1f}")
        if asym > params["max_asym"]:
            reasons.append(f"ac_asym={asym:.2e} > {params['max_asym']:.2e}")
        if min(rho_arr) <= 0.0:
            reasons.append("Densite non positive dans acoustic_pulse_3d")

    elif check == "multiphysics_3d":
        assert dims is not None and field_data is not None
        for req in ("C", "TurbulentViscosity", "Biofilm_B", "Scalar_Phi", "Scalar_S"):
            if req not in field_data:
                reasons.append(f"Champ {req} absent du VTK multiphysique")
        if not reasons:
            c_arr = field_data["C"]
            b_arr = field_data["Biofilm_B"]
            phi_arr = field_data["Scalar_Phi"]
            s_arr = field_data["Scalar_S"]
            mut_arr = field_data["TurbulentViscosity"]
            metrics["mp_max_mut"] = max(mut_arr)
            metrics["mp_max_B"] = max(b_arr)
            metrics["mp_mean_phi"] = sum(phi_arr) / len(phi_arr)
            metrics["mp_mean_S"] = sum(s_arr) / len(s_arr)
            if min(c_arr) < -1.0e-6 or max(c_arr) > 1.0 + 1.0e-6:
                reasons.append("VOF C hors [0, 1]")
            if max(b_arr) <= 0.1 or max(b_arr) > 0.90:
                reasons.append(f"Biofilm_B hors plage attendue: max={max(b_arr):.3f}")
            if max(mut_arr) <= 0.0 or min(mut_arr) < -1.0e-15:
                reasons.append(f"TurbulentViscosity invalide: [{min(mut_arr):.2e}, {max(mut_arr):.2e}]")
            if min(s_arr) < -1.0e-9 or max(s_arr) > 0.65:
                reasons.append(f"Scalar_S hors plage: [{min(s_arr):.2e}, {max(s_arr):.2e}]")

    return len(reasons) == 0, metrics, reasons


def check_baseline_drift(
    case_id: str,
    metrics: Dict[str, float],
    baseline: Dict[str, Any],
) -> List[str]:
    if case_id not in baseline:
        return []
    drifts: List[str] = []
    ref = baseline[case_id]
    for key in ("kinetic_energy", "max_u", "u_min_centerline", "rel_l2_u", "mean_nusselt",
                "rel_l1_vof", "laplace_dp", "rel_l2_phi", "s_strat_ratio", "max_mu_t", "bio_phi_ratio",
                "sod_p_star", "sod_u_star", "svp_d_ratio", "svp_omega_z", "ac_dp_ring", "mp_max_B"):
        if key in metrics and key in ref:
            v_cur = metrics[key]
            v_ref = ref[key]
            denom = max(1.0e-10, abs(v_ref))
            rel = abs(v_cur - v_ref) / denom
            if rel > 1.0e-3:
                drifts.append(f"derive baseline {key}: {v_cur:.6g} vs {v_ref:.6g} ({100.0*rel:.3f}%)")
    return drifts


# ---------------------------------------------------------------------------
# Rapport Markdown & point d'entrée CLI
# ---------------------------------------------------------------------------

def write_reports(results: List[Dict[str, Any]], ctest_res: Optional[Tuple[bool, float, str]]) -> None:
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    passed = sum(1 for r in results if r["passed"])
    total = len(results)
    tot_time = sum(r["elapsed_s"] for r in results)

    lines = [
        "# Rapport de Régression Automatisée — COVOF-3D (Fortran 2018 / MPI-3)",
        "",
        f"- **Date** : {ts}",
        f"- **Binaire** : `bin/covof3d_fortran`",
        f"- **Statut global** : **{passed}/{total} cas PASS** (temps cumulé : `{tot_time:.2f} s`)",
    ]
    if ctest_res is not None:
        c_ok, c_dt, c_msg = ctest_res
        lines.append(f"- **Porte CTest Debug** : `{'PASS' if c_ok else 'FAIL'}` ({c_dt:.1f} s) — `{c_msg}`")
    lines += [
        "",
        "| ID | Sem. | Groupe | `np` | Temps | Statut | Métriques clés |",
        "|---:|:---:|---|---:|---:|:---:|---|",
    ]

    for r in results:
        m = r["metrics"]
        parts = []
        if "rel_l2_u" in m:
            parts.append(f"rel_L2={m['rel_l2_u']:.3e}")
        if "u_min_centerline" in m:
            parts.append(f"u_min={m['u_min_centerline']:.5f}")
        if "mean_nusselt" in m and m["mean_nusselt"] > 0.0:
            parts.append(f"Nu={m['mean_nusselt']:.4f}")
        if "max_u_solid" in m:
            parts.append(f"u_sol={m['max_u_solid']:.2e} ({int(m['solid_cells'])} cells)")
        if "rel_l1_vof" in m:
            parts.append(f"|dV|/V0={m['rel_dv']:.2e}, L1={m['rel_l1_vof']:.4f}")
        if "laplace_dp" in m:
            parts.append(f"dP={m['laplace_dp']:.4f} ({100.0*m['laplace_rel_err']:.2f}%), u_par={m['u_parasitic']:.2e}")
        if "n_markers" in m:
            parts.append(f"mk={int(m['n_markers'])}")
        if "vol_liq" in m:
            parts.append(f"|dV|/V0={m['rel_dv']:.2e}, KE={m['kinetic_energy']:.2f}")
        if "rel_l2_phi" in m:
            parts.append(f"L2_phi={m['rel_l2_phi']:.4f}, pk={m['peak_phi']:.3f}, |dM|/M0={m['rel_dm_phi']:.2e}")
        if "s_strat_ratio" in m:
            parts.append(f"S_bot/top={m['s_strat_ratio']:.2f}, dep={100.0*m['s_dep_frac']:.1f}%")
        if "max_mu_t" in m:
            parts.append(f"max_mut={m['max_mu_t']:.2e}")
        if "bio_phi_ratio" in m:
            parts.append(f"u_bio/u={m['bio_vel_ratio']:.3f}, phi_b/t={m['bio_phi_ratio']:.3f}, maxB={m['bio_max_B']:.3f}")
        if "sod_p_star" in m:
            parts.append(f"p*={m['sod_p_star']:.4f}, u*={m['sod_u_star']:.4f}, |dM|/M0={m['sod_rel_dm']:.2e}")
        if "svp_omega_z" in m:
            parts.append(f"D_s/f={m['svp_d_ratio']:.4f}, om_z={m['svp_omega_z']:.3f}")
        if "ac_dp_ring" in m:
            parts.append(f"dp_ring={m['ac_dp_ring']:.1f}Pa, asym={m['ac_asym']:.1e}")
        if "mp_max_B" in m:
            parts.append(f"maxB={m['mp_max_B']:.3f}, mut={m['mp_max_mut']:.1e}, <S>={m['mp_mean_S']:.3f}")
        if "parity_max_diff" in m:
            parts.append(f"MPI_diff={m['parity_max_diff']:.2e}")
        parts.append(f"div={m.get('max_div', 0.0):.2e}")
        status = "PASS" if r["passed"] else "FAIL"
        lines.append(
            f"| **{r['id']}** | S{r['week']} | `{r['group']}` | {r['np']} | {r['elapsed_s']:.2f} s | **{status}** | {', '.join(parts)} |"
        )

    failures = [r for r in results if not r["passed"]]
    if failures:
        lines += ["", "## Détail des échecs"]
        for r in failures:
            lines.append(f"- **{r['id']}** ({r['title']}) : " + " ; ".join(r["reasons"]))

    (REPORTS_DIR / "regression_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (REPORTS_DIR / "regression_results.json").write_text(
        json.dumps({"timestamp": ts, "passed": passed, "total": total, "results": results}, indent=2),
        encoding="utf-8",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite de regression automatisee COVOF-3D")
    parser.add_argument("--mode", choices=["quick", "full"], default="full")
    parser.add_argument("--quick", action="store_true", help="Raccourci pour --mode quick")
    parser.add_argument("--week", type=int, default=0, help="Filtrer sur une semaine specifique (1..4)")
    parser.add_argument("--cases", type=str, default="", help="Liste CSV d'identifiants (ex: R01,R03)")
    parser.add_argument("--build", action="store_true", help="Recompile covof3d_fortran en Release avant execution")
    parser.add_argument("--with-ctest", action="store_true", help="Execute aussi la suite unitaire CTest Debug")
    parser.add_argument("--update-baseline", action="store_true", help="Met a jour baseline_metrics.json")
    args = parser.parse_args()

    mode = "quick" if args.quick else args.mode
    if args.build:
        rebuild_release()

    ctest_res: Optional[Tuple[bool, float, str]] = None
    if args.with_ctest:
        print("[CTEST] Execution de la suite unitaire Fortran Debug ...", flush=True)
        ctest_res = run_ctest_gate()
        print(f"[CTEST] {'PASS' if ctest_res[0] else 'FAIL'} ({ctest_res[1]:.1f}s) : {ctest_res[2]}", flush=True)

    all_cases = build_regression_cases()
    selected = []
    wanted_ids = {s.strip().upper() for s in args.cases.split(",") if s.strip()} if args.cases else set()
    for c in all_cases:
        if wanted_ids and c["id"].upper() not in wanted_ids:
            continue
        if args.week > 0 and c["week"] != args.week:
            continue
        if not wanted_ids and mode == "quick" and not c["quick"]:
            continue
        selected.append(c)

    if not selected:
        print("Aucun cas de regression selectionne.", file=sys.stderr)
        return 2

    baseline: Dict[str, Any] = {}
    if BASELINE_PATH.exists() and not args.update_baseline:
        baseline = json.loads(BASELINE_PATH.read_text(encoding="utf-8"))

    results: List[Dict[str, Any]] = []
    new_baseline: Dict[str, Any] = dict(baseline)

    print(f"=== COVOF-3D Regression Suite ({mode}, {len(selected)} cas) ===", flush=True)
    for case in selected:
        cid = case["id"]
        np_p = int(case["np"])
        print(f"  -> {cid} [S{case['week']}, np={np_p}] {case['title']} ...", end=" ", flush=True)
        ok_run, elapsed, out_dir, _ = run_one_execution(case["config"], cid, f"np{np_p}", np_p, int(case["timeout_s"]))
        reasons: List[str] = []
        metrics: Dict[str, float] = {}
        if not ok_run:
            reasons.append(f"Execution MPI np={np_p} echouee (voir {out_dir / 'run.log'})")
        else:
            ok_chk, metrics, chk_reasons = evaluate_case(case, out_dir, np_p)
            if not ok_chk:
                reasons.extend(chk_reasons)

        # Contrôle de parité MPI np=1 vs np=N si demandé
        if not reasons and case.get("parity_np1", False):
            ok_1, el_1, out_1, _ = run_one_execution(case["config"], cid, "np1", 1, int(case["timeout_s"]))
            elapsed += el_1
            if not ok_1:
                reasons.append(f"Execution parite np=1 echouee (voir {out_1 / 'run.log'})")
            else:
                ok_c1, m1, r1 = evaluate_case(case, out_1, 1)
                if not ok_c1:
                    reasons.extend([f"[np=1] {x}" for x in r1])
                else:
                    tol_p = float(case["params"].get("parity_tol", 1.0e-8))
                    max_diff = 0.0
                    for k in ("kinetic_energy", "max_u", "u_min_centerline", "rel_l1_vof", "rel_dv",
                              "laplace_dp", "u_parasitic", "rel_l2_phi", "peak_phi", "sod_p_star", "sod_u_star"):
                        if k in metrics and k in m1:
                            max_diff = max(max_diff, abs(metrics[k] - m1[k]))
                    if case["check"] == "leveque_vortex_3d":
                        _, df_n = load_latest_pvtr(out_dir)
                        _, df_1 = load_latest_pvtr(out_1)
                        max_diff = max(max_diff, max(abs(a - b) for a, b in zip(df_n["C"], df_1["C"])))
                    metrics["parity_max_diff"] = max_diff
                    if max_diff > tol_p:
                        reasons.append(f"Ecart parite MPI np=1/np={np_p} : {max_diff:.3e} > {tol_p:.3e}")

        if not reasons and not args.update_baseline:
            reasons.extend(check_baseline_drift(cid, metrics, baseline))

        passed = len(reasons) == 0
        if passed:
            new_baseline[cid] = metrics
        status_str = "PASS" if passed else "FAIL"
        print(f"{status_str} ({elapsed:.2f}s)", flush=True)
        if not passed:
            for rsn in reasons:
                print(f"       [!] {rsn}", flush=True)

        results.append({
            "id": cid,
            "week": case["week"],
            "group": case["group"],
            "title": case["title"],
            "np": np_p,
            "elapsed_s": round(elapsed, 3),
            "passed": passed,
            "metrics": metrics,
            "reasons": reasons,
        })

    if args.update_baseline and all(r["passed"] for r in results):
        BASELINE_PATH.write_text(json.dumps(new_baseline, indent=2) + "\n", encoding="utf-8")
        print(f"[BASELINE] Mise a jour enregistree dans {BASELINE_PATH}", flush=True)

    write_reports(results, ctest_res)
    n_pass = sum(1 for r in results if r["passed"])
    print(f"=== BILAN : {n_pass}/{len(results)} PASS | Rapport : {REPORTS_DIR / 'regression_report.md'} ===", flush=True)

    all_ok = (n_pass == len(results)) and (ctest_res is None or ctest_res[0])
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
