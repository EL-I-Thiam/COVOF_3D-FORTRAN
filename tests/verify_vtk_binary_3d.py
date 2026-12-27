#!/usr/bin/env python3
"""Vérifie l'intégrité binaire bit-à-bit des exports .pvtr/.vtr (access='stream')
et du fichier _history.csv générés par test_vtk_binary_3d."""

from __future__ import annotations

import csv
import math
import struct
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


def parse_vtr_binary(vtr_path: Path) -> tuple[tuple[int, ...], dict[str, list[float] | list[int]]]:
    raw = vtr_path.read_bytes()
    marker = b'<AppendedData encoding="raw">\n_'
    idx = raw.find(marker)
    if idx < 0:
        raise AssertionError(f"Balise AppendedData raw introuvable dans {vtr_path}")

    xml_head = raw[:idx].decode("ascii") + "</VTKFile>"
    # Remplace la fin tronquée par fermeture propre pour ElementTree
    if "</RectilinearGrid>" not in xml_head:
        raise AssertionError(f"Structure XML invalide dans {vtr_path}")
    root = ET.fromstring(xml_head)
    appended = raw[idx + len(marker):]

    grid = root.find("RectilinearGrid")
    assert grid is not None
    piece = grid.find("Piece")
    assert piece is not None
    ext = tuple(int(v) for v in piece.attrib["Extent"].split())

    arrays: dict[str, list[float] | list[int]] = {}
    for parent_tag in ("Coordinates", "CellData"):
        node = piece.find(parent_tag)
        assert node is not None
        for da in node.findall("DataArray"):
            name = da.attrib["Name"]
            dtype = da.attrib["type"]
            offset = int(da.attrib["offset"])
            (nbytes,) = struct.unpack_from("<I", appended, offset)
            start = offset + 4
            if dtype == "Float64":
                count = nbytes // 8
                vals = list(struct.unpack_from(f"<{count}d", appended, start))
            elif dtype == "Int32":
                count = nbytes // 4
                vals = list(struct.unpack_from(f"<{count}i", appended, start))
            else:
                raise AssertionError(f"Type VTK non géré: {dtype}")
            arrays[name] = vals
    return ext, arrays


def main() -> int:
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("output_vtk_test_3d")
    pvtr_path = out_dir / "test_bin3d_000001.pvtr"
    csv_path = out_dir / "test_bin3d_history.csv"

    if not pvtr_path.exists():
        raise AssertionError(f"Fichier maître manquant: {pvtr_path}")
    if not csv_path.exists():
        raise AssertionError(f"Fichier CSV manquant: {csv_path}")

    pvtr = ET.parse(pvtr_path).getroot()
    pgrid = pvtr.find("PRectilinearGrid")
    assert pgrid is not None
    whole = tuple(int(v) for v in pgrid.attrib["WholeExtent"].split())
    assert whole == (0, 16, 0, 14, 0, 12), f"WholeExtent inattendu: {whole}"

    pieces = pgrid.findall("Piece")
    assert len(pieces) == 8, f"Attendu 8 pièces MPI, trouvé {len(pieces)}"

    dx, dy, dz = 1.6 / 16.0, 1.4 / 14.0, 1.2 / 12.0
    total_cells = 0
    max_err = 0.0

    for piece in pieces:
        src = out_dir / piece.attrib["Source"]
        p_ext = tuple(int(v) for v in piece.attrib["Extent"].split())
        ext, arrays = parse_vtr_binary(src)
        assert ext == p_ext, f"Extent incohérent pour {src}: {ext} != {p_ext}"

        xs, xe, ys, ye, zs, ze = ext
        nx, ny, nz = xe - xs, ye - ys, ze - zs
        total_cells += nx * ny * nz

        # Vérification des coordonnées binaires
        for i in range(nx + 1):
            max_err = max(max_err, abs(arrays["x_coords"][i] - (xs + i) * dx))
        for j in range(ny + 1):
            max_err = max(max_err, abs(arrays["y_coords"][j] - (ys + j) * dy))
        for k in range(nz + 1):
            max_err = max(max_err, abs(arrays["z_coords"][k] - (zs + k) * dz))

        # Vérification des champs scalaires et vectoriels en ordre Fortran (i,j,k)
        idx = 0
        for k in range(nz):
            zc = (zs + k + 0.5) * dz
            for j in range(ny):
                yc = (ys + j + 0.5) * dy
                for i in range(nx):
                    xc = (xs + i + 0.5) * dx
                    c_exp = 0.5 * (1.0 + math.sin(xc) * math.cos(yc) * math.cos(zc))
                    p_exp = 10.0 * xc + 20.0 * yc + 30.0 * zc
                    phi_exp = xc * yc * zc
                    mask_exp = 1 if (xc < 0.3 and yc < 0.3) else 0

                    max_err = max(max_err, abs(arrays["PhaseIndicator"][idx] - c_exp))
                    max_err = max(max_err, abs(arrays["Pressure"][idx] - p_exp))
                    max_err = max(max_err, abs(arrays["Scalar_Phi"][idx] - phi_exp))
                    assert arrays["SolidMask"][idx] == mask_exp, f"SolidMask err at {i},{j},{k}"

                    vx = arrays["Velocity"][3 * idx]
                    vy = arrays["Velocity"][3 * idx + 1]
                    vz = arrays["Velocity"][3 * idx + 2]
                    max_err = max(max_err, abs(vx - 2.0 * xc))
                    max_err = max(max_err, abs(vy + 1.0 * yc))
                    max_err = max(max_err, abs(vz + 1.0 * zc))
                    idx += 1

    assert total_cells == 16 * 14 * 12, f"Cellules totales incorrectes: {total_cells}"
    assert max_err < 1.0e-13, f"Erreur binaire VTK trop élevée: {max_err}"

    # Vérification du fichier CSV
    with csv_path.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 1, f"Attendu 1 ligne CSV, trouvé {len(rows)}"
    assert int(rows[0]["step"]) == 1
    assert abs(float(rows[0]["time"]) - 0.25) < 1.0e-10
    assert float(rows[0]["bubble_volume"]) > 0.0

    print(f"PASS: verify_vtk_binary_3d ({len(pieces)} pieces, {total_cells} cells, max_err={max_err:.3e})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
