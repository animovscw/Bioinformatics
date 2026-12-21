#!/usr/bin/env python3
"""Build a superposition of two predicted structures from a TM-align rotation
matrix, colour it by chain in PyMOL, save a session (*.pse) and PNG snapshots.

Structure 1 (RoseTTAFold2) is rotated onto structure 2 (OpenFold) with the
TM-align matrix and written as chain A; structure 2 is kept in place as chain B.

Usage:
    python render_alignment.py RF2.pdb OPENFOLD.pdb matrix.txt OUT_DIR
"""
import re
import sys
from pathlib import Path

from pymol import cmd


def read_matrix(path):
    t, u = [0.0] * 3, [[0.0] * 3 for _ in range(3)]
    rows = 0
    for line in Path(path).read_text().splitlines():
        m = re.match(r"^\s*([012])\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$", line)
        if m:
            i = int(m.group(1))
            t[i] = float(m.group(2))
            u[i] = [float(m.group(k)) for k in (3, 4, 5)]
            rows += 1
    if rows != 3:
        sys.exit(f"could not parse rotation matrix from {path}")
    return t, u


def atom_lines(path, chain, transform=None):
    out = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("ENDMDL"):
            break  # first model only
        if not line.startswith(("ATOM", "HETATM")):
            continue
        line = line.ljust(80)
        if transform:
            t, u = transform
            x, y, z = (float(line[c:c + 8]) for c in (30, 38, 46))
            X, Y, Z = (t[i] + u[i][0] * x + u[i][1] * y + u[i][2] * z for i in range(3))
            line = f"{line[:30]}{X:8.3f}{Y:8.3f}{Z:8.3f}{line[54:]}"
        out.append(line[:21] + chain + line[22:])
    return out


def main(pdb1, pdb2, matrix, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    combined = out / "superposition_RF2_A__OpenFold_B.pdb"
    lines = ["REMARK  chain A = RoseTTAFold2 (rotated by TM-align matrix)",
             "REMARK  chain B = OpenFold (reference frame)"]
    lines += atom_lines(pdb1, "A", read_matrix(matrix)) + ["TER"]
    lines += atom_lines(pdb2, "B") + ["TER", "END"]
    combined.write_text("\n".join(l.rstrip() for l in lines) + "\n")

    cmd.load(str(combined), "alignment")
    cmd.hide("everything")
    cmd.show("cartoon")
    cmd.color("marine", "chain A")
    cmd.color("orange", "chain B")
    cmd.set("cartoon_transparency", 0.0)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.orient("alignment")
    cmd.save(str(out / "alignment_RF2_vs_OpenFold.pse"))

    shots = Path(out_dir).parent / "screenshots"
    shots.mkdir(exist_ok=True)
    for name, (axis, angle) in {"view1": ("y", 0), "view2": ("y", 90), "view3": ("x", 90)}.items():
        cmd.orient("alignment")
        if angle:
            cmd.turn(axis, angle)
        cmd.png(str(shots / f"alignment_{name}.png"), width=1600, height=1200, dpi=300, ray=1)
    print("written:", combined, out / "alignment_RF2_vs_OpenFold.pse", shots)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
