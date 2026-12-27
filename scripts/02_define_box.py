#!/usr/bin/env python3
"""Определение бокса для сайт-направленного докинга в циклооксигеназный канал ЦОГ-2.

Центр бокса — центроид опорных атомов, размечающих канал от устья (Arg120/Tyr355)
до вершины (Tyr385) и до ацетилированного Ser530. Ребро 24 A: расстояние
Arg120 CZ - Tyr385 OH составляет 13.4 A, лиганд мал (M = 169 Da), поэтому
24 A покрывают весь канал с запасом, не захватывая поверхность белка.

Результат: docking/box.json и docking/box.txt (конфиг Vina)
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
RECEPTOR = ROOT / "receptor" / "5f19_chainA_clean.pdb"
OUT_JSON = ROOT / "docking" / "box.json"
OUT_TXT = ROOT / "docking" / "box.txt"

# (номер остатка, имя атома): точки, размечающие циклооксигеназный канал
ANCHORS = [
    (120, "CZ"),    # Arg120  - устье канала, солевой мостик у карбоксильных НПВП
    (355, "OH"),    # Tyr355  - второй остаток констрикции устья
    (352, "CD1"),   # Leu352  - стенка канала
    (385, "OH"),    # Tyr385  - каталитическая вершина (радикал тирозина)
    (523, "CG1"),   # Val523  - вход в боковой карман, специфичный для ЦОГ-2
    (527, "CB"),    # Ala527  - дно канала
    (530, "OG"),    # Ser530 (OAS) - мишень ацетилирования аспирином
]
BOX_SIZE = (24.0, 24.0, 24.0)


def main() -> int:
    coords = {}
    for line in RECEPTOR.read_text().splitlines():
        if line[:6] not in ("ATOM  ", "HETATM"):
            continue
        key = (int(line[22:26]), line[12:16].strip())
        if key in ANCHORS:
            coords[key] = [float(line[30 + 8 * i:38 + 8 * i]) for i in range(3)]

    missing = [k for k in ANCHORS if k not in coords]
    if missing:
        raise SystemExit(f"не найдены опорные атомы: {missing}")

    pts = np.array([coords[k] for k in ANCHORS])
    center = pts.mean(axis=0).round(3)

    half = np.array(BOX_SIZE) / 2
    margin = (half - np.abs(pts - center).max(axis=0)).round(2)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps({
        "center": center.tolist(),
        "size": list(BOX_SIZE),
        "anchors": {f"{n}:{a}": coords[(n, a)] for n, a in ANCHORS},
    }, indent=2) + "\n")
    OUT_TXT.write_text(
        f"center_x = {center[0]}\ncenter_y = {center[1]}\ncenter_z = {center[2]}\n"
        f"size_x = {BOX_SIZE[0]}\nsize_y = {BOX_SIZE[1]}\nsize_z = {BOX_SIZE[2]}\n"
    )

    print(f"центр бокса: {center.tolist()}")
    print(f"размер бокса: {list(BOX_SIZE)} A")
    print(f"запас от опорных атомов до граней: {margin.tolist()} A")
    return 0


if __name__ == "__main__":
    sys.exit(main())
