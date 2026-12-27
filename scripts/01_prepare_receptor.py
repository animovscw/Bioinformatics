#!/usr/bin/env python3
"""Подготовка рецептора 5F19 (аспирин-ацетилированная человеческая ЦОГ-2).

Из кристаллической структуры оставляем цепь A: белок (остатки 33-583) плюс
модифицированный остаток OAS 530 (ацетилированный аспирином Ser530, запись MODRES).
Удаляем: вторую копию димера (цепь B), гликаны (NAG/MAN, цепи C/D/E и HETATM),
кофактор Co-протопорфирин IX (COH), криопротектор (EDO), детергент (BOG),
акриловую кислоту (AKR) и воду. Альтернативные конформации: берём altloc A.

Результат: receptor/5f19_chainA_clean.pdb
"""
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT / "data" / "5F19.pdb"
DST = ROOT / "receptor" / "5f19_chainA_clean.pdb"

KEEP_CHAIN = "A"
# гетерогруппы, которые остаются частью рецептора (ковалентно связанный остаток)
KEEP_HET = {"OAS"}


def main() -> int:
    kept, dropped = [], {}
    for line in SRC.read_text().splitlines():
        rec = line[:6]
        if rec not in ("ATOM  ", "HETATM"):
            continue
        chain = line[21]
        resname = line[17:20].strip()
        altloc = line[16]

        if chain != KEEP_CHAIN:
            dropped[f"chain {chain}"] = dropped.get(f"chain {chain}", 0) + 1
            continue
        if rec == "HETATM" and resname not in KEEP_HET:
            dropped[resname] = dropped.get(resname, 0) + 1
            continue
        if altloc not in (" ", "A"):
            dropped[f"altloc {altloc}"] = dropped.get(f"altloc {altloc}", 0) + 1
            continue
        # обнуляем altloc, чтобы не осталось формально неоднозначных атомов
        kept.append(line[:16] + " " + line[17:])

    DST.parent.mkdir(parents=True, exist_ok=True)
    with DST.open("w") as fh:
        fh.write("REMARK   receptor: 5F19 chain A, protein + OAS530 (acetyl-Ser530)\n")
        fh.write("\n".join(kept) + "\nTER\nEND\n")

    print(f"{DST.relative_to(ROOT)}: {len(kept)} атомов")
    for key in sorted(dropped, key=lambda k: -dropped[k]):
        print(f"  удалено {key}: {dropped[key]} атомов")
    return 0


if __name__ == "__main__":
    sys.exit(main())
