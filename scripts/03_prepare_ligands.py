#!/usr/bin/env python3
"""Подготовка лигандов из SMILES: 3D-конформер (ETKDGv3) + оптимизация MMFF94s.

Лиганды (data/ligands.smi):
  fluoro_paracetamol - заданный лиганд, N-(3-фтор-4-гидроксифенил)ацетамид
  paracetamol        - контроль, немодифицированный парацетамол

Атомам присваиваются химически осмысленные имена (нумерация кольца от ипсо-углерода,
несущего ацетамидную группу), чтобы таблица контактов читалась без догадок:
  C1 - ипсо-углерод кольца (связан с N1)   N1 - амидный азот
  C2, C5, C6 - CH кольца                   C7 - карбонильный углерод
  C3 - C-F (у парацетамола CH)             O7 - карбонильный кислород
  C4 - C-OH                                C8 - метил
  F3 - фтор                                O4 - фенольный гидроксил
  HN1, HO4 - полярные водороды

Выход: ligand/<name>.sdf, ligand/<name>.pdbqt, ligand/<name>_info.txt
"""
import pathlib
import subprocess
import sys

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

ROOT = pathlib.Path(__file__).resolve().parent.parent
SMI = ROOT / "data" / "ligands.smi"
OUTDIR = ROOT / "ligand"
SEED = 0xF0CA

# эталон для именования: SMILES-паттерн -> имена атомов в порядке атомов паттерна
NAME_PATTERNS = {
    "fluoro_paracetamol": ("CC(=O)Nc1ccc(O)c(F)c1",
                           ["C8", "C7", "O7", "N1", "C1", "C6", "C5", "C4", "O4",
                            "C3", "F3", "C2"]),
    "paracetamol": ("CC(=O)Nc1ccc(O)cc1",
                    ["C8", "C7", "O7", "N1", "C1", "C6", "C5", "C4", "O4", "C3", "C2"]),
}
AROMATIC_CH = {"C2", "C3", "C5", "C6"}


def assign_names(molh: Chem.Mol, ligand_name: str) -> None:
    """Имена тяжёлым атомам по подструктурному совпадению, водородам - по соседу."""
    smarts, names_in_order = NAME_PATTERNS[ligand_name]
    patt = Chem.MolFromSmiles(smarts)
    match = molh.GetSubstructMatch(patt)
    if len(match) != patt.GetNumAtoms():
        raise SystemExit(f"{ligand_name}: структура не совпала с эталоном для именования")

    names = {mol_idx: names_in_order[i] for i, mol_idx in enumerate(match)}

    h_counter: dict[str, int] = {}
    for atom in molh.GetAtoms():
        if atom.GetSymbol() != "H":
            continue
        nb = atom.GetNeighbors()[0]
        base = names[nb.GetIdx()]
        if nb.GetSymbol() in ("N", "O"):
            names[atom.GetIdx()] = "H" + base
        else:
            h_counter[base] = h_counter.get(base, 0) + 1
            suffix = "" if base in AROMATIC_CH else str(h_counter[base])
            names[atom.GetIdx()] = f"H{base[1:]}{suffix}"

    for atom in molh.GetAtoms():
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f"{names[atom.GetIdx()]:<4s}")
        info.SetResidueName("LIG")
        info.SetResidueNumber(1)
        info.SetChainId("X")
        info.SetIsHeteroAtom(True)
        atom.SetMonomerInfo(info)


def rename_pdbqt(pdbqt: pathlib.Path, molh: Chem.Mol) -> None:
    """Meeko сохраняет координаты, но не имена: ставим их обратно по координатам."""
    conf = molh.GetConformer()
    ref = []
    for atom in molh.GetAtoms():
        p = conf.GetAtomPosition(atom.GetIdx())
        ref.append(((p.x, p.y, p.z), atom.GetMonomerInfo().GetName().strip()))

    out = []
    for line in pdbqt.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            xyz = [float(line[30 + 8 * i:38 + 8 * i]) for i in range(3)]
            dist, name = min(
                ((sum((a - b) ** 2 for a, b in zip(xyz, p)) ** 0.5, n) for p, n in ref),
                key=lambda t: t[0],
            )
            if dist > 0.01:
                raise SystemExit(f"атом PDBQT {xyz} не сопоставлен атому SDF (d={dist:.4f})")
            # колонки PDB: 13-16 имя атома, 17 altLoc, 18-20 имя остатка
            line = line[:12] + f"{name:<4s}" + " " + "LIG" + line[20:]
        out.append(line)
    pdbqt.write_text("\n".join(out) + "\n")


def prepare(smiles: str, name: str) -> None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise SystemExit(f"RDKit не разобрал SMILES: {smiles}")
    mol.SetProp("_Name", name)

    molh = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(molh, params) != 0:
        raise SystemExit(f"{name}: не удалось построить 3D-конформер")
    if AllChem.MMFFOptimizeMolecule(molh, mmffVariant="MMFF94s", maxIters=2000) != 0:
        print(f"{name}: предупреждение, MMFF94s не сошёлся за 2000 итераций")
    assign_names(molh, name)

    sdf = OUTDIR / f"{name}.sdf"
    pdbqt = OUTDIR / f"{name}.pdbqt"
    with Chem.SDWriter(str(sdf)) as w:
        w.write(molh)

    # Meeko: SDF -> PDBQT (дерево торсий, типы атомов AutoDock, заряды Gasteiger)
    subprocess.run(
        [sys.executable, str(ROOT / ".venv" / "bin" / "mk_prepare_ligand.py"),
         "-i", str(sdf), "-o", str(pdbqt)],
        check=True, stdout=subprocess.DEVNULL,
    )
    rename_pdbqt(pdbqt, molh)

    n_rot = sum(1 for line in pdbqt.read_text().splitlines() if line.startswith("BRANCH"))
    info = [
        f"name                     : {name}",
        f"SMILES (вход)            : {smiles}",
        f"SMILES (канонический)    : {Chem.MolToSmiles(mol)}",
        f"формула                  : {rdMolDescriptors.CalcMolFormula(mol)}",
        f"M, Da                    : {Descriptors.MolWt(mol):.2f}",
        f"тяжёлых атомов           : {mol.GetNumHeavyAtoms()}",
        f"вращаемых связей (RDKit) : {rdMolDescriptors.CalcNumRotatableBonds(mol)}",
        f"торсий в PDBQT (Meeko)   : {n_rot}",
        f"доноров H-связи          : {rdMolDescriptors.CalcNumHBD(mol)}",
        f"акцепторов H-связи       : {rdMolDescriptors.CalcNumHBA(mol)}",
        f"cLogP (Crippen)          : {Descriptors.MolLogP(mol):.2f}",
        f"TPSA, A^2                : {Descriptors.TPSA(mol):.2f}",
        f"seed ETKDGv3             : {SEED}",
    ]
    (OUTDIR / f"{name}_info.txt").write_text("\n".join(info) + "\n")
    print("\n".join(info))
    print()


def main() -> int:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    for line in SMI.read_text().splitlines():
        if not line.strip():
            continue
        smiles, name = line.split()[:2]
        prepare(smiles, name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
