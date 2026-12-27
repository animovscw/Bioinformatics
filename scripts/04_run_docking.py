#!/usr/bin/env python3
"""Докинг в циклооксигеназный канал ЦОГ-2 (AutoDock Vina 1.2.7, scoring function `vina`).

Рецептор жёсткий, лиганд гибкий. Каждый лиганд докуется трижды с разными
значениями seed: это позволяет оценить, сошёлся ли поиск.

Выход: docking/<ligand>_seed<N>.pdbqt, docking/<ligand>_seed<N>.log, docking/scores.json
"""
import json
import pathlib
import sys

from vina import Vina

ROOT = pathlib.Path(__file__).resolve().parent.parent
RECEPTOR = ROOT / "receptor" / "5f19_chainA.pdbqt"
LIGAND_DIR = ROOT / "ligand"
BOX = ROOT / "docking" / "box.json"
OUTDIR = ROOT / "docking"

LIGANDS = ["fluoro_paracetamol", "paracetamol"]
EXHAUSTIVENESS = 32
N_POSES = 9
SEEDS = [1, 2, 3]


def main() -> int:
    box = json.loads(BOX.read_text())
    results = {
        "settings": {
            "vina_version": "1.2.7",
            "scoring_function": "vina",
            "exhaustiveness": EXHAUSTIVENESS,
            "num_modes": N_POSES,
            "seeds": SEEDS,
            "center": box["center"],
            "size": box["size"],
            "receptor": str(RECEPTOR.relative_to(ROOT)),
            "flexible_residues": None,
        },
        "ligands": {},
    }

    for ligand in LIGANDS:
        lig_path = LIGAND_DIR / f"{ligand}.pdbqt"
        results["ligands"][ligand] = {"ligand_file": str(lig_path.relative_to(ROOT)),
                                      "runs": {}}
        for seed in SEEDS:
            v = Vina(sf_name="vina", seed=seed, cpu=0, verbosity=1)
            v.set_receptor(str(RECEPTOR))
            v.set_ligand_from_file(str(lig_path))
            v.compute_vina_maps(center=box["center"], box_size=box["size"])

            print(f"\n=== {ligand}, seed {seed} ===")
            v.dock(exhaustiveness=EXHAUSTIVENESS, n_poses=N_POSES)

            out = OUTDIR / f"{ligand}_seed{seed}.pdbqt"
            v.write_poses(str(out), n_poses=N_POSES, overwrite=True)

            # energies(): [total, inter, intra, torsion, intra_best_pose]
            energies = [[round(float(x), 4) for x in row]
                        for row in v.energies(n_poses=N_POSES)]
            results["ligands"][ligand]["runs"][str(seed)] = {
                "poses_file": str(out.relative_to(ROOT)),
                "affinities_kcal_per_mol": [row[0] for row in energies],
                "energy_terms": energies,
            }
            (OUTDIR / f"{ligand}_seed{seed}.log").write_text(
                f"# AutoDock Vina 1.2.7, scoring=vina, ligand={ligand}, seed={seed}, "
                f"exhaustiveness={EXHAUSTIVENESS}\n"
                f"# center={box['center']} size={box['size']}\n"
                "mode | affinity (kcal/mol) | inter | intra | torsion\n"
                + "\n".join(
                    f"{i + 1:4d} | {e[0]:19.2f} | {e[1]:5.2f} | {e[2]:5.2f} | {e[3]:7.2f}"
                    for i, e in enumerate(energies)) + "\n"
            )
            print(f"лучшая аффинность: {energies[0][0]:.2f} ккал/моль -> {out.name}")

    (OUTDIR / "scores.json").write_text(json.dumps(results, indent=2) + "\n")
    print()
    for ligand, data in results["ligands"].items():
        best = {s: r["affinities_kcal_per_mol"][0] for s, r in data["runs"].items()}
        print(f"{ligand}: лучшие аффинности по seed {best}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
