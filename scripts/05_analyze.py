#!/usr/bin/env python3
"""Анализ результатов докинга: сходимость по seed, контакты, положение в канале.

Выход: results/affinities.tsv, results/contacts_<ligand>.tsv, results/analysis.json,
       docking/<ligand>_best_pose.pdb (лучшая поза в PDB для визуализации),
       docking/complex_<ligand>.pdb (рецептор + лучшая поза одним файлом)
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
RECEPTOR = ROOT / "receptor" / "5f19_chainA_prepared.pdb"
SCORES = ROOT / "docking" / "scores.json"
RESULTS = ROOT / "results"

CONTACT_CUTOFF = 4.0   # A, тяжёлый атом - тяжёлый атом
HBOND_CUTOFF = 3.5     # A, между донором/акцептором (N, O, F)
POLAR = {"N", "O", "F"}
RT = 0.001987 * 298.15  # ккал/(моль), T = 298.15 K

AD_TO_ELEMENT = {"A": "C", "OA": "O", "NA": "N", "HD": "H", "SA": "S", "N": "N",
                 "C": "C", "O": "O", "F": "F", "S": "S", "H": "H"}

# реперные точки циклооксигеназного канала
LANDMARKS = {
    "Arg120:NH1": (120, "NH1"), "Arg120:NH2": (120, "NH2"),
    "Tyr355:OH": (355, "OH"), "Tyr385:OH": (385, "OH"),
    "Trp387:NE1": (387, "NE1"), "Ser530(OAS):OG": (530, "OG"),
    "OAS530:OAC (ацетил C=O)": (530, "OAC"), "Val523:CG1": (523, "CG1"),
}


def read_pdbqt_models(path):
    """Позы из PDBQT -> [[(имя, элемент, xyz), ...], ...] по моделям."""
    models, cur = [], []
    for line in path.read_text().splitlines():
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ENDMDL"):
            models.append(cur)
        elif line.startswith(("ATOM", "HETATM")):
            adtype = line[77:79].strip()
            cur.append((line[12:16].strip(), AD_TO_ELEMENT.get(adtype, adtype),
                        np.array([float(line[30 + 8 * i:38 + 8 * i]) for i in range(3)])))
    if cur and not models:
        models.append(cur)
    return models


def read_receptor(path):
    atoms = []
    for line in path.read_text().splitlines():
        if line[:6] not in ("ATOM  ", "HETATM"):
            continue
        element = (line[76:78].strip() or line[12:16].strip()[0]).upper()
        if element == "H":
            continue
        atoms.append({"name": line[12:16].strip(), "resname": line[17:20].strip(),
                      "resnum": int(line[22:26]), "element": element,
                      "xyz": np.array([float(line[30 + 8 * i:38 + 8 * i])
                                       for i in range(3)])})
    return atoms


def heavy(model):
    return [a for a in model if a[1] != "H"]


def pose_rmsd(a, b):
    pa = np.array([x[2] for x in heavy(a)])
    pb = np.array([x[2] for x in heavy(b)])
    return float(np.sqrt(((pa - pb) ** 2).sum(axis=1).mean()))


def pose_pdb_lines(model, serial_start=1):
    lines = []
    for i, (name, element, xyz) in enumerate(model, start=serial_start):
        lines.append(f"HETATM{i:5d} {name:<4s} LIG X   1    "
                     f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          "
                     f"{element:>2s}")
    return lines


def kd_micromolar(dg_kcal):
    """Оценка Kd из оценки свободной энергии связывания: Kd = exp(dG / RT)."""
    return round(float(np.exp(dg_kcal / RT) * 1e6), 1)


def analyze_ligand(name, data, rec, rec_xyz, box):
    runs = data["runs"]
    best_models = {s: read_pdbqt_models(ROOT / r["poses_file"])[0] for s, r in runs.items()}
    seeds = sorted(best_models)
    best_seed = min(runs, key=lambda s: runs[s]["affinities_kcal_per_mol"][0])
    best = best_models[best_seed]
    best_aff = runs[best_seed]["affinities_kcal_per_mol"][0]
    all_best = [runs[s]["affinities_kcal_per_mol"][0] for s in seeds]
    pair_rmsd = {f"{a} vs {b}": round(pose_rmsd(best_models[a], best_models[b]), 3)
                 for i, a in enumerate(seeds) for b in seeds[i + 1:]}

    lig = heavy(best)
    lig_xyz = np.array([a[2] for a in lig])
    dmat = np.linalg.norm(rec_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)

    per_res, hbonds = {}, []
    for ri, ratom in enumerate(rec):
        for li, (lname, lelem, _) in enumerate(lig):
            d = float(dmat[ri, li])
            if d > CONTACT_CUTOFF:
                continue
            key = (ratom["resnum"], ratom["resname"])
            prev = per_res.get(key)
            if prev is None or d < prev["min_dist"]:
                per_res[key] = {"min_dist": d, "rec_atom": ratom["name"], "lig_atom": lname}
            if d <= HBOND_CUTOFF and ratom["element"] in POLAR and lelem in POLAR:
                hbonds.append({"residue": f"{ratom['resname']}{ratom['resnum']}",
                               "rec_atom": ratom["name"], "lig_atom": lname,
                               "dist": round(d, 2)})

    order = sorted(per_res, key=lambda k: per_res[k]["min_dist"])
    rows = ["residue\tmin_dist_A\treceptor_atom\tligand_atom"]
    rows += [f"{n}{num}\t{per_res[(num, n)]['min_dist']:.2f}\t"
             f"{per_res[(num, n)]['rec_atom']}\t{per_res[(num, n)]['lig_atom']}"
             for (num, n) in order]
    (RESULTS / f"contacts_{name}.tsv").write_text("\n".join(rows) + "\n")

    lm = {}
    for label, (num, aname) in LANDMARKS.items():
        hit = [a for a in rec if a["resnum"] == num and a["name"] == aname]
        if hit:
            lm[label] = round(float(np.linalg.norm(lig_xyz - hit[0]["xyz"], axis=1).min()), 2)

    (ROOT / "docking" / f"{name}_best_pose.pdb").write_text(
        "\n".join(pose_pdb_lines(best)) + "\nEND\n")
    rec_lines = [l for l in RECEPTOR.read_text().splitlines()
                 if l[:6] in ("ATOM  ", "HETATM")]
    (ROOT / "docking" / f"complex_{name}.pdb").write_text(
        "\n".join(rec_lines) + "\nTER\n"
        + "\n".join(pose_pdb_lines(best, serial_start=len(rec_lines) + 2)) + "\nEND\n")

    # запас лучшей позы до граней бокса: если он мал, бокс поставлен неудачно
    center = np.array(box["center"])
    half = np.array(box["size"]) / 2
    margin = round(float((half - np.abs(lig_xyz - center).max(axis=0)).min()), 2)

    return {
        "best": {"seed": best_seed, "affinity_kcal_per_mol": best_aff,
                 "estimated_Kd_uM": kd_micromolar(best_aff),
                 "pose_file": runs[best_seed]["poses_file"],
                 "min_margin_to_box_face_A": margin},
        "reproducibility": {
            "best_affinity_per_seed": dict(zip(seeds, all_best)),
            "mean": round(float(np.mean(all_best)), 3),
            "sd": round(float(np.std(all_best, ddof=1)), 3),
            "estimated_Kd_uM_from_mean": kd_micromolar(float(np.mean(all_best))),
            "heavy_atom_rmsd_between_best_poses_A": pair_rmsd,
        },
        "n_contact_residues": len(per_res),
        "contact_residues": [f"{n}{num}" for (num, n) in order],
        "hydrogen_bonds": sorted(hbonds, key=lambda h: h["dist"]),
        "distances_to_channel_landmarks_A": lm,
    }, rows


def main() -> int:
    RESULTS.mkdir(exist_ok=True)
    scores = json.loads(SCORES.read_text())
    rec = read_receptor(RECEPTOR)
    rec_xyz = np.array([a["xyz"] for a in rec])

    aff_rows = ["ligand\tseed\tmode\taffinity_kcal_per_mol\tinter\tintra\ttorsion"]
    analysis = {"settings": scores["settings"], "ligands": {}}

    for name, data in scores["ligands"].items():
        for seed, run in data["runs"].items():
            for i, t in enumerate(run["energy_terms"], start=1):
                aff_rows.append(f"{name}\t{seed}\t{i}\t{t[0]:.3f}\t{t[1]:.3f}\t"
                                f"{t[2]:.3f}\t{t[3]:.3f}")
        res, contact_rows = analyze_ligand(name, data, rec, rec_xyz,
                                           scores["settings"])
        analysis["ligands"][name] = res

        print(f"\n######## {name} ########")
        print(f"лучшая поза: seed {res['best']['seed']}, "
              f"{res['best']['affinity_kcal_per_mol']:.2f} ккал/моль, "
              f"Kd ~ {res['best']['estimated_Kd_uM']} мкМ, "
              f"запас до грани бокса {res['best']['min_margin_to_box_face_A']} A")
        rp = res["reproducibility"]
        print(f"по seed: {list(rp['best_affinity_per_seed'].values())}  "
              f"среднее {rp['mean']}, sd {rp['sd']}")
        print(f"RMSD между лучшими позами разных seed: "
              f"{rp['heavy_atom_rmsd_between_best_poses_A']}")
        print("\n".join(contact_rows))
        print("водородные связи (<= 3.5 A):")
        for h in res["hydrogen_bonds"]:
            print(f"  {h['residue']} {h['rec_atom']} ... {h['lig_atom']}  {h['dist']} A")
        print("расстояния до реперов канала:")
        for k, v in res["distances_to_channel_landmarks_A"].items():
            print(f"  {k}: {v} A")

    (RESULTS / "affinities.tsv").write_text("\n".join(aff_rows) + "\n")
    (RESULTS / "analysis.json").write_text(
        json.dumps(analysis, indent=2, ensure_ascii=False) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
