#!/usr/bin/env bash
# Полный пересчёт домашнего задания 6 с нуля.
#
#   bash scripts/run_all.sh
#
# Окружение (один раз):
#   python3 -m venv .venv
#   .venv/bin/pip install -r requirements.txt
set -euo pipefail

cd "$(dirname "$0")/.."
PY=${PY:-.venv/bin/python}
PYMOL=${PYMOL:-.venv/bin/pymol}

# 0. исходная структура (если её нет в data/)
if [[ ! -f data/5F19.pdb ]]; then
  curl -sS -o data/5F19.pdb https://files.rcsb.org/download/5F19.pdb
fi

NAKB=$("$PY" -c "import meeko,pathlib;print(pathlib.Path(meeko.__file__).parent/'data'/'NAKB_templates.json')")

echo "== 1. рецептор: чистка структуры =="
"$PY" scripts/01_prepare_receptor.py

echo "== 2. бокс для докинга =="
"$PY" scripts/02_define_box.py
CENTER=$("$PY" -c "import json;print(' '.join(str(x) for x in json.load(open('docking/box.json'))['center']))")

echo "== 3. рецептор: PDBQT (Meeko) =="
# -d: девять поверхностных остатков с неразрешёнными боковыми цепями
#     (>=17 A от центра бокса, ни одного атома внутри бокса)
"$PY" .venv/bin/mk_prepare_receptor.py \
  --read_pdb receptor/5f19_chainA_clean.pdb \
  -o receptor/5f19_chainA \
  -p receptor/5f19_chainA.pdbqt \
  --write_pdb receptor/5f19_chainA_prepared.pdb \
  --add_templates "$NAKB" \
  --box_size 24 24 24 --box_center $CENTER \
  -v docking/vina_box.txt \
  -d "A:74,81,267,281,428,473,476,486,490"

echo "== 4. лиганды =="
"$PY" scripts/03_prepare_ligands.py

echo "== 5. докинг =="
"$PY" scripts/04_run_docking.py

echo "== 6. анализ =="
"$PY" scripts/05_analyze.py

echo "== 7. визуализация =="
mkdir -p figures pymol
"$PYMOL" -cq scripts/06_render.pml

echo "готово"
