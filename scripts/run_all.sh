#!/usr/bin/env bash
# Локальный контрольный прогон TM-align + рендер PyMOL.
# Требует: predictions/rf2.pdb, predictions/openfold.pdb;
#          TMALIGN — путь к бинарнику, собранному из https://zhanggroup.org/TM-align/TMalign.cpp
#          PY — python с установленным pymol-open-source
set -euo pipefail
cd "$(dirname "$0")/.."
TMALIGN=${TMALIGN:-TMalign}
PY=${PY:-python3}
mkdir -p tmalign/local logs
"$TMALIGN" predictions/rf2.pdb predictions/openfold.pdb \
    -m tmalign/local/matrix.txt -o tmalign/local/TM_sup \
    | tee tmalign/local/tmalign_output.txt
# матрица с веб-сервера приоритетна, если сохранена
MATRIX=tmalign/local/matrix.txt
[ -s tmalign/web/matrix.txt ] && MATRIX=tmalign/web/matrix.txt
QT_QPA_PLATFORM=offscreen "$PY" scripts/render_alignment.py \
    predictions/rf2.pdb predictions/openfold.pdb "$MATRIX" pymol 2>&1 | tee logs/render.log
