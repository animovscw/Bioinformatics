# Домашнее задание 5: предсказание и выравнивание третичных структур
Анисимов Кирилл Сергеевич, гр. 23214

## 1. Исходные данные и программы
**Последовательность** (100 а.о., `data/sequence.fasta`):
```
MALEQALQAARQGELDVLRSLHAAGLLGPSLRDPLDALPVHHAARAGKLHCLRFLVEEAALPAAARARNGATPAHDASATGHLACLQWLLSQGGCRVQDK
```

| Этап | Программа | Ссылка |
|---|---|---|
| Предсказатель 1 | RoseTTAFold2 (ColabFold) | https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/RoseTTAFold2.ipynb |
| Предсказатель 2 | OpenFold | https://colab.research.google.com/github/aqlaboratory/openfold/blob/main/notebooks/OpenFold.ipynb |
| Выравниватель | TM-align (веб-версия) | https://zhanggroup.org/TM-align/ |
| Визуализация | PyMOL (open-source 3.2) + RCSB Mol* 3D View | https://www.rcsb.org/3d-view/ |

## 2. Структура репозитория
| Путь | Содержимое |
|---|---|
| `notebooks/RoseTTAFold2.ipynb`, `notebooks/OpenFold.ipynb` | выполненные ноутбуки Colab с выводом |
| `predictions/rf2.pdb`, `predictions/openfold.pdb` | предсказанные структуры (лучшая модель каждого инструмента) |
| `tmalign/web/` | полная выдача веб-сервера TM-align: HTML-страница результата, выравнивание, матрица поворота, файлы суперпозиции |
| `tmalign/local/` | контрольный локальный прогон TM-align (тот же алгоритм, исходник с zhanggroup.org) |
| `pymol/alignment_RF2_vs_OpenFold.pse` | сессия PyMOL |
| `pymol/superposition_RF2_A__OpenFold_B.pdb` | суперпозиция: chain A = RoseTTAFold2, chain B = OpenFold |
| `screenshots/` | снимки раскрашенного выравнивания (PyMOL и RCSB 3D View) |
| `scripts/` | скрипты сборки суперпозиции и рендера |

## 3. Выравнивание (TM-align, Chain A против Chain A)
Параметры: структура 1 — RoseTTAFold2, структура 2 — OpenFold, Assembly 1, Chain A.

| Метрика | Значение |
|---|---|
| Aligned length | _TBD_ |
| RMSD, Å | _TBD_ |
| Seq_ID | _TBD_ |
| TM-score (норм. по RF2) | _TBD_ |
| TM-score (норм. по OpenFold) | _TBD_ |

## 4. Визуализация
Раскраска по цепям: **chain A (RoseTTAFold2): синий (marine)**, **chain B (OpenFold): оранжевый**.
Воспроизведение: `TMALIGN=/path/to/TMalign PY=/path/to/python scripts/run_all.sh`.

## 5. Выводы
_TBD_
