# Домашнее задание 5: предсказание и выравнивание третичных структур
Анисимов Кирилл Сергеевич, гр. 23214

## 1. Исходные данные и программы
**Последовательность** (100 а.о., `data/sequence.fasta`):
```
MALEQALQAARQGELDVLRSLHAAGLLGPSLRDPLDALPVHHAARAGKLHCLRFLVEEAALPAAARARNGATPAHDASATGHLACLQWLLSQGGCRVQDK
```

| Этап | Программа | Ссылка |
|---|---|---|
| Предсказатель 1 | **RoseTTAFold2** (ColabFold notebook, веса `RF2_apr23`) | https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/RoseTTAFold2.ipynb |
| Предсказатель 2 | **OpenFold** (веса OpenFold, режим monomer) | https://colab.research.google.com/github/aqlaboratory/openfold/blob/main/notebooks/OpenFold.ipynb |
| Выравниватель | **TM-align**, веб-версия | https://zhanggroup.org/TM-align/ |
| Визуализация | PyMOL (open-source 3.2) | |

## 2. Структура репозитория
| Путь | Содержимое |
|---|---|
| `notebooks/RoseTTAFold2.ipynb`, `notebooks/OpenFold.ipynb` | выполненные ноутбуки Colab с выводом |
| `predictions/rf2.pdb` | модель RoseTTAFold2 (chain A, 100 а.о., pLDDT в B-factor) |
| `predictions/openfold.pdb` | модель OpenFold после AMBER-релаксации (chain A, 100 а.о., с атомами H) |
| `predictions/rf2_output/` | полная выдача RoseTTAFold2: `settings.txt`, `.npz` (pLDDT/PAE/дистограмма), MSA MMseqs2 |
| `predictions/openfold_output/` | полная выдача OpenFold: `selected_prediction.pdb`, `predicted_aligned_error.json` |
| `tmalign/web/` | полная выдача веб-сервера TM-align (job `1796707121202339`) |
| `tmalign/local/` | контрольный локальный прогон TM-align (исходник с zhanggroup.org): вывод, матрица поворота, файлы `TM_sup*` |
| `pymol/alignment_RF2_vs_OpenFold.pse` | сессия PyMOL |
| `pymol/superposition_RF2_A__OpenFold_B.pdb` | суперпозиция: chain A = RoseTTAFold2, chain B = OpenFold |
| `screenshots/alignment_view{1,2,3}.png` | раскрашенное выравнивание с трёх ракурсов |
| `scripts/` | сборка суперпозиции, раскраска и рендер (`render_alignment.py`, `run_all.sh`) |

### Выдача веб-сервера TM-align (`tmalign/web/`)
| Файл | Что это |
|---|---|
| `job_submitted.html`, `result.html` | страница постановки задачи и страница результата |
| `tmalign_web_output.txt` | текстовая выдача программы (метрики и выравнивание) |
| `A…pdb`, `B…pdb` | загруженные структуры 1 (rf2.pdb) и 2 (openfold.pdb) |
| `C…pdb`, `D…pdb` | суперпозиция Cα-трасс: выровненные участки / вся цепь (RasMol-скрипт + PDB) |
| `E…pdb`, `F…pdb`, `G…pdb` | полноатомная суперпозиция: выровненные участки / вся цепь / с лигандами и растворителем |

## 3. Как получены предсказания
Оба ноутбука в текущем Colab (Python 3.12, свежий PyTorch) **не запускаются без правок**. Все исправления сохранены отдельными ячейками в `.ipynb`.

**RoseTTAFold2**: GPU не выделен, расчёт шёл на CPU.
- `pip install --no-dependencies torchdata==0.9.0`: библиотеке `dgl` нужен модуль `torchdata.datapipes`.
- Импорт `dgl.graphbolt` сделан некритичным: нет сборки под PyTorch 2.9, а для RF2 он не нужен.
- Веса `RF2_apr23` скачаны вручную: фоновая загрузка прервалась.
- CPU-патч: заглушки для функций `torch.cuda.*` и NVTX, расчёт в float32 вместо half-точности (в коде помечено «GPU ONLY»).
- Параметры (`predictions/rf2_output/settings.txt`): MSA MMseqs2 (unpaired, N=611), 6 рециклов, 1 модель, seed 0.

**OpenFold**: Tesla T4 GPU.
- PyTorch переустановлен на `2.5.1+cu124`: установленный по умолчанию был собран под CUDA 13.2 и несовместим с `nvcc` 12.5.
- Пакет OpenFold (коммит `1ffd197`) собран с `--no-build-isolation`.
- Файл `stereo_chemical_props.txt` взят из зеркала (Uni-Fold): исходный сервер отвечает 403.
- Параметры: режим `monomer`, веса `OpenFold`, MSA jackhmmer (UniRef90, small BFD, MGnify), 3 рецикла, 5 моделей (`finetuning_3/4/5`, `finetuning_ptm_2`, `finetuning_no_templ_ptm_1`). Лучшая модель выбрана по pLDDT, затем AMBER-релаксация.
- В ноутбуке остались ячейки CPU-патчей (`attention patch`, `kernel patch`) от попытки запуска без GPU. В финальном прогоне на T4 они не выполнялись: номер выполнения пуст, вывод сохранён от прежнего сеанса.

## 4. Выравнивание TM-align (rf2.pdb → openfold.pdb, Chain A против Chain A)
| Метрика | Значение |
|---|---|
| Длина цепей | 100 / 100 |
| Aligned length | **100** |
| RMSD | **0.50 Å** |
| Seq_ID (n_identical/n_aligned) | 1.000 |
| TM-score (норм. по RF2) | **0.98558** |
| TM-score (норм. по OpenFold) | **0.98558** |

Все 100 пар остатков выровнены с d < 5 Å (`:` по всей длине), без гэпов. Локальный прогон TM-align дал те же значения. Координаты суперпозиции веб-сервера (`F…pdb`) совпадают с `pymol/superposition_RF2_A__OpenFold_B.pdb` с отклонением 0.000 Å по всем Cα.

## 5. Визуализация
Сессия `pymol/alignment_RF2_vs_OpenFold.pse` построена по суперпозиции TM-align. Раскраска по цепям исходных структур:
- **chain A (RoseTTAFold2): синий (marine)**;
- **chain B (OpenFold): оранжевый**.

![view1](screenshots/alignment_view1.png)

Воспроизведение: `TMALIGN=/path/to/TMalign PY=/path/to/python scripts/run_all.sh`.

## 6. Выводы
1. **Предсказания практически совпадают.** TM-score = 0.986 (максимум 1; > 0.5 означает одинаковую укладку), RMSD = 0.50 Å по всем 100 Cα. Это расхождение на уровне точности экспериментальных структур. Выравнивание тривиальное: 100/100 остатков без гэпов.
2. **Вторичная структура идентична (100/100 позиций по DSS в PyMOL).** Оба инструмента предсказывают 3 повтора «спираль-поворот-спираль», соединённых длинными петлями: α 2–12, 15–24, 39–46, 49–59, 73–80, 83–92. Такая укладка и мотивы `…TPAHDAS…GHL…` указывают на домен анкириновых повторов.
3. **Расхождения есть только на C-конце.** Среднее расстояние между Cα 0.31 Å (медиана 0.21 Å). Отклонения > 1 Å только у остатков 93–94 и 97–100 (максимум 3.4 Å на последнем остатке). По ядру (остатки 5–95) RMSD 0.29 Å. Эти же остатки обе программы оценивают с низкой уверенностью (pLDDT < 70: RF2 93–100, OpenFold 97–100). Значит, расхождение касается подвижного неструктурированного хвоста, а не укладки.
4. **Обе модели уверенные:** средний pLDDT 89.3 (RoseTTAFold2) и 93.2 (OpenFold). Инструменты разные по архитектуре (трёхтрековая сеть с SE(3)-трансформером против реимплементации AlphaFold2) и по источнику MSA (MMseqs2 против jackhmmer). Их совпадение говорит о том, что предсказанная укладка надёжна.
