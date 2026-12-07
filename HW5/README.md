# Домашнее задание № 5. Сравнение структур ESMFold и AlphaFold2

**Фиткулин Ильдар Ринатович**

Исходная последовательность — 100 аминокислот. В обоих предсказаниях
использована одна цепь A. [Последовательность в FASTA](./sequence.fasta)

## Предсказания

| Метод | Выполненный ноутбук | Модель для сравнения | Средний pLDDT по Cα | pTM модели |
| --- | --- | --- | ---: | ---: |
| ESMFold v1 | [ESMFold.ipynb](./ESMFold.ipynb) | [PDB](./results/esmfold/ptm0.572_r3_default.pdb) | 67,94 | 0,572 |
| AlphaFold2 pTM | [AlphaFold2.ipynb](./AlphaFold2.ipynb) | [PDB, rank 001](./results/alphafold2/hw5_alphafold2_e16e6_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb) | 92,35 | 0,785 |

Оба ноутбука ColabFold выполнены в Google Colab с тремя рециклами. Для
ESMFold при сборке OpenFold флаг C++17 заменён на C++20 для совместимости
с PyTorch в Colab. [Результаты ESMFold](./results/esmfold/)

Для AlphaFold2 множественное выравнивание получено через MMseqs2.
Предсказание выполнено без шаблонов и Amber-релаксации. Из пяти моделей
выбрана первая по среднему pLDDT. Значение pTM приведено по журналу расчёта.
[Результаты AlphaFold2](./results/alphafold2/) · [Журнал](./results/alphafold2/log.txt)

## Выравнивание TM-align

В веб-версию TM-align первым загружен PDB ESMFold, вторым — PDB AlphaFold2.
В каждом входном файле одна модель с цепью A из 100 остатков.
[Выдача сервера](./results/tmalign/result.html) · [Текст выравнивания](./results/tmalign/alignment.txt) · [Все файлы сервера](./results/tmalign/)

| Метрика | Значение |
| --- | ---: |
| Выровнено остатков | 88 из 100 |
| RMSD выровненных Cα | 1,94 Å |
| TM-score относительно ESMFold | 0,73619 |
| TM-score относительно AlphaFold2 | 0,73619 |
| Одинаковые аминокислоты в парах структурного выравнивания | 80 из 88 (90,9%) |

В PyMOL ESMFold показан синим, AlphaFold2 — оранжевым.
[Сессия PyMOL](./results/visualization/alignment.pse) · [Снимок окна PyMOL](./results/visualization/pymol-screenshot.png) · [Изображение наложения](./results/visualization/alignment.png)

## Вывод

Общая укладка двух моделей похожа. В позициях 1–79 TM-align сопоставил
остатки с одинаковыми номерами, и в 77 из этих пар расстояние между Cα
меньше 5 Å. Основные расхождения приходятся на C-конец (остатки 80–100).
Здесь в выравнивании появляются пропуски и пары остатков с разными номерами.
Эти пары объясняют, почему идентичность структурного выравнивания ниже
100% при одной и той же исходной последовательности.
