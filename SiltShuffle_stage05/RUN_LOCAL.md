# 本地运行指南：Stage 05（回归检查 + 全沼泽沉积长度 + 报告）

全部命令在 macOS「终端」里依次运行。每一步结束后再进行下一步。

## 0. 准备（每次打开新终端都要做）

```bash
cd /Users/benthosyy/Desktop/NEXRAD/SiltShuffle
source /Users/benthosyy/Desktop/NEXRAD/nexrad-downloader/.venv/bin/activate
unset PROJ_LIB PROJ_DATA
```

## 1. 合成测试（几秒）

```bash
python -m unittest discover -s SiltShuffle_stage05 -p 'test_*.py'
```

最后应打印 `Ran 17 tests` 和 `OK`。这些测试只校验代码（平行条带、桥接规则、阈值计数、运行守卫、
和 Stage 04 的逐格对比），不用项目数据。

## 2. 回归检查（约 9 分钟，需要约 4 GB 空闲内存）

12 月 2 日已在 `results/05_deposition_20261202_local` 里运行并通过。只要两个输入文件和
`bookkeeping.py`、`width_pruning.py`、`closure_per_island.py`、`make_boundaries.py` 没有改动，就不用重跑：
第 3 步会逐项核对 SHA-256，不一致时会停下并说明原因。需要重跑时用：

```bash
python SiltShuffle_stage05/check_stage04.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --reference-run results/04_closure_20261201_local_v2 \
    --out results/05_deposition_20261202_local
```

它用 Stage 05 重写的簿记把 Stage 04 完整重算一遍，然后做三项比对。结束时应打印：

```
tables: 148 rows compared with reports/stage04_closure: ALL MATCH
grid grid_w3_distance_m.tif: 39,227,811 cells, identical
grid grid_w3_island.tif: 39,227,811 cells, identical
grid grid_w5_distance_m.tif: 39,227,811 cells, identical
grid grid_w5_island.tif: 39,227,811 cells, identical
pooled mask w3: d* = 63.8766 m, 0 cells differ from the threshold mask
pooled mask w5: d* = 82.2611 m, 0 cells differ from the threshold mask
PASS: wrote results/05_deposition_20261202_local/stage04_check.json
```

如果最后一行是 `FAIL`，把屏幕输出发给 Claude，不要继续。

## 3. 完整运行（约 4 分钟）

```bash
python SiltShuffle_stage05/deposition_length.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --out results/05_deposition_20261202_local
```

`--geometry`、`--boundaries`、`--out` 必须和第 2 步完全相同。不写 `--points` 就是完整运行，会覆盖同一文件夹里
12 月 2 日中心算例的表。屏幕上每个算例一行，其中六行应为：

```
b_ws1.4_q0.1: d_q 63.4 m, low 46.71 %, patches >= 100 m2 43, largest 196.8 ha
b_ws1.4_q0.1 against the per-island power law: same low-supply label on 89.4 % of the platform, same class on 74.7 %
b_ws1.4_q0.1: d_q 80.9 m, low 47.06 %, patches >= 100 m2 27, largest 196.2 ha
b_ws1.4_q0.1 against the per-island power law: same low-supply label on 89.2 % of the platform, same class on 75.4 %
a_ws1.4_q0.1: d_q 63.4 m, low 55.75 %, patches >= 100 m2 22, largest 224.3 ha
a_ws1.4_q0.1 against the per-island power law: same low-supply label on 87.3 % of the platform, same class on 68.9 %
```

依次是 3 m、5 m (b)、5 m (a)。最后一行是 `done`。

## 4. 出图（约 30 秒）

```bash
python SiltShuffle_stage05/plot_deposition_length.py --run results/05_deposition_20261202_local
open results/05_deposition_20261202_local/fig*.png
```

应有 fig1 到 fig5 五张图。fig5 是和 Stage 04 的对比。

## 5. 和 Claude 的 replica 逐项比对

```bash
python SiltShuffle_stage05/compare_stage05.py results/05_deposition_20261202_claude_full results/05_deposition_20261202_local
```

应打印 `ALL MATCH: 2455 rows compared`。若有差异，它会列出是哪一项，把输出发给 Claude 即可。

## 6. 生成报告

```bash
python SiltShuffle_stage05/build_stage05_report.py \
    --run results/05_deposition_20261202_local \
    --replica results/05_deposition_20261202_claude_full \
    --out reports/stage05_deposition_length
```

它先核对四件事，任何一件不满足都不写文件：本地运行是用现在的代码做的完整运行；回归检查通过并且比对过
1 m 栅格；图不比表旧；本地运行和 replica 一致。通过后把表、图、`deposition_summary.json`、`stage04_check.json`
复制到 `reports/stage05_deposition_length/`，并写出 `provenance.json`。`findings.md` 是手写的，不会被覆盖。

## 常见问题

- 报 PROJ 或 proj.db 错误：确认第 0 步的 `unset PROJ_LIB PROJ_DATA` 已运行。
- 报 MemoryError，或电脑明显变卡：关掉其他占内存的程序后重跑。
- 报 ModuleNotFoundError：`pip install -r SiltShuffle_stage05/requirements.txt`。
- 第 3 步提示 SHA-256 不同：说明第 2 步之后输入或 `bookkeeping.py` 等文件有改动，重跑第 2 步即可。
- 第 6 步提示 `has changed since the run`：第 3 步之后 `deposition_length.py` 有改动，重跑第 3、4 步。
- 第 6 步提示 figures older than the tables：重跑第 4 步。
