# 本地运行指南：Stage 07（全湿地一个 L 和逐处 L 的比较，3 m 网络）

全部命令在 macOS「终端」里依次运行。每一步结束后再进行下一步。

## 0. 准备（每次打开新终端都要做）

```bash
cd /Users/benthosyy/Desktop/NEXRAD/SiltShuffle
source /Users/benthosyy/Desktop/NEXRAD/nexrad-downloader/.venv/bin/activate
unset PROJ_LIB PROJ_DATA
```

## 1. 合成测试（几秒）

```bash
python -m unittest discover -s SiltShuffle_stage07 -p 'test_*.py'
```

最后应打印 `Ran 28 tests` 和 `OK`。这些测试只校验代码，不用项目数据：条带（L = 半宽）、圆（L = 半径）、
矩形（中线和四条角平分线，正放和转 17°、31°）、岸对着高地边（射线停在台地边界）、射线和内切圆遇到非台地
地面、不规则形状上快速算法和逐步参照走法的一致、统计量和 Stage 06 的核对，以及比对规则本身。

## 2. 计算（Mac 上约 7 分钟，云端 14 分钟；需要约 5 GB 空闲内存）

```bash
python SiltShuffle_stage07/local_basin_length.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --check-run results/05_deposition_20261202_local \
    --out results/07_local_basin_length_20261203_local
```

`--check-run` 还是 12 月 2 日通过回归检查的 Stage 05 运行文件夹。脚本先核对输入和代码的 SHA-256，把重建的
距离场和岛屿与那个文件夹里的 1 m 栅格逐格比对，再和已提交的 Stage 06 表核对 114 个值。写文件之前它还要确认：
把全湿地的 L 代入逐处 L 的例程，得到的就是 Single L 的 136 个值。任何一步不一致都会停下并说明原因。

屏幕上每行开头是 `[ 秒数 s]`。秒数之后，下面这些行应当一致（最慢的一步是内切圆，约占一半时间，期间没有输出）：

```
A = 1490.10 ha; P = 181.67 km (polyline); single L = A/P = 82.02 m
Stage 06: 114 values of the 3 m network at w_s = 1e-4, 1.4e-4, 2e-4 m/s reproduced
36.98 % of the platform is farther than the single L from a supply bank; 32.08 % on islands of at least 100 ha
1 m grid: 15,098,053 platform cells (14,900,946 original); 1,243,308 supply-bank pieces
rays: 97.96 % end at a divide (37.08 % where the other bank lies beside the ray), 2.04 % at the edge of the platform
discs: radius below the ray length less 0.5 m on 0.002 % of the 1 m cells
reference walk, same rule on 50,004 cells: mean C 0.3184 (main rule on the same cells 0.3183); L within 0.5 m on 99.70 %
reference walk, 5 m rule on 50,004 cells: mean C 0.3130 (main rule on the same cells 0.3183); L within 0.5 m on 89.06 %
tolerance 0.25 m: mean C 0.3146, median 0.2451 (main, 0.5 m: 0.3187, 0.2485)
tolerance 1 m: mean C 0.3243, median 0.2531 (main, 0.5 m: 0.3187, 0.2485)
peaks: 7,356 (6,606 interior), mean 81.1 m (interior 80.0 m); divide line 495.6 km, length-weighted mean 64.8 m, median 45.9 m; between banks that face each other 117.3 km, mean 73.7 m; single L 82.0 m
local_L_ray: L mean 121.5 m, median 100.7 m, harmonic mean 51.9 m; above the single L on 58.7 % of the platform
local_L_disc: L mean 185.0 m, median 166.6 m, harmonic mean 97.8 m; above the single L on 80.5 % of the platform
single_L, w_s 1.0e-4: mean C 0.318, median 0.223, C < 0.2 on 47.5 %, beyond the single L: mean 0.040 (large islands 0.037)
local_L_ray, w_s 1.0e-4: mean C 0.319, median 0.249, C < 0.2 on 36.8 %, beyond the single L: mean 0.209 (large islands 0.213)
local_L_disc, w_s 1.0e-4: mean C 0.478, median 0.445, C < 0.2 on 8.1 %, beyond the single L: mean 0.311 (large islands 0.320)
```

（`w_s 0.5e-4` 和 `1.5e-4` 各还有三行。）最后两行应为：

```
Local L routines with a uniform L: 136 Single L values returned
done
```

## 3. 出图（约 1 分钟）

```bash
python SiltShuffle_stage07/plot_local_basin_length.py --run results/07_local_basin_length_20261203_local
open results/07_local_basin_length_20261203_local/fig*.png
```

应有五张图：fig1 三张浓度地图（Single L、Local L 射线、Local L 最大内切圆），fig2 浓度分布和三个沉降速度下的
平均值，fig3 预测沉积随离岸距离的分配，fig4 逐处 L 的地图、分布和分水线上的离岸距离，fig5 各岛的平均浓度。

## 4. 和 Claude 的 replica 逐项比对

Stage 07 有两个 Claude 的运行文件夹，都在 Linux 上做：

- `results/07_local_basin_length_20261203_claude_same_inputs`：replica，读的是和本地运行完全相同的两个输入文件
  （文件夹里的 `inputs.json` 记着它们的 SHA-256）。它必须和本地运行一致。
- `results/07_local_basin_length_20261203_claude`：另一版几何，即 Stage 04 到 06 的 replica 用的、从 Stage 01 PDF
  恢复的几何。它和本地几何相差不到 0.03 mm。距离感觉不到这点差别，但个别射线的终点会变，所以这一份只记录差异，
  不要求一致。

```bash
python SiltShuffle_stage07/compare_stage07.py results/07_local_basin_length_20261203_claude_same_inputs results/07_local_basin_length_20261203_local
```

应打印 `ALL MATCH: 2525 rows compared (11 tables).`。若有差异，它会列出是哪一项，把输出发给 Claude 即可。
规则和前几个阶段一样（相对容差 1e-5），只有一处例外：`ray_checks.csv` 里参照走法和快速走法之差的第 99 百分位
（约 0.15 m，小于射线终点的定位精度 0.25 m）在不同平台上会差约 1 mm，这一项按 0.01 m 比。

想看另一版几何的差异，可以再跑（会列出 17 项并以"differences"结束，这是预期的）：

```bash
python SiltShuffle_stage07/compare_stage07.py results/07_local_basin_length_20261203_claude results/07_local_basin_length_20261203_local
```

## 5. 生成报告

```bash
python SiltShuffle_stage07/build_stage07_report.py \
    --run results/07_local_basin_length_20261203_local \
    --replica results/07_local_basin_length_20261203_claude_same_inputs \
    --other-geometry results/07_local_basin_length_20261203_claude \
    --out reports/stage07_local_basin_length
```

它先核对几件事，任何一件不满足都不写文件：本地运行是用现在的代码做的；它依托的回归检查通过并且比对过 1 m
栅格；它复现了现在已提交的 Stage 06 表；全域 L 代入逐处 L 例程的核对通过；每条射线都有终点；图不比表旧；
本地运行和 replica 一致，并且 replica 读的就是本地运行的两个输入文件。屏幕上应依次出现：

```
replica: 2525 rows compared with results/07_local_basin_length_20261203_claude_same_inputs: ALL MATCH
replica: read the same two input files as the record run (SHA-256)
other geometry: 2525 rows compared with results/07_local_basin_length_20261203_claude: 17 values differ by more than 1e-05 (recorded, not required to agree)
```

接着是那 17 项的清单，最后一行是 `Wrote reports/stage07_local_basin_length: 11 tables, 5 figures, ...`。它把 11 张表、
5 张图和 `local_basin_length_summary.json` 复制到 `reports/stage07_local_basin_length/`，并写出 `provenance.json`
（其中 `other_geometry_check` 记着那 17 项）。`findings.md` 是手写的，不会被覆盖。

## 常见问题

- 报 PROJ 或 proj.db 错误：确认第 0 步的 `unset PROJ_LIB PROJ_DATA` 已运行。
- 报 MemoryError，或电脑明显变卡：关掉其他占内存的程序后重跑。
- 第 2 步提示 SHA-256 不同：输入或 `bookkeeping.py` 等文件在 12 月 2 日的回归检查之后有改动，需要先按
  `SiltShuffle_stage05/RUN_LOCAL.md` 第 2 步重跑回归检查。
- 第 2 步提示 `Stage 06 values are not reproduced`：`reports/stage06_concentration/metrics.csv` 不是已提交的版本，
  用 `git status` 和 `git diff` 查看。
- 第 5 步提示 `has changed since the run`：第 2 步之后 `local_basin_length.py`、`transects.py` 或 Stage 06 的表有改动，
  重跑第 2、3 步。只改 `compare_stage07.py`、`build_stage07_report.py`、测试或文档不需要重跑。
- 第 5 步提示 `names other input files`：replica 读的不是本地运行的输入文件，把输出发给 Claude。
- 第 5 步提示 figures older than the tables：重跑第 3 步。
