# 本地运行指南：Stage 06（平台上的相对泥沙浓度）

全部命令在 macOS「终端」里依次运行。每一步结束后再进行下一步。

## 0. 准备（每次打开新终端都要做）

```bash
cd /Users/benthosyy/Desktop/NEXRAD/SiltShuffle
source /Users/benthosyy/Desktop/NEXRAD/nexrad-downloader/.venv/bin/activate
unset PROJ_LIB PROJ_DATA
```

## 1. 合成测试（几秒）

```bash
python -m unittest discover -s SiltShuffle_stage06 -p 'test_*.py'
```

最后应打印 `Ran 11 tests` 和 `OK`。这些测试只校验代码（平行条带上的闭式解、和 Stage 05 表的核对规则），
不用项目数据。

## 2. 计算（约 3 到 5 分钟，需要约 4 GB 空闲内存）

```bash
python SiltShuffle_stage06/concentration.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --check-run results/05_deposition_20261202_local \
    --out results/06_concentration_20261203_local
```

`--check-run` 是 12 月 2 日通过回归检查的 Stage 05 运行文件夹，不用重跑那 9 分钟的检查。脚本会先核对输入和代码的
SHA-256，再把重建的距离场和岛屿与那个文件夹里的 1 m 栅格逐格比对。算完后、写文件前，它还要和已提交的 Stage 05
表核对 54 个值（平均值和 C < 0.05、0.1、0.2 的面积比例），任何一步不一致都会停下并说明原因。

屏幕上每个算例一行，每行开头是 `[ 秒数 s]`。其中三行（主算例 w_s = 1.0 × 10⁻⁴ m/s，依次是 3 m、5 m (b)、
5 m (a)）在秒数之后应为：

```
(b) w_s 1.0e-4: L_D 38.5 m, mean C 0.318, median 0.223, C < 0.1 on 33.97 % of the platform, half of the deposition within 18.1 m
(b) w_s 1.0e-4: L_D 49.2 m, mean C 0.317, median 0.219, C < 0.1 on 33.89 % of the platform, half of the deposition within 23.3 m
(a) w_s 1.0e-4: L_D 38.5 m, mean C 0.266, median 0.144, C < 0.1 on 43.51 % of the platform, half of the deposition within 19.4 m
```

最后两行应为：

```
Stage 05: 54 values (mean and shares below 0.05, 0.1, 0.2) reproduced
done
```

## 3. 出图（约 20 秒）

```bash
python SiltShuffle_stage06/plot_concentration.py --run results/06_concentration_20261203_local
open results/06_concentration_20261203_local/fig*.png
```

应有四张图：fig1 浓度地图，fig2 浓度在平台上的分布，fig3 预测沉积随离岸距离的分配，fig4 各岛的平均浓度。

## 4. 和 Claude 的 replica 逐项比对

```bash
python SiltShuffle_stage06/compare_stage06.py results/06_concentration_20261203_claude results/06_concentration_20261203_local
```

应打印 `ALL MATCH: 2241 rows compared`。若有差异，它会列出是哪一项，把输出发给 Claude 即可。

## 5. 生成报告

```bash
python SiltShuffle_stage06/build_stage06_report.py \
    --run results/06_concentration_20261203_local \
    --replica results/06_concentration_20261203_claude \
    --out reports/stage06_concentration
```

它先核对五件事，任何一件不满足都不写文件：本地运行是用现在的代码做的；它依托的回归检查通过并且比对过 1 m 栅格；
它复现了现在已提交的 Stage 05 表；图不比表旧；本地运行和 replica 一致。通过后把表、图和 `concentration_summary.json`
复制到 `reports/stage06_concentration/`，并写出 `provenance.json`。`findings.md` 是手写的，不会被覆盖。

## 常见问题

- 报 PROJ 或 proj.db 错误：确认第 0 步的 `unset PROJ_LIB PROJ_DATA` 已运行。
- 报 MemoryError，或电脑明显变卡：关掉其他占内存的程序后重跑。
- 第 2 步提示 SHA-256 不同：输入或 `bookkeeping.py` 等文件在 12 月 2 日的回归检查之后有改动，需要先按
  `SiltShuffle_stage05/RUN_LOCAL.md` 第 2 步重跑回归检查。
- 第 5 步提示 `has changed since the run`：第 2 步之后代码或 Stage 05 的表有改动，重跑第 2、3 步。
- 第 5 步提示 figures older than the tables：重跑第 3 步。
