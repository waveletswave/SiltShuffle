# 本地运行指南：Stage 04（边界 + 按岛计算 q 和低供给斑块）

全部命令在 macOS「终端」里依次运行。每一步结束后再进行下一步。

## 0. 准备（每次打开新终端都要做）

```bash
cd /Users/benthosyy/Desktop/NEXRAD/SiltShuffle
source /Users/benthosyy/Desktop/NEXRAD/nexrad-downloader/.venv/bin/activate
unset PROJ_LIB PROJ_DATA
```

第三行用来避开 Homebrew 旧版 PROJ 的冲突（上次 dem.py 报错就是它）。

检查需要的包（只需第一次）：

```bash
python -c "import numpy, scipy, shapely, fiona, rasterio, pyproj, matplotlib; print('ok', shapely.__version__)"
```

打印 `ok 2.x.x` 即可。如果提示缺某个包（ModuleNotFoundError），运行 `pip install 包名`，例如 `pip install pyproj`。

## 1. 重建边界（约 1 分钟）

```bash
python SiltShuffle_stage04/make_boundaries.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --dem data/interim/SC_DEM_2022_2m_mean.tif \
    --out results/04_boundaries_20261201_local
```

结束时打印一段汇总，其中应有 `"domain_islands": 59` 和 `"platform_in_domain_ha": 1490.1`。

## 2. 按岛计算 3 m 和 5 m（约 6 分钟，需要约 4 GB 空闲内存）

```bash
python SiltShuffle_stage04/closure_per_island.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --out results/04_closure_20261201_local_v2
```

屏幕会逐步打印进度。两行关键输出应为：

```
per island: mean q 0.2500, low 0.4642, patches >= 100 m2 91, largest 147.52 ha (21.3 % of low area)
per island: mean q 0.2500, low 0.4642, patches >= 100 m2 66, largest 162.49 ha (23.5 % of low area)
```

最后一行是 `done`。这一版还会写出 1 m 分辨率的栅格（约 150 MB，可在 QGIS 里打开）。

## 3. 出图（约 20 秒）

```bash
python SiltShuffle_stage04/plot_closure.py --run results/04_closure_20261201_local_v2
open results/04_closure_20261201_local_v2/fig*.png
```

## 4. 和 Claude 的结果逐项比对

```bash
python SiltShuffle_stage04/compare_runs.py results/04_boundaries_20261201 results/04_boundaries_20261201_local
python SiltShuffle_stage04/compare_runs.py results/04_closure_20261201_claude_v2 results/04_closure_20261201_local_v2
```

两条命令都打印 `ALL MATCH`，就说明本地运行和 Claude 的运行完全一致。若有差异，它会列出是哪一项，把输出发给 Claude 即可。
第 1 步的边界没有改动，已经跑过的话可以跳过，直接从第 2 步开始。

## 常见问题

- 报 PROJ 或 proj.db 错误：确认第 0 步的 `unset PROJ_LIB PROJ_DATA` 已运行。
- 报 MemoryError，或电脑明显变卡：关掉其他占内存的程序后重跑。
- 报 ModuleNotFoundError：按第 0 步安装缺的包。
