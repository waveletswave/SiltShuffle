# North Inlet 3 m / 5 m 分析复跑

这套脚本读取 SiltShuffle 仓库里的原始平台、Stage 03 沟网和北部区域高差栅格，重算两种沟宽情景。区域比较限于 Central 和 North，固定平台的距离与斑块在 Test area C 计算。运行过程中会另外检查一个理想直岸涨潮输运算例。

## 1. 确认位置

在 Mac「终端」逐段复制命令。脚本和输入文件都在本机。脚本已随仓库提交在 scripts/north_inlet_3m_5m/，无需另行安装。

```bash
cd /Users/benthosyy/Desktop/NEXRAD/SiltShuffle
ls scripts/north_inlet_3m_5m/run.sh
```

应显示该脚本路径。Mac 上的启动器默认找到相邻的 nexrad-downloader Python 环境，并查找 GDAL 的 ogr2ogr。

## 2. 在独立的新目录中重算

```bash
bash scripts/north_inlet_3m_5m/run.sh
```

五个阶段依次是中央岸线、25 个沟段、C 区固定平台、直岸守恒测试和成品核验。终端开头和结尾的 Results 行给出本次输出目录。每次运行都会在 results/north_inlet_3m_5m 下建立新的 run_* 目录，从原始输入重算。保存在该目录下的 run.log 包含环境版本、执行过程和核验输出。最后一行 PASS 标记也会单独写入 PASS.txt。

## 3. 查看结果

同一个终端中执行以下命令。第一行选中最近一次运行的目录。

```bash
run_dir="$(ls -dt "$PWD"/results/north_inlet_3m_5m/run_* | head -n 1)"
cat "$run_dir/PASS.txt"
open "$run_dir/focal/C_central_bank_3m_vs_5m.png"
open "$run_dir/fixed/C_3m_5m_fixed_platform.png"
open "$run_dir"
```

| 核对项目 | 3 m | 5 m |
|---|---:|---:|
| 有脊侧 30.00 m 岸线中保留长度 | 30.00 m | 0 m |
| 对岸 26.17 m 岸线中保留长度 | 26.17 m | 0 m |
| 原始平台像元数 | 7,960,147 | 7,960,147 |
| 候选供沙岸线长度 | 34.56 km | 28.02 km |
| 平均最近供沙距离 | 46.35 m | 55.18 m |
| 最大低供给斑块面积 | 26.59 ha | 32.97 ha |
| 25 个沟段中保留至少一半候选岸线的沟段 | 17 | 7 |
| 7 个一致判为有岸脊的沟段中保留至少一半的沟段 | 5 | 2 |

两组的低供给像元比例均为 46.42%。从 3 m 改到 5 m，11.74 ha 进入低供给类，另有 11.74 ha 移出。详细数字分别在 focal/central_bank_lengths.csv、banks/independent_reaches_3m_5m.csv、fixed/fixed_pair_metrics.csv 和 fixed/fixed_pair_transitions.csv。GIS 文件在 fixed 下，带有场景标签和 EPSG:32617 坐标。25 段的沿岸 DEM 形态判读是先前记录的观察输入；位置、剖面计数和保留比例从源数据重算。水沙守恒测试是直岸解析算例，North Inlet 实际沟网的水沙输运还未在这套程序内模拟。

## 4. 只对已生成的结果重新核验

以下命令使用第 3 步的 run_dir，对同一批文件再查一遍。第 2 步用来从源数据独立重算，第 4 步适合核查已有成品。

```bash
env -u PROJ_LIB -u PROJ_DATA ../nexrad-downloader/.venv/bin/python \
  scripts/north_inlet_3m_5m/verify_run.py --out "$run_dir"
```

## 如果中途停止

- 找不到 run.sh：检查终端所在位置是 SiltShuffle 根目录。
- 显示 Missing input：错误里会给出需要恢复的原始文件路径。
- 找不到 Python：默认解释器是 ../nexrad-downloader/.venv/bin/python；若换了环境，可用 SILTSHUFFLE_PYTHON 指向安装有 NumPy、SciPy、Shapely、Rasterio、Fiona、Matplotlib 和 Pillow 的 Python。
- 如果没有 PASS.txt：查看本次目录 run.log 的末尾和终端错误。保留该目录便于排查；再次执行第 2 步会创建新的运行目录。
