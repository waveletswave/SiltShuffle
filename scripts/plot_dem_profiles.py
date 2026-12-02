"""Plot three reviewed North Inlet bank transects using the original DEM."""
from pathlib import Path

import fiona
import matplotlib
import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.transform import rowcol
from rasterio.windows import Window, bounds

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

root = Path(__file__).resolve().parents[1]
dem = root / "data/raw/SC_DEM_2022_0_5m_TB.tif"
gpkg = root / "results/01_geometry_review/derived_geometry.gpkg"
output = root / "results/dem_profiles/north_inlet_dem_profiles.png"

# 每行依次为：编号、岸点东坐标、北坐标、指向平台内部的单位方向向量。
sites = [
    ("A", 668795.478721638, 3686287.628797178, -0.999074531788,  0.043012555520),
    ("B", 668559.867942601, 3686752.880898084, -0.708351989420, -0.705859376282),
    ("C", 669482.989557397, 3690480.556959493,  0.872506015998, -0.488603368845),
]
inland = np.arange(1, 20.01, 0.5)  # 向平台内，从 1 m 到 20 m
across = np.arange(0.5, 43, 0.5)   # 向对岸，每 0.5 m 检查是否重新遇到平台

fig, (maps, profiles) = plt.subplots(2, 3, figsize=(11, 6.5), layout="constrained")

with rasterio.open(dem) as src, fiona.open(gpkg, layer="full_union") as land:
    from hashlib import file_digest

    originals = [
        (dem, src.crs, "ff3d5a3540c031f0fe221f6050f2b8a8b5a80154550689208d44c723f6463061"),
        (gpkg, land.crs, "eeb73943233dcb8d71e430aef4771a2e5027e03cba99477d416ebf2497c32325"),
    ]
    for path, crs, expected in originals:
        epsg = crs.to_epsg() if crs else None
        print(f"{path.name}: EPSG={epsg}")
        if str(epsg) == "32617":
            continue
        with path.open("rb") as f:
            actual = file_digest(f, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"{path.name}: CRS={crs}, SHA256={actual}; input differs from verified original.")
        print("  SHA-256 matches the verified EPSG:32617 original.")
    if not np.allclose([src.transform.a, src.transform.b, src.transform.d, src.transform.e],
                       [0.5, 0, 0, -0.5]):
        raise ValueError("Use the original north-up 0.5 m DEM.")

    for (name, e, n, dx, dy), m, p in zip(sites, maps, profiles):
        # 只读取岸点周围的一小块数据，并把多边形对齐到 DEM 原始网格。
        row, col = src.index(e, n)
        win = Window(col - 88, row - 88, 176, 176)
        left, bottom, right, top = bounds(win, src.transform)
        transform = src.window_transform(win)
        shapes = [f["geometry"] for f in land.filter(bbox=(left, bottom, right, top))]
        marsh = rasterize(shapes, out_shape=(176, 176), transform=transform,
                          fill=0, default_value=1, dtype="uint8")

        # 同一个岸点，朝相反的两个方向取样。
        inside = rowcol(transform, e + inland * dx, n + inland * dy)
        outside = rowcol(transform, e - across * dx, n - across * dy)
        hits = np.flatnonzero(marsh[outside])
        if not hits.size or not marsh[inside].all():
            raise ValueError(f"{name}: check that you are using the Stage 01 full_union layer.")

        # 对岸位置取“最后一个空隙点”和“第一个平台点”的中点。
        gap = across[hits[0]] - 0.25
        z = src.read(1, window=win, masked=True)[inside]
        if np.ma.getmaskarray(z).any() or not np.isfinite(z).all():
            raise ValueError(f"{name}: missing DEM values along the transect.")
        z = np.asarray(z)

        # 每条剖面以自身岸内 10–20 m 的高程中位数为零点。
        z = z - np.median(z[inland >= 10])
        relief = np.median(z[inland <= 5])
        print(f"{name}  gap={gap:.2f} m   samples={len(z)}   near minus interior={relief:+.2f}")

        # 上排：绿色是已绘盐沼，虚线跨向对岸，实线伸向平台内部。
        m.imshow(marsh, extent=(left-e, right-e, bottom-n, top-n), origin="upper",
                 cmap=ListedColormap(["#eef3f4", "#bad7c7"]), interpolation="nearest")
        m.plot([0, -gap*dx], [0, -gap*dy], "--", color="#b45118", lw=2)
        m.plot([0, 20*dx], [0, 20*dy], color="#184337", lw=2)
        m.scatter(0, 0, s=14, color="#184337")
        m.set(xlim=(-40, 40), ylim=(-40, 40), title=f"{name}   Mapped gap ~ {gap:.1f} m",
              xlabel="East of bank point (m)")

        # 下排：沿上排实线读取的高程。浅棕和浅绿标出两个比较区间。
        p.axvspan(1, 5, color="#f1dfcb")
        p.axvspan(10, 20, color="#daeade")
        p.axhline(0, ls="--", lw=0.8, color="gray")
        p.plot(inland, z, ".-", color="#184337", ms=4)
        p.set(xlim=(0, 20.5), xlabel="Distance inland (m)",
              title=f"Near minus interior: {relief:+.2f}")

# 三条剖面使用相同纵轴，方便直接比较。
ymin = min(p.get_ylim()[0] for p in profiles)
ymax = max(p.get_ylim()[1] for p in profiles)
for p in profiles:
    p.set_ylim(ymin, ymax)

maps[0].set_ylabel("North of bank point (m)")
profiles[0].set_ylabel("Relative elevation (DEM units)")
fig.suptitle("North Inlet creek-bank profiles\n"
             "Green = mapped marsh   |   Dashed = mapped gap   |   Solid = inland transect")
output.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(output, dpi=200)
plt.close(fig)
print(output)
