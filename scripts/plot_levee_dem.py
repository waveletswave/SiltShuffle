"""Map two selected North Inlet candidate bank ridges. Run from any directory."""
from hashlib import file_digest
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
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib import patheffects

ROOT = Path(__file__).resolve().parents[1]
DEM = ROOT / "data/raw/SC_DEM_2022_0_5m_TB.tif"
POLYGONS = ROOT / "results/01_geometry_review/derived_geometry.gpkg"
OUTPUT = ROOT / "results/dem_profiles/north_inlet_levee_dem.png"

# Bank station (UTM easting, northing) and landward unit normal.
# Stations are 5 m apart along the mapped bank, from -15 to +15 m.
# Examples chosen for repeated positive near-bank relief in the central window.
REACHES = [
    [
        (668799.01628587, 3687187.34620400, -0.369509437, 0.929226978),
        (668794.13153744, 3687186.57808954, -0.106782629, 0.994282390),
        (668789.51059214, 3687184.90265814, -0.549285019, 0.835635069),
        (668785.90015294, 3687181.48418834, -0.799239682, 0.601012421),
        (668783.69158440, 3687177.03711737, -0.899804352, 0.436293625),
        (668781.73617227, 3687172.51265571, -0.986124086, 0.166009903),
        (668780.60769403, 3687167.67842242, -0.954117362, 0.299432897),
    ], [
        (669052.87190139, 3686552.99967809, 0.697739837, 0.716351254),
        (669048.96749235, 3686555.81318592, 0.468512688, 0.883456768),
        (669044.47028702, 3686557.93404940, 0.326336011, 0.945253832),
        (669040.27512892, 3686559.66351482, 0.429062081, 0.903275003),
        (669036.13995288, 3686562.44648953, 0.538674825, 0.842513758),
        (669032.10445411, 3686565.36447697, 0.7430926079, 0.669188595),
        (669030.15789533, 3686569.87475977, 0.942086626, 0.335369632),
    ],
]
DIST = np.arange(1, 20.01, 0.5)
OFFSHORE = np.arange(0.5, 42.01, 0.5)
INTERIOR = DIST >= 10


def verify_crs(path, crs, known_hash):
    if crs and str(crs.to_epsg()) == "32617":
        return
    with path.open("rb") as file:
        if file_digest(file, "sha256").hexdigest() == known_hash:
            return
    raise ValueError(f"Could not verify horizontal CRS for {path.name}: {crs}")


def read_reach(dem, polygons, stations):
    e0, n0, dx0, dy0 = stations[3]
    row, col = dem.index(e0, n0)
    window = Window(col - 96, row - 96, 192, 192)
    transform = dem.window_transform(window)
    left, bottom, right, top = bounds(window, dem.transform)
    shapes = [f["geometry"] for f in polygons.filter(bbox=(left, bottom, right, top))]
    marsh = rasterize(shapes, out_shape=(192, 192), transform=transform,
                      default_value=1, dtype="uint8").astype(bool)
    tile = dem.read(1, window=window, masked=True).filled(np.nan)
    profiles = []
    for e, n, dx, dy in stations:
        inside = rowcol(transform, e + DIST*dx, n + DIST*dy)
        values = tile[inside]
        if not marsh[inside].all() or not np.isfinite(values).all():
            raise ValueError(f"Incomplete platform profile at E {e}, N {n}")
        profiles.append(values)
    profiles = np.stack(profiles)
    baseline = np.median(profiles[:, INTERIOR])
    outside = rowcol(transform, e0 - OFFSHORE*dx0, n0 - OFFSHORE*dy0)
    hits = np.flatnonzero(marsh[outside])
    if not len(hits) or hits[0] < 2 or not marsh[outside][hits[0]:hits[0]+6].all():
        raise ValueError("Cannot identify the opposing mapped bank")
    width = OFFSHORE[hits[0]] - 0.25
    delta = np.median(profiles[:, DIST <= 5], axis=1) - np.median(profiles[:, INTERIOR], axis=1)
    print(f"Central mapped gap {width:.2f} m; near minus interior (native DEM units):", delta.round(2))
    return (stations, width, (left-e0, right-e0, bottom-n0, top-n0), marsh,
            tile - baseline, profiles - baseline)


def main():
    with rasterio.open(DEM) as dem, fiona.open(POLYGONS, layer="full_union") as polygons:
        verify_crs(DEM, dem.crs, "ff3d5a3540c031f0fe221f6050f2b8a8b5a80154550689208d44c723f6463061")
        verify_crs(POLYGONS, polygons.crs, "eeb73943233dcb8d71e430aef4771a2e5027e03cba99477d416ebf2497c32325")
        if not np.allclose((dem.transform.a, dem.transform.b, dem.transform.d, dem.transform.e),
                           (0.5, 0, 0, -0.5)):
            raise ValueError("Use the original north-up 0.5 m DEM.")
        reaches = [read_reach(dem, polygons, stations) for stations in REACHES]

    # Share one symmetric colour scale across the two 96 m windows.
    valid = np.concatenate([np.abs(z[marsh & np.isfinite(z)]) for _, _, _, marsh, z, _ in reaches])
    limit = np.ceil(np.percentile(valid, 97) * 10) / 10
    fig = plt.figure(figsize=(10.8, 9.8), layout="constrained")
    grid = fig.add_gridspec(4, 2, height_ratios=(4.4, 0.22, 2.0, 0.38), wspace=0.05)
    profile_axes = []
    fig.suptitle("Candidate creek-bank levees at North Inlet", fontsize=21, fontweight="bold")
    water, missing = "#bcc5cf", "#faf6c7"
    colours = plt.get_cmap("RdBu_r")
    for i, (stations, width, extent, marsh, z, curves) in enumerate(reaches):
        ax = fig.add_subplot(grid[0, i])
        e0, n0, dx0, dy0 = stations[3]
        ax.imshow(marsh.astype(int), extent=extent, origin="upper",
                  cmap=ListedColormap([water, missing]), vmin=0, vmax=1, interpolation="nearest")
        layer = ax.imshow(np.ma.masked_where(~marsh | ~np.isfinite(z), z), extent=extent,
                          origin="upper", cmap=colours, vmin=-limit, vmax=limit, interpolation="nearest")
        for j, (e, n, dx, dy) in enumerate(stations):
            xy = np.array([e-e0, n-n0])
            central = j == 3
            end = xy + np.array([dx, dy]) * 20
            ax.plot([xy[0], end[0]], [xy[1], end[1]], color="#24272a",
                    lw=1.65 if central else 0.85, alpha=1 if central else 0.58,
                    path_effects=[patheffects.withStroke(linewidth=2.7 if central else 1.6,
                                                        foreground="#fafafa")])
        ax.plot([0, -width*dx0], [0, -width*dy0], color="#232323", lw=1.4, ls="--")
        ax.plot(0, 0, "o", ms=4.0, mec="white", mew=0.8, color="#141414")
        ax.set_title(f"{chr(65+i)}    Mapped gap {width:.2f} m", fontsize=15, loc="left")
        ax.set(xlim=(-43, 43), ylim=(-43, 43), xlabel="East of bank point (m)")
        if i == 0:
            ax.set_ylabel("North of bank point (m)")
        ax.set_xticks([-40, -20, 0, 20, 40])
        ax.set_yticks([-40, -20, 0, 20, 40])
        p = fig.add_subplot(grid[2, i], sharey=profile_axes[0] if i else None)
        profile_axes.append(p)
        p.axvspan(10, 20, color="#e9ecef", lw=0)
        p.axhline(0, ls="--", color="#83919c", lw=0.85)
        for j, curve in enumerate(curves):
            central = j == 3
            p.plot(DIST, curve, color="#172e3c" if central else "#7c8b92",
                   lw=2.1 if central else 0.85, alpha=1 if central else 0.75,
                   zorder=3 if central else 2)
        p.set(xlim=(0, 20.5), xlabel="Distance inland from mapped bank (m)")
        p.set_xticks([0, 5, 10, 15, 20])
        if i == 0:
            p.set_ylabel("Relative elevation\n(native DEM units)")
        p.spines[["top", "right"]].set_visible(False)
    cb = fig.colorbar(layer, cax=fig.add_subplot(grid[1, :]), orientation="horizontal", extend="both")
    cb.set_label("Elevation relative to the local platform interior (native DEM units)")
    legend_ax = fig.add_subplot(grid[3, :])
    legend_ax.axis("off")
    legend_ax.legend(handles=[
        Patch(color=water, label="Outside mapped platform"), Patch(color=missing, label="Missing DEM"),
        Line2D([], [], color="#172e3c", lw=2, label="Central transect"),
        Line2D([], [], color="#7c8b92", lw=1, label="Six adjacent transects"),
        Line2D([], [], color="#232323", lw=1.4, ls="--", label="Mapped gap")],
        loc="center", ncol=3, fontsize=9, frameon=False)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, dpi=200, bbox_inches="tight", pad_inches=.15)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    main()
