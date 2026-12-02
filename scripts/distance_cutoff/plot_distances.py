"""Paired maps of 3-to-4 m and 4-to-5 m changes in nearest-bank distance."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import ListedColormap, to_rgb
from matplotlib.patches import Rectangle
import numpy as np
from PIL import Image
import rasterio
from rasterio.windows import Window, bounds

REGIONAL = "regional_distances.tif"
CENTRAL = "Test_C_distances_3m_4m_5m.tif"
TITLE = "North_Inlet_distance_changes"
INK, TEXT = "#1e353c", "#486168"
# Increasing distance is shown with one warm sequential ramp. Negative bands
# appear in the common legend only when present in either reporting extent.
COLORS = [
    "#fffefd",
    "#477f9e",
    "#93b7c7",
    "#d6dedd",
    "#fff1ce",
    "#f8da94",
    "#f4b85f",
    "#e7803e",
    "#c3462b",
    "#852732",
]
LABELS = ["Outside mask", "<−1", "−1 to <0", "0", ">0 to 1", "1–5", "5–15", "15–50", "50–100", ">100"]
PALETTE = np.rint(np.array([to_rgb(color) for color in COLORS]) * 255).astype(np.uint8)
CMAP = ListedColormap(PALETTE / 255)
POS_BREAKS = np.array([1.0, 5.0, 15.0, 50.0, 100.0])
PAIRS = ("3 → 4 m cutoff", "4 → 5 m cutoff")
TILE = 1024


def classify(delta, valid):
    # Edges on the positive side are upper-inclusive to agree with the >1 m area statistic.
    key = np.zeros(delta.shape, dtype=np.uint8)
    key[valid] = 3
    key[valid & (delta < -1)] = 1
    key[valid & (delta >= -1) & (delta < 0)] = 2
    pos = valid & (delta > 0)
    key[pos] = 4 + np.searchsorted(POS_BREAKS, delta[pos], side="left").astype(np.uint8)
    return key


def tile_windows(src):
    for row in range(0, src.height, TILE):
        for col in range(0, src.width, TILE):
            yield Window(col, row, min(TILE, src.width - col), min(TILE, src.height - row))


class DistanceMap:
    """Overview from pooled display colors; magnifiable PDF uses each original 0.5 m pixel."""

    def __init__(self, path, central_bounds):
        self.path = path
        self.count = 0
        self.count_in_c = 0
        self.totals = np.zeros(2)
        self.over_one = np.zeros(2, dtype=np.int64)
        self.minima = np.full(2, np.inf)
        with rasterio.open(path) as src:
            if src.count != 5 or src.crs.to_epsg() != 32617 or src.res != (0.5, 0.5):
                raise ValueError(f"Expected a 5-band, 0.5 m UTM 17N distance raster: {path}")
            self.bounds = src.bounds
            self.res = src.res[0]
            factor = 8 if src.height > 6000 else 2
            self.factor = factor
            h, w = (src.height + factor - 1) // factor, (src.width + factor - 1) // factor
            self.images = [np.empty((h, w, 3), dtype=np.uint8) for _ in PAIRS]
            for image in self.images:
                image[:] = PALETTE[0]
            self.overview_extent = (
                src.bounds.left,
                src.bounds.left + w * factor * self.res,
                src.bounds.top - h * factor * self.res,
                src.bounds.top,
            )
            self.native_windows = []
            for window in tile_windows(src):
                data = src.read((4, 5), window=window)
                valid = (data[0] != src.nodata) & np.isfinite(data[0])
                if not np.array_equal(valid, (data[1] != src.nodata) & np.isfinite(data[1])):
                    raise ValueError("The two changes do not share a fixed platform mask.")
                if not valid.any():
                    continue
                self.count += int(np.count_nonzero(valid))
                y, x = int(window.row_off), int(window.col_off)
                th, tw = valid.shape
                if central_bounds is not None:
                    xx = src.bounds.left + (x + np.arange(tw) + 0.5) * self.res
                    yy = src.bounds.top - (y + np.arange(th) + 0.5) * self.res
                    inside_x = (xx >= central_bounds.left) & (xx < central_bounds.right)
                    inside_y = (yy > central_bounds.bottom) & (yy <= central_bounds.top)
                    self.count_in_c += np.count_nonzero(valid[np.ix_(inside_y, inside_x)])
                ir, jc = np.nonzero(valid)
                self.native_windows.append(
                    Window(x + int(jc.min()), y + int(ir.min()), int(np.ptp(jc)) + 1, int(np.ptp(ir)) + 1)
                )
                # Pool colors in complete native-pixel blocks, padding only the east/south page margins.
                dh, dw = (th + factor - 1) // factor, (tw + factor - 1) // factor
                for i, a in enumerate(data):
                    v = a[valid]
                    self.totals[i] += v.sum(dtype=np.float64)
                    self.minima[i] = min(self.minima[i], float(v.min()))
                    self.over_one[i] += np.count_nonzero(v > 1)
                    ids = np.pad(classify(a, valid), ((0, dh * factor - th), (0, dw * factor - tw)))
                    image = Image.fromarray(PALETTE[ids]).resize((dw, dh), Image.Resampling.BOX)
                    self.images[i][y // factor : y // factor + dh, x // factor : x // factor + dw] = np.asarray(
                        image
                    )
        if not self.count:
            raise ValueError(f"No valid platform pixels in {self.path}")

    def draw(self, axes, native):
        if not native:
            for ax, image in zip(axes, self.images):
                ax.imshow(image, extent=self.overview_extent, interpolation="nearest", origin="upper")
            return
        with rasterio.open(self.path) as src:
            for win in self.native_windows:
                left, bottom, right, top = bounds(win, src.transform)
                for ax, a in zip(axes, src.read((4, 5), window=win)):
                    valid = (a != src.nodata) & np.isfinite(a)
                    ax.imshow(
                        classify(a, valid),
                        extent=(left, right, bottom, top),
                        interpolation="none",
                        origin="upper",
                        cmap=CMAP,
                        vmin=-0.5,
                        vmax=len(COLORS) - 0.5,
                        rasterized=False,
                    )


def scale_and_extent(ax, b, regional, central_bounds):
    x0, y0, x1, y1 = b
    ax.set_facecolor(COLORS[0])
    ax.set(xlim=(x0, x1), ylim=(y0, y1), xticks=[], yticks=[], aspect="equal")
    for s in ax.spines.values():
        s.set_color("#bdcaca")
        s.set_linewidth(0.65)
    if regional:
        effect = [patheffects.withStroke(linewidth=2, foreground="white", alpha=0.92)]
        l, bottom, r, t = central_bounds
        ax.add_patch(
            Rectangle(
                (l, bottom),
                r - l,
                t - bottom,
                edgecolor="#214d59",
                lw=0.85,
                ls=(0, (4, 2)),
                facecolor="none",
                path_effects=effect,
                zorder=6,
            )
        )
        ax.annotate(
            "C",
            (l, t),
            xytext=(2, 3),
            textcoords="offset points",
            size=9.2,
            weight="bold",
            color="#214d59",
            path_effects=effect,
            zorder=7,
        )
    halo = [patheffects.withStroke(linewidth=2.2, foreground="white", alpha=0.95)]
    sx, sy = x0 + 0.043 * (x1 - x0), y0 + 0.041 * (y1 - y0)
    dist = 1000 if regional else 250
    ax.plot([sx, sx + dist], [sy, sy], color=INK, lw=1.7, solid_capstyle="butt", zorder=6, path_effects=halo)
    ax.text(
        sx + dist / 2,
        sy + 0.009 * (y1 - y0),
        "1 km" if regional else "250 m",
        ha="center",
        va="bottom",
        color=INK,
        fontsize=9.3,
        weight="bold",
        zorder=6,
        path_effects=halo,
    )
    ax.text(
        0.96,
        0.975,
        "N ↑",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=10,
        color=INK,
        weight="bold",
        zorder=6,
        path_effects=halo,
    )


def page(data, regional, c_bounds, legend, native):
    w = 10.6 if regional else 12
    margin = 0.47 if regional else 0.52
    gap = 0.43 if regional else 0.49
    map_w = (w - 2 * margin - gap) / 2
    b = data.bounds
    map_h = map_w * (b.top - b.bottom) / (b.right - b.left)
    foot_h, head_h = 1.49, 1.55
    h = head_h + map_h + foot_h
    fig = plt.figure(figsize=(w, h), facecolor="white")

    def note(x, y, s, sz=11, color=TEXT, bold=False, **kw):
        return fig.text(
            x / w,
            y / h,
            s,
            fontsize=sz,
            color=color,
            va="center",
            fontweight="bold" if bold else "normal",
            **kw,
        )

    note(
        margin,
        h - 0.31,
        "Change in distance to the nearest candidate supply bank",
        21.1 if regional else 23,
        INK,
        True,
    )
    area = data.count * data.res**2 / 1e4
    sub = (
        "North Inlet  /  Northern DEM-observed platform"
        if regional
        else "North Inlet  /  Test area C  /  Original mapped platform"
    )
    note(margin, h - 0.67, f"{sub}    ·    {area:,.2f} ha    ·    0.5 m cells", 12.1)
    axes = []
    for i, comparison in enumerate(PAIRS):
        x = margin + i * (map_w + gap)
        note(x, h - 1.035, comparison, 16.2, INK, True)
        avg = data.totals[i] / data.count
        pct = data.over_one[i] * 100 / data.count
        note(x, h - 1.35, f"Mean  {avg:+.2f} m     ·     {pct:.1f}% of cells >1 m farther", 10.2)
        axes.append(fig.add_axes([x / w, foot_h / h, map_w / w, map_h / h]))
    data.draw(axes, native)
    for ax in axes:
        scale_and_extent(ax, data.bounds, regional, c_bounds)
    note(margin, 1.275, "Distance change (m)", 11.6, INK, True)
    # Swatches use text widths rather than a uniform gap to give the mask label room.
    axis = fig.add_axes([margin / w, 0.81 / h, (w - 2 * margin) / w, 0.34 / h])
    axis.set(xlim=(0, 1), ylim=(0, 1))
    axis.axis("off")
    widths = np.asarray([1.55 if label == 0 else 1.0 for label in legend])
    widths /= widths.sum()
    start = 0.0
    for key, span in zip(legend, widths):
        axis.add_patch(
            Rectangle((start, 0.18), 0.030, 0.61, facecolor=COLORS[key], edgecolor="#9da7a6", lw=0.45)
        )
        axis.text(start + 0.039, 0.49, LABELS[key], ha="left", va="center", fontsize=9.4, color=INK)
        start += span
    if regional:
        scope = f"Box C contains {100*data.count_in_c/data.count:.1f}% of the northern DEM-observed platform. South is excluded."
    else:
        scope = "The same original platform cells are used for all cutoffs, including cells without DEM observations."
    note(margin, 0.57, scope, 10.1)
    note(
        margin,
        0.29,
        "Distances are straight-line distances from platform cell centers to eligible original creek banks.",
        9.5,
    )
    return fig


def render(out):
    out = Path(out)
    paths = [out / REGIONAL, out / CENTRAL]
    with rasterio.open(paths[1]) as src:
        c_bounds = src.bounds
    datasets = [DistanceMap(paths[0], c_bounds), DistanceMap(paths[1], None)]
    smallest = min(float(np.min(ds.minima)) for ds in datasets)
    legend = [0] + ([1] if smallest < -1 else []) + ([2] if smallest < 0 else []) + list(range(3, len(COLORS)))
    runstyle = {
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "image.composite_image": False,
        "pdf.compression": 6,
        "path.simplify": False,
    }
    with plt.rc_context(runstyle):
        with PdfPages(
            out / (TITLE + ".pdf"),
            metadata={
                "Title": "North Inlet: change in nearest candidate supply-bank distance",
                "CreationDate": None,
                "ModDate": None,
            },
        ) as pdf:
            for i, (ds, png) in enumerate(zip(datasets, (TITLE + ".png", "Test_C_distance_changes.png"))):
                regional = i == 0
                fig = page(ds, regional, c_bounds, legend, native=False)
                fig.savefig(out / png, dpi=300, facecolor="white")
                plt.close(fig)
                fig = page(ds, regional, c_bounds, legend, native=True)
                pdf.savefig(fig)
                plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    render(parser.parse_args().out)
