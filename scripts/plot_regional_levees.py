"""Regional DEM and bank-ridge inspection map for North Inlet, excluding South.

Run with the Stage 01 Python environment. PNG and a native-grid 2-band GeoTIFF
are written to results/regional_levees. Band 1 is observed platform elevation in
native DEM units, band 2 is the elevation relative to the surrounding platform.
"""
import argparse
import json
import math
import subprocess
import sys
import tempfile
from hashlib import file_digest
from pathlib import Path

import matplotlib
import numpy as np
import rasterio
from rasterio.features import bounds as feature_bounds, rasterize
from rasterio.transform import from_origin
from rasterio.windows import Window, bounds
from scipy.ndimage import uniform_filter
from shapely.geometry import box, mapping, shape

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
DEM = ROOT / "data/raw/SC_DEM_2022_0_5m_TB.tif"
FOOTPRINT = ROOT / "results/01_geometry_review/derived_geometry.gpkg"
DEFAULT_SOUTH_LIMIT = 3683800.0  # North edge of the Stage 03 S test window.
RADIUS = 40                      # 81 native cells = 40.5 m across.
NODATA = -9999.0

def local_relief(tile: np.ndarray, radius: int = 40, min_support: float = 0.25) -> np.ndarray:
    """Subtract a centred square-window mean of finite platform elevations.

    The centre contributes to the mean. At dataset edges, support is counted
    against the entire square, with the area outside the dataset treated as
    missing. For tiled processing, read a halo of `radius` source cells and
    write only the tile interior. Never pad an edge by reflecting the terrain.
    """
    if tile.ndim != 2 or radius < 0 or not 0 < min_support <= 1:
        raise ValueError("Expected a 2D tile, radius >= 0, and 0 < min_support <= 1.")
    width = 2 * radius + 1
    area = width * width
    finite = np.isfinite(tile)
    # The filter divides by the full window area. Recover exact counts before
    # applying the support limit, including cases exactly at the threshold.
    support = uniform_filter(finite, size=width, mode="constant", cval=0, output=np.float64)
    support = np.rint(support * area, out=support)
    keep = finite & (support >= math.ceil(min_support * area))
    mean = uniform_filter(np.where(finite, tile, 0), size=width, mode="constant",
                          cval=0, output=np.float64)
    mean *= area
    np.divide(mean, support, out=mean, where=keep)
    relief = np.full(tile.shape, np.nan, dtype=np.float32)
    np.subtract(tile, mean, out=relief, where=keep)
    return relief


def projected_parts():
    # Fiona and Rasterio wheels can bundle different GDAL versions. Only pass
    # ordinary geometry coordinates between the vector and raster processes.
    reader = """
import json, sys
import fiona
from fiona.model import to_dict
with fiona.open(sys.argv[1], layer="full_union") as layer:
    json.dump({"epsg": layer.crs.to_epsg() if layer.crs else None,
               "geometries": [to_dict(f["geometry"]) for f in layer]}, sys.stdout)
"""
    result = subprocess.run([sys.executable, "-X", "faulthandler", "-c", reader, str(FOOTPRINT)],
                            stdout=subprocess.PIPE, check=True)
    source = json.loads(result.stdout)
    verify_projection(FOOTPRINT, source["epsg"], "eeb73943233dcb8d71e430aef4771a2e5027e03cba99477d416ebf2497c32325")
    parts = []
    for geometry in source["geometries"]:
        geom = shape(geometry)
        parts.extend(geom.geoms if geom.geom_type == "MultiPolygon" else [geom])
    return parts


def verify_projection(path, epsg, expected_hash):
    if str(epsg) != "32617":
        with path.open("rb") as stream:
            if file_digest(stream, "sha256").hexdigest() != expected_hash:
                raise ValueError(f"Cannot verify EPSG:32617 for {path}")


def write_raster(output_path, parts, south_limit):
    """Write only the DEM rectangle within the AOI; leave uncovered marsh missing."""
    # Only geometries in this DEM's neighborhood are passed to GDAL on each tile.
    shapes = [(g.bounds, mapping(g)) for g in parts if g.bounds[3] > south_limit]
    observed_count = relief_count = 0
    with rasterio.open(DEM) as src:
        verify_projection(DEM, src.crs.to_epsg() if src.crs else None,
                          "ff3d5a3540c031f0fe221f6050f2b8a8b5a80154550689208d44c723f6463061")
        if not np.allclose((src.transform.a, src.transform.b, src.transform.d, src.transform.e),
                           (0.5, 0, 0, -0.5)):
            raise ValueError("The original north-up 0.5 m DEM is required.")
        # Cell-centre membership. The output starts at the original DEM's upper-left pixel.
        height = min(src.height, math.floor((src.bounds.top - south_limit) / 0.5 - 0.5) + 1)
        if height < 1:
            raise ValueError("There is no DEM area north of this limit.")
        profile = dict(driver="GTiff", height=height, width=src.width, count=2, dtype="float32",
                       crs="EPSG:32617", transform=src.transform, nodata=NODATA, tiled=True,
                       blockxsize=256, blockysize=256, compress="deflate", predictor=3,
                       zlevel=4, BIGTIFF="IF_SAFER")
        with rasterio.open(output_path, "w", **profile) as dst:
            dst.set_band_description(1, "Mapped marsh platform elevation (native DEM units)")
            dst.set_band_description(2, "Local platform relief (native DEM units)")
            dst.update_tags(south_limit_northing=str(south_limit), background="81 x 81 native cells; valid platform only",
                            min_background_pixels="1641", horizontal_grid="0.5 metres", elevation_unit="not specified by input",
                            source_DEM=DEM.name, platform_layer="derived_geometry.gpkg:full_union")
            for y in range(0, height, 768):
                h = min(768, height - y)
                for x in range(0, src.width, 2048):
                    w = min(2048, src.width-x)
                    core = Window(x, y, w, h)
                    x0, y0 = max(0, x-RADIUS), max(0, y-RADIUS)
                    halo = Window(x0, y0, min(src.width, x+w+RADIUS)-x0, min(height, y+h+RADIUS)-y0)
                    left, bot, right, top = bounds(halo, src.transform)
                    shapes_here = [g for (a,b,c,d),g in shapes if c >= left and a <= right and d >= bot and b <= top]
                    raw = np.full((h, w), NODATA, dtype=np.float32)
                    relief = raw.copy()
                    if shapes_here:
                        z = src.read(1, window=halo, masked=True).filled(np.nan)
                        land = rasterize(shapes_here, out_shape=z.shape, transform=src.window_transform(halo),
                                         default_value=1, dtype="uint8")
                        z[land == 0] = np.nan
                        inner = np.s_[y-y0:y-y0+h, x-x0:x-x0+w]
                        z0 = z[inner]
                        valid = np.isfinite(z0)
                        if np.any(valid):
                            raw[valid] = z0[valid]
                            residual = local_relief(z, radius=RADIUS)[inner]
                            supported = np.isfinite(residual)
                            relief[supported] = residual[supported]
                            observed_count += int(valid.sum())
                            relief_count += int(supported.sum())
                    dst.write(raw, 1, window=core)
                    dst.write(relief, 2, window=core)
                if y % (768*6) == 0:
                    print(f"Processed {min(y+h, height):,} / {height:,} rows", flush=True)
            if relief_count == 0:
                raise ValueError("No platform pixels have sufficient DEM data for the local background.")
            print("Closing native-resolution GeoTIFF ...", flush=True)
    return observed_count * 0.25e-6, relief_count * 0.25e-6


def pixel_means(src, factor=8):
    """Read native strips, pooling each band over valid cells in 8 x 8 blocks."""
    out_h, out_w = math.ceil(src.height / factor), math.ceil(src.width / factor)
    means = np.full((2, out_h, out_w), np.nan, dtype=np.float32)
    totals = np.zeros(2, dtype=np.int64)
    strip = 32 * factor
    for y in range(0, src.height, strip):
        h = min(strip, src.height-y)
        n = math.ceil(h / factor)
        window = Window(0, y, src.width, h)
        for band in (1, 2):
            values = src.read(band, window=window, masked=True).filled(np.nan)
            padded = np.pad(values, ((0, n*factor-h), (0, out_w*factor-src.width)),
                            constant_values=np.nan)
            blocks = padded.reshape(n, factor, out_w, factor)
            valid = np.isfinite(blocks)
            count = valid.sum(axis=(1, 3))
            total = np.sum(blocks, axis=(1, 3), where=valid, dtype=np.float64)
            dest = means[band-1, y//factor:y//factor+n]
            np.divide(total, count, where=count > 0, out=dest)
            totals[band-1] += count.sum()
    extent = (src.bounds.left, src.bounds.left + out_w*factor*src.res[0],
              src.bounds.top - out_h*factor*src.res[1], src.bounds.top)
    return np.ma.masked_invalid(means), extent, totals * (src.res[0]*src.res[1]/1e6)


def render_map(raster_path, polygons, south_limit, png_path, north_area_km2):
    """Plot the continuous relief screen and native-pixel examples on a shared scale."""
    stations = [
        ("N", "Northern reach", 668888.419282, 3689525.449071, 27.75),
        ("C", "Central reach", 668785.900153, 3687181.484188, 4.75),
    ]
    outside, no_dem, low_support = "#dfe7e6", "#a6a8ad", "#ecc66b"
    ink, soft = "#1b343a", "#42575c"
    cmap = plt.get_cmap("RdBu_r")
    regions = [(geom, feature_bounds(geom)) for geom in polygons]
    north_bounds = [b for _, b in regions if b[3] > south_limit]
    left = 4 * math.floor(min(b[0] for b in north_bounds) / 4)
    right = 4 * math.ceil(max(b[2] for b in north_bounds) / 4)
    top = 4 * math.ceil(max(b[3] for b in north_bounds) / 4)
    bottom = max(south_limit, min(b[1] for b in north_bounds))
    height = math.ceil((top - bottom) / 4)
    width = math.ceil((right - left) / 4)
    full_extent = (left, left + 4*width, top - 4*height, top)
    fig = plt.figure(figsize=(11.0, 10.1), facecolor="white")
    overview = fig.add_axes([.040, .183, .536, .681])
    zoom_axes = [fig.add_axes([.605, .560, .348, .305]),
                 fig.add_axes([.605, .183, .348, .305])]

    def platform_base(ax, shape, transform, extent):
        x0, x1, y0, y1 = extent
        intersecting = [geom for geom, (w, s, e, n) in regions
                        if e >= x0 and w <= x1 and n >= y0 and s <= y1]
        platform = (rasterize(intersecting, out_shape=shape, transform=transform,
                              fill=0, default_value=1, dtype="uint8") if intersecting
                    else np.zeros(shape, dtype="uint8"))
        ax.imshow(platform, extent=extent, origin="upper", interpolation="nearest",
                  vmin=0, vmax=1, cmap=ListedColormap([outside, no_dem]))

    def relief_overlay(ax, elev, resid, extent):
        support_veto = ~np.ma.getmaskarray(elev) & np.ma.getmaskarray(resid)
        ax.imshow(np.ma.masked_where(~support_veto, support_veto), origin="upper", extent=extent,
                  interpolation="nearest", cmap=ListedColormap([low_support]), vmin=0, vmax=1)
        ax.imshow(resid, extent=extent, origin="upper", interpolation="nearest", norm=norm, cmap=cmap)
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_edgecolor("#8a9b9c")
            spine.set_linewidth(.65)

    def scale_bar(ax, length, text):
        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()
        x = x0 + .05*(x1-x0)
        y = y0 + .047*(y1-y0)
        stroke = [patheffects.withStroke(linewidth=3.8, foreground="white")]
        ax.plot([x, x+length], [y, y], color=ink, lw=2.2, solid_capstyle="butt", path_effects=stroke)
        ax.text(x, y+.018*(y1-y0), text, color=ink, fontsize=8, ha="left", va="bottom",
                weight="bold", path_effects=[patheffects.withStroke(linewidth=2, foreground="white")])

    with rasterio.open(raster_path) as src:
        if (src.count != 2 or src.tags().get("platform_layer") != "derived_geometry.gpkg:full_union"
                or float(src.tags().get("south_limit_northing", "nan")) != south_limit):
            raise ValueError("GeoTIFF metadata does not match the requested map. Rerun without --plot-only.")
        print("Reading native pixels for the regional map ...", flush=True)
        small, preview_extent, (coverage_km2, supported_km2) = pixel_means(src)
        quant = np.percentile(np.abs(small[1].compressed()), 99)
        limit = max(.1, math.ceil(quant*10)/10)
        norm = Normalize(-limit, limit)
        platform_base(overview, (height, width), from_origin(left, top, 4, 4), full_extent)
        relief_overlay(overview, small[0], small[1], preview_extent)
        overview.set(xlim=full_extent[:2], ylim=(bottom,top))
        scale_bar(overview, 1000, "1 km")
        overview.annotate("N", xy=(.93,.955), xytext=(.93,.884),
                          xycoords="axes fraction", textcoords="axes fraction",
                          ha="center", va="center", color=ink, fontsize=9, fontweight="bold",
                          arrowprops=dict(arrowstyle="-|>", lw=1.2, color=ink))
        overview.set_title("Mapped marsh within the study area", loc="left",
                           fontsize=13, color=ink, fontweight="bold", pad=8)
        for (code, name, x, y, gap), zoom in zip(stations, zoom_axes):
            if y < south_limit:
                zoom.set_visible(False)
                continue
            overview.plot(x, y, marker="o", ms=6, mfc="white", mec=ink, mew=1.2, zorder=6)
            overview.annotate(code, (x,y), xytext=(8,3), textcoords="offset points", va="bottom",
                              fontsize=10, fontweight="bold", color=ink,
                              bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=.9))
            row, col = src.index(x,y)
            # Native 0.5 m cells in a 140 m by 120 m frame.
            win = Window(col-140, row-120, 280, 240)
            sw, ss, se, sn = bounds(win, src.transform)
            zext = (sw,se,ss,sn)
            data = np.ma.masked_all((2,240,280), dtype=np.float32)
            inside = win.intersection(Window(0, 0, src.width, src.height))
            r, c = int(inside.row_off-win.row_off), int(inside.col_off-win.col_off)
            data[:, r:r+int(inside.height), c:c+int(inside.width)] = src.read((1, 2), window=inside, masked=True)
            platform_base(zoom,(240,280),src.window_transform(win),zext)
            relief_overlay(zoom, data[0], data[1], zext)
            zoom.set(xlim=(sw,se), ylim=(ss,sn))
            zoom.plot(x, y, marker="o", ms=7, mfc="none", mec="white", mew=2.4)
            zoom.plot(x, y, marker="o", ms=7, mfc="none", mec=ink, mew=1.1)
            zoom.set_title(f"{code}   {name}   ·   {gap:.2f} m mapped gap",
                           loc="left", fontsize=11.5, color=ink, fontweight="bold", pad=7)
            scale_bar(zoom, 20, "20 m")

    fig.text(.060, .961, "North Inlet marsh-platform relief", fontsize=25, color=ink,
             weight="bold", va="top")
    fig.text(.062, .910,
             f"Northing ≥ {south_limit:,.0f} m   ·   DEM coverage {coverage_km2:.2f} of "
             f"{north_area_km2:.2f} km² of mapped marsh ({coverage_km2/north_area_km2:.1%})",
             fontsize=11, color=soft)
    cbax = fig.add_axes([.063, .123, .46, .017])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cbax,
                      orientation="horizontal", extend="both")
    cb.set_ticks(np.linspace(-limit,limit,5))
    cb.ax.tick_params(labelsize=8.5)
    cb.set_label("Elevation above or below surrounding platform (native DEM units)",
                 labelpad=4, fontsize=9, color=ink)
    fig.legend(handles=[
        Patch(facecolor=outside,label="Outside mapped platform"),
        Patch(facecolor=no_dem,label="Mapped platform without valid DEM"),
        Patch(facecolor=low_support,label="Too little surrounding platform for relief"),
    ], loc="center left", bbox_to_anchor=(.601,.12), frameon=False, fontsize=8.6,
               handlelength=1.25, handleheight=.9, labelspacing=.34)
    fig.text(.062,.046, "Local reference: mean of valid platform cells in a 40.5 m square (≥25% support). "
             "Colours saturate at the scale limits.", color=soft, fontsize=8.5)
    fig.text(.062,.026, "Circles mark mapped bank points. Insets show native 0.5 m cells. "
             "All panels are north-up, WGS 84 / UTM zone 17N.", color=soft, fontsize=8.5)
    print("Saving regional PNG ...", flush=True)
    fig.savefig(png_path, dpi=200, facecolor="white")
    plt.close(fig)
    return coverage_km2, supported_km2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--south-limit", type=float, default=DEFAULT_SOUTH_LIMIT,
                        help="Keep platform north of this UTM 17N northing in metres (default 3683800).")
    parser.add_argument("--out", type=Path, default=ROOT / "results/regional_levees")
    parser.add_argument("--plot-only", action="store_true", help="Render the PNG from a completed output GeoTIFF.")
    args = parser.parse_args()
    parts = projected_parts()
    minx = min(g.bounds[0] for g in parts)
    maxx = max(g.bounds[2] for g in parts)
    top = max(g.bounds[3] for g in parts)
    if not np.isfinite(args.south_limit) or args.south_limit >= top:
        parser.error("The southern limit must leave part of the mapped marsh in the study area.")
    aoi = box(minx-1, args.south_limit, maxx+1, top+1)
    north_area = sum(g.intersection(aoi).area for g in parts if g.bounds[3] > args.south_limit) / 1e6
    out = args.out.expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    tif = out / "north_inlet_platform_relief.tif"
    png = out / "north_inlet_regional_levees.png"
    with tempfile.TemporaryDirectory(dir=out) as tmp, rasterio.Env(GDAL_CACHEMAX=150_000_000, GDAL_NUM_THREADS="1"):
        work_tif, work_png = (Path(tmp) / p.name for p in (tif, png))
        written_areas = None
        if args.plot_only:
            if not tif.is_file():
                parser.error(f"No completed GeoTIFF at {tif}. Run without --plot-only first.")
        else:
            print("Writing native-resolution GeoTIFF ...", flush=True)
            written_areas = write_raster(work_tif, parts, args.south_limit)
            work_tif.replace(tif)
            print(f"GeoTIFF saved: {tif}", flush=True)
        coverage, supported = render_map(tif, [mapping(g) for g in parts], args.south_limit,
                                         work_png, north_area)
        if written_areas is not None and not np.allclose(written_areas, (coverage, supported), rtol=0, atol=1e-9):
            raise ValueError("Valid pixel counts changed when reopening the completed GeoTIFF.")
        work_png.replace(png)
    print(f"Mapped platform {north_area:.4f} km2 | valid DEM {coverage:.4f} km2 | local relief {supported:.4f} km2")
    print(png)
    print(tif)


if __name__ == "__main__":
    main()
