"""Native regional relief and original-platform coverage north of the South test area."""
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize, to_rgb
from PIL import Image
import rasterio
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.windows import Window
from shapely.geometry import box

OUTSIDE_COLOR = "#f7f8f6"
MISSING_COLOR = "#dfded9"
MISSING_HATCH = "#b9bbb5"
LOW_SUPPORT_COLOR = "#eadbbd"
RELIEF_CMAP = LinearSegmentedColormap.from_list(
    "pale_platform_relief", ["#a1bcc5", "#d8e4e3", "#faf9f3", "#eddfc9", "#d1b489"]
)
RELIEF_NORM = Normalize(-.45, .45, clip=True)
OFFSET, SHADES = 4, 65
TILE, OVERVIEW_FACTOR = 1024, 8
ADJACENCY_M = .75
PIXEL_M = .5


class DemBackdrop:
    """One byte per native 0.5 m pixel. Categories distinguish water, coverage and local relief."""

    def __init__(self, codes, transform, north_footprint, south_limit, elevation_cells, relief_cells):
        self.codes = codes
        self.transform = transform
        self.north_footprint = north_footprint
        self.south_limit = south_limit
        self.elevation_cells = elevation_cells
        self.relief_cells = relief_cells
        self.coverage_percent = 100 * elevation_cells * PIXEL_M**2 / north_footprint.area
        self.relief_percent = 100 * relief_cells * PIXEL_M**2 / north_footprint.area
        h, w = codes.shape
        self.bounds = (transform.c, transform.f - h*PIXEL_M, transform.c + w*PIXEL_M, transform.f)
        discrete = np.vstack((
            [to_rgb(c) for c in (OUTSIDE_COLOR, MISSING_COLOR, MISSING_HATCH, LOW_SUPPORT_COLOR)],
            RELIEF_CMAP(np.linspace(0, 1, SHADES))[:, :3],
        ))
        self.palette = np.rint(discrete * 255).astype("uint8")
        self.palette_cmap = ListedColormap(self.palette / 255)
        self.overview = self._pooled_map()

    def _tiles(self):
        h, w = self.codes.shape
        for y in range(0, h, TILE):
            for x in range(0, w, TILE):
                yield y, x, self.codes[y:y+TILE, x:x+TILE]

    def _pooled_map(self):
        # Reduce RGB display values over each footprint, retaining muted edges and small gaps.
        # The native grid is kept intact for PDF export and adjacency tests.
        h, w = self.codes.shape
        f = OVERVIEW_FACTOR
        out = np.empty((h//f, w//f, 3), dtype=np.uint8)
        for y, x, tile in self._tiles():
            th, tw = tile.shape
            dest = out[y//f:(y+th)//f, x//f:(x+tw)//f]
            if tile.any():
                rgb = Image.fromarray(self.palette[tile])
                dest[:] = np.asarray(rgb.resize((tw//f, th//f), Image.Resampling.BOX))
            else:
                dest[:] = self.palette[0]
        return out

    def draw(self, ax, native=False):
        """Draw one pooled overview or unresampled native tiles for a vector PDF."""
        left, bottom, right, top = self.bounds
        ax.set_facecolor(OUTSIDE_COLOR)
        if native:
            # Matplotlib's PDF backend embeds each tile at its source dimensions when
            # interpolation='none'. The palette holds 65 visible relief shades.
            for y, x, tile in self._tiles():
                if not tile.any():
                    continue
                h, w = tile.shape
                extent = (left + x*PIXEL_M, left + (x+w)*PIXEL_M,
                          top - (y+h)*PIXEL_M, top - y*PIXEL_M)
                ax.imshow(tile, extent=extent, origin="upper", interpolation="none",
                          cmap=self.palette_cmap, vmin=-.5, vmax=OFFSET+SHADES-.5, zorder=0)
        else:
            ax.imshow(self.overview, extent=(left, right, bottom, top), origin="upper",
                      interpolation="nearest", zorder=0)
        ax.set(xlim=(left, right), ylim=(bottom, top), aspect="equal")

    def supported(self, xy, band=1):
        """Find midpoints within 0.75 m of any valid native platform cell centre."""
        if band not in (1, 2):
            raise ValueError("Coverage band must be 1 (elevation) or 2 (relief).")
        xy = np.asarray(xy, dtype=float)
        if xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all():
            raise ValueError("Expected a finite (n, 2) array of UTM coordinates.")
        valid = np.zeros(len(xy), dtype=bool)
        h, w = self.codes.shape
        min_code = 3 if band == 1 else OFFSET
        for start in range(0, len(xy), 100_000):
            pts = xy[start:start+100_000]
            found = valid[start:start+len(pts)]
            cols = (pts[:, 0] - self.transform.c) / PIXEL_M - .5
            rows = (self.transform.f - pts[:, 1]) / PIXEL_M - .5
            x0 = np.rint(cols).astype(np.int32)
            y0 = np.rint(rows).astype(np.int32)
            for dy in range(-2, 3):
                for dx in range(-2, 3):
                    if abs(dy) + abs(dx) > 2:
                        continue
                    xx, yy = x0 + dx, y0 + dy
                    near = ((xx - cols)**2 + (yy - rows)**2 <= (ADJACENCY_M/PIXEL_M)**2)
                    inside = near & ~found & (xx >= 0) & (xx < w) & (yy >= 0) & (yy < h)
                    if inside.any():
                        found[inside] |= self.codes[yy[inside], xx[inside]] >= min_code
        return valid


def prepare_dem(repo, original):
    """Compute coverage against the entire north platform, including areas outside the TIFF."""
    path = Path(repo) / "results/regional_levees/north_inlet_platform_relief.tif"
    with rasterio.Env(GDAL_CACHEMAX=192_000_000), rasterio.open(path) as src:
        meta = src.tags()
        south = float(meta["south_limit_northing"])
        if (src.count != 2 or src.crs.to_epsg() != 32617 or src.res != (PIXEL_M, PIXEL_M)
                or src.transform.b != 0 or src.transform.d != 0 or src.transform.e != -PIXEL_M
                or south != 3683800. or meta.get("platform_layer") != "derived_geometry.gpkg:full_union"):
            raise ValueError("Expected the Stage 03 north-only, 0.5 m EPSG:32617 two-band relief raster.")
        minx, _, maxx, maxy = original.bounds
        north = original.intersection(box(minx-1, south, maxx+1, maxy+1))
        xmin, ymin, xmax, ymax = north.bounds
        # Snap to the original (not a new) grid. Pad at most 7 cells east and north to
        # keep native and pooled images aligned; the southern cut never moves south.
        col0 = int(np.floor((xmin - src.transform.c) / PIXEL_M))
        col1 = int(np.ceil((xmax - src.transform.c) / PIXEL_M))
        row0 = int(np.floor((src.transform.f - ymax) / PIXEL_M))
        row1 = int(np.ceil((src.transform.f - ymin) / PIXEL_M))
        f = OVERVIEW_FACTOR
        col1 += (-(col1-col0)) % f
        row0 -= (-(row1-row0)) % f
        transform = from_origin(src.transform.c + col0*PIXEL_M, src.transform.f - row0*PIXEL_M,
                                PIXEL_M, PIXEL_M)
        codes = np.zeros((row1-row0, col1-col0), dtype=np.uint8)
        rasterize([(north, 1)], out=codes, transform=transform)
        # Hatching applies only to mapped platform without a valid elevation cell.
        # A broad hatch at 42 m spacing is legible both in an overview and on zoom.
        global_cols = np.arange(codes.shape[1], dtype=np.int32)[None, :]
        for y in range(0, codes.shape[0], 128):
            subset = codes[y:y+128]
            yy = np.arange(y, y+len(subset), dtype=np.int32)[:, None]
            subset[(subset == 1) & ((global_cols+yy) % 84 < 8)] = 2
        supported_count, elevation_count = 0, 0
        xoff, xstop = max(col0, 0), min(src.width, col1)
        start, stop = max(row0, 0), min(src.height, row1)
        for y in range(start, stop, 256):
            height = min(256, stop-y)
            window = Window(xoff, y, xstop-xoff, height)
            elev, relief = src.read((1, 2), window=window, masked=True)
            elevated = ~np.ma.getmaskarray(elev) & np.isfinite(elev.data)
            supported = ~np.ma.getmaskarray(relief) & np.isfinite(relief.data)
            if np.any(supported & ~elevated):
                raise ValueError("Relief contains a valid cell without elevation.")
            dest = codes[y-row0:y-row0+height, xoff-col0:xstop-col0]
            dest[elevated] = 3
            vals = np.asarray(RELIEF_NORM(relief.data[supported]), dtype=np.float32)
            dest[supported] = OFFSET + np.rint(vals * (SHADES-1)).astype(np.uint8)
            elevation_count += np.count_nonzero(elevated)
            supported_count += np.count_nonzero(supported)
    return DemBackdrop(codes, transform, north, south, int(elevation_count), int(supported_count))
