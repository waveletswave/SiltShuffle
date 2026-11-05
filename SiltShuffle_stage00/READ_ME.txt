SiltShuffle Stage 00 data audit
Version 0.1.0 | 5 November 2026

This package starts the real-data workflow described in the supplied AGU26
handoff. It audits local inputs without assigning channel/platform meaning.
The North Inlet source files have NOT been read or analyzed in this package.
Only synthetic fixtures were used to verify the code.

QUICK START (macOS, Python 3.10 or later)

Place this SiltShuffle_stage00 folder inside:
/Users/benthosyy/Desktop/NEXRAD/SiltShuffle

From your activated Python environment:

cd /Users/benthosyy/Desktop/NEXRAD/SiltShuffle
python -m pip install -r SiltShuffle_stage00/requirements.txt
python SiltShuffle_stage00/audit_marsh.py --root .

The package works with the directory structure already shown in the chat.
Do not move or rename the raw GIS inputs. If you prefer a separate environment,
create one first with python3 -m venv .venv-siltshuffle and activate it using
source .venv-siltshuffle/bin/activate before installing the requirements.

After completion, upload the audit_return.zip path printed by the script.
The ZIP contains audit metadata, CSV summaries, text report, and overview PNGs;
it does not contain the original GIS datasets. Local root paths, source metadata,
and a few vector attribute examples are included in the report.

OUTPUTS

results/00_audit_<UTC timestamp>/
  report.txt                Quick status, unresolved inputs, and read errors
  audit.json                Full metadata, environment, masks, stats, sources
  inventory.csv             Paths, sizes, modification times, checksum status
  raster_summary.csv        One record per raster band
  vector_summary.csv        One record per shapefile dataset
  coverage_overview.png     Raster footprints and separate vector comparisons
  product_previews.png      AGB and masked mosaics; first band only
  audit_return.zip           Bundle to return for interpretation

Only existing TIFF/TIFF and SHP datasets are opened as geospatial sources.
All non-hidden source files are inventoried (except results/outputs/code/venv
folders). The .ovr, .tfw, .aux.xml and other sidecars are not independent products.
GeoPackage/GeoJSON/DEM extensions other than TIFF require a later reader update.
No network access or external data download occurs during the audit.

WHAT THE FIRST RUN DOES

- Reads raster CRS, affine transform, bounds, resolution, type, bands, units,
  scale/offset, masks, NoData, overviews, embedded tags and small sidecar text.
- Samples up to 25 non-overlapping native-resolution 64 x 64 windows per band.
  It does not obtain the statistics from reduced-resolution overviews.
- Reports raw values and scale/offset-adjusted values separately. GDAL/driver
  masks and declared NoData are honored. Finite valid zeros are retained.
- Reports sample-estimated valid pixel fraction and projected valid area.
  These are descriptive estimates, not exact area measurements or confidence
  intervals. Sparse valid patches may be missed. An all-empty sample does not
  establish that the whole raster is empty.
- Reads vector schema, attributes, counts, types, holes, CRS and invalid/empty
  geometries. No repair, dissolve, mask selection, reprojection of source data,
  or write to the source datasets is performed.
- Converts vector metrics to metres/metres squared only with known projected
  linear units. Areas are sums of valid feature areas and can double-count
  overlaps. Length includes polygon perimeter and is NOT drainage density.
- Checks grid alignment relative to the named AGB raster. Equal grid spacing
  alone does not imply aligned origins or overlapping valid data.
- Checks complete SHP/SHX/DBF/PRJ sets and reports orphan sidecar basenames.
- Hashes small metadata files; records uncomputed checksums explicitly.

The maps show candidate geometry and raster footprints, not a verified marsh
platform or channel network. Overview maps are in longitude/latitude only for
location checking. These display coordinates are not used to measure distance.
Product previews may use existing overviews, use independent 2-98% colour limits,
and cannot be compared by colour as if they shared one scale. They are not
scientific final figures. Missing CRS prevents reliable location.

An audit report is still produced if individual files cannot be read. A nonzero
exit status (2) indicates read/plot errors; inspect report.txt and return the ZIP.
Zero reported errors does not mean source geometry or scientific assumptions
have been validated. Inspect the invalid counts and warnings in audit.json.

OPTIONAL COMPLETE COUNTS AND CHECKSUMS

python SiltShuffle_stage00/audit_marsh.py --root . --full-stats --sha256

This scans every band's native pixels in bounded windows and hashes all input
files. It can be slow for large data. Exact counts/min/max/mean are added;
quantiles remain sampled. Pixel-derived areas use projected CRS units, not a
geodesic correction. Every run uses a new timestamped output folder. An explicit
--out path must not already exist. --no-plots skips figure generation.

WHAT REMAINS TO DECIDE BEFORE DISTANCE ANALYSIS

1. Confirm the actual site from coordinates and provenance. NorthInlet in a
   filename is suggestive, not a verified site identification. NIWB is the
   intended mapped-network case for the December work, subject to inspecting
   which inputs actually contain that network.
2. Establish whether marshAreaLine contains marsh perimeters, channel banks,
   channel centerlines or another feature type. Polygon boundaries and holes
   cannot automatically be treated as tidal channel edges.
3. Select complete physical platform units and include nearby channel sources
   outside reporting crops where they can be the nearest source.
4. Confirm source units/methods/dates for AGB and species outputs. Tile suffixes
   20231 through 20238 do not prove eight years or eight acquisition dates.
5. Decide grid resolution, bank/centerline interpretation and any defensible
   width assumptions. Preserve physical domain normalization for S(d).

NEXT ANALYSIS AFTER REVIEW

Stage 01: pilot physical platform + verified channel representation; nearest
channel-edge distance map and distribution, then full suitable analysis units.

Stage 02: S(d) = A(distance > d)/A_platform with equal distances receiving equal
values; q = S^Lambda. Begin scenarios at Lambda=3 and q<0.10. Compare 4/8-neighbour
patch connectivity; check grid/domain/bank-width sensitivity. Match parallel
controls by platform area and centerline drainage density, not bank length.
The handoff's 3.6, 8.3 and ~7 ratios are prior synthetic claims, not observations
from these new files and not replication results of this package.

Stage 03: conditional vegetation associations where elevation and species data
support them. AGB is standing biomass, not annual production. Without reliable
DEM, report descriptive associations separately. q is a monotonic transform of
distance within a unit; it is not an independent explanatory variable or field
validation of sediment delivery. Do not renormalize S on the vegetation subset.

VERIFICATION

python -m unittest discover -s SiltShuffle_stage00 -p 'test_audit.py' -v

Tests use temporary synthetic data for masks/zeros/NaN, scale and offset, grid
alignment, sampling windows, CRS area handling, invalid polygons/holes/feet,
and return-bundle creation after a failed input. Original source bytes are
checked for preservation in the CLI test. No real-site numeric results included.

API REFERENCES

https://rasterio.readthedocs.io/en/stable/topics/masks.html
https://rasterio.readthedocs.io/en/stable/api/rasterio.io.html
https://fiona.readthedocs.io/en/stable/manual.html

Dependency ranges are in requirements.txt; actual versions are recorded with
each run. tested_environment.txt records the environment used for fixture tests.
