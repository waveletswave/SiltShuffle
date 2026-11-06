# Stage 01 vector geometry and boundary-distance pilot

This stage compares the supplied polygon versions, audits linework, repairs
invalid geometry on derived copies, and calculates geometric distances on a
small reviewed candidate. It does not yet classify all edges as tidal-channel
banks or validate a physical marsh basin.

## Run

From the existing SiltShuffle repository root:

```bash
python -m pip install -r SiltShuffle_stage01/requirements.txt
python SiltShuffle_stage01/inspect_geometry.py --source marshAreaDigitization
```

The original input directory is read-only. A new timestamped folder is created
under `results/`. To choose the destination, pass `--out NEW_DIRECTORY`.
An existing output folder is rejected. All source files are SHA-256 checked
before and after the run. The configured inputs must use EPSG:32617.

The default candidate is zero-based source FID 69 in marshAreaPolygon. Its
original attribute `Id` is not the same as its file feature index; many source
Id values are zero. Candidate identity is tied to the source file checksums.
The default grid sizes are 0.5, 1, 2 and 5 metres. Runtime depends on geometry
complexity; full overlay comparisons can take several minutes.

## What is written

- `dataset_comparison.csv`: feature counts, invalidity, area and ring counts.
- `*_repair.csv`: per-feature repairs and alternative-method differences.
- `footprint_differences.csv`: full-versus-variant areas.
- `linework_diagnostics.json`: outer frame, duplication and boundary overlap.
- `pilot_selection.json`: candidate identity, cross-version matches and limits.
- `derived_geometry.gpkg`: repaired full/small features, unions and pilot.
- `pilot_boundary_distance_*m.tif`: distance at interior pixel centres, in metres.
- `pilot_grid_metrics.csv`: sampled area, distance summaries and 4/8 connectivity.
- `geometry_versions.png/pdf`: mapped footprints and candidate location.
- `pilot_boundary_distance.png/pdf`: pilot map and distance distributions.
- `provenance.json`: source/code hashes, configuration, environment and limits.

## Geometry and numerical decisions

Invalid features are repaired with Shapely make_valid(method='linework'), with
lower-dimensional remnants counted and saved separately if present. Valid
features are retained unchanged. The structure repair is calculated as an
alternative and compared per feature. No geometry is snapped, simplified,
buffered or smoothed in the saved repaired outputs or the distance calculation.
Raw areas of invalid inputs are only numeric comparison values, not validated
reference truth. Similar area does not establish similar connectivity.

Line/boundary comparisons additionally use 1 mm, 1 cm and 10 cm precision grids
as diagnostics. These rounded geometries never define the distance boundary.
An axis-aligned rectangle is flagged for the no-frame diagnostic only when it
strictly encloses the full union and its boundary is disjoint from that union.
This identifies an external frame, not the roles of all remaining edges.

The candidate must be an already-valid source Polygon, match a standalone
polygon component of the full union, and have no intersection with other
repaired source features. Interior clearance and version agreement are
screening checks, not proof of physical completeness or representativeness.

Each distance is the exact GEOS Euclidean distance from a sampled point to the
nearest vector boundary segment. Every exterior/interior ring is retained.
Pixel centres outside the polygon, on the boundary or inside holes are NoData.
Grid origins are integer multiples of the chosen resolution in EPSG:32617.
Float64 distances produce the summary statistics; GeoTIFFs store float32.
Area statistics are equal-cell, centre-sampling approximations. The reported
maximum is the maximum among sampled centres, not the continuous maximum.

Mask connectivity describes the sampled pilot support, not low-supply patches.
It must not be interpreted as hydrologic connectivity. S(d), q, channel drainage
density, matched parallel controls and vegetation associations are deferred
until physical source boundaries and normalization domains are defensible.

## Tests

```bash
python -m unittest discover -s SiltShuffle_stage01 -p 'test_*.py' -v
```

The nine focused synthetic tests cover analytic square distances, holes,
strict centre masks, vector-unit checks, nearest-segment queries, external
frames, duplicates and preservation of a real rectangular polygon boundary.

## References

- https://shapely.readthedocs.io/en/stable/reference/shapely.make_valid.html
- https://shapely.readthedocs.io/en/stable/strtree.html
