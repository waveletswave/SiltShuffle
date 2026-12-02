# Stage 02 pilot: sediment-supply closure on FID 69

This stage computes the planned closure on the reviewed Stage 01 candidate
(zero-based source FID 69 of marshAreaPolygon, a standalone 9.70 ha mapped
component):

    S(d) = A(distance > d) / A_platform      strict exceedance; equal d share S
    q    = S(d) ** Lambda                     normalized concentration index
    low supply: q < q*

It maps q, identifies low-supply patches under 4- and 8-neighbour rules,
tests grid, threshold, Lambda, bank-length-scale and boundary-offset
sensitivity, and compares the pilot with equal-area parallel-channel controls
matched by equivalent channel density. q is a model index under stated
assumptions; it is not measured deposition, accretion or concentration.

## Run on the source data (authoritative)

From the repository root, with the Stage 01 environment:

```bash
python -m pip install -r SiltShuffle_stage02/requirements.txt
python SiltShuffle_stage02/supply_pilot.py --source marshAreaDigitization
```

The source directory is read-only and SHA-256 checked before and after the
run. Distances use the Stage 01 functions in `SiltShuffle_stage01/distance_pilot.py`
unchanged, and `stage01_crosscheck.csv` compares valid-cell counts and mean
distances with `reports/stage01_geometry/pilot_grid_metrics.csv`. A new
timestamped folder is written under `results/`; pass `--out NEW_DIRECTORY` to
choose it. Runtime is about 20 s.

## Run on recovered geometry (how the committed report was produced)

The committed report was prepared in a session without access to the source
shapefiles. `tools/recover_pdf_geometry.py` rebuilds the pilot and the repaired
Full and Small unions from the vector paths in the committed Stage 01
`geometry_versions.pdf` and validates them against Stage 01 tables:

```bash
python SiltShuffle_stage02/tools/recover_pdf_geometry.py \
  --pdf reports/stage01_geometry/geometry_versions.pdf \
  --pilot-json reports/stage01_geometry/pilot_selection.json \
  --comparison-csv reports/stage01_geometry/dataset_comparison.csv \
  --out results/00_recovered_geometry
python SiltShuffle_stage02/supply_pilot.py \
  --geometry results/00_recovered_geometry/recovered_geometry.gpkg --layer pilot_fid69
```

The recovered pilot differs from the recorded Stage 01 values by -3.9e-6 m2 in
area, 6.7e-6 m in perimeter and at most 2.5e-6 m in bounds, and it reproduces
every Stage 01 grid exactly (same valid cells; mean distance within 1.4e-7 m).
Re-running with `--source` should therefore reproduce the report to the printed
precision; that run is still the authoritative record.

## Outputs

- `supply_metrics.csv`: one row per case x closure x grid x Lambda x q* x connectivity.
- `exceedance_curves.csv`: S(d) for the pilot grids and analytic strip/disk references.
- `channel_density_scale.csv`: perimeter, equivalent density P/(2A) and strip width
  after 0-5 m Douglas-Peucker simplification.
- `parallel_controls.csv`: control definitions (W, strip count, length, rule).
- `boundary_offset_sensitivity.csv`: +-0.5 and +-1 m boundary offsets.
- `stage01_crosscheck.csv`, `headline_metrics.json`, `provenance.json`.
- `pilot_S_0.5m.tif`, `pilot_q_lambda3_0.5m.tif`, `pilot_lowsupply_patches8_*.tif`,
  `pilot_S_flowpath_0.5m.tif` (results folder only).
- Figures: `supply_maps`, `supply_curves`, `pilot_vs_parallel`,
  `closure_structure_check` (PNG and PDF). `--slide-figures` also writes
  large-type PNGs without figure titles or captions to `slide_figures/`.
  `tools/context_map.py` draws the locator map (`--slide` for the large-type version).

## Definitions and decisions

- A_platform is the sampled support (valid cells x cell area), so S is
  normalized on exactly the cells on which patches are evaluated.
- Two quantities are fixed by the closure for any geometry: the low-supply area
  fraction equals q*^(1/Lambda) and the platform-mean q equals 1/(Lambda+1).
  They are reported as checks. Geometry enters through threshold distances and
  the arrangement of low-supply cells.
- d* is the smallest distance among low-supply cells. Depth = d - d* is the
  distance from a low-supply cell to the q = q* contour.
- Effective mesh = sum(a_i^2) / sum(a_i), the expected size of the patch that
  contains a random low-supply cell.
- Parallel controls: strips of bank-to-bank width W with both long sides as
  sources and divides at the strip ends, total area equal to the pilot. The
  primary match uses W = 2A/P (equivalent centreline density P/(2A) when every
  bank faces one channel that has a second bank). The centreline network is not
  mapped, so this is a bank-based proxy; its sensitivity to the bank-length
  measurement scale is tabulated. The layout (strip count, length) changes the
  control's patch count and effective mesh but not S(d), d* or depth.
- The flow-path closure (S normalized within straight-ray streamtubes from 5 m
  bank stations) is exploratory and is not the planned closure.

## Tests

```bash
python -m unittest discover -s SiltShuffle_stage02 -p 'test_*.py' -v
```

Ten synthetic tests cover strict exceedance and ties, the two closure
invariants, 4/8 connectivity, the Stage 01 sampling convention, analytic
parallel-strip and disk exceedance, and flow-path/platform agreement on a long
strip.
