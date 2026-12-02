# Stage 04 — per-island closure for northern North Inlet (AGU 2026)

Step 1 (`make_boundaries.py`, 1 Dec 2026): analysis domain and non-source banks, built by
rules instead of hand-drawn QGIS polygons. Rules approved by Brad on 1 Dec.
Step 2 (`closure_per_island.py`, 1 Dec 2026): per-island S, q and low-supply patches at 3 m and 5 m,
with s* sensitivity, absolute remoteness and 1 m grids.
Step 3 (`plot_boundaries.py`, `plot_closure.py`, `plot_exponential_compare.py`): figures.
Step 4 (`build_report.py`): checks the record run against an independent replica run and writes the
committed record to `reports/stage04_closure/`.
`compare_runs.py` compares two runs of step 1 or step 2. `RUN_LOCAL.md`: step-by-step local run (Chinese).
Results and interpretation: [`reports/stage04_closure/findings.md`](../reports/stage04_closure/findings.md).

| Item | Rule |
|---|---|
| Domain | Complete islands of the 5 m network that are at least half covered by the main DEM block, minus those east of the eastern main channel (inside the 30 m units containing the two `EAST_SEEDS`). Every 3 m island lies inside one 5 m island, so 3 m and 5 m use the same complete islands and cells; no domain edge cuts an island. The straight DEM-block edge is kept as `dem_block_reference`. |
| Non-source: road/bridge | NW elevated ridge mapped as a gap (the 12.07 ha body that becomes enclosed at w = 4 m) plus straight digitized edges (≥ 25 m) within 600 m that run along elevated ground (DEM p90 ≥ 0.8 m). |
| Non-source: upland | Banks on the marsh outer envelope (gaps < 300 m closed) whose outer side is land: mean elevation of off-platform cells 4–14 m away ≥ 0.6 m. Beyond the DEM, the label of the nearest DEM-checked outer bank within 2 km is used (`upland_inferred`, checked on the map); with none within 2 km the bank defaults to upland. |
| Stays a supply bank | Outer-envelope banks whose outer side is water (< 0.6 m). The outer-side elevations are bimodal: water −0.6…0.2 m, land 0.8…1.6 m. |

q does not use the DEM; the DEM only sets the domain and bank roles. Bank roles are set for all banks
within 1,000 m of the domain (`MARGIN_M`), more than the largest cell-to-bank distance (490 m at 5 m).

## Run (repo root)

```bash
python -m pip install -r SiltShuffle_stage04/requirements.txt   # if needed
python SiltShuffle_stage04/make_boundaries.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --dem data/interim/SC_DEM_2022_2m_mean.tif \
    --out results/04_boundaries_20261201_local
python SiltShuffle_stage04/closure_per_island.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --out results/04_closure_20261201_local_v2
python SiltShuffle_stage04/plot_boundaries.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --dem data/interim/SC_DEM_2022_2m_mean.tif \
    --out results/04_boundaries_20261201_local
python SiltShuffle_stage04/plot_closure.py --run results/04_closure_20261201_local_v2
python SiltShuffle_stage04/plot_exponential_compare.py --run results/04_closure_20261201_local_v2
python SiltShuffle_stage04/build_report.py \
    --boundaries results/04_boundaries_20261201_local \
    --closure results/04_closure_20261201_local_v2 \
    --replica-boundaries results/04_boundaries_20261201 \
    --replica-closure results/04_closure_20261201_claude_v2 \
    --out reports/stage04_closure
```

`make_boundaries.py --dem-raw data/raw/SC_DEM_2022_0_5m_TB.tif` builds the 2 m DEM if it is missing.
`python SiltShuffle_stage04/compare_runs.py <reference_dir> <local_dir>` compares two runs directly.
The closure needs about 4 GB of memory (5–6 min on Yiyun's Mac, 12 min on 2 CPUs) and writes about
150 MB of 1 m GeoTIFFs (`--no-grids` skips them; the plots need them).
The scripts drop `PROJ_LIB`/`PROJ_DATA` when they point to Homebrew: an older Homebrew `proj.db`
breaks the PROJ bundled with the rasterio/fiona wheels.

### Closure method (step 2)
1. Supply banks at w: original exterior-ring pieces (≤ 0.25 m) within 0.5 m of the exterior rings of the
   platform pruned at w (3w rule for trapped water), minus `non_source`. Interior rings are not sources.
2. Cells: 0.5 m centres of the original platform in the domain (identical for every w).
   d = straight-line distance to the nearest supply bank.
3. Islands at w = connected parts of the pruned platform; removed creeks and filled remnants are "filled" cells.
4. Per island: S = share of the island's original cells farther than d; q = S^3. Filled cells take q
   from the same S, for connectivity only.
5. Low supply q < 0.1; patches 8-connected over original + filled cells; areas count original cells.
6. Comparisons: `unbridged` (filled cells do not connect), `pooled` (one S for the domain),
   `wide_bodies_as_sources` (trapped wide water bodies supply sediment).
7. Λ and q* enter the low-supply mask only through s* = q*^(1/Λ): low supply is the s* of each island
   farthest from its banks. Sensitivity rows: s* = 0.2, 0.3, 0.4, 0.5, 0.6 (column `q_star` = s*^3).
8. Absolute remoteness, independent of the closure: platform area farther than 50/100/200 m from any supply bank.
9. Per island: number of low-supply patches and the share of the island's low-supply area in its largest patch.

### Figures (step 3)
- `boundaries_check.png` (`plot_boundaries.py`): domain, non-source banks and outer edges kept as sources.
- `fig1_supply_classes.png`: q in four log-spaced classes (strong ≥ 0.5, moderate 0.1–0.5, low 0.01–0.1,
  very low < 0.01). Class areas are fixed (20.6/33.0/24.9/21.5 % of every island); their locations are not.
- `fig2_zoom_south.png`: the southern island at 3 m and 5 m.
- `fig3_distance.png`: distance to the nearest supply bank at 3 m and 5 m and its increase.
- `fig4_patches.png`: low-supply patches coloured by area.
- `fig5_metrics.png`: patch metrics against s*, and absolute remoteness.
- `fig6_powerlaw_vs_exponential.png` (`plot_exponential_compare.py`): q = S³ against the exponential
  exp(−3(1 − S)) of Lester et al. (preprint, eq. 7) on the same per-island S; low supply 46.4 % vs 23.2 %.

## Outputs

- Committed record, `reports/stage04_closure/`: `findings.md`, `metrics.csv`, `islands_w3.csv`,
  `islands_w5.csv`, `patches_w3.csv`, `patches_w5.csv`, `closure_summary.json`, `boundaries_summary.json`,
  `figures/`, `provenance.json` (SHA-256 of inputs, code and these files; environment; replica check).
- Local only, regenerated by the scripts (`results/`): `boundaries.gpkg` (`analysis_domain`,
  `dem_block_reference`, `non_source` with field `reason`: road_bridge, upland_dem, upland_inferred;
  `outer_edge_water_kept_as_source` with field `basis`: dem, inferred), `bank_roles.npz` (role of every
  0.25 m bank piece) and the 1 m grids `grid_w*_{distance_m,q,patch_rank,island}.tif`.
- Runs of 1 Dec: record run on Yiyun's Mac (`results/04_boundaries_20261201_local`,
  `results/04_closure_20261201_local_v2`; geometry derived from the source shapefiles) and replica run
  in the cloud (`results/04_boundaries_20261201`, `results/04_closure_20261201_claude_v2`; geometry
  recovered from the Stage 01 PDF). `results/04_closure_20261201_claude/` is the first version
  (no grids or sensitivity).
