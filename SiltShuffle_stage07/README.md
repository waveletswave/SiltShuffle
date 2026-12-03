# Stage 07: one basin length for the marsh against the basin length of every cell (AGU 2026)

Brad (3 Dec): keep the 3 m network. The method of Lester et al. (preprint) uses one basin length L
for a marsh, which is Stage 06. Show that first, then what changes once the channel network is taken
into account, and judge it on North Inlet. With the network, every place has its own distance from a
channel to the divide. Stage 07 compares the two readings of L on the 3 m network, under the decay
law and the parameters of Stage 06:

- **Single L (as in Lester et al.)**: one L for the marsh, C = exp(−Λ d / L).
- **Local L (from the channel network)**: the L of each cell's own transect, C = exp(−Λ d / L_cell).

Step 1 (`local_basin_length.py`): L_cell of every cell, the distribution, mean and percentiles of
the relative concentration under both readings, predicted deposition by distance, the cells far from
the supply banks, island means, Brad's measure of the channel-to-divide distance, and 1 m grids. It
runs only on the state that Stage 05 checked, and it must reproduce the committed Stage 06 table
before it writes anything.
`transects.py`: the geometry (rays, discs, peaks and the divide line) on plain arrays.
Step 2 (`plot_local_basin_length.py`): figures.
Step 3 (`build_stage07_report.py`): compares the record run with the replica run, records the
differences of a run on the other version of the geometry, and assembles
`reports/stage07_local_basin_length/`.
`compare_stage07.py` compares two runs. `test_stage07.py`: synthetic tests of the code.
`RUN_LOCAL.md`: step-by-step local run (Chinese). Stage 03 to 06 files are imported and not modified.

## Definitions

| Quantity | Definition |
|---|---|
| d | Straight-line distance from a 0.5 m cell centre to the nearest supply bank of the 3 m network: the Stage 04 field. |
| Λ | L / L_D = w_s T / (β δ), with β = 3, δ = 0.7 m, T = 12.42 h (Stage 05). w_s = 1.0 × 10⁻⁴ m/s is the main case (Λ = 2.13); 0.5 and 1.5 × 10⁻⁴ m/s are sensitivity cases (Λ = 1.06 and 3.19). |
| Single L | L = A / P_w, platform area per unit length of supply bank: 82.02 m (Stages 05 and 06). C = exp(−Λ d / L) = exp(−d / L_D). |
| Local L, ray (main) | L_cell is the length of the ray that starts at the nearest supply-bank point (the foot of the cell on its nearest 0.25 m bank piece), passes through the cell centre and runs straight on to the divide: the first point where another supply bank is nearer than the bank the ray left by more than 0.5 m. A ray also ends where it leaves the platform (a road, an upland edge, a trapped water body or any other cell that is neither platform nor a removed creek). All cells along one ray share its L. |
| Local L, disc (upper value) | L_cell is the radius of the largest disc that holds the cell and no supply bank. It is not smaller than the ray length (to within the 0.5 m), because the end of a ray is the centre of such a disc. Only supply banks limit the radius, so a strip between a channel and an upland edge has its full width as radius; a disc does not reach across cells that are not platform. Radii are found in classes (0.5 m apart below 10 m, 1 m apart to 30 m, 3 % apart above), a disc may reach one cell beyond its radius on the grid, and a cell is given the upper edge of its class. |
| C with a local L | exp(−Λ d / L_cell). L_cell is never below d, so C is never below exp(−Λ): 0.345, 0.119 and 0.041 at the three settling velocities. This floor is set by the model, not found. |
| Grids | L_cell is calculated on the 1 m grid (every second 0.5 m cell in both directions). A 0.5 m cell takes the L of the sampled cell of its 2 × 2 block, or of the nearest sampled platform cell where that one is not platform. All statistics are over the 0.5 m platform cells, as in Stages 04 to 06. |
| Distribution, percentiles, predicted deposition | As in Stage 06: share of the platform with C below each of 121 levels; C_pNN; the cells within distance x of a supply bank hold Σ(d ≤ x) C / Σ C of the predicted deposition. |
| Beyond the single L | The cells farther than 82.02 m from a supply bank (37.0 % of the platform), and those of them on the five islands of at least 100 ha (32.1 %): mean and median C, and their share of the predicted deposition. |
| End of a ray | At the edge of the platform, or at a divide. At a divide, the angle between the ray and the direction away from the bank point that takes over: 180° where the ray runs straight at the other bank, below 90° where that bank lies beside the ray (a bend of the same bank or of a neighbouring one). |
| Peaks (Brad, 2 Dec) | Cells of the 1 m distance grid that are farther from the supply banks than all eight neighbours. Peaks with a neighbour off the platform are listed apart. Their distances are channel-to-divide distances at the summits of the distance field. |
| Divide line | Pairs of neighbouring 1 m cells (sharing a side) whose nearest supply-bank points are more than 5 m apart. The divide between them is the perpendicular bisector of the two bank points; the pair carries its length between the two cell centres, and its distance to the banks is taken on the divide. Statistics are weighted by length. Listed apart: the part where the two banks face each other (seen from the divide under 90° or more). |

The tolerance of 0.5 m, the 5 m of the divide line and the 90° are set, not found. `ray_checks.csv`
gives the mean and median C for tolerances of 0.25 and 1.0 m, and for rays that end where the nearest
bank point is more than 5 m from the foot of the ray (the other rule considered on 3 December).

## Run (repo root)

```bash
python -m unittest discover -s SiltShuffle_stage07 -p 'test_*.py' -v
python SiltShuffle_stage07/local_basin_length.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --check-run results/05_deposition_20261202_local \
    --out results/07_local_basin_length_20261203_local
python SiltShuffle_stage07/plot_local_basin_length.py --run results/07_local_basin_length_20261203_local
python SiltShuffle_stage07/compare_stage07.py results/07_local_basin_length_20261203_claude_same_inputs results/07_local_basin_length_20261203_local
python SiltShuffle_stage07/build_stage07_report.py \
    --run results/07_local_basin_length_20261203_local \
    --replica results/07_local_basin_length_20261203_claude_same_inputs \
    --other-geometry results/07_local_basin_length_20261203_claude \
    --out reports/stage07_local_basin_length
```

`--check-run` is the Stage 05 run folder that holds `stage04_check.json` and the 1 m distance and
island grids written by `SiltShuffle_stage05/check_stage04.py`. The run needs about 5 GB of memory.

## Checks

1. Run guard (Stage 05), as in Stage 06: SHA-256 of the two inputs and of the guarded files; the
   distances and islands rebuilt here against the 1 m grids of `--check-run`; platform area, supply
   banks, mean distance and the areas farther than 50, 100 and 200 m against Stage 04.
2. Stage 06 regression. The Single L values of the 3 m network at w_s = 1.0, 1.4 and
   2.0 × 10⁻⁴ m/s must equal `reports/stage06_concentration/metrics.csv` (relative tolerance 1e-5):
   114 values. Nothing is written otherwise.
3. Uniform L. The Local L routines, given the single L in every cell, must return the Single L
   values at the three settling velocities of this stage: 136 values.
4. Bank pieces and distances. The supply-bank pieces are cut again to obtain their directions; they
   must be the pieces of Stage 05, and the distances from the 1 m cells to them must equal the Stage
   04 distance grid exactly.
5. Rays. Every ray must end, at a divide or at the edge of the platform. On every 298th platform
   cell of the 1 m grid (50,004 cells) the ray is walked again in steps of 0.25 m with the nearest
   bank piece looked up exactly at every step; `ray_checks.csv` records the agreement. The disc
   radius must not fall below the ray length (the share of cells where it does is recorded).
6. Synthetic tests (`test_stage07.py`). Closed forms for the ray length and the disc radius: a strip
   between two parallel banks (L = half-width), a round island (L = radius), a rectangle along the
   grid and turned by 17° and 31° (centre line and corner diagonals), a bank facing an upland edge
   (the ray ends at the edge), ground that is not platform in the path of a ray or a disc, and an
   irregular shape on which the rays are compared with the reference walk. Also the peak rule, the
   length of the divide line, the transfer to the 0.5 m cells, the statistics against Stage 06 on the
   strip of the Stage 05 tests, and the tolerances of the comparison. The shapes check the code only.
   They are not controls for North Inlet.
7. Independent replica run in a Linux environment on the same two input files as the record run
   (`inputs.json` in the replica folder gives their SHA-256), compared value by value with
   `compare_stage07.py`: relative tolerance 1e-5, as in Stages 04 to 06. One value has its own
   tolerance of 0.01 m: the 99th percentile of the difference between the reference walk and the fast
   walk in `ray_checks.csv`, about 0.15 m, which moves by a millimetre from one platform to another.
8. Other geometry. In Stages 04 to 06 the replica ran on the geometry recovered from the Stage 01
   PDF, which lies within 0.03 mm of the geometry derived from the shapefiles. Distances do not
   notice such a difference. The end of a ray can: it depends on which bank piece is nearest and on
   where a straight line first meets another bank. A run on the recovered geometry is therefore
   compared in the same way, and its differences are recorded, not required to vanish
   (`--other-geometry`; findings, Checks).
9. Report (`build_stage07_report.py`). Written only from a run made with the code as it is, resting
   on a Stage 04 check that included the 1 m grids, with checks 2, 3 and 5 passed, figures not older
   than its tables, and in agreement with the replica run, which must have read the input files of
   the record run.

## Outputs (run folder, local only)

- `metrics.csv`: one row per reading (Single L, Local L ray, Local L disc) and settling velocity: Λ,
  the floor exp(−Λ), mean C, percentiles of C, shares of the platform with C below 0.01, 0.05, 0.1,
  0.2 and 0.5, shares of the area and of the predicted deposition within 10, 20, 50 and 100 m, the
  distances holding half and 90 % of the deposition, and C and the deposition beyond the single L.
- `distribution.csv`, `deposition_by_distance.csv`, `islands.csv`, `islands_by_size.csv`: as in Stage
  06, per reading; `islands.csv` also has the mean and median L_cell of each island.
- `basin_length.csv`, `basin_length_distribution.csv`: mean, harmonic mean and percentiles of L_cell
  over the platform, and the share of the platform with L_cell below 0, 5, ..., 400 m.
- `ray_ends.csv`: share of the 1 m platform cells whose ray ends at the edge of the platform and at
  a divide, by the angle at which the other bank is met.
- `ray_checks.csv`: reference walk, the 5 m rule, tolerances of 0.25 and 1.0 m, disc against ray.
- `divide.csv`, `divide_classes.csv`: peaks and divide line: number or length, mean, quantiles and
  maximum of the distance to the supply banks, and shares by distance class.
- `grid_w3_C_single.tif`, `grid_w3_C_local_ray.tif`, `grid_w3_C_local_disc.tif`: 1 m grids of C at
  w_s = 1.0 × 10⁻⁴ m/s. `grid_w3_L_ray_m.tif`, `grid_w3_L_disc_m.tif`: L_cell.
  `grid_w3_ray_end.tif`: 1 divide with the other bank facing the ray, 2 edge of the platform,
  3 divide with the other bank beside the ray. `grid_w3_divide.tif`: 1 cell of the divide line,
  2 peak at the edge, 3 interior peak.
- `summary.json`: settings, Λ and floors, platform and single L, ray ends, the checks, code record.
- `fig1_concentration_maps.png`, `fig2_distribution.png`, `fig3_deposition.png`,
  `fig4_basin_length.png`, `fig5_islands.png`.

The committed record is `reports/stage07_local_basin_length/` (tables, figures, `findings.md`,
`provenance.json`).
