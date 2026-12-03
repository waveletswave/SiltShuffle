# Stage 05: one deposition length for the whole marsh (AGU 2026)

Stage 04 normalizes distance within each island (q = S^Λ), which fixes the low-supply share of every
island at q*^(1/Λ). Stage 05 lets supply decay with absolute distance from the nearest supply bank,
with one deposition length L_D for the whole marsh: the exponential of Lester et al. (preprint,
eq. 7), with their basin length L taken from the channel network as platform area per unit length of
supply bank. The low-supply area is then a result of the channel network. Plan, settled decisions and
open choices: `docs/handoff_20261202.md`.

Step 1 (`check_stage04.py`): recalculates the whole Stage 04 record with the Stage 05 bookkeeping and
compares it with the committed tables (148 rows) and with the 1 m grids of the Stage 04 run.
Step 2 (`deposition_length.py`): low-supply share, mean q and low-supply patches under one L_D, and a
cell-by-cell comparison with the per-island power law of Stage 04. It runs only after step 1 has
passed in the same run folder, on the same inputs and code.
Step 3 (`plot_deposition_length.py`): figures.
Step 4 (`build_stage05_report.py`): compares the record run with the replica run and assembles
`reports/stage05_deposition_length/`.
`bookkeeping.py` restates the setup that Stage 04 keeps inside `closure_per_island.main` (grid, islands,
bank roles, distances). Stage 03 and Stage 04 files are imported and not modified.
`compare_stage05.py` compares two runs. `test_stage05.py`: synthetic tests of the code.
`RUN_LOCAL.md`: step-by-step local run (Chinese).

## Definitions

| Quantity | Definition |
|---|---|
| d | Straight-line distance from a 0.5 m cell centre to the nearest supply bank at width w. The Stage 04 field: same cells, banks and bank roles, w = 3 m (main) and 5 m (sensitivity). |
| A | Platform of the domain, original platform cells only: 1,490.10 ha at both widths. Removed creeks and filled remnants (filled cells) and open water are not counted. |
| P_w | Supply banks on the domain islands at width w, along the polyline: 181.67 km (3 m) and 142.33 km (5 m). Non-source banks and banks of islands outside the domain are not counted. |
| L_w = A / P_w | Platform area per unit length of supply bank: L_3 = 82.02 m, L_5 = 104.69 m. Between parallel channels it is the distance from a channel to the divide (the L of the preprint), or 1 / (2 × drainage density). |
| Λ = w_s T / (β δ) | δ = 0.7 m (tidal amplitude; tidal range 1.4 m), T = 12.42 h, β = 3. Λ = 2.13 / 2.98 / 4.26 for w_s = 1.0 / 1.4 / 2.0 × 10⁻⁴ m/s. |
| L_D = β L (δ / T) / w_s = L / Λ | Deposition length of the preprint. (b), main: L = L_w, so L_D follows the network. (a), bracket: L = L_3 at every width, so L_D does not adjust when narrow channels are removed. At 3 m the two are the same. |
| q | exp(−d / L_D). A normalized suspended-sediment concentration under these assumptions (Φ/Φ₀ of the preprint), not measured deposition. |
| Low supply | q < q*, i.e. d > d_q = L_D ln(1/q*) (strict): one distance threshold for the marsh. |
| Low-supply share | Share of the cells with d > d_q, exact from the sorted distances. It is the pooled S(d) of Stage 04 at d_q. |
| Mean q | Mean of exp(−d / L_D) over the cells. It does not depend on q*. |
| Exponential distances | Reference beside each low-supply share and mean q: their values if d were exponentially distributed over the platform with scale L_w, exp(−d_q / L_w) and 1 / (1 + L_w / L_D). Under (b) these are q*^(1/Λ) and 1 / (1 + Λ) for every network. |
| Patches | 8-connected over original and filled cells. A filled cell is low when its own d exceeds the same d_q; it connects patches and adds no area. Areas count original cells only. |
| Comparison with Stage 04 | At the central cases, every original cell is classed under both closures (strong q ≥ 0.5, moderate 0.1–0.5, low 0.01–0.1, very low q < 0.01): the per-island power law q = S³ of Stage 04, recalculated here, and q = exp(−d / L_D). Shares of the platform with the same low-supply label and the same class, and low-supply shares of the islands smaller than 10 ha, of 10 to 100 ha and of at least 100 ha. |

Symbols. β and δ are the symbols of the preprint (eq. 7 and Table S1). `docs/handoff_20261202.md` and
the Stage 04 findings show them as ϖ and ε, an artifact of the PDF text layer; the values are the same.

Bank length. Banks are cut into pieces no longer than 0.25 m (mean 0.236 m). Stage 04 reports bank
length as the number of pieces times 0.25 m (191.73 and 149.90 km), which is 5.5 % and 5.3 % more than
the polyline. Distances, q and patches use only the piece midpoints and are not affected. Stage 05
takes P_w along the polyline (`BANK_LENGTH` in `deposition_length.py`); with the Stage 04 lengths L
would be 77.72 and 99.41 m. `summary.json` gives both.

Named cases at q* = 0.1 (L_D / d_q in m):

| w_s (10⁻⁴ m/s) | Λ | 3 m | 5 m (b) | 5 m (a) |
|---|---|---|---|---|
| 1.0 | 2.129 | 38.5 / 88.7 | 49.2 / 113.2 | 38.5 / 88.7 |
| 1.4 | 2.981 | 27.5 / 63.4 | 35.1 / 80.9 | 27.5 / 63.4 |
| 2.0 | 4.258 | 19.3 / 44.4 | 24.6 / 56.6 | 19.3 / 44.4 |

## Run (repo root)

```bash
python -m pip install -r SiltShuffle_stage05/requirements.txt   # if needed
python -m unittest discover -s SiltShuffle_stage05 -p 'test_*.py' -v
python SiltShuffle_stage05/check_stage04.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --reference-run results/04_closure_20261201_local_v2 \
    --out results/05_deposition_20261202_local
python SiltShuffle_stage05/deposition_length.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --out results/05_deposition_20261202_local
python SiltShuffle_stage05/plot_deposition_length.py --run results/05_deposition_20261202_local
python SiltShuffle_stage05/compare_stage05.py results/05_deposition_20261202_claude_full results/05_deposition_20261202_local
python SiltShuffle_stage05/build_stage05_report.py \
    --run results/05_deposition_20261202_local \
    --replica results/05_deposition_20261202_claude_full \
    --out reports/stage05_deposition_length
```

`--points full` (default) calculates the patches at w_s = 1.0, 1.4 and 2.0 × 10⁻⁴ m/s with q* = 0.1
(3 m, 5 m (b), 5 m (a)), at q* = 0.05 and 0.2 with 1.4 × 10⁻⁴ m/s, an unbridged comparison at the three
central cases, and d_q = 20, 30, ..., 150 m for the patch trend. `--points central` calculates only the
three central cases (w_s = 1.4 × 10⁻⁴ m/s, q* = 0.1). The low-supply curve, the sweep of w_s (51 values,
both options, q* = 0.05 / 0.1 / 0.2) and the comparison with Stage 04 are always written. The report
needs a full run. Each step needs about 4 GB of memory, like the Stage 04 closure.

## Checks

1. Stage 04 regression (`check_stage04.py`). All 18 rows of `metrics.csv` (per island, unbridged, five
   s*, pooled, wide water bodies as sources) and the two per-island tables (71 + 59 rows) are
   recalculated and compared with `reports/stage04_closure/` under the rules of
   `SiltShuffle_stage04/compare_runs.py` (relative tolerance 1e-5): 148 rows. With `--reference-run`
   the 1 m distance and island grids must equal those of the Stage 04 run cell by cell. The pooled
   low-supply mask must equal the threshold mask d ≥ d* cell by cell.
2. Run guard. `stage04_check.json` is written to the run folder with the SHA-256 of the two inputs
   (geometry, `boundaries.gpkg`) and of `bookkeeping.py`, `width_pruning.py`, `closure_per_island.py`
   and `make_boundaries.py`. `deposition_length.py` checks each of them, and the distances and islands
   it rebuilds against the 1 m grids written by step 1, and stops at any difference. Platform area,
   supply banks, mean distance and the areas farther than 50, 100 and 200 m must equal the Stage 04
   values.
3. Synthetic tests (`test_stage05.py`). On a strip between two parallel supply banks the low-supply
   share is 1 − d_q / L, mean q has its closed form and the low supply is one patch; filled cells
   connect patches and add no area; threshold counts equal the double-precision comparison; the
   comparison with the per-island power law gives the shares worked out by hand. The strip checks the
   code only. It is not a control for North Inlet.
4. Quick look of 2 Dec. `summary.json` repeats the quick-look quantities of
   `docs/handoff_20261202.md` (L from pieces × 0.25 m) next to the quick-look values.
5. Independent replica run on the geometry recovered from the Stage 01 PDF, compared value by value
   with `compare_stage05.py`.
6. Report (`build_stage05_report.py`). `summary.json` records the SHA-256 of `deposition_length.py`
   and of the guarded files at run time. The report is written only from a full run made with the
   code as it is, whose Stage 04 check included the 1 m grids, whose figures are not older than its
   tables, and which agrees with the replica run.

## Outputs (run folder, local only)

- `stage04_check.json`, `stage04_check/` (recalculated Stage 04 tables), `grid_w{3,5}_distance_m.tif`,
  `grid_w{3,5}_island.tif` (step 1).
- `metrics.csv`: one row per width and case: Λ, L, L_D, d_q, low-supply area and share, mean q, patch
  counts, largest patch and ten largest patches (ha, share of the low-supply area, share of the
  platform), effective mesh Σa²/Σa. At 3 m option (a) equals (b) and is not repeated.
- `sweep_ws.csv`: low-supply share and mean q against w_s for 3 m, 5 m (b) and 5 m (a), each with its
  reference for exponentially distributed distances.
- `curve_low_share.csv`: low-supply share against d_q, 0 to 500 m, with exp(−d_q / L) beside it.
- `islands.csv`, `patches.csv`: per island and per patch, for the named cases.
- `stage04_comparison.csv`: per central case, shares of the platform that are low supply under both
  closures, under one only and under neither, share with the same class, and the class shares of each.
  `islands_by_size.csv`: low-supply share of three island size classes under both.
- `grid_w3_b_patch_rank.tif`, `grid_w5_b_patch_rank.tif`, `grid_w5_a_patch_rank.tif`: 1 m patch grids of
  the central cases. `grid_w*_agreement.tif`: 1 supplied in both, 2 low in both, 3 low only per island,
  4 low only with one L_D. `summary.json`: settings, L by both bank lengths, quick-look check, code record.
- `fig1_low_share.png`, `fig2_supply_maps.png`, `fig3_patches.png`, `fig4_patch_metrics.png` (full run),
  `fig5_stage04_comparison.png`.

The committed record is `reports/stage05_deposition_length/` (tables, figures, `findings.md`,
`provenance.json`).
