# Stage 06: sediment concentration on the platform (AGU 2026)

Brad (2 Dec): calculate the sediment concentration by the method of Lester et al. (preprint), with
the channel network and channel density of this project. Stage 06 applies their eq. 7 to every
platform cell: the distance x of their transect becomes the distance d to the nearest supply bank of
the mapped network, and their basin length L becomes the platform area per unit length of supply
bank. The decay law and its parameters are theirs. This is the closure of Stage 05, option (b),
reported as a concentration at the default settling velocity of the preprint.

Step 1 (`concentration.py`): distribution, mean and percentiles of the relative concentration over
the platform, predicted deposition by distance, island means and 1 m grids. It runs only on the state
that Stage 05 checked, and it must reproduce the committed Stage 05 tables before it writes anything.
Step 2 (`plot_concentration.py`): figures.
Step 3 (`build_stage06_report.py`): compares the record run with the replica run and assembles
`reports/stage06_concentration/`.
`compare_stage06.py` compares two runs. `test_stage06.py`: synthetic tests of the code.
`RUN_LOCAL.md`: step-by-step local run (Chinese). Stage 03, 04 and 05 files are imported and not modified.

## Definitions

| Quantity | Definition |
|---|---|
| d | Straight-line distance from a 0.5 m cell centre to the nearest supply bank at width w: the Stage 04 field, w = 3 m (main) and 5 m (sensitivity). |
| L_w = A / P_w | Platform area per unit length of supply bank (Stage 05): 82.02 m at 3 m and 104.69 m at 5 m. Between parallel channels it is the distance from a channel to the divide, the L of the preprint, or 1 / (2 × drainage density). |
| L_D = β L (δ / T) / w_s | Deposition length of the preprint (eq. 7), β = 3, δ = 0.7 m, T = 12.42 h. (b), main: L = L_w. (a), bracket: L = L_3 at 5 m. |
| w_s | 1.0 × 10⁻⁴ m/s, the default of the preprint (Table S1; Brad, 2 Dec), is the main case. 1.4 and 2.0 × 10⁻⁴ m/s are sensitivity cases. L_D = 38.5 / 27.5 / 19.3 m at 3 m and 49.2 / 35.1 / 24.6 m at 5 m (b). |
| C = Φ/Φ₀ | exp(−d / L_D): suspended-sediment concentration relative to the concentration Φ₀ at the supply banks, which is taken as the same at every bank and is not specified. C is the q of Stages 04 and 05. |
| Distribution | Share of the platform with C < x, exact from the sorted distances (C < x where d > L_D ln(1/x)), on 121 levels from 0.001 to 1. Beside it x^(L_D / L_w), its value if d were exponentially distributed with scale L_w; under (b) this is x^(1/Λ) for every network. |
| Percentiles | C_pNN: NN % of the platform has C at or below this value. An order statistic of the distances, no interpolation. C_p50 is the median. |
| Predicted deposition | The deposition rate of the preprint is w_s Φ. The cells within distance x of a supply bank therefore hold Σ(d ≤ x) C / Σ C of the deposition. Also the distance within which half and 90 % of it falls, and the share of the platform that this is. A prediction of the closure, not measured deposition. |
| Islands | Mean C and C at the median distance of each island; area-weighted mean C of the islands smaller than 10 ha, of 10 to 100 ha and of at least 100 ha. |

An absolute concentration is C times Φ₀. No channel concentration for North Inlet is used here.

## Run (repo root)

```bash
python -m unittest discover -s SiltShuffle_stage06 -p 'test_*.py' -v
python SiltShuffle_stage06/concentration.py \
    --geometry results/01_geometry_review/derived_geometry.gpkg \
    --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
    --check-run results/05_deposition_20261202_local \
    --out results/06_concentration_20261203_local
python SiltShuffle_stage06/plot_concentration.py --run results/06_concentration_20261203_local
python SiltShuffle_stage06/compare_stage06.py results/06_concentration_20261203_claude results/06_concentration_20261203_local
python SiltShuffle_stage06/build_stage06_report.py \
    --run results/06_concentration_20261203_local \
    --replica results/06_concentration_20261203_claude \
    --out reports/stage06_concentration
```

`--check-run` is the Stage 05 run folder that holds `stage04_check.json` and the 1 m distance and
island grids written by `SiltShuffle_stage05/check_stage04.py`. The run needs about 4 GB of memory.

## Checks

1. Run guard (Stage 05). The SHA-256 of the two inputs and of `bookkeeping.py`, `width_pruning.py`,
   `closure_per_island.py` and `make_boundaries.py` must equal those recorded by the Stage 04 check in
   `--check-run`; the distances and islands rebuilt here must equal its 1 m grids cell by cell; platform
   area, supply banks, mean distance and the areas farther than 50, 100 and 200 m must equal the
   Stage 04 values.
2. Stage 05 regression. For every width, option and settling velocity, mean C and the shares of the
   platform with C < 0.05, 0.1 and 0.2 must equal the mean q and the low-supply shares of
   `reports/stage05_deposition_length/sweep_ws.csv` (relative tolerance 1e-5): 54 values. Nothing is
   written otherwise.
3. Synthetic tests (`test_stage06.py`). On a strip between two parallel supply banks the shares below
   a level equal direct counts, the mean has its closed form (a geometric series), the percentiles are
   the expected order statistics, and the deposition within a distance and the distance holding a share
   of it follow from the same series. The strip checks the code only. It is not a control for North
   Inlet.
4. Independent replica run on the geometry recovered from the Stage 01 PDF, compared value by value
   with `compare_stage06.py`.
5. Report (`build_stage06_report.py`). `summary.json` records the SHA-256 of `concentration.py`, of
   `deposition_length.py` and of the guarded files at run time, and of the Stage 05 table used in
   check 2. The report is written only from a run made with the code as it is, resting on a Stage 04
   check that included the 1 m grids, with figures not older than its tables, and in agreement with the
   replica run.

## Outputs (run folder, local only)

- `metrics.csv`: one row per width, option and settling velocity: Λ, L, L_D, mean C, percentiles of C,
  shares of the platform with C below 0.01, 0.05, 0.1, 0.2 and 0.5, shares of the area and of the
  predicted deposition within 10, 20, 50 and 100 m, and the distances holding half and 90 % of the
  deposition. Mean and shares each with their value for exponentially distributed distances.
- `distribution.csv`: share of the platform with C below each of 121 levels.
- `deposition_by_distance.csv`: shares of the area and of the predicted deposition within d = 0, 5, ..., 300 m.
- `islands.csv`, `islands_by_size.csv`: per island and per island size class.
- `grid_w3_b_C.tif`, `grid_w5_b_C.tif`, `grid_w5_a_C.tif`: 1 m grids of C at w_s = 1.0 × 10⁻⁴ m/s.
- `summary.json`: settings, L and distance percentiles of each width, the two regressions, code record.
- `fig1_concentration_maps.png`, `fig2_distribution.png`, `fig3_deposition.png`, `fig4_islands.png`.

The committed record is `reports/stage06_concentration/` (tables, figures, `findings.md`,
`provenance.json`).
