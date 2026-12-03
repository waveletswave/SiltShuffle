# SiltShuffle

Analysis of tidal-marsh geometry, distance to mapped channels, and the spatial
arrangement of predicted sediment supply in the North Inlet marsh (North
Inlet–Winyah Bay, South Carolina).

## Current status

- **Stage 00** (5 November 2026): data audit. 41 TIFF datasets and five shapefile
  datasets were read successfully. Known polygon-validity and raster-alignment
  issues are recorded in [the audit findings](reports/stage00_20261105/findings.md).
- **Stage 01** (5 November): compared the polygon versions, repaired invalid
  geometry on derived copies and measured boundary distances on a standalone
  9.70 ha pilot (zero-based FID 69); see [the geometry findings](reports/stage01_geometry/findings.md).
- **Stage 02** (19 November): applied the closure S(d) and q = S^Λ to that pilot,
  mapped low-supply patches and compared them with equal-area parallel-channel
  controls; see [the supply findings](reports/stage02_supply/findings.md). Prepared
  from geometry recovered from the committed Stage 01 figure and validated against
  Stage 01 records; a re-run on the source shapefiles is pending.
- **Stage 03** (20 November): which channels count as supply channels. A width rule
  (closing with a disk of diameter w) was compared with Strahler order on three
  1.6 km test areas. One order does not correspond to one width (order-2 median
  width 2.7 / 4.7 / 6.9 m in the S / C / N areas), so a single width threshold is
  used: main w = 5 m, sensitivity 3 and 10 m; see [the width–order findings](reports/stage03_width_vs_order/findings.md).
  A re-run on the source shapefiles agrees with every table within a relative
  difference of 2.2e-6.
- **Exploratory checks** (23–24 November): DEM bank ridges, supply banks under the
  3 m and 5 m rules, and a 4 m distance cutoff; with a synthetic parallel-versus-dendritic
  network model (1 December). See [scripts/README.md](scripts/README.md).
- **Stage 04** (1 December): rule-based analysis domain and non-source banks from the
  2 m DEM, then per-island S, q and low-supply patches over 59 complete islands
  (1,490 ha) at w = 3 m and 5 m. From 3 m to 5 m, supply banks fall from 192 to 150 km,
  mean distance to supply rises from 78 to 95 m, and low supply consolidates into fewer
  patches (91 to 66 of at least 100 m²); see [the closure findings](reports/stage04_closure/findings.md).
  Run on geometry derived from the source shapefiles and reproduced independently.
- **Stage 05** (2 December): supply decaying with absolute distance from the nearest
  supply bank, q = exp(−d/L_D), with one deposition length for the marsh (Lester et al.,
  preprint, eq. 7) and its basin length taken from the network as platform area per unit
  length of supply bank (L = 82 m at 3 m, 105 m at 5 m). At w_s = 1.4 × 10⁻⁴ m/s low
  supply (q < 0.1) covers 46.7 % of the platform at 3 m; at 5 m it covers 47.1 % if L_D
  follows the network and 55.7 % if L_D keeps its 3 m value. Distance from supply is close
  to exponentially distributed, so the maps resemble those of Stage 04 (same low-supply
  label on 89 % of the platform) and differ by island size; see
  [the deposition-length findings](reports/stage05_deposition_length/findings.md). The
  Stage 05 bookkeeping first reproduced the Stage 04 tables and 1 m grids. Run on geometry
  derived from the source shapefiles and reproduced independently.
- **Stage 06** (2–3 December): the suspended-sediment concentration of Lester et al. over
  the platform, relative to the concentration at the supply banks, C = Φ/Φ₀ = exp(−d/L_D),
  with L from the channel density as in Stage 05 and the default settling velocity of the
  preprint, w_s = 1.0 × 10⁻⁴ m/s (L_D = 38.5 m at 3 m). Mean C is 0.318 and the median
  0.223; 34.0 % of the platform has C < 0.1. Half of the predicted deposition falls within
  18 m of a supply bank, on 19.7 % of the platform. When L_D follows the network, the
  distribution of C is nearly the same at 3 m and 5 m (it is set by Λ); see
  [the concentration findings](reports/stage06_concentration/findings.md). C is not an
  absolute concentration, and the predicted deposition is not measured deposition. Run on
  the state checked by Stage 05, after reproducing the Stage 05 tables, and reproduced
  independently.
- **Stage 07** (3 December): one basin length for the marsh against the basin length of
  every cell, on the 3 m network (Brad, 3 Dec). With one L, as in Lester et al. (Stage 06),
  mean C is 0.318. With the L of each cell's own transect, measured from the nearest
  supply-bank point through the cell to the divide, C = exp(−Λ d / L_cell): the mean is
  0.319 and the median 0.249 (0.223 with one L), and on the 37 % of the platform farther
  than 82 m from a supply bank the mean rises from 0.040 to 0.209. No cell then lies below
  exp(−Λ) = 0.119, a floor set by the model. The radius of the largest disc that holds a
  cell and no supply bank is an upper value for L_cell (mean C 0.478). Where the mean falls
  between the two depends on what is taken as a divide: 37 % of the transects end where a
  bend of a bank comes closer from the side; see
  [the local basin length findings](reports/stage07_local_basin_length/findings.md). Cells
  farther from the supply banks than all eight neighbours lie 81 m from them on average,
  against A / P_w = 82 m. Run on the state checked by Stage 05, after reproducing the Stage
  06 table, and reproduced on a second platform from the same input files. On the geometry
  recovered from the Stage 01 PDF, which lies within 0.03 mm, 30 of 15 million ray lengths
  change by more than 0.5 m and platform statistics by at most 2 parts in 100,000.

Open (after Stage 07): what ends a transect on a channel network (any supply bank that
becomes nearer than the bank it left, as in Stage 07, or only a bank that faces it);
whether L_D follows the network when narrow channels are removed (Stages 05 and 06; Stage
07 treats the 3 m network only); the tidal amplitude (0.7 m here, half the mean range of
1.39 m at Oyster Landing; a range of about 1.5 m is also reported); and the channel
concentration needed for absolute values. Vegetation associations have not been calculated.

## Repository layout

| Path | Contents |
|---|---|
| `SiltShuffle_stage00/` – `SiltShuffle_stage07/` | Code for each stage with its run instructions and dependency ranges; synthetic tests for Stages 00–03 and 05–07 |
| `reports/` | Committed record of each stage: selected tables, figures, findings and provenance |
| `scripts/` | Exploratory checks and the synthetic network model ([index](scripts/README.md)) |
| `docs/` | Work plan of 5 November 2026 and an explainer notebook for S(d) (Chinese) |
| `data/`, `results/` | Local inputs and run outputs, excluded from Git |

Source datasets are external inputs and are not distributed in this repository. Keep
them in their local locations: `marshAreaDigitization/`, `OutputImages/`,
`WV2_AGB_WDRVI_masked.tif` and `data/raw/` (2022 0.5 m DEM). Each run writes a new
folder under `results/`; selected outputs are copied to `reports/`.

## Scientific scope

First verify channel banks and complete physical platform units, then calculate
nearest-channel distance. For a fixed platform, the closure is
`S(d) = A(distance > d) / A_platform` and `q = S(d)^Lambda`; Stage 04 applies it to
each island. Stage 05 replaces the per-island normalization with an exponential decay
over absolute distance, `q = exp(-d / L_D)`. Stage 06 reports the same quantity as a
relative concentration, `C = Phi / Phi_0`, at the default settling velocity of Lester et
al., with the share of the predicted deposition by distance from the supply banks. Stage
07 compares that single basin length with the basin length of each cell's own transect,
`C = exp(-Lambda d / L_cell)`.
Predicted q is normalized suspended concentration under stated assumptions; it is not a
measured deposition or accretion rate. Equal raster distances must receive equal S
values. Vegetation work remains conditional on product metadata, overlap and usable
elevation information.

## Run the audit (Stage 00)

Use Python 3.10 or later. From the repository root in an activated environment:

```bash
python -m pip install -r SiltShuffle_stage00/requirements.txt
python SiltShuffle_stage00/audit_marsh.py --root .
```

The audit creates a new timestamped folder under `results/` and opens source
files read-only. The first run uses distributed native-resolution sample windows.
Use `--full-stats --sha256` when complete pixel counts and file hashes are needed.
The original full `audit.json` remains in the local run folder. The committed
snapshot retains selected relative-path metadata and findings, without the
full embedded source XML or machine-specific absolute paths. It is not a
byte-for-byte replacement for the original audit bundle.

Later stages: `INSTALL_AND_RUN.txt` (Stages 01–03) or `README.md` (Stages 04–07) in
each stage folder.

## Tests

```bash
python -m unittest discover -s SiltShuffle_stage00 -p 'test_*.py' -v
python -m unittest discover -s SiltShuffle_stage01 -p 'test_*.py' -v
python -m unittest discover -s SiltShuffle_stage02 -p 'test_*.py' -v
python -m unittest discover -s SiltShuffle_stage03 -p 'test_*.py' -v
python -m unittest discover -s SiltShuffle_stage05 -p 'test_*.py' -v
python -m unittest discover -s SiltShuffle_stage06 -p 'test_*.py' -v
python -m unittest discover -s SiltShuffle_stage07 -p 'test_*.py' -v
```

The 38 synthetic tests (8, 9, 10 and 11) passed on 1 December 2026 on macOS
(Python 3.12) and Linux (Python 3.13). Test environments are recorded in
`tested_environment.txt` where present, and the data-run environments in the
reports' provenance files. The 17 synthetic tests of Stage 05 passed on 2 December 2026
in the same two environments, the 11 of Stage 06 on 2–3 December, and the 28 of Stage 07
on 3 December. Stage 04 has no
synthetic tests yet; it is checked by an independent re-run
(`SiltShuffle_stage04/compare_runs.py`, `build_report.py`) and is recalculated by
Stage 05 before it runs (`SiltShuffle_stage05/check_stage04.py`).
