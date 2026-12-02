# Stage 02 pilot: S(d), q and low-supply patches on FID 69

This stage applies the planned closure for the first time, on the reviewed
Stage 01 candidate (zero-based source FID 69 of marshAreaPolygon; 9.70 ha;
standalone mapped component). Every mapped boundary segment of the candidate is
treated as a sediment source. That is defensible for a component surrounded by
unmapped gaps, but the gaps have not yet been checked against imagery. Results
describe one small unit and are not representative of NIWB.

## Input and validation

The source shapefiles could not be read in the session that prepared this
stage. The pilot and the repaired Full and Small unions were therefore
recovered from the vector paths stored in the committed Stage 01
`geometry_versions.pdf` (tools/recover_pdf_geometry.py). The PDF holds every
vertex at six decimals in points, which is about 3e-6 m for the pilot panel.

| Check | Recovered | Stage 01 record | Difference |
| --- | ---: | ---: | ---: |
| Pilot area (m²) | 96,969.848024 | 96,969.848028 | -3.9e-6 |
| Pilot perimeter (m) | 2,815.843613 | 2,815.843607 | 6.7e-6 |
| Pilot bounds (m) | | | ≤ 2.5e-6 |
| Full union area (m²), parts, holes | 30,677,244.499; 191; 12 | 30,677,244.496; 191; 12 | 0.0033 m² |
| Small union area (m²), parts, holes | 24,148,038.702; 186; 11 | 24,148,038.692; 186; 11 | 0.011 m² |

Stage 01 distances were reproduced exactly in structure: identical grid frames,
valid-cell counts (387,855 / 96,926 / 24,256 / 3,877 at 0.5 / 1 / 2 / 5 m) and
component counts, with mean distances within 1.4e-7 m (stage01_crosscheck.csv).
Re-running `supply_pilot.py --source marshAreaDigitization` on the source data
remains the authoritative record and should agree to the printed precision.

## Closure and checks

S_i = #(d > d_i) / N over the sampled platform cells (strict exceedance, so
equal distances share S); q = S^Λ; low supply is q < q*. For any geometry
this closure fixes the low-supply area fraction at q*^(1/Λ) and the
platform-mean q at 1/(Λ+1). At 0.5 m both were reproduced to within 3e-6
(0.464161 vs 0.464159 for Λ = 3, q* = 0.10; mean q 0.249999 vs 0.25). These
are consistency checks, not findings: geometry can change *where* low supply
occurs and *how far from a bank* it begins, but not how much area it covers.

## Main results (0.5 m grid, Λ = 3, q* = 0.10, 8-neighbour patches)

| Metric | Pilot FID 69 | Parallel control, W = 68.9 m |
| --- | ---: | ---: |
| Low-supply area fraction | 46.4% | 46.4% |
| d*: distance at which q falls below q* | 23.2 m | 18.5 m |
| Deepest cell from nearest bank | 79.9 m | 34.4 m |
| Maximum depth beyond the q = q* contour | 56.8 m | 15.9 m |
| Mean depth of low-supply cells | 18.8 m | 7.9 m |
| Low-supply patches | 2 (99.8% in one 4.49 ha core) | 5 bands of 0.90 ha |

The control has the pilot's area and equivalent channel density
D_eq = P/(2A) = 0.0145 m⁻¹ (14.5 km km⁻²), i.e. strips of bank-to-bank width
W = 2A/P = 68.9 m with both long sides as sources. For the same low-supply
area, the pilot concentrates it in one contiguous interior core whose deepest
cell lies 56.8 m beyond the q = 0.1 contour, 3.6 times the depth of a parallel
band. Low supply also begins 4.7 m (25%) farther from the nearest bank. The
control's patch count and band size follow from its near-square layout (5
strips × 281.6 m) and are not independent results; d*, depth and S(d) do not
depend on the layout.

## Sensitivity

- Λ and q*: for q* = 0.10, d* = 54.3 / 32.6 / 23.2 / 14.6 m at Λ = 1 / 2 / 3 / 5
  (control 31.0 / 23.6 / 18.5 / 12.7 m). The pilot's maximum depth exceeds the
  control's by 7.6 / 4.4 / 3.6 / 3.0 times. Over all 12 Λ × q* combinations the
  ratio is 2.8–11.0 and one patch holds ≥ 98.4% of the low-supply area.
- Grid and connectivity: across 0.5–5 m, d* = 23.13–23.18 m and the largest
  patch holds 99.7–99.8% (Λ = 3, q* = 0.10). Eight-neighbour patch counts are 2
  at every grid; four-neighbour rules add up to four small patches at 2 and 5 m.
  Over all 96 pilot rows the largest-patch fraction is ≥ 0.98 except one: 5 m,
  Λ = 1, q* = 0.05, four-neighbour (194 cells split diagonally into two patches).
- Bank-length scale: the mapped perimeter falls from 2,815.8 m to 2,636.4 m
  after 5 m Douglas-Peucker simplification, so W_eq rises from 68.9 to 73.6 m
  and the control's depth from 15.9 to 17.1 m (ratio 3.3). Matching mean
  distance instead (W = 4 × 25.14 = 100.6 m) gives d* = 26.9 m and depth
  23.3 m; the pilot core is still 2.4 times deeper.
- Boundary offsets of ±0.5 and ±1 m change d* to 22.9–24.0 m and maximum depth
  to 56.0–58.9 m; the largest patch holds ≥ 99.7%. A +1 m offset closes narrow
  creeks (26 enclosed holes; perimeter 2,816 → 2,509 m).

## Exploratory closure-structure check

Normalizing S on the whole platform is equivalent to a contour-averaged mass
balance: concentration is uniform along each iso-distance line. If S is instead
normalized within straight-ray flow paths (cells grouped by the 5 m bank
station holding their nearest boundary segment; 558 tubes, median 218 cells),
the low-supply area is unchanged (46.5%) but its arrangement is not: low supply
follows every divide, reaches within 0.3 m of the bank in thin peninsulas and
splits into 37 patches (largest 93.5%). The two normalizations coincide for
parallel strips, so the choice affects the dendritic-versus-parallel contrast
itself. This is a modelling choice to settle before network-wide runs; the
flow-path variant is not the planned closure.

## Note for discussion: physical reading of Λ

A derivation sketch, not a computed result. With bathtub flooding (water level
rising at rate r over the whole platform), the volume flux through the
iso-distance contour d is r·A(>d). With settling velocity w_s, a quasi-steady,
contour-averaged suspended-sediment balance for the area beyond d gives
(r + w_s)∫C dA = r A(>d) C(d), whose solution is C/C₀ = S(d)^(w_s/r). This
identifies Λ = w_s / (dη/dt) and makes the invariants physical: platform-mean
q = r/(r + w_s), and a fraction Λ/(1+Λ) of the incoming flood-tide load settles
(75% for Λ = 3) regardless of channel geometry. Λ = 3 then corresponds to
w_s ≈ 3 dη/dt over the flooded phase.

## Remaining work

1. Re-run with `--source marshAreaDigitization` and commit the authoritative
   provenance alongside this report.
2. Verify the pilot's surrounding gaps as water or mud using imagery (or the
   unmasked WV2 class mosaics) before calling d a channel distance.
3. Decide the closure structure (platform versus flow-path normalization).
4. Extend to complete platforms of the network, with upland margins and
   artificial cuts treated as non-sources, and a centreline-based drainage
   density for matched controls.
5. Bound Λ physically from settling velocity and North Inlet flood-tide rise
   rates; vegetation associations remain conditional on aligned AGB/species
   grids and usable elevation.

Generated spatial files are in `results/02_supply_recovered_20261119` and
`results/00_recovered_geometry` after unpacking the delivery.
