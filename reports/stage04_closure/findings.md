# Stage 04: per-island supply closure, northern North Inlet, w = 3 m and 5 m

Runs of 1 December 2026 (`SiltShuffle_stage04/`; method and commands in its README).
The record run used the Stage 01 geometry derived from the source shapefiles (macOS).
An independent replica run in a Linux environment, on geometry recovered from the
Stage 01 PDF, gave the same 34 boundary values and 148 table rows (relative tolerance
1e-5; `provenance.json`).

## Question

Stage 03 chose a width rule for supply channels; w = 3 m is the main case and 5 m the
sensitivity case (Brad, 1 Dec). Over the DEM-covered northern marsh, how does w change the
distance to supply and the arrangement of predicted low supply?

## Domain and bank roles

Rules on a 2 m DEM replace hand-drawn boundaries (`figures/boundaries_check.png`).

- Domain: the 59 complete 5 m islands at least half covered by the main DEM block, excluding
  the units east of the eastern main channel: 1,490.1 ha of platform, of which 124.6 ha lie
  beyond the DEM (q does not use the DEM). Each 3 m island lies inside one 5 m island, so both
  widths use the same 59.6 million 0.5 m cells.
- Non-source banks within 1 km of the domain: road and bridge 5.2 km; upland 1.9 km (DEM),
  4.3 km (inferred from the nearest DEM-checked edge) and 2.0 km (default, no checked edge
  within 2 km). Outer edges on water stay supply banks: 3.3 km (DEM) and 6.9 km (inferred).
  Outer-side elevations are bimodal (water −0.6 to 0.2 m, land 0.8 to 1.6 m), and the 0.6 m
  threshold lies in the gap between the modes.

## Closure

For each island: d = straight-line distance from each 0.5 m cell to the nearest supply bank;
S = share of the island's cells farther than d (strict); q = S^Λ with Λ = 3. Low supply is
q < q* = 0.1, i.e. S < s* = q*^(1/Λ) = 0.464. Patches are 8-connected and bridged across
removed creeks (bridge cells connect patches but add no area).

## Results (Λ = 3, q* = 0.1; `metrics.csv`, `islands_w*.csv`)

| | w = 3 m | w = 5 m |
|---|---:|---:|
| Islands | 71 | 59 |
| Supply banks on domain islands | 191.7 km | 149.9 km |
| Mean distance to the nearest supply bank | 77.9 m | 95.5 m |
| d*, area-weighted median over islands (IQR) | 74.9 m (48.3–87.0) | 102.6 m (66.4–105.8) |
| Platform farther than 50 / 100 / 200 m from supply | 819 / 438 / 110 ha | 940 / 578 / 177 ha |
| Low-supply patches ≥ 100 m² | 91 | 66 |
| Largest patch (share of low-supply area) | 147.5 ha (21.3 %) | 162.5 ha (23.5 %) |
| Ten largest patches | 85.7 % | 95.3 % |
| Effective mesh Σa²/Σa | 72.3 ha | 104.6 ha |

1. **The low-supply area is set by the closure, not found.** On every island of at least
   100 m², mean q is 0.249–0.250 and the low-supply fraction 0.464–0.465, the closure's
   1/(Λ+1) and q*^(1/Λ): within an island S is uniformly distributed. The four q classes of
   fig1 therefore cover the same shares of every island (20.6 / 33.0 / 24.9 / 21.5 %). The
   network decides where low supply lies and how far from a bank it begins.
2. **Removing the 3–5 m channels moves supply away from the interior.** From 3 m to 5 m, mean
   distance rises by 23 %, d* by 37 %, and the area farther than 100 m from any supply bank by
   32 % (farther than 200 m: 61 %).
3. **Low supply consolidates.** Patches ≥ 100 m² fall from 91 to 66, and the ten largest hold
   95 % of the low-supply area at 5 m. The southern island (350 ha) has nine patches at 3 m
   (largest 46 %); at 5 m one patch holds more than 99.9 %.
4. **Islands set the patch structure.** Most islands hold a single low-supply patch (52 of 69
   islands ≥ 100 m² at 3 m, 45 of 57 at 5 m). The 12 (3 m) or 9 (5 m) islands of at least 10 ha
   hold 98–99 % of the platform; their median d* is 48.5 m and 66.4 m. Islands under 1 ha
   (51 and 45) have d* of about 4 m.
5. **Robustness** (patches ≥ 100 m², 3 m → 5 m). s* = 0.2 / 0.3 / 0.4 / 0.5 / 0.6:
   90 → 67 / 86 → 67 / 87 → 63 / 95 → 65 / 97 → 72; the share in the ten largest rises at
   every s*. Unbridged: 126 → 117 (largest 14.6 % → 13.7 %), so most of the consolidation
   comes from removed creeks that no longer separate patches. One S for the whole domain
   (pooled): 43 → 29. Trapped wide water bodies as sources: 96 → 68.

## Limits

- q is a normalized suspended-sediment concentration under the closure's assumptions
  (flood-tide mass balance averaged along distance contours, straight-line distance, equal
  supply from every bank). It is not measured deposition or accretion.
- Per-island normalization makes each island's interior "low" relative to its own banks,
  whatever the island's size. The pooled variant and the remoteness areas are absolute
  counterparts: both are thresholds on d over the whole domain.
- Outer-edge roles beyond the DEM (11.2 km inferred, 2.0 km default) are shown on
  `figures/boundaries_check.png` for review.

## Open question (1 December meeting)

q = S^Λ is the two-dimensional form of the first-flood solution of Lester et al.
(preprint, SI eq. S14; Φ/Φ0 = (1 − x/L)^(w_s+) in one dimension). Their eq. 7, compared
with field transects from many marshes (their Fig. 3, one decay length per marsh), is an
exponential decay Φ ≈ Φ0 exp(−x/L_D) with L_D = ϖL(ε/T)/w_s, ϖ ≈ 3. fig6 applies the
exponential to the same per-island S: with Λ = 3 it marks 23.2 % of every island as low
supply instead of 46.4 %, and every cell it marks is also low under the power law. With one
L_D for the whole marsh and absolute distance d, low supply becomes d > L_D ln(1/q*): the
low-supply area is then no longer fixed by construction and depends on the channel network.
This is the next step.

## Files

| File | Contents |
|---|---|
| `metrics.csv` | One row per width, variant and q*: platform, banks, mean q and low fraction with their expected values, distances, remoteness, patch metrics |
| `islands_w3.csv`, `islands_w5.csv` | Per island: area, mean q, low fraction, d*, mean and maximum distance, patches, largest-patch share |
| `patches_w3.csv`, `patches_w5.csv` | Areas of all low-supply patches, largest first |
| `closure_summary.json`, `boundaries_summary.json` | Settings, invariant checks and boundary statistics of the record run |
| `figures/` | `boundaries_check.png` and fig1–fig6 (see `SiltShuffle_stage04/README.md`) |
| `provenance.json` | SHA-256 of inputs, code and these files; environment; replica comparison |
