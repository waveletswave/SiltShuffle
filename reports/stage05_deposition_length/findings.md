# Stage 05: one deposition length for the marsh, northern North Inlet, w = 3 m and 5 m

Runs of 2 December 2026 (`SiltShuffle_stage05/`; method and commands in its README).
The record run used the Stage 01 geometry derived from the source shapefiles and the domain
and bank roles of the Stage 04 record run (macOS). Before anything new was calculated, the
Stage 05 bookkeeping reproduced the Stage 04 record: 148 table rows (relative tolerance 1e-5)
and the four 1 m distance and island grids, cell by cell (`stage04_check.json`). An independent
replica run in a Linux environment, on geometry recovered from the Stage 01 PDF, gave the same
2,455 table rows (`provenance.json`).

## Question

Stage 04 normalizes distance within each island, which sets the low-supply share of every
island at 46.4 %. Brad (1 Dec) pointed to the exponential decay of Lester et al. (preprint,
eq. 7). With decay over absolute distance from the nearest supply bank and one deposition
length for the whole marsh, how much of the platform is in low supply, how is it arranged,
and how does it change with w?

## Closure

d and the 0.5 m cells are those of Stage 04 (same domain, banks and bank roles). Supply is
q = exp(−d / L_D), with L_D = β L (δ / T) / w_s = L / Λ and Λ = w_s T / (β δ): β = 3, tidal
amplitude δ = 0.7 m, T = 12.42 h. In the preprint L is the distance from a channel to the basin
divide. Here one L stands for the marsh, taken from the channel network: L = A / P_w, the
platform area per unit length of supply bank (between parallel channels this is the distance
to the divide, or 1 / (2 × drainage density)). A is 1,490.1 ha of original platform cells and
P_w, along the polyline, 181.7 km at 3 m and 142.3 km at 5 m, so L = 82.0 m and 104.7 m. Low
supply is q < q* = 0.1, i.e. d > d_q = L_D ln(1/q*): one distance threshold for the marsh.

When narrow channels are removed, L_D either follows the network, L = A / P_w at each width
(b, main), or keeps its 3 m value (a, bracket). The central case is w_s = 1.4 × 10⁻⁴ m/s
(Λ = 2.98, the Λ = 3 of Stage 04). Patches are 8-connected and bridged across removed creeks,
as in Stage 04.

## Results (w_s = 1.4 × 10⁻⁴ m/s, q* = 0.1; `metrics.csv`)

| | 3 m | 5 m, L_D follows the network (b) | 5 m, L_D of the 3 m network (a) |
|---|---:|---:|---:|
| L_D | 27.5 m | 35.1 m | 27.5 m |
| d_q | 63.4 m | 80.9 m | 63.4 m |
| Low supply | 696 ha (46.7 %) | 701 ha (47.1 %) | 831 ha (55.7 %) |
| Low supply if d were exponentially distributed | 46.2 % | 46.2 % | 54.6 % |
| Mean q | 0.249 | 0.248 | 0.205 |
| Mean q if d were exponentially distributed | 0.251 | 0.251 | 0.208 |
| Low-supply patches ≥ 100 m² | 43 | 27 | 22 |
| Largest patch (share of low-supply area) | 196.8 ha (28.3 %) | 196.2 ha (28.0 %) | 224.3 ha (27.0 %) |
| Ten largest patches | 90.3 % | 97.8 % | 97.3 % |
| Effective mesh Σa²/Σa | 97.6 ha | 135.7 ha | 151.3 ha |
| Islands with low supply | 13 of 71 | 9 of 59 | 9 of 59 |

1. **Under (b) the low-supply share is close to q*^(1/Λ), whatever the network.** q depends on
   d only through d / L_D, and under (b) L_D = L / Λ, so the result depends on the distribution
   of d / L alone. Over the platform d is close to exponentially distributed with scale
   L = A / P_w (fig5a, `curve_low_share.csv`): 78.5, 48.7 and 29.4 % of the platform lie
   farther than 20, 60 and 100 m from a 3 m supply bank, against 78.4, 48.1 and 29.5 % for
   exp(−d / L), and the share farther than L is 37.0 % at both widths (exp(−1) = 36.8 %). For
   exponentially distributed distances the low-supply share is q*^(1/Λ) and mean q is
   1 / (1 + Λ). At q* = 0.1 the calculated shares stay within 1.2 points of that over the
   whole sweep (fig1b): 34.0 / 46.7 / 58.9 % at 3 m and 33.9 / 47.1 / 59.4 % at 5 m for
   w_s = 1.0 / 1.4 / 2.0 × 10⁻⁴ m/s, against 33.9 / 46.2 / 58.2 %. With L_D tied to the
   channel density, the density cancels: removing the 3 to 5 m channels lengthens the distances
   (mean distance +22.5 %) and L_D (+27.6 %), and the low-supply area stays at 696 and 701 ha. This
   near-constancy is set by the closure and the near-exponential distances; it is not found.
   What the network adds is the departure from exponential, mostly beyond 150 m (at 200 m,
   7.4 % of the platform against 8.7 % at 3 m).
2. **The low-supply share is set by Λ.** From w_s = 1.0 to 2.0 × 10⁻⁴ m/s it rises from 34 to
   59 % and mean q falls from 0.318 to 0.189 (3 m). With q* = 0.05 and 0.2 at the central w_s
   it is 36.8 and 58.9 %. β and w_s enter only through Λ, so the sweep also covers β from 4.2
   to 2.1 at w_s = 1.4 × 10⁻⁴ m/s.
3. **If L_D does not follow the network, removing the 3 to 5 m channels raises low supply by
   a fifth.** Under (a) low supply at 5 m is 831 ha against 696 ha at 3 m (+19 %), and mean q
   falls from 0.249 to 0.205; over the sweep the share is 43.5 to 66.4 %. Whether L_D follows
   the network is a choice about the flow: whether creeks narrower than w still carry the
   tidal prism of the platform when they are not counted as supply. It is not a result.
4. **Low supply consolidates from 3 m to 5 m under both options.** Patches ≥ 100 m² fall from
   43 to 27 (b) and 22 (a); at w_s = 1.0 and 2.0 × 10⁻⁴ m/s from 44 to 22 / 29 and from 41 to
   25 / 28. The ten largest hold 90 to 93 % of the low-supply area at 3 m and 97 to 98 % at
   5 m, and the effective mesh rises from 98 ha to 136 (b) and 151 ha (a). At every distance
   threshold from 20 to 150 m the 5 m network has more low supply, fewer patches and a larger
   largest patch than the 3 m network (fig4). Unbridged, the counts are 88 → 76 (b) and 80 (a)
   and the largest patch 123 → 116 and 131 ha: as in Stage 04, most of the consolidation comes
   from removed creeks that no longer separate patches.
5. **The maps are close to those of Stage 04 and differ by island size** (fig5,
   `stage04_comparison.csv`, `islands_by_size.csv`). When S(d) = exp(−d / L),
   S^Λ = exp(−d / L_D): the power law and the exponential are the same function of distance.
   At 3 m the two closures give the same low-supply label on 89.4 % of the platform (low
   under both 41.3 %, supplied under both 48.1 %) and the same class on 74.7 %. 5.2 % of the
   platform is low only per island, in the interiors of small and medium islands; 5.4 % is low
   only with one L_D, on the rims of the low-supply cores of the large islands. With one L_D
   the 59 islands smaller than 10 ha (1.7 % of the platform) have 62.5 m² of low supply, on
   one island; the 7 islands of 10 to 100 ha (21.0 %) have 34.6 % (15 to 47 % per island); the 5
   islands of at least 100 ha (77.3 %) have 51.0 % (31 to 58 %). Stage 04 sets 46.4 % on each.
   Patches ≥ 100 m² fall from 91 (Stage 04) to 43. The single threshold is nearly the pooled
   d* of Stage 04: 63.4 against 63.9 m at 3 m (43 patches in both) and 80.9 against 82.3 m at
   5 m (27 against 29 patches).
6. **Bank length.** Stage 04 reports bank length as the number of pieces times 0.25 m (191.7
   and 149.9 km). The pieces are at most 0.25 m long, so these lengths are 5.5 and 5.3 % more
   than the polyline (181.7 and 142.3 km). L uses the polyline. With the Stage 04 lengths L would be 77.7 and 99.4 m and the
   central low-supply shares 48.7 % (3 m), 49.0 % (5 m, b) and 57.5 % (5 m, a), which
   reproduces the quick look of 2 Dec on 1 m grids (48.5, 48.8 and 57.3 %;
   `deposition_summary.json`). Distances, q and patches of Stage 04 do not use the bank length.

## Limits

- q is Φ/Φ₀, a normalized suspended-sediment concentration under the assumptions of the
  closure (the same concentration at every supply bank, straight-line distance, one L_D). It
  is not measured deposition or accretion. An absolute concentration needs the channel
  concentration Φ₀ of North Inlet.
- The exponential of the preprint describes the platform between a channel and its divide
  (x up to about L) and is not accurate near the divide. Here 37 % of the platform lies farther
  from supply than L, and 29 % farther than 100 m at 3 m.
- One L_D assumes that the interior of the large islands has the marsh-wide deposition length.
  (b) is the marsh-wide average end and the per-island power law of Stage 04 the local end;
  the marsh lies between them.
- L = A / P_w is one value for the marsh. L per island or per bank (the local distance to the
  divide) has not been calculated.
- β = 3 (2 to 4 in the preprint), δ = 0.7 m and T = 12.42 h are taken as given.

## Open (2 December)

Next step (Brad, 2 Dec; details to be confirmed): the sediment concentration of the preprint
with L_D from the channel network and channel density of this project. Stage 05 (b) is that
calculation with one channel density for the whole domain. To settle: the scale at which
channel density sets L (domain, island or bank); whether L_D follows the network when narrow
channels are removed, (a) or (b); w_s (10⁻⁴ m/s is the default of the preprint); and Φ₀ if an
absolute concentration is wanted.

## Files

| File | Contents |
|---|---|
| `metrics.csv` | One row per width and case: Λ, L, L_D, d_q, low-supply area and share, mean q, both with their reference for exponential distances, patch metrics |
| `sweep_ws.csv` | Low-supply share and mean q against w_s (51 values) for 3 m, 5 m (b) and 5 m (a), q* = 0.05, 0.1 and 0.2 |
| `curve_low_share.csv` | Share of the platform farther than d, 0 to 500 m, beside exp(−d / L) |
| `islands.csv`, `patches.csv` | Per island and per patch, for the nine named cases |
| `stage04_comparison.csv`, `islands_by_size.csv` | Central cases against the per-island power law of Stage 04: shares of the platform by label and class, and low-supply shares by island size |
| `deposition_summary.json` | Settings, L by both bank lengths, quick-look check and code record of the record run |
| `stage04_check.json` | Stage 04 regression of the record run: tables, 1 m grids, pooled mask, guard records |
| `figures/` | fig1–fig5 (see `SiltShuffle_stage05/README.md`) |
| `provenance.json` | SHA-256 of inputs, code and these files; environment; replica comparison |
