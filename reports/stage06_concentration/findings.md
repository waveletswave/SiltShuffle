# Stage 06: sediment concentration on the platform, northern North Inlet

Runs of 2–3 December 2026 (`SiltShuffle_stage06/`; method and commands in its README; run
times in `provenance.json`). The record run (macOS) used the Stage 01 geometry derived from the
source shapefiles and the domain and bank roles of the Stage 04 record run. It ran on the state
that Stage 05 had checked against Stage 04 (148 table rows, four 1 m grids), and it reproduced
54 values of the committed Stage 05 tables before it wrote anything. An independent replica run
in a Linux environment, on geometry recovered from the Stage 01 PDF, gave the same 2,241 table
rows (`provenance.json`).

## Question

Brad (2 Dec): calculate the sediment concentration by the method of Lester et al. (preprint),
with the channel network and channel density of this project. What concentration does their
decay law give over the North Inlet platform, how is it distributed, and where does the
predicted deposition fall?

## Method

The decay law and its parameters are those of the preprint (eq. 7, Table S1):
Φ/Φ₀ = exp(−x / L_D), L_D = β L (δ / T) / w_s, with β = 3, δ = 0.7 m and T = 12.42 h. Two
quantities come from the mapped network instead of a transect. x is the straight-line distance d
from each 0.5 m platform cell to the nearest supply bank (the cells, domain and bank roles of
Stage 04). L is the platform area per unit length of supply bank, L = A / P_w = 82.0 m for the
3 m network and 104.7 m for the 5 m network; between parallel channels this is the distance from
a channel to the divide, the L of the preprint.

The main case is the 3 m network at w_s = 1.0 × 10⁻⁴ m/s, the default of the preprint (Brad,
2 Dec): Λ = L / L_D = 2.13 and L_D = 38.5 m. Sensitivity cases are w_s = 1.4 and
2.0 × 10⁻⁴ m/s, and the 5 m network with L_D following the network (b, L_D = 49.2 m) or kept
at its 3 m value (a). C = Φ/Φ₀ is relative to the concentration Φ₀ at the supply banks, taken as
the same at every bank and not specified. The deposition rate of the preprint is w_s Φ, so
shares of the predicted deposition are shares of the summed C.

## Results (w_s = 1.0 × 10⁻⁴ m/s; `metrics.csv`)

| | 3 m | 5 m, L_D follows the network (b) | 5 m, L_D of the 3 m network (a) |
|---|---:|---:|---:|
| L_D | 38.5 m | 49.2 m | 38.5 m |
| Mean C | 0.318 | 0.317 | 0.266 |
| Mean C if d were exponentially distributed | 0.320 | 0.320 | 0.269 |
| Median C | 0.223 | 0.219 | 0.144 |
| C at the 10th and 90th percentile of the platform | 0.0095, 0.800 | 0.013, 0.799 | 0.0041, 0.751 |
| Platform with C < 0.01 | 10.3 % | 8.1 % | 16.2 % |
| Platform with C < 0.1 | 34.0 % | 33.9 % | 43.5 % |
| Platform with C ≥ 0.5 | 27.4 % | 27.1 % | 22.1 % |
| Half of the predicted deposition within | 18.1 m, on 19.7 % of the platform | 23.3 m, on 19.7 % | 19.4 m, on 16.7 % |
| 90 % of the predicted deposition within | 61.6 m, on 52.3 % of the platform | 80.4 m, on 52.7 % | 67.1 m, on 46.2 % |

1. **Concentration over the platform.** At the main case the mean relative concentration is
   0.318 and the median 0.223: half of the platform has less than 22 % of the concentration at
   the supply banks. A tenth of the platform has C below 0.0095 and a tenth above 0.80; 34.0 %
   has C < 0.1 and 27.4 % has C ≥ 0.5 (fig1, fig2a).
2. **The distribution is close to x^(1/Λ) for both networks.** Distance from supply is close to
   exponentially distributed with scale L (Stage 05), so when L_D follows the network the share
   of the platform with C < x is close to x^(1/Λ): at x = 0.1, 34.0 % (3 m) and 33.9 % (5 m)
   against 33.9 %; at x = 0.5, 72.6 % and 72.9 % against 72.2 % (fig2a). The mean is 0.318 and
   0.317 against 1 / (1 + Λ) = 0.320. With L_D tied to the channel density, the density cancels
   and the distribution of concentration over the platform is set by Λ: removing the 3 to 5 m
   channels leaves it nearly unchanged. This follows from the closure and the near-exponential
   distances; it is not found. The departure is at the low end, where the far tail of distances
   is thinner than exponential: 10.3 % (3 m) and 8.1 % (5 m) of the platform have C < 0.01,
   against 11.5 %.
3. **Settling velocity.** For w_s = 1.0, 1.4 and 2.0 × 10⁻⁴ m/s the 3 m network has mean C
   0.318, 0.249 and 0.189, median C 0.223, 0.122 and 0.050, and C < 0.1 on 34.0, 46.7 and
   58.9 % of the platform (fig2b). β, δ, T and w_s enter only through Λ = w_s T / (β δ).
4. **If L_D does not follow the network.** Under (a), removing the 3 to 5 m channels lowers
   the mean from 0.318 to 0.266 and the median from 0.223 to 0.144, and raises the share of
   the platform with C < 0.1 from 34.0 to 43.5 %. Whether L_D follows the network is a choice
   about the flow, not a result (Stage 05).
5. **Predicted deposition is concentrated near the supply banks.** At the main case half of the
   predicted deposition falls within 18 m of a supply bank, on 19.7 % of the platform, and 90 %
   within 62 m, on 52 % of the platform. The 11.5 % of the platform within 10 m of a supply
   bank receives 32 %; the 29 % farther than 100 m receives 2.3 % (fig3a). For the 5 m network
   under (b) the distances are longer (half within 23 m), but the share of the platform that
   receives half of the deposition is the same, 19.7 %; for exponentially distributed distances
   it is 1 − 2^(−1/(1+Λ)) = 19.9 % for every network (fig3b).
6. **Islands** (3 m, main case; fig4, `islands_by_size.csv`). Mean C falls with island area:
   0.73 on the 59 islands smaller than 10 ha (0.57 to 0.97 per island), 0.38 on the 7 islands
   of 10 to 100 ha (0.31 to 0.50), and 0.29 on the 5 islands of at least 100 ha (0.25 to 0.40),
   which hold 77 % of the platform.

## Limits

- C is a relative concentration, Φ/Φ₀, with the same Φ₀ at every supply bank. An absolute
  concentration is C times Φ₀, and no channel concentration for North Inlet was available for
  this stage.
- The predicted deposition is the w_s Φ of the closure. It is not measured deposition or
  accretion; a rate per area needs Φ₀, the time of inundation and a bulk density.
- The exponential of the preprint describes the platform between a channel and its divide
  (x up to about L) and is not accurate near the divide. Here 37 % of the platform lies farther
  from supply than L. One L_D for the marsh assumes that the interior of the large islands has
  the marsh-wide deposition length (Stage 05).
- β = 3 (2 to 3 in the preprint), δ = 0.7 m and T = 12.42 h are taken as given, as in Stage 05.
  In the preprint δ is the amplitude of the tide in the channel, η₀ = δ cos(2πt/T), half the
  tidal range. At the NOAA station Oyster Landing (8662245, datums of the 1983–2001 epoch) the
  mean range is 1.39 m (δ = 0.70 m) and the great diurnal range 1.56 m (δ = 0.78 m). Yang et
  al. (2025, GIScience & Remote Sensing 62, 2481689) give an average range of about 1.5 m,
  citing Hughes et al. (2012). Λ at 10⁻⁴ m/s is 2.13, 1.99 and 1.91 for δ = 0.70, 0.75 and
  0.78 m.

## Open (after Brad's reply of 2 December)

Brad confirmed w_s = 10⁻⁴ m/s on 2 December. To confirm with him: L as one value for the marsh
from the channel density, as here, or the local distance from each bank to its divide; whether
L_D follows the network when narrow channels are removed, (b) as here or (a); the tidal
amplitude δ, from the mean range as here or from a larger range; and a channel concentration
Φ₀ for North Inlet if an absolute concentration is wanted.

## Files

| File | Contents |
|---|---|
| `metrics.csv` | One row per width, option and settling velocity: Λ, L, L_D, mean and percentiles of C, shares of the platform below five levels of C, shares of area and predicted deposition within 10, 20, 50 and 100 m, distances holding half and 90 % of the deposition; references for exponentially distributed distances |
| `distribution.csv` | Share of the platform with C below each of 121 levels from 0.001 to 1 |
| `deposition_by_distance.csv` | Shares of the area and of the predicted deposition within d = 0, 5, ..., 300 m |
| `islands.csv`, `islands_by_size.csv` | Mean C and C at the median distance per island; area-weighted mean per island size class |
| `concentration_summary.json` | Settings, L and distance percentiles of each width, the Stage 04 check and Stage 05 regression the run rests on, code record |
| `figures/` | fig1–fig4 (see `SiltShuffle_stage06/README.md`) |
| `provenance.json` | SHA-256 of inputs, code and these files; environment; replica comparison |
