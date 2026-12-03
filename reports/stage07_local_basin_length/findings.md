# Stage 07: one basin length for the marsh against the basin length of every cell, northern North Inlet

Runs of 3 December 2026 (`SiltShuffle_stage07/`; method and commands in its README; run times in
`provenance.json`). The record run (macOS) used the Stage 01 geometry derived from the source
shapefiles and the domain and bank roles of the Stage 04 record run. It ran on the state that Stage
05 had checked against Stage 04 (148 table rows, four 1 m grids), and it reproduced 114 values of the
committed Stage 06 table before it wrote anything. An independent replica run in a Linux
environment, on the same two input files, gave the same 2,525 table rows. A further Linux run on
the geometry recovered from the Stage 01 PDF, the replica geometry of Stages 04 to 06, differs
from the record run in 17 table values (Checks; `provenance.json`).

## Question

Brad (3 Dec): keep the 3 m network. The method of Lester et al. (preprint) uses one basin length L
for a marsh, which is Stage 06. Show that first, then what changes once the channel network is taken
into account, and judge it on North Inlet. What does the decay law of the preprint give over the
platform when every cell has the L of its own transect, measured on the mapped network, instead of
one L for the marsh?

## Method

The decay law and its parameters are those of Stage 06: C = Φ/Φ₀ = exp(−Λ x / L) with
Λ = L / L_D = w_s T / (β δ), β = 3, δ = 0.7 m, T = 12.42 h, and x the straight-line distance d from
each 0.5 m platform cell to the nearest supply bank of the 3 m network. The main case is
w_s = 1.0 × 10⁻⁴ m/s (Λ = 2.13); 0.5 and 1.5 × 10⁻⁴ m/s are sensitivity cases (Λ = 1.06 and 3.19).
Two readings of L are compared.

- **Single L (as in Lester et al.).** One L for the marsh, the platform area per unit length of
  supply bank: L = A / P_w = 82.0 m. This is Stage 06.
- **Local L (from the channel network).** Every cell has the L of its own transect.
  *Ray (main).* The transect starts at the supply-bank point nearest to the cell, passes through the
  cell and runs straight on. It ends at the divide, the first point where another supply bank is
  nearer than the bank it left by more than 0.5 m, or where it leaves the platform (a road, an
  upland edge, a trapped water body). L_cell is its length.
  *Largest disc (upper value).* L_cell is the radius of the largest disc that holds the cell and no
  supply bank. It is not smaller than the ray length, because the end of a ray is the centre of such
  a disc.

L_cell is never below d. With a local L the concentration is therefore never below exp(−Λ), which
is 0.119 at the main settling velocity. This floor is set by the model, not found.

L_cell is calculated on the 1 m grid and given to the 0.5 m cells; all statistics are over the
59,604,079 platform cells of Stages 04 to 06. The deposition rate of the preprint is w_s Φ, so
shares of the predicted deposition are shares of the summed C.

## Results (w_s = 1.0 × 10⁻⁴ m/s; `metrics.csv`, `basin_length.csv`)

| | Single L | Local L, ray | Local L, largest disc (upper value) |
|---|---:|---:|---:|
| L | 82.0 m | mean 121 m, median 101 m | mean 185 m, median 167 m |
| Mean C | 0.318 | 0.319 | 0.478 |
| Median C | 0.223 | 0.249 | 0.445 |
| C at the 10th and 90th percentile of the platform | 0.0095, 0.800 | 0.136, 0.624 | 0.212, 0.803 |
| Platform with C < 0.2 | 47.5 % | 36.8 % | 8.1 % |
| Platform with C ≥ 0.5 | 27.4 % | 17.2 % | 42.1 % |
| Mean C beyond the single L (37.0 % of the platform) | 0.040 | 0.209 | 0.311 |
| The same on the five islands of at least 100 ha | 0.037 | 0.213 | 0.320 |
| Half of the predicted deposition within | 18.1 m, on 19.7 % of the platform | 35.4 m, on 34.5 % | 37.5 m, on 36.1 % |
| Predicted deposition beyond the single L | 4.6 % | 24.3 % | 24.1 % |

1. **With the ray reading the mean stays and the spread narrows.** The mean relative concentration
   is 0.319 against 0.318 with a single L, and the median 0.249 against 0.223. The lowest tenth of
   the platform rises from below 0.0095 to below 0.136, and the highest tenth falls from above 0.80
   to above 0.62 (fig1, fig2a). The two means agree at this settling velocity only (result 6).
2. **The interior rises.** On the 37.0 % of the platform that lies farther than 82 m from a supply
   bank, the mean rises from 0.040 to 0.209, and on the five islands of at least 100 ha from 0.037
   to 0.213. There the transects are longer than the single L, so the same distance d is a smaller
   part of the way to the divide.
3. **Ground on short transects falls.** L_cell is above the single L on 58.7 % of the platform and
   below it on 41.3 %; its mean is 121 m, its median 101 m and its harmonic mean 52 m (fig4a, b).
   Where creeks are closely spaced the transects are short, and a cell 20 m from a bank is far along
   its transect. The share of the platform with C ≥ 0.5 falls from 27.4 to 17.2 %.
4. **The floor is set, not found.** With a single L, 34.0 % of the platform has C < 0.1. With a
   local L no cell lies below exp(−Λ) = 0.119, because L_cell is never below d. That no ground falls
   below 0.1 is therefore a property of the reading. The comparison rests on the distribution above
   the floor, the mean, the median and the deposition shares.
5. **What counts as the divide decides how far the mean moves.** 98.0 % of the rays end at a divide
   and 2.0 % at the edge of the platform. On 60.9 % of the platform the bank that takes over faces
   the ray: the divide lies between two channels or two opposite banks. On 37.1 % it lies beside the
   ray: a bend of the same bank, or of a neighbouring one, comes closer from the side
   (`ray_ends.csv`). Those rays are shorter (median 77 m against 116 m). The largest disc is not
   cut short by such bends and gives the upper value: mean 0.478, median 0.445, and 0.311 beyond
   the single L. The mean with a local L lies between 0.32 and 0.48, and its place in that range
   depends on what is taken as a divide. The tolerance matters little: the mean is 0.315 at 0.25 m
   and 0.324 at 1.0 m. If a ray ends where the nearest bank point is more than 5 m from its start,
   the mean on 50,004 sampled cells is 0.313, against 0.318 for the main rule on the same cells
   (`ray_checks.csv`).
6. **Settling velocity** (mean C; in parentheses, beyond the single L).

   | w_s (10⁻⁴ m/s) | Λ | Floor exp(−Λ) | Single L | Local L, ray | Local L, largest disc |
   |---|---:|---:|---:|---:|---:|
   | 0.5 | 1.06 | 0.345 | 0.485 (0.175) | 0.541 (0.449) | 0.673 (0.548) |
   | 1.0 | 2.13 | 0.119 | 0.318 (0.040) | 0.319 (0.209) | 0.478 (0.311) |
   | 1.5 | 3.19 | 0.041 | 0.237 (0.010) | 0.204 (0.101) | 0.356 (0.182) |

   Beyond the single L on the islands of at least 100 ha the means are 0.167, 0.453 and 0.556 at
   0.5 × 10⁻⁴ m/s; 0.037, 0.213 and 0.320 at 1.0; and 0.009, 0.104 and 0.190 at 1.5. Over the whole
   platform the ray reading is above the single L at the low settling velocity and below it at the
   high one. Beyond the single L it is above at all three (fig2b).
7. **Predicted deposition reaches farther from the banks.** Half of the predicted deposition falls
   within 18 m of a supply bank with a single L and within 35 m with the ray reading; 90 % falls
   within 62 m and within 140 m. The ground beyond the single L receives 4.6 % of it with a single L
   and 24.3 % with the ray reading. The disc gives nearly the same shares as the ray (half within
   37 m, 24.1 % beyond the single L), although its mean concentration is higher (fig3).
8. **Islands.** With a single L the mean falls with island area: 0.73 on the 59 islands smaller
   than 10 ha, 0.38 on the 7 of 10 to 100 ha, and 0.29 on the 5 of at least 100 ha. With the ray
   reading it is 0.39, 0.33 and 0.31, and 0.311 to 0.323 on the five large islands (fig5,
   `islands_by_size.csv`). C then depends on d / L_cell only, so the size of an island drops out.
   This follows from the reading; it is not found.
9. **The channel-to-divide distance read from the distance grid (Brad, 2 Dec).** 7,356 cells of the
   1 m grid are farther from the supply banks than all eight neighbours; 6,606 of them have eight
   platform neighbours. Their mean distance is 81.1 m (80.0 m for the 6,606), within 3 % of
   A / P_w = 82.0 m; the median is 55 m, the middle half 20 to 121 m, and the largest 388 m. These
   cells are the summits of the divide. The whole divide line, taken where the nearest bank points
   of two neighbouring cells are more than 5 m apart, is 495.6 km long, with a length-weighted mean
   distance of 64.8 m and a median of 45.9 m. Of it, 117.3 km lies between banks that face each
   other (mean 73.7 m, median 49.8 m); the rest runs from that line into the bends of the banks.
   Half the length of the supply banks is 90.8 km (fig4c, `divide.csv`).

## Checks

- Stage 06: 114 values of the 3 m network reproduced. The Local L routines, given the single L in
  every cell, returned the 136 Single L values.
- Rays: every ray ended. On 50,004 cells (every 298th) the rays were walked again in steps of
  0.25 m with the nearest bank piece looked up exactly: the length agrees within 0.5 m on 99.70 %
  of them (99th percentile of the difference 0.15 m), and the mean C is 0.3184 against 0.3183 for
  the fast walk.
- Discs: the radius is below the ray length by more than 0.5 m on 0.002 % of the cells.
- Synthetic shapes (28 tests): strip, round island, rectangle along the grid and turned, a bank
  facing an upland edge, ground that is not platform in the way of a ray or a disc. They check the
  code only and are not controls for North Inlet.
- Replica (Linux, the same two input files, SHA-256 checked). All 2,525 table rows agree with the
  record run to 1 part in 100,000. One value has its own tolerance of 0.01 m: the 99th percentile
  of the difference between the reference walk and the fast walk, 0.149 m in the record run and
  0.150 m in the replica. The 1 m grids of the two runs were also compared cell by cell on
  3 December, outside the report builder: platform cells, ray ends, divide and disc radius are the
  same in all 15,098,053 cells; the ray length is the same in 15,088,986 of them and within 0.06 m
  in the other 9,067.
- Other geometry (Linux, recovered from the Stage 01 PDF). On the 1 m grid the distances to the
  supply banks differ from the record run by at most 0.03 mm, and each run has one platform cell
  that the other lacks. The ray length differs by more than 0.5 m in 30 cells of 15,098,052, by at
  most 26 m; 28 of the 30 lie on rays that end beside a bank. The disc radius differs in 5 cells.
  In the tables 17 values differ by more than 1 part in 100,000: three statistics of the whole
  platform, by at most 2 parts in 100,000, and 14 values of the reference walk. That walk takes
  every 298th cell in the order of the grid, so the cell that each run has alone shifts the sample
  by one cell over 13 % of the platform (`provenance.json`; grids compared on 3 December).

## Limits

- C is a relative concentration, Φ/Φ₀, with the same Φ₀ at every supply bank. The predicted
  deposition is the w_s Φ of the closure, not measured deposition or accretion (Stage 06).
- The local L is read from the geometry of the mapped banks. A transect is a straight line away
  from the nearest bank point. The flow over the platform is not calculated, and the preprint
  derives its law for a transect between parallel channels.
- What counts as a divide is set. The main rule ends a transect where any other supply bank is
  nearer, so bends of a bank shorten the transects beside them (result 5). The disc radius is an
  upper value: it is limited by supply banks only, and it is rounded up by one radius class.
- The end of a single ray is sensitive to the geometry. Between the two versions of the geometry,
  which are within 0.03 mm of each other, 30 of 15 million rays change their length by more than
  0.5 m. Statistics over the platform change by at most 2 parts in 100,000 (Checks).
- The floor exp(−Λ) and the equal island means follow from the reading (results 4 and 8).
- The exponential of the preprint is not accurate near the divide. With a local L every cell lies
  within its own L, and the cells at the divide have the floor value.
- L_cell is calculated on the 1 m grid; a ray end is located to 0.25 m. Only the 3 m network is
  treated. β, δ and T are taken as given (Stage 06, Limits).

## Open (after Brad's reply of 3 December)

To confirm with Brad: what ends a transect on the network. Here it is any supply bank that becomes
nearer than the bank the transect left. If only a bank that faces the transect counts, the transects
beside bends become longer and the mean moves toward the upper value; that rule has not been run
on the whole platform. Also to confirm: whether the poster shows the local L as the ray reading
with the disc as its upper value, as here.

## Files

| File | Contents |
|---|---|
| `metrics.csv` | One row per reading and settling velocity: Λ, floor, mean and percentiles of C, shares of the platform below five levels of C, shares of area and predicted deposition within 10, 20, 50 and 100 m, distances holding half and 90 % of the deposition, and C and deposition beyond the single L |
| `distribution.csv` | Share of the platform with C below each of 121 levels from 0.001 to 1 |
| `deposition_by_distance.csv` | Shares of the area and of the predicted deposition within d = 0, 5, ..., 300 m |
| `islands.csv`, `islands_by_size.csv` | Mean and median C per island and reading, with the mean and median L_cell; area-weighted mean per island size class |
| `basin_length.csv`, `basin_length_distribution.csv` | Mean, harmonic mean and percentiles of L_cell over the platform; share of the platform with L_cell below 0, 5, ..., 400 m |
| `ray_ends.csv` | Share of the 1 m platform cells whose ray ends at the edge of the platform or at a divide, by the angle at which the other bank is met |
| `ray_checks.csv` | Reference walk, the 5 m rule, tolerances of 0.25 and 1.0 m, disc radius against ray length |
| `divide.csv`, `divide_classes.csv` | Peaks and divide line: number or length, mean, quantiles and maximum of the distance to the supply banks; shares by distance class |
| `local_basin_length_summary.json` | Settings, Λ and floors, platform and single L, ray ends, the Stage 04 check, the Stage 06 regression and the uniform-L check, code record |
| `figures/` | fig1–fig5 (see `SiltShuffle_stage07/README.md`) |
| `provenance.json` | SHA-256 of inputs, code and these files; environment; replica comparison; the 17 values that differ on the other geometry |
