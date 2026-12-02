# Stage 03, step 1: width threshold vs Strahler order (North Inlet)

Run of `SiltShuffle_stage03/stage03_width_vs_order.ipynb` on 20 November 2026 with
the footprint recovered from the Stage 01 PDF (Stage 02 tools). A re-run on the
source shapefiles agrees with every table (last section). The full notebook, with code and
every table, is in `stage03_width_vs_order.html`.

## Question

Before the network-wide closure, the finest mapped creeks are to be removed and the
main channels kept. Should "finest" be defined by Strahler order (as in Sullivan et
al. 2019, who filled 1st- and 2nd-order creeks) or by width, which the polygons give
directly? If by width, which orders does a threshold remove?

## Data cleaning

The Full union has 191 parts; 34 are digitizing slivers below 1 m2 (0.5 m2 in total)
and were dropped, leaving 157 islands (152 of at least 100 m2). The 12 mapped holes
(13.6 ha) are excluded from platform and sources. Small differs from Full only by 15
blocks totalling 6.53 km2 (mostly the southern marsh); elsewhere the versions are
identical, so Full vs Small is a domain choice, not a mapping-detail choice.

## Width rule, whole footprint

Closing with a disk of diameter w; enclosed remnants narrower than 3w filled, wider
enclosed water kept and listed for review. All boundaries treated alike (roles not
yet classified).

| w (m) | boundary km | % of mapped | islands >= 100 m2 | P/(2A) km^-1 | remnants filled | kept for review |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 659.8 | 100.0 | 152 | 10.75 | 0 | 0 |
| 2 | 508.7 | 77.1 | 130 | 8.24 | 2,825 | 100 |
| 3 | 410.0 | 62.1 | 108 | 6.61 | 3,368 | 64 |
| 5 | 332.3 | 50.4 | 83 | 5.32 | 1,738 | 28 |
| 10 | 252.3 | 38.2 | 47 | 3.99 | 552 | 8 |
| 20 | 194.3 | 29.4 | 18 | 3.02 | 186 | 3 |

The largest body kept for review (about 12 ha, 170 m wide, near 667,000 E /
3,688,800 N) is an elongated non-marsh feature joined to open water only by a narrow
gap; its role must be classified before the network-wide run.

## Width vs order on three 1.6 km test areas

Centerlines from the 0.5 m water mask; loops (channels around islands) carry no
order; blind-creek trees are ordered. Area C contains the Stage 01/02 pilot.

| Median segment width (m) | C | N | S |
| --- | ---: | ---: | ---: |
| order 1 | 2.7 | 2.9 | 1.9 |
| order 2 | 4.7 | 6.9 | 2.7 |
| order 3 | 10.5 | - | 4.7 |
| order 4 | - | - | 5.0 |

* One order is not one width: "remove orders 1-2" is about 2-3 m in S, 4-8 m in C
  and 12-15 m in N.
* In area C, w = 5 m removes 84 % of order-1, 71 % of order-2, 20 % of order-3
  centerline length and 11 % of loop channels.
* Matching the order rule by its effect on centerline density and d* in area C:
  "orders <= 1" corresponds to w = 2.7-2.9 m, "orders <= 2" to w = 7.3-8.2 m.
* Order stability: if creeks narrower than 2 m had not been mapped, 9 % (C), 11 % (N)
  and 40 % (S) of the remaining blind-creek length would drop in order.
* 38 % of the centerline length in area C lies on loops, where order is undefined.
  Centerline density in C is 10.3 km km^-2 (Novakowski et al. 2004 reported 13.1
  km km^-2 regionally at North Inlet from 0.7 m imagery).

## Closure on test area C (Lambda = 3, q* = 0.1, 8-connectivity)

| scenario | centerline km km^-2 | d* (m) | patches >= 100 m2 | largest patch (ha) |
| --- | ---: | ---: | ---: | ---: |
| mapped | 10.3 | 24.9 | 44 | 31.7 |
| width 3 m | 6.4 | 40.0 | 20 | 31.6 |
| width 5 m | 5.0 | 50.6 | 15 | 34.4 |
| width 10 m | 3.3 | 74.4 | 8 | 54.2 |
| orders <= 1 | 6.5 | 38.1 | 21 | 32.6 |
| orders <= 2 | 4.4 | 61.0 | 11 | 35.1 |

Mean q (0.249-0.250) and the low-supply fraction (0.464) are the same in every
scenario, as the closure requires. The threshold moves d*, merges low-supply patches
and can move the largest connected low-supply patch to a different island.

## Proposal

Define "fine channels" by width, with one threshold for the whole marsh: main
w = 5 m, sensitivity 3 m and 10 m, and the mapped network as the other end member.
Width is directly measured, stable to mapping detail, applies to loops and creeks
alike, and relates to conveyance. Read in widths, Sullivan et al. (2019) filled
creeks with mouths of 4.4 +/- 2.9 m and 5.9 +/- 2.7 m (orders 1-2) with negligible
effect on overmarsh circulation, and saw clear effects once 7.6-10.5 m creeks
(orders 3-4) were also filled. The 3-10 m range brackets both order rules in area C.

## Caveats

* Recovered geometry; boundary roles (open water vs upland at the footprint edge,
  enclosed non-marsh features) not yet classified.
* Widths are mapped top widths from imagery, accurate to about +/- 0.25 m.
* Test area S includes some non-marsh area at its eastern margin that is treated as
  water; it affects only the S calibration curves near that edge.
* Three test areas of 2.56 km2 each; the width-order correspondence varies between
  them and should not be transferred elsewhere without checking.

## Re-run on the source shapefiles (20 November 2026)

The notebook was re-run on macOS from `marshAreaDigitization/marshAreaPolygon.shp`
(257 features, 21 invalid geometries repaired on derived copies) with identical
settings; its provenance is `provenance_source_rerun.json`. Three tables are
byte-identical (`best_width_per_order_rule.csv`, `order_stability.csv`,
`width_order_removal.csv`). In `closure_metrics_area_C.csv`, `network_summary.csv`
and `order_width_summary.csv` every value agrees within a relative difference of
2.2e-6 (largest for the order-1 widths of area C); cell counts in area C differ by
at most one 0.5 m cell of about 7.96 million. The tables, figures and conclusions
above therefore hold for the source data.
