# Stage 03, step 1: which channels count as "main"? Width threshold vs Strahler order

Before the network-wide closure (S(d) = A(distance > d) / A_platform, q = S^Lambda),
the finest mapped creeks are to be removed and the main channels kept. This stage
makes that rule reproducible and checks it against Strahler order, the measure
used in the literature (Sullivan et al. 2019 filled 1st- and 2nd-order creeks).

Everything is in one notebook, `stage03_width_vs_order.ipynb`, written to be
shown step by step. The executed copy in this folder already contains all
outputs; an HTML export is in `reports/stage03_width_vs_order/`.

## Run

From the repository root, in the Stage 02 environment:

```bash
python -m pip install -r SiltShuffle_stage03/requirements.txt
jupyter lab SiltShuffle_stage03/stage03_width_vs_order.ipynb      # run all cells
# or, without opening Jupyter:
jupyter nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.timeout=1200 SiltShuffle_stage03/stage03_width_vs_order.ipynb
```

If `marshAreaDigitization/marshAreaPolygon.shp` exists, the source shapefile is
used (repaired as in Stage 01). Otherwise the notebook falls back to
`results/00_recovered_geometry/recovered_geometry.gpkg` from Stage 02. The
Stage 02 package (`SiltShuffle_stage02/`) must be present: the closure metrics
reuse `supply_closure.py` unchanged. Runtime is about 3 minutes; outputs go to
`results/03_width_vs_order_<date>/`.

## Method in brief

* **Width rule (polygons).** Channels narrower than *w* are removed by a
  morphological closing of the platform, `buffer(+w/2).buffer(-w/2)`. Water left
  enclosed behind a constriction narrower than *w* is filled when its maximum
  inscribed width is below 3*w*; wider enclosed bodies are kept as water and
  listed for review. Mapped holes (ponds, hammocks) are excluded throughout.
  Digitizing slivers below 1 m2 are dropped.
* **Centerlines and order (raster, 0.5 m).** Skeleton of the water mask, turned
  into a graph of junctions and channel segments. Half-width at each centerline
  pixel is the exact vector distance to the mapped boundary; width = 2r + h/2
  (mean half-pixel bias measured on synthetic channels). Spurs that reach less
  than max(own width, 2 m) beyond the parent bank are removed. Segments on loops
  (channels around islands, connected to the domain edge) are "loop channels"
  with no order; the remaining blind-creek trees get Strahler order.
* **Calibration.** For each *w*, the share of each order's centerline length that
  the width rule removes, on three 1.6 km test areas (C around the Stage 01/02
  pilot, N, S). Order stability is tested by dropping creeks below 1.5-3 m.
* **Closure.** Stage 02 metrics (d*, low-supply patches) on test area C for every
  *w* and for the order rule "fill all blind creeks of order <= k".

## Main results (recovered geometry, 20 November 2026)

* Median width by order differs between areas: order 1 is 1.9 / 2.7 / 2.9 m and
  order 2 is 2.7 / 4.7 / 6.9 m in S / C / N. One order does not mean one width.
* If creeks below 2 m had not been mapped, 9 / 11 / 40 % (C / N / S) of the
  remaining blind-creek length would drop in order; widths would not change.
* 38 % of the centerline length in area C lies on loops, where order is undefined.
* In area C, "orders <= 1" corresponds to w ~ 3 m and "orders <= 2" to w ~ 7-8 m
  (same centerline density and d*). w = 5 m removes 84 % of order-1, 71 % of
  order-2, 20 % of order-3 length and 11 % of loop channels.
* Proposed: one width threshold, main w = 5 m, sensitivity 3 and 10 m, plus the
  mapped network. Mean q and the low-supply fraction are unchanged by
  construction; d* (24.9 -> 50.6 m at 5 m) and the patch arrangement are not.

## Files

- `width_pruning.py` loading, cleaning, width rule, network-wide table.
- `centerline_order.py` grid, skeleton graph, widths, spurs, loops, Strahler order.
- `order_width_analysis.py` test areas, removal by order, order rule, closure metrics.
- `plot_stage03.py` figures.
- `stage03_width_vs_order.py` the notebook in percent format (same cells).
- `test_stage03.py` 11 synthetic tests.

## Tests

```bash
python -m unittest discover -s SiltShuffle_stage03 -p 'test_*.py' -v
```

## References

- Sullivan, J. C., Torres, R., & Garrett, A. (2019). Intertidal creeks and overmarsh
  circulation in a small salt marsh basin. JGR Earth Surface, 124, 447-463.
  https://doi.org/10.1029/2018JF004861
- Novakowski, K. I., Torres, R., Gardner, L. R., & Voulgaris, G. (2004). Geomorphic
  analysis of tidal creek networks. Water Resources Research, 40.
  https://doi.org/10.1029/2003WR002722
