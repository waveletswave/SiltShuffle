# Poster figures, AGU 2026

Figures for the AGU 2026 poster "From Basin Length to Channel Networks: What Channel Geometry Does and Does
Not Control in Inorganic Sediment Delivery to Tidal Marshes". They apply the decay law with one basin length
for the marsh and with each location's own L = A/P_w, and compare Locations 1 and 2 of the Murray et al.
draft with that draft's Figure 7.

Run from the repository root, in the environment of Stage 07 (`requirements.txt`):

    python SiltShuffle_poster/make_poster_figures.py --png                      # the four poster figures
    python SiltShuffle_poster/make_poster_figures.py --only fig5 --png          # fig5, not on the poster
    python SiltShuffle_poster/make_poster_figures.py --only fig4 --anchor B     # fig4 with anchor B

The figures go to `results/poster_agu2026/`, which is not tracked:

- `fig1_study_area`: analysed platform, supply banks, banks that are not supply, Locations 1 and 2, with latitude
  and longitude on the frame.
- `fig2_method`: distance to the nearest supply bank, A and P_w in a zoom window, the decay law and the numbers.
- `fig3_concentration_maps`: C with one L for the whole marsh, and in Locations 1 and 2 with each location's own L.
- `fig4_locations`: a, distributions of C in Locations 1 and 2, with each location's own L and with one L for the
  whole marsh; b, c, Locations 1 and 2 as the R_SLR = 4 mm/yr panels of the draft's Figure 7, with the slopes
  of A_inorg that C gives over each location. The model gives slope ratios only; anchor A centres each band on
  the draft's wedge, anchor B puts the median C on the draft's Fig. 5b line (`fig4_locations_anchorB`).
- `fig5_distributions` (only with `--only fig5`, not on the poster): distributions of the distance to the nearest
  supply bank and of C in Locations 1 and 2, with each location's own L and with one L for the whole marsh.
- `box_stats.csv`: the numbers behind figs 3 to 5.

The script reads the Stage 07 record run (`results/07_local_basin_length_20261203_local`), the geometry and
boundaries of Stages 01 and 04, and the code of Stages 03 to 07, and stops if the supply-bank pieces or the
platform cells differ from those of the record run. In this folder:

- `remote_sensing_boxes.geojson`: the four boxes of the draft's site map (WGS84), read from the vector paths
  of its GeoPDF.
- `basin_length_review.md`: how the basin length L is estimated in the literature, and why A/P_w.
- `draft_digitized/` (needed by fig4, not in the repository): values digitized from Figures 5b, 6 and 7 of the
  unpublished draft. They stay out of this public repository until the draft is published.

## Flow-path test

    python SiltShuffle_poster/flow_path_test.py --png      # about 10 minutes; needs pyamg as well

`flow_path_test.py` replaces the straight-line distance d by the flow-path length l in C = exp(-Lambda l / L),
with the same L, Lambda and single L as the figures above (the first layer only; l/l_max of D'Alpaos et al., 2007,
is not done). The field is the equal-stage one: -lap(u) = 1 on the platform of every island, u = 0 on the supply
banks of the 3 m network, no flux across every other edge. Paths follow -grad(u) from every platform cell to a
supply bank. The main run covers the whole marsh on a 2 m grid; the islands of Locations 1 and 2 are run again at
1 m as a check. It writes, in `results/poster_agu2026/flow_path/`:

- `flow_path_stats.csv`: for the whole marsh and per location and grid, l/d (median, 90th percentile) and C (mean,
  C10 to C90, C75/C25) with d and with l, for each location's own L and the single L.
- `flow_path_checks.json`: the three checks (parallel channels, l >= d, 2 m against 1 m) and the solver of every
  island.
- `l_2m.tif`: l of every original platform cell on the 2 m grid; `l_over_d_2m.tif`: l/d of the cells of
  Locations 1 and 2.
- `fig2_method_d_and_l`: fig2 with both distances; the zoom window adds the contours of u and one cell's flow path.
- `fig3_concentration_maps_flow_path`: fig3 with l in place of d.
- `fig4_locations_flow_path`: fig4 with d, and in green the width that l adds to the C25 to C75 band of each
  location's own L (needs `draft_digitized/`).
- `fig6_flow_paths`: l/d over Locations 1 and 2, with the paths from cells 100 m apart.
- `fig7_delta_C`: the change in C with flow paths, Delta C = C(l) - C(d), in the layout of fig3.

The figures are drawn only when all three checks pass.
