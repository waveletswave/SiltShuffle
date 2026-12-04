# Poster figures, AGU 2026

Figures for the AGU 2026 poster "From Basin Length to Channel Networks: What Channel Geometry Does and Does
Not Control in Inorganic Sediment Delivery to Tidal Marshes". They apply the decay law with one basin length
for the marsh and with each location's own L = A/P_w, and compare Locations 1 and 2 of the Murray et al.
draft with that draft's Figure 7.

Run from the repository root, in the environment of Stage 07 (`requirements.txt`):

    python SiltShuffle_poster/make_poster_figures.py --png                      # all five figures
    python SiltShuffle_poster/make_poster_figures.py --only fig4 --anchor B     # fig4 with anchor B

The figures go to `results/poster_agu2026/`, which is not tracked:

- `fig1_study_area`: analysed platform, supply banks, banks that are not supply, Locations 1 and 2.
- `fig2_method`: distance to the nearest supply bank, A and P_w in a zoom window, the decay law and the numbers.
- `fig3_concentration_maps`: C with one L for the whole marsh, and in Locations 1 and 2 with each location's own L.
- `fig4_locations`: Locations 1 and 2 as the R_SLR = 4 mm/yr panels of the draft's Figure 7, with the slopes
  of A_inorg that C gives over each location. The model gives slope ratios only; anchor A centres each band on
  the draft's wedge, anchor B puts the median C on the draft's Fig. 5b line (`fig4_locations_anchorB`).
- `fig5_distributions`: distributions of the distance to the nearest supply bank and of C in Locations 1 and 2,
  with each location's own L and with one L for the whole marsh.
- `box_stats.csv`: the numbers behind figs 3 to 5.

The script reads the Stage 07 record run (`results/07_local_basin_length_20261203_local`), the geometry and
boundaries of Stages 01 and 04, and the code of Stages 03 to 07, and stops if the supply-bank pieces or the
platform cells differ from those of the record run. In this folder:

- `remote_sensing_boxes.geojson`: the four boxes of the draft's site map (WGS84), read from the vector paths
  of its GeoPDF.
- `basin_length_review.md`: how the basin length L is estimated in the literature, and why A/P_w.
- `draft_digitized/` (needed by fig4, not in the repository): values digitized from Figures 5b, 6 and 7 of the
  unpublished draft. They stay out of this public repository until the draft is published.
