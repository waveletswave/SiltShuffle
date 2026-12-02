# Reproduce the C and N bank sample

Run from the repository root with the SiltShuffle Python environment.

```bash
python scripts/north_inlet_3m_5m/banks/reproduce_reaches.py --repo . --out results/north_inlet_3m_5m/banks
```

The output `independent_reaches_3m_5m.csv` has one row per sampled bank. South and both previously illustrated banks are excluded. Candidate bank fractions are proportions in [0, 1]. A bank is majority-retained when the fraction is ≥0.5.

## Site selection and measurement

- The script rebuilds 25 sites (13 central, 12 northern) from the original Stage 01 platform and the Stage 03 C/N centerlines. It uses a fixed random seed (20261123) within width strata. The sampling order starts with 4–6 m, then covers <3, 3–4, 6–10 and 10–20 m. The centre stations of sampled sites are at least 200 m apart. No two selected centerlines share a graph endpoint. The seven 5 m-spaced profiles on each original 30 m bank count as one reach.
- Segment-median width is taken from the Stage 03 centerline feature. The central normal gap is independently measured across the mapped creek from the selected bank. The midpoint between the last gap sample and first opposing platform sample gives quarter-metre increments on the 0.5 m sampling grid.
- Profile heights come from the original `data/raw/SC_DEM_2022_0_5m_TB.tif`. Sample every 0.5 m from 1 to 20 m landward, retain valid DEM samples with native grid centres on `full_union`, and compare the median elevations at 1–5 m and 10–20 m. A profile contributes to the positive count only if all samples are valid and the first median exceeds the second.
- The two width scenarios use the repository’s Stage 03 full-domain pruning function at 3 and 5 m, both with the historical fill factor of three. The script checks the rebuilt 5 m footprint against the saved `pruned_platform_w5m` layer. It measures the share of 300 original bank midpoint samples, every 0.1 m, within 0.5 m of an exterior-connected scenario boundary. Enclosed-water shores and islands nested within them do not qualify. These bank flags describe geometry and do not establish hydraulic connectivity or measured sediment flux.

## Frozen terrain observations

`frozen_terrain_readings.csv` holds the two historical width-blinded visual classifications, anonymous panel IDs, spatial reach IDs, and the first interpretation notes. The source figures used band 2 of the regional platform relief raster and native DEM profiles. A candidate ridge was an elongated raised bank-parallel strip with a landward fall over a substantial part of the sampled bank. The readers assessed the terrain before seeing which bank survived either threshold.

The script checks that geometry-based sampling selects exactly those reach IDs before joining any visual record. Matching classifications give the output morphology label. Disagreement yields `readings differ`. The original image judgments remain fixed qualitative observations. All site-selection, width, coordinate, numerical terrain and bank-retention fields are recalculated. Profile signs and the visual morphology measure different features, for example a distinct crest several metres inland can occur alongside a low immediate bank rim.

The reference sample has 7 agreed candidate ridges, 14 agreed with no clear ridge, 3 disagreements and 1 indeterminate site. Across all 25 reaches, 17 and 7 banks are majority-retained under 3 m and 5 m. Among the seven agreed candidate ridges, the corresponding counts are 5 and 2.
