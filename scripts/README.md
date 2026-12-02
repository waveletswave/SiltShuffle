# Exploratory scripts

Checks made between Stage 03 and Stage 04 (23–24 November 2026) and the synthetic network
model. They are not stages: each answers one question and writes to its own folder under
`results/` (not committed). Run them from the repository root with the project Python
environment. The `run.sh` launchers check their inputs, write a new `run_*` folder, verify
the results and finish with `PASS.txt`; they use `../nexrad-downloader/.venv/bin/python`
unless `SILTSHUFFLE_PYTHON` is set. These checks motivated comparing w = 3 m and 5 m in
Stage 04, which does not import them.

| Path | Question | Run |
|---|---|---|
| `plot_regional_levees.py` | Where are bank ridges (levees) in the DEM-covered North Inlet marsh, South excluded? Writes `results/regional_levees/north_inlet_platform_relief.tif`, which the folders below read. | `python scripts/plot_regional_levees.py` |
| `plot_levee_dem.py`, `plot_dem_profiles.py` | Maps and DEM transects of selected candidate ridges (to `results/dem_profiles/`). | `python scripts/plot_levee_dem.py` |
| `north_inlet_3m_5m/` | Which banks supply sediment under the 3 m and 5 m rules? Central bank, a 25-reach sample with frozen width-blind terrain readings, the fixed test-area C platform (distances, low-supply patches) and a straight-bank conservation benchmark. Reference values in `reference/`; instructions in `README_zh.md`. | `bash scripts/north_inlet_3m_5m/run.sh` |
| `regional_cutoff/` | Bank roles under the 3, 4 and 5 m rules across the region, with a map. Needs Poppler (`pdfinfo`, `pdfimages`, `pdftotext`). | `bash scripts/regional_cutoff/run.sh` |
| `distance_cutoff/` | How a 4 m cutoff changes nearest-bank distances in test area C and the DEM-covered north. | `bash scripts/distance_cutoff/run.sh` |
| `synthetic/marsh_network_deposition.py` | Do dendritic networks concentrate low supply more than parallel channels of the same drainage density? v4.1 (1 Dec): the largest low-supply patch covers 22.6 ± 1.3 % of the platform over 12 dendritic realizations versus 3.2 % for parallel channels (7.1×); 5.7–8.0× for thresholds 0.05–0.2 and 10.0–5.5× for Λ = 1–8. | `mkdir -p results/synthetic && MARSH_OUT_DIR=results/synthetic python scripts/synthetic/marsh_network_deposition.py \| tee results/synthetic/run_log.txt` |
