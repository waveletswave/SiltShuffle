#!/bin/bash
# Reproduce the Test C and DEM-covered North Inlet maps using the project's GIS Python.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd -P)"
repo="${1:-$(cd "$here/../.." && pwd -P)}"
parent="${2:-$repo/results/distance_cutoff}"
py="${SILTSHUFFLE_PYTHON:-$repo/../nexrad-downloader/.venv/bin/python}"
export PATH="$PATH:/opt/homebrew/bin:/usr/local/bin"
export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/silt-distance-matplotlib"
unset PROJ_LIB PROJ_DATA
if [[ ! -x "$py" ]]; then
    echo "Set SILTSHUFFLE_PYTHON to the GIS Python used for the regional cutoff map." >&2
    exit 1
fi
for file in scripts/regional_cutoff/bank_roles.py \
    scripts/north_inlet_3m_5m/fixed/fixed_pair.py \
    results/regional_levees/north_inlet_platform_relief.tif; do
    [[ -f "$repo/$file" ]] || { echo "Missing project input: $repo/$file" >&2; exit 1; }
done
mkdir -p "$parent"
out="$(mktemp -d "$parent/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")"
echo "Results: $out"
{
    "$py" -u "$here/central.py" --repo "$repo" --out "$out"
    "$py" -u "$here/regional.py" --repo "$repo" --out "$out"
    "$py" -u "$here/check_distances.py" --repo "$repo" --central "$out/Test_C_distances_3m_4m_5m.tif" --regional "$out/regional_distances.tif"
    "$py" -u "$here/compare_areas.py" --out "$out"
    "$py" -u "$here/plot_distances.py" --out "$out"
    "$py" -u "$here/check_figures.py" "$out"
} 2>&1 | tee "$out/run.log"
echo "PASS — 3/4/5 m platform distances and maps verified." | tee "$out/PASS.txt"
echo "Results: $out"
