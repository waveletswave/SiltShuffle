#!/bin/bash
# Run from SiltShuffle with: bash scripts/north_inlet_3m_5m/run.sh
# An explicit input repository and output parent support working in a second checkout.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd -P)"
repo="${1:-$(cd "$here/../.." && pwd -P)}"
out_parent="${2:-$repo/results/north_inlet_3m_5m}"
py="${SILTSHUFFLE_PYTHON:-$repo/../nexrad-downloader/.venv/bin/python}"
if [[ ! -x "$py" ]]; then
  echo "Python environment unavailable: $py. Set SILTSHUFFLE_PYTHON to the project interpreter." >&2
  exit 1
fi
export PATH="$PATH:/opt/homebrew/bin:/usr/local/bin"
export PYTHONDONTWRITEBYTECODE=1
unset PROJ_LIB PROJ_DATA
for input_file in \
  "SiltShuffle_stage03/width_pruning.py" \
  "SiltShuffle_stage02/supply_closure.py" \
  "scripts/plot_levee_dem.py" \
  "data/raw/SC_DEM_2022_0_5m_TB.tif" \
  "results/regional_levees/north_inlet_platform_relief.tif" \
  "results/01_geometry_review/derived_geometry.gpkg" \
  "results/03_width_vs_order_20261120/stage03_network_definition.gpkg"; do
  if [[ ! -r "$repo/$input_file" ]]; then
    echo "Missing input: $repo/$input_file" >&2
    exit 1
  fi
done
if ! command -v ogr2ogr >/dev/null; then
  echo "Could not locate ogr2ogr. Check the GIS environment used for Stage 03." >&2
  exit 1
fi
mkdir -p "$out_parent"
out="$(mktemp -d "$out_parent/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")"
echo "Results: $out"
export MPLCONFIGDIR="$out/.mplconfig"
{
  echo "Input repository: $repo"
  echo "Interpreter: $py"
  "$py" - <<'PY'
import sys
from importlib.metadata import version
print(sys.version)
for name in ('numpy', 'scipy', 'shapely', 'rasterio', 'fiona', 'matplotlib', 'Pillow'):
    print(f'{name} {version(name)}')
PY
  ogr2ogr --version
  echo "[1/5] Mapping the central bank under 3 m and 5 m"
  "$py" "$here/focal/compare_central_bank.py" --repo "$repo" --out "$out/focal"
  echo "[2/5] Recomputing the independent reach comparison"
  "$py" "$here/banks/reproduce_reaches.py" --repo "$repo" --out "$out/banks"
  echo "[3/5] Computing fixed-platform distances, low-supply patches and exchange inputs"
  "$py" "$here/fixed/fixed_pair.py" --repo "$repo" --out "$out/fixed"
  echo "[4/5] Running the straight-bank conservation benchmark"
  "$py" "$here/exchange/straight_platform_check.py" --out "$out/exchange/straight_platform_check.csv"
  echo "[5/5] Checking results against reference data and GIS structure"
  "$py" "$here/verify_run.py" --out "$out"
  echo "PASS — 3 m / 5 m reproduction verified."
} 2>&1 | tee "$out/run.log"
printf '%s\n' "PASS — 3 m / 5 m reproduction verified." > "$out/PASS.txt"
echo "Results: $out"
