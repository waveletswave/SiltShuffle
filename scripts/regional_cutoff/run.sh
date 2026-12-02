#!/bin/bash
# Run inside SiltShuffle, or supply the input repository and a writable results parent.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd -P)"
repo="${1:-$(cd "$here/../.." && pwd -P)}"
parent="${2:-$repo/results/regional_cutoff}"
py="${SILTSHUFFLE_PYTHON:-$repo/../nexrad-downloader/.venv/bin/python}"
export PATH="$PATH:/opt/homebrew/bin:/usr/local/bin"
export PYTHONDONTWRITEBYTECODE=1
unset PROJ_LIB PROJ_DATA
if [[ ! -x "$py" ]]; then
    echo "Set SILTSHUFFLE_PYTHON to the Python used for the verified 3/5 m analysis." >&2
    exit 1
fi
for tool in pdfinfo pdfimages pdftotext; do command -v "$tool" >/dev/null || { echo "Missing Poppler program $tool" >&2; exit 1; }; done
mkdir -p "$parent"
out="$(mktemp -d "$parent/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/silt-regional-matplotlib"
echo "Results: $out"
"$py" -u "$here/make_map.py" --repo "$repo" --out "$out"
"$py" "$here/verify_map.py" "$out" | tee "$out/PASS.txt.partial"
mv "$out/PASS.txt.partial" "$out/PASS.txt"
echo "Results: $out"
