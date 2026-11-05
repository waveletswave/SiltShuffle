# SiltShuffle

Analysis of tidal-marsh geometry, distance to mapped channels, and the spatial
arrangement of predicted sediment supply. The intended mapped-network case is
North Inlet–Winyah Bay (NIWB); the currently audited products carry North Inlet
filenames. The physical analysis domain is still being established.

## Current status

Stage 00 completed on 5 November 2026: 41 TIFF datasets and five shapefile
datasets were read successfully. Known polygon-validity and raster-alignment
issues are recorded in [the audit findings](reports/stage00_20261105/findings.md).
Distance, concentration, connected-patch and vegetation-association results
have not yet been calculated for these inputs.

## Run the audit

Use Python 3.10 or later. From the repository root in an activated environment:

```bash
python -m pip install -r SiltShuffle_stage00/requirements.txt
python SiltShuffle_stage00/audit_marsh.py --root .
```

Keep the supplied datasets in their existing local locations:
`marshAreaDigitization/`, `OutputImages/`, and `WV2_AGB_WDRVI_masked.tif`.
Source datasets are external inputs and are not distributed in this repository.
The audit creates a new timestamped folder under `results/` and opens source
files read-only. The first run uses distributed native-resolution sample windows.
Use `--full-stats --sha256` when complete pixel counts and file hashes are needed.

## Repository contents

- `SiltShuffle_stage00/`: audit scripts, dependency ranges, and synthetic tests.
- `reports/stage00_20261105/`: selected real-data audit tables, inspection maps,
  actual macOS environment, provenance, and interpretation notes.
- `results/`: local repeat-run outputs, excluded from Git.

The original full `audit.json` remains in the local run folder. The committed
snapshot retains selected relative-path metadata and findings, without the
full embedded source XML or machine-specific absolute paths. It is not a
byte-for-byte replacement for the original audit bundle.

## Scientific scope

First verify channel banks and complete physical platform units, then calculate
nearest-channel distance. For a fixed platform, the planned closure is
`S(d) = A(distance > d) / A_platform` and `q = S(d)^Lambda`.
Predicted q is normalized suspended concentration under stated assumptions;
it is not a measured deposition or accretion rate. Equal raster distances must
receive equal S values. Vegetation work remains conditional on product
metadata, overlap and usable elevation information.

## Tests

```bash
python -m unittest discover -s SiltShuffle_stage00 -p 'test_audit.py' -v
```

Eight synthetic fixture tests passed during preparation of Stage 00. Their
Linux test environment is in `SiltShuffle_stage00/tested_environment.txt`.
The separate successful macOS data-audit environment is recorded under reports.
