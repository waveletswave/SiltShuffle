"""Assemble the committed Stage 04 record in reports/stage04_closure/.

  python SiltShuffle_stage04/build_report.py \
      --boundaries results/04_boundaries_20261201_local \
      --closure results/04_closure_20261201_local_v2 \
      --replica-boundaries results/04_boundaries_20261201 \
      --replica-closure results/04_closure_20261201_claude_v2 \
      --out reports/stage04_closure

Compares the record run with an independent replica run (the rules of compare_runs.py),
then copies the record run's tables and figures and writes provenance.json: SHA-256 of
inputs, code and copied files, settings and the Python environment. Writes nothing if a
figure is missing or the two runs differ. boundaries.gpkg, bank_roles.npz and the 1 m
grids stay in results/ (regenerable, not committed). findings.md is written by hand.
"""
import os
for _k in ('PROJ_LIB', 'PROJ_DATA'):
    if 'homebrew' in os.environ.get(_k, ''):
        os.environ.pop(_k)
import argparse
import hashlib
import json
import platform
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))
import compare_runs as cr  # noqa: E402

TABLES = ['metrics.csv', 'islands_w3.csv', 'islands_w5.csv', 'patches_w3.csv', 'patches_w5.csv']
FIGURES = ['fig1_supply_classes.png', 'fig2_zoom_south.png', 'fig3_distance.png',
           'fig4_patches.png', 'fig5_metrics.png', 'fig6_powerlaw_vs_exponential.png']
CODE = sorted(HERE.glob('*.py')) + [REPO / 'SiltShuffle_stage03' / 'width_pruning.py']
PACKAGES = ('numpy', 'scipy', 'shapely', 'rasterio', 'fiona', 'pyproj', 'matplotlib')
RAW_DEM = REPO / 'data' / 'raw' / 'SC_DEM_2022_0_5m_TB.tif'


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def rel(path):
    path = Path(path).resolve()
    try:
        return path.relative_to(REPO.resolve()).as_posix()
    except ValueError:
        return str(path)


def repo_path(path):
    path = Path(path)
    return path if path.is_absolute() else REPO / path


def record(path, **extra):
    path = Path(path)
    return {'path': rel(path), 'bytes': path.stat().st_size, 'sha256': sha256(path), **extra}


def finished(path):
    return datetime.fromtimestamp(Path(path).stat().st_mtime, timezone.utc).isoformat(timespec='seconds')


def environment():
    env = {'python': platform.python_version(), 'platform': platform.platform()}
    for name in PACKAGES:
        try:
            env[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            env[name] = None
    for label, module, attr in (('GEOS', 'shapely', 'geos_version_string'),
                                ('GDAL', 'rasterio', '__gdal_version__'),
                                ('PROJ', 'pyproj', 'proj_version_str')):
        try:
            env[label] = getattr(__import__(module), attr)
        except Exception:
            env[label] = None
    return env


def git_head():
    try:
        return subprocess.run(['git', '-C', str(REPO), 'rev-parse', 'HEAD'], check=True,
                              capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def compare(record_dir, replica_dir):
    """compare_runs.py rules, with the replica as the reference."""
    n, problems = 0, []
    if (replica_dir / 'boundaries_summary.json').exists():
        fa = cr.flat(json.loads((replica_dir / 'boundaries_summary.json').read_text()))
        fb = cr.flat(json.loads((record_dir / 'boundaries_summary.json').read_text()))
        for k in sorted(set(fa) | set(fb)):
            n += 1
            if not cr.same(fa.get(k), fb.get(k)):
                problems.append(f'{k}: {fa.get(k)} vs {fb.get(k)}')
        unit = 'boundary values'
    else:
        m, bad = cr.compare_tables('metrics', cr.rows(replica_dir / 'metrics.csv'),
                                   cr.rows(record_dir / 'metrics.csv'), ('w_m', 'variant', 'q_star'))
        n, problems = n + m, problems + bad
        for f in sorted(replica_dir.glob('islands_w*.csv')):
            m, bad = cr.compare_tables(f.name, cr.rows(f), cr.rows(record_dir / f.name), ('island',))
            n, problems = n + m, problems + bad
        unit = 'rows (metrics + per-island tables)'
    return {'replica': rel(replica_dir), 'compared': n, 'unit': unit,
            'relative_tolerance': cr.REL, 'differences': len(problems),
            'first_differences': problems[:20]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ('--boundaries', '--closure', '--replica-boundaries', '--replica-closure', '--out'):
        ap.add_argument(name, required=True, type=Path)
    a = ap.parse_args()
    b_dir, c_dir = repo_path(a.boundaries), repo_path(a.closure)
    rb_dir, rc_dir, out = repo_path(a.replica_boundaries), repo_path(a.replica_closure), repo_path(a.out)

    need = ([b_dir / 'boundaries_summary.json', b_dir / 'boundaries.gpkg', b_dir / 'boundaries_check.png',
             c_dir / 'summary.json', rb_dir / 'boundaries_summary.json', rc_dir / 'metrics.csv']
            + [c_dir / f for f in TABLES + FIGURES])
    missing = [rel(p) for p in need if not p.exists()]
    if missing:
        sys.exit('Missing files (draw figures with plot_boundaries.py, plot_closure.py and '
                 'plot_exponential_compare.py first):\n  ' + '\n  '.join(missing))

    bsum = json.loads((b_dir / 'boundaries_summary.json').read_text())
    csum = json.loads((c_dir / 'summary.json').read_text())
    if (csum['settings']['geometry'] != bsum['geometry']
            or repo_path(csum['settings']['boundaries']).resolve() != (b_dir / 'boundaries.gpkg').resolve()):
        sys.exit('The closure run did not use this boundaries run and geometry.')

    checks = {'boundaries': compare(b_dir, rb_dir), 'closure': compare(c_dir, rc_dir)}
    for name, c in checks.items():
        verdict = 'ALL MATCH' if not c['differences'] else f"{c['differences']} differences"
        print(f"{name}: {c['compared']} {c['unit']} compared with {c['replica']}: {verdict}")
        for p in c['first_differences']:
            print('  ' + p)
    if any(c['differences'] for c in checks.values()):
        sys.exit('Record and replica runs differ; nothing written.')

    (out / 'figures').mkdir(parents=True, exist_ok=True)
    copies = [(c_dir / f, out / f) for f in TABLES]
    copies += [(c_dir / 'summary.json', out / 'closure_summary.json'),
               (b_dir / 'boundaries_summary.json', out / 'boundaries_summary.json'),
               (b_dir / 'boundaries_check.png', out / 'figures' / 'boundaries_check.png')]
    copies += [(c_dir / f, out / 'figures' / f) for f in FIGURES]
    for src, dst in copies:
        shutil.copy2(src, dst)

    print('Hashing inputs and code (the 0.5 m DEM takes a few seconds) ...')
    prov = {
        'created_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
        'record_runs': {
            'boundaries': {'folder': rel(b_dir), 'finished_utc': finished(b_dir / 'boundaries_summary.json'),
                           'runtime_s': bsum.get('runtime_s')},
            'closure': {'folder': rel(c_dir), 'finished_utc': finished(c_dir / 'summary.json'),
                        'runtime_s': csum.get('runtime_s')},
        },
        'input': {
            'geometry': record(repo_path(bsum['geometry']), layer='full_union',
                               note='Stage 01 derived copy of the source shapefiles'),
            'dem_2m': record(repo_path(bsum['dem']),
                             note='4 x 4 block mean of the 0.5 m DEM; sets the domain and bank roles only'),
            'dem_0_5m': record(RAW_DEM) if RAW_DEM.exists() else None,
            'boundaries': record(b_dir / 'boundaries.gpkg', note='output of the record boundaries run'),
        },
        'settings': {'boundaries': bsum.get('thresholds'),
                     'closure': {k: v for k, v in csum['settings'].items() if k not in ('geometry', 'boundaries')}},
        'replica_check': checks,
        'code': {'git_base': git_head(),
                 'note': 'hashed when this report was built; committed in the same commit as this report',
                 'files': [record(p) for p in CODE]},
        'environment': environment(),
        'environment_note': 'interpreter that built this report; the record runs used the same virtual environment',
        'report_files': [record(dst) for _, dst in copies],
    }
    (out / 'provenance.json').write_text(json.dumps(prov, indent=2, ensure_ascii=False) + '\n')
    print(f'Wrote {rel(out)}: {len(TABLES) + 2} tables, {len(FIGURES) + 1} figures and provenance.json')


if __name__ == '__main__':
    main()
