"""Assemble the committed Stage 05 record in reports/stage05_deposition_length/.

  python SiltShuffle_stage05/build_stage05_report.py \
      --run results/05_deposition_20261202_local \
      --replica results/05_deposition_20261202_claude_full \
      --out reports/stage05_deposition_length

Checks the record run, compares it with an independent replica run (the rules of
compare_stage05.py), then copies the record run's tables and figures and writes
provenance.json: SHA-256 of inputs, code and copied files, the Stage 04 regression, settings
and the Python environment. Writes nothing unless
  - the record run is a full run made with the code as it is now (SHA-256 in summary.json);
  - its Stage 04 check passed on the same inputs and code, with the committed tables and
    with the 1 m grids of the Stage 04 record run;
  - every figure is present and not older than the tables;
  - the record and replica runs agree.
The 1 m grids stay in results/ (regenerable, not committed). findings.md is written by hand.
"""
import argparse
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bookkeeping as bk  # noqa: E402
import compare_stage05 as c5  # noqa: E402
import deposition_length as dl  # noqa: E402

REPO = bk.REPO
TABLES = ['metrics.csv', 'sweep_ws.csv', 'curve_low_share.csv', 'islands.csv', 'patches.csv',
          'stage04_comparison.csv', 'islands_by_size.csv']
FIGURES = ['fig1_low_share.png', 'fig2_supply_maps.png', 'fig3_patches.png', 'fig4_patch_metrics.png',
           'fig5_stage04_comparison.png']
CODE = sorted(HERE.glob('*.py')) + [bk.STAGE03 / 'width_pruning.py'] + [
    bk.STAGE04 / f for f in ('closure_per_island.py', 'make_boundaries.py', 'compare_runs.py', 'plot_closure.py')]


def repo_path(path):
    path = Path(path)
    return path if path.is_absolute() else REPO / path


def finished(path):
    return datetime.fromtimestamp(Path(path).stat().st_mtime, timezone.utc).isoformat(timespec='seconds')


def environment():
    env = bk.environment()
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


def check_record_run(run):
    """Summary and Stage 04 check of the record run, or a list of reasons not to build."""
    summary = json.loads((run / 'summary.json').read_text())
    problems = []
    if summary.get('points') != 'full':
        problems.append(f"the run is a --points {summary.get('points')} run; the report needs --points full")
    if not summary.get('code'):
        problems.append('summary.json has no code record: the run was made with an earlier deposition_length.py')
    for r in summary.get('code', []):
        p = repo_path(r['path'])
        if not p.exists() or bk.sha256(p) != r['sha256']:
            problems.append(f"{r['path']} has changed since the run")
    if problems:
        return summary, None, [p + '; run deposition_length.py again' for p in problems]
    geometry, boundaries = (repo_path(summary['settings'][k]) for k in ('geometry', 'boundaries'))
    layer = json.loads((run / dl.CHECK_NAME).read_text()).get('guard', {}).get('inputs', {}).get('geometry', {}).get('layer')
    check = dl.require_check(run, geometry, boundaries, layer or bk.LAYER)     # stops if inputs or guarded code differ
    t = check['tables']
    if t['differences'] or t['rows_compared'] != t['rows_expected']:
        problems.append('the Stage 04 tables were not reproduced')
    if not check['grids'].get('compared'):
        problems.append('the 1 m grids were not compared with the Stage 04 record run: '
                        'run check_stage04.py with --reference-run')
    tables_time = max((run / f).stat().st_mtime for f in TABLES)
    stale = [f for f in FIGURES if (run / f).stat().st_mtime < tables_time]
    if stale:
        problems.append('figures older than the tables (run plot_deposition_length.py again): ' + ', '.join(stale))
    return summary, check, problems


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ('--run', '--replica', '--out'):
        ap.add_argument(name, required=True, type=Path)
    a = ap.parse_args()
    run, replica, out = repo_path(a.run), repo_path(a.replica), repo_path(a.out)

    need = [run / f for f in ['summary.json', dl.CHECK_NAME] + TABLES + FIGURES]
    need += [replica / f for f in ['summary.json', dl.CHECK_NAME] + TABLES]
    missing = [bk.rel(p) for p in need if not p.exists()]
    if missing:
        sys.exit('Missing files (a full run of deposition_length.py, then plot_deposition_length.py):\n  '
                 + '\n  '.join(missing))

    summary, check, problems = check_record_run(run)
    if problems:
        sys.exit('The record run cannot be reported; nothing written:\n  ' + '\n  '.join(problems))

    n, differences = c5.compare(replica, run)
    verdict = 'ALL MATCH' if not differences else f'{len(differences)} differences'
    print(f'replica: {n} rows compared with {bk.rel(replica)}: {verdict}')
    for p in differences[:20]:
        print('  ' + p)
    if differences:
        sys.exit('Record and replica runs differ; nothing written.')
    rsum = json.loads((replica / 'summary.json').read_text())
    rcheck = json.loads((replica / dl.CHECK_NAME).read_text())

    (out / 'figures').mkdir(parents=True, exist_ok=True)
    copies = [(run / f, out / f) for f in TABLES]
    copies += [(run / 'summary.json', out / 'deposition_summary.json'), (run / dl.CHECK_NAME, out / dl.CHECK_NAME)]
    copies += [(run / f, out / 'figures' / f) for f in FIGURES]
    for src, dst in copies:
        shutil.copy2(src, dst)

    prov = {
        'created_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
        'record_run': {'folder': bk.rel(run), 'points': summary['points'],
                       'finished_utc': finished(run / 'summary.json'), 'runtime_s': summary.get('runtime_s')},
        'input': check['guard']['inputs'],
        'stage04_regression': {
            'file': dl.CHECK_NAME, 'status': check['status'], 'created_utc': check['created_utc'],
            'rows_compared': check['tables']['rows_compared'], 'reference_tables': check['tables']['reference'],
            'grids_identical': [f['file'] for f in check['grids']['files']],
            'reference_run': check['grids']['reference_run'],
            'pooled_threshold_mask': check['pooled_threshold_mask'],
            'runtime_s': check.get('runtime_s'), 'environment': check.get('environment')},
        'settings': {k: v for k, v in summary['settings'].items() if k not in ('geometry', 'boundaries')},
        'replica_check': {
            'replica': bk.rel(replica), 'compared': n,
            'unit': 'rows (metrics, sweep, curve, islands, patches, comparison with Stage 04, islands by size)',
            'relative_tolerance': c5.cr.REL, 'differences': 0,
            'input': rcheck.get('guard', {}).get('inputs'),
            'stage04_rows_compared': rcheck['tables']['rows_compared'],
            'stage04_grids_compared': rcheck['grids'].get('compared', False),
            'environment': rcheck.get('environment'), 'runtime_s': rsum.get('runtime_s')},
        'code': {'git_base': git_head(),
                 'note': 'hashed when this report was built; committed in the same commit as this report',
                 'files': [bk.file_record(p) for p in CODE]},
        'environment': environment(),
        'environment_note': 'interpreter that built this report; the record run used the same virtual environment',
        'report_files': [bk.file_record(dst) for _, dst in copies],
    }
    (out / 'provenance.json').write_text(json.dumps(prov, indent=2, ensure_ascii=False) + '\n')
    print(f'Wrote {bk.rel(out)}: {len(TABLES)} tables, {len(FIGURES)} figures, deposition_summary.json, '
          f'{dl.CHECK_NAME} and provenance.json')


if __name__ == '__main__':
    main()
