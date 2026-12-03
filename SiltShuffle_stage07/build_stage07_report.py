"""Assemble the committed Stage 07 record in reports/stage07_local_basin_length/.

  python SiltShuffle_stage07/build_stage07_report.py \
      --run results/07_local_basin_length_20261203_local \
      --replica results/07_local_basin_length_20261203_claude_same_inputs \
      --other-geometry results/07_local_basin_length_20261203_claude \
      --out reports/stage07_local_basin_length

Checks the record run, compares it with an independent replica run (the rules of
compare_stage07.py), then copies the record run's tables and figures and writes
provenance.json: SHA-256 of inputs, code and copied files, the checks the run rests on,
settings and the Python environment. Writes nothing unless
  - the record run was made with the code as it is now (SHA-256 in summary.json);
  - the Stage 05 run folder it rests on holds a Stage 04 check that passed on the same inputs
    and code, with the committed tables and with the 1 m grids of the Stage 04 record run;
  - it reproduced the Stage 06 table as it is committed now, and its Local L routines returned
    the Single L values for a uniform L;
  - every ray ended, at a divide or at the edge of the platform;
  - every figure is present and not older than the tables;
  - the record and replica runs agree. Where the replica folder holds inputs.json (the SHA-256
    of the two input files it read), these must be the input files of the record run.

--other-geometry (optional) is a run on another version of the geometry, here the one recovered
from the Stage 01 PDF. The end of a ray depends on which bank piece is nearest and on where a
straight line first meets another bank, so it can change when the banks move by less than a
millimetre. That run is therefore not required to agree: its differences from the record run
are listed and written to provenance.json.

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
import local_basin_length as lb  # noqa: E402  (puts the Stage 05 and Stage 06 folders on the path)
import compare_stage07 as c7  # noqa: E402
import bookkeeping as bk  # noqa: E402
import deposition_length as dl  # noqa: E402

REPO = bk.REPO
TABLES = [name for name, _ in c7.TABLES]
FIGURES = ['fig1_concentration_maps.png', 'fig2_distribution.png', 'fig3_deposition.png', 'fig4_basin_length.png',
           'fig5_islands.png']
TOLERANCES = {f'{table}: {column}': tol for (table, column), tol in c7.ABSOLUTE.items()}   # the one exception to 1e-5
CODE = (sorted(HERE.glob('*.py')) + [lb.STAGE06 / 'concentration.py']
        + [lb.STAGE05 / f for f in ('bookkeeping.py', 'deposition_length.py')]
        + [bk.STAGE03 / 'width_pruning.py']
        + [bk.STAGE04 / f for f in ('closure_per_island.py', 'make_boundaries.py', 'compare_runs.py', 'plot_closure.py')])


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
    for r in summary.get('code', []):
        p = repo_path(r['path'])
        if not p.exists() or bk.sha256(p) != r['sha256']:
            problems.append(f"{r['path']} has changed since the run; run local_basin_length.py again")
    if not summary.get('code'):
        problems.append('summary.json has no code record; run local_basin_length.py again')
    if problems:
        return summary, None, problems
    settings = summary['settings']
    check_run = repo_path(settings['check_run'])
    if not (check_run / dl.CHECK_NAME).exists():
        return summary, None, [f"{settings['check_run']}/{dl.CHECK_NAME} not found"]
    layer = json.loads((check_run / dl.CHECK_NAME).read_text()).get('guard', {}).get('inputs', {}).get('geometry', {}).get('layer')
    check = dl.require_check(check_run, repo_path(settings['geometry']), repo_path(settings['boundaries']),
                             layer or bk.LAYER)                     # stops if inputs or guarded code differ
    t = check['tables']
    if t['differences'] or t['rows_compared'] != t['rows_expected']:
        problems.append('the Stage 04 tables were not reproduced by the check')
    if not check['grids'].get('compared'):
        problems.append(f"the check in {settings['check_run']} did not compare the 1 m grids with the Stage 04 record run")
    reg = summary.get('stage06_regression', {})
    table = repo_path(reg.get('table', {}).get('path', ''))
    if reg.get('differences') != 0 or not reg.get('values_compared'):
        problems.append('the run did not reproduce the Stage 06 table')
    elif not table.is_file() or bk.sha256(table) != reg['table']['sha256']:
        problems.append(f"{reg['table']['path']} has changed since the run; run local_basin_length.py again")
    twin = summary.get('uniform_L_check', {})
    if twin.get('differences') != 0 or not twin.get('values_compared'):
        problems.append('the Local L routines did not return the Single L values for a uniform L')
    rays = summary.get('rays', {})
    if abs(rays.get('end_at_divide', 0) + rays.get('end_at_edge', 0) - 1.0) > 1e-12:
        problems.append('not every ray ended at a divide or at the edge of the platform')
    tables_time = max((run / f).stat().st_mtime for f in TABLES)
    stale = [f for f in FIGURES if (run / f).stat().st_mtime < tables_time]
    if stale:
        problems.append('figures older than the tables (run plot_local_basin_length.py again): ' + ', '.join(stale))
    return summary, check, problems


def same_inputs(replica, check):
    """True or False where the replica folder records the input files it read (inputs.json), else None."""
    path = replica / 'inputs.json'
    if not path.exists():
        return None
    theirs, ours = json.loads(path.read_text()), check['guard']['inputs']
    return all(theirs.get(k, {}).get('sha256') == ours[k]['sha256'] for k in ('geometry', 'boundaries'))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ('--run', '--replica', '--out'):
        ap.add_argument(name, required=True, type=Path)
    ap.add_argument('--other-geometry', type=Path, help='a run on another version of the geometry; its differences are recorded')
    a = ap.parse_args()
    run, replica, out = repo_path(a.run), repo_path(a.replica), repo_path(a.out)
    other = repo_path(a.other_geometry) if a.other_geometry else None

    need = [run / f for f in ['summary.json'] + TABLES + FIGURES] + [replica / f for f in ['summary.json'] + TABLES]
    need += [other / f for f in ['summary.json'] + TABLES] if other else []
    missing = [bk.rel(p) for p in need if not p.exists()]
    if missing:
        sys.exit('Missing files (local_basin_length.py, then plot_local_basin_length.py):\n  ' + '\n  '.join(missing))

    summary, check, problems = check_record_run(run)
    if problems:
        sys.exit('The record run cannot be reported; nothing written:\n  ' + '\n  '.join(problems))

    n, differences = c7.compare(replica, run)
    verdict = 'ALL MATCH' if not differences else f'{len(differences)} differences'
    print(f'replica: {n} rows compared with {bk.rel(replica)}: {verdict}')
    for p in differences[:20]:
        print('  ' + p)
    if differences:
        sys.exit('Record and replica runs differ; nothing written.')
    rsum = json.loads((replica / 'summary.json').read_text())
    inputs_equal = same_inputs(replica, check)
    if inputs_equal is False:
        sys.exit(f'{bk.rel(replica / "inputs.json")} names other input files than those of the record run; nothing written.')
    if inputs_equal:
        print('replica: read the same two input files as the record run (SHA-256)')
    other_check = None
    if other:
        m, listed = c7.compare(other, run)
        osum = json.loads((other / 'summary.json').read_text())
        print(f'other geometry: {m} rows compared with {bk.rel(other)}: {len(listed)} values differ '
              f'by more than {c7.cr.REL:g} (recorded, not required to agree)')
        for p in listed:
            print('  ' + p)
        other_check = {'run': bk.rel(other), 'geometry': osum['settings']['geometry'],
                       'boundaries': osum['settings']['boundaries'], 'check_run': osum['settings']['check_run'],
                       'compared': m, 'unit': f'rows of {len(TABLES)} tables', 'relative_tolerance': c7.cr.REL,
                       'absolute_tolerance': TOLERANCES, 'values_that_differ': len(listed), 'differences': listed,
                       'platform': {k: osum['platform'][k] for k in ('cells', 'cells_1m', 'supply_bank_pieces', 'single_L_m')},
                       'runtime_s': osum.get('runtime_s')}

    (out / 'figures').mkdir(parents=True, exist_ok=True)
    copies = [(run / f, out / f) for f in TABLES]
    copies += [(run / 'summary.json', out / 'local_basin_length_summary.json')]
    copies += [(run / f, out / 'figures' / f) for f in FIGURES]
    for src, dst in copies:
        shutil.copy2(src, dst)

    check_file = repo_path(summary['settings']['check_run']) / dl.CHECK_NAME
    prov = {
        'created_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
        'record_run': {'folder': bk.rel(run), 'finished_utc': finished(run / 'summary.json'),
                       'runtime_s': summary.get('runtime_s')},
        'input': check['guard']['inputs'],
        'stage04_regression': {
            'check': bk.file_record(check_file), 'status': check['status'], 'created_utc': check['created_utc'],
            'rows_compared': check['tables']['rows_compared'],
            'grids_identical': [f['file'] for f in check['grids']['files']],
            'reference_run': check['grids']['reference_run']},
        'stage06_regression': summary['stage06_regression'],
        'uniform_L_check': summary['uniform_L_check'],
        'rays': summary['rays'],
        'settings': {k: v for k, v in summary['settings'].items() if k not in ('geometry', 'boundaries')},
        'replica_check': {
            'replica': bk.rel(replica), 'compared': n, 'unit': f'rows of {len(TABLES)} tables',
            'relative_tolerance': c7.cr.REL, 'absolute_tolerance': TOLERANCES, 'differences': 0,
            'geometry': rsum['settings']['geometry'], 'boundaries': rsum['settings']['boundaries'],
            'check_run': rsum['settings']['check_run'], 'same_input_files_as_record_run': inputs_equal,
            'stage06_regression': rsum.get('stage06_regression'), 'runtime_s': rsum.get('runtime_s')},
        'other_geometry_check': other_check,
        'code': {'git_base': git_head(),
                 'note': 'hashed when this report was built; committed in the same commit as this report',
                 'files': [bk.file_record(p) for p in CODE]},
        'environment': environment(),
        'environment_note': 'interpreter that built this report; the record run used the same virtual environment',
        'report_files': [bk.file_record(dst) for _, dst in copies],
    }
    (out / 'provenance.json').write_text(json.dumps(prov, indent=2, ensure_ascii=False) + '\n')
    print(f'Wrote {bk.rel(out)}: {len(TABLES)} tables, {len(FIGURES)} figures, local_basin_length_summary.json '
          'and provenance.json')


if __name__ == '__main__':
    main()
