"""Compare two Stage 04 runs, e.g. Claude's reference run and a local run.

  python SiltShuffle_stage04/compare_runs.py <reference_dir> <local_dir>

Works on either kind of output folder:
  boundaries (boundaries_summary.json): every value except file paths and run time;
  closure    (metrics.csv, islands_w*.csv): every number, relative tolerance 1e-5
             (the files store 6 significant digits).
"""
import csv
import json
import math
import sys
from pathlib import Path

REL = 1e-5
SKIP = {'geometry', 'dem', 'boundaries', 'runtime_s'}


def same(a, b):
    try:
        x, y = float(a), float(b)
    except (TypeError, ValueError):
        return a == b
    if math.isnan(x) and math.isnan(y):
        return True
    return math.isclose(x, y, rel_tol=REL, abs_tol=1e-9)


def flat(d, prefix=''):
    out = {}
    for k, v in d.items():
        if k in SKIP:
            continue
        key = f'{prefix}{k}'
        if isinstance(v, dict):
            out.update(flat(v, key + '.'))
        elif isinstance(v, list):
            for i, x in enumerate(v):
                out.update(flat(x, f'{key}[{i}].') if isinstance(x, dict) else {f'{key}[{i}]': x})
        else:
            out[key] = v
    return out


def rows(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh))


def compare_tables(name, ra, rb, key):
    bad = []
    ia = {tuple(r[k] for k in key): r for r in ra}
    ib = {tuple(r[k] for k in key): r for r in rb}
    for k in sorted(set(ia) | set(ib)):
        if k not in ia or k not in ib:
            bad.append(f'{name} {k}: only in {"reference" if k in ia else "local"} run')
            continue
        for col in ia[k]:
            if not same(ia[k][col], ib[k].get(col, '')):
                bad.append(f'{name} {k} {col}: {ia[k][col]} vs {ib[k].get(col)}')
    return len(ia), bad


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    a, b = Path(sys.argv[1]), Path(sys.argv[2])
    n, problems = 0, []
    if (a / 'boundaries_summary.json').exists():
        fa = flat(json.loads((a / 'boundaries_summary.json').read_text()))
        fb = flat(json.loads((b / 'boundaries_summary.json').read_text()))
        for k in sorted(set(fa) | set(fb)):
            n += 1
            if not same(fa.get(k), fb.get(k)):
                problems.append(f'boundaries {k}: {fa.get(k)} vs {fb.get(k)}')
        what = 'boundary values'
    else:
        ma, mb = rows(a / 'metrics.csv'), rows(b / 'metrics.csv')
        key = ('w_m', 'variant', 'q_star') if ma and 'q_star' in ma[0] else ('w_m', 'variant')
        m, bad = compare_tables('metrics', ma, mb, key)
        n += m; problems += bad
        for f in sorted(a.glob('islands_w*.csv')):
            m, bad = compare_tables(f.name, rows(f), rows(b / f.name), ('island',))
            n += m; problems += bad
        what = 'rows (metrics + per-island tables)'
    if problems:
        print(f'{len(problems)} differences:')
        for p in problems[:60]:
            print('  ' + p)
        sys.exit(1)
    print(f'ALL MATCH: {n} {what} compared.')


if __name__ == '__main__':
    main()
