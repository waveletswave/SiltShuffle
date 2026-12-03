"""Compare two Stage 07 runs, e.g. the replica run and a local run.

  python SiltShuffle_stage07/compare_stage07.py <reference_dir> <local_dir>

Every number of the eleven tables of a run is compared under the rules of
SiltShuffle_stage04/compare_runs.py (relative tolerance 1e-5; the files store 6 significant digits),
with one exception, ABSOLUTE below.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'SiltShuffle_stage04'))
import compare_runs as cr  # noqa: E402

CASE = ('w_m', 'model', 'w_s_m_per_s')
TABLES = (('metrics.csv', CASE),
          ('distribution.csv', CASE + ('C',)),
          ('deposition_by_distance.csv', CASE + ('d_m',)),
          ('islands.csv', CASE + ('island',)),
          ('islands_by_size.csv', CASE + ('size_class',)),
          ('basin_length.csv', ('w_m', 'model')),
          ('basin_length_distribution.csv', ('w_m', 'model', 'L_m')),
          ('ray_ends.csv', ('w_m', 'end')),
          ('ray_checks.csv', ('check',)),
          ('divide.csv', ('w_m', 'measure')),
          ('divide_classes.csv', ('w_m', 'measure', 'from_m')))


# ray_checks.csv gives the 99th percentile of the difference between two calculations of the same
# ray lengths (the reference walk and the fast walk). It is about 0.15 m, below the 0.25 m to which
# the end of a ray is bracketed, and it moves by about a millimetre from one platform to another
# on the same input files. It is compared to 0.01 m.
ABSOLUTE = {('ray_checks.csv', 'p99_abs_difference_m'): 0.01}


def compare_tables(name, ra, rb, key):
    """compare_runs.compare_tables, with the absolute tolerances of ABSOLUTE for the columns named there."""
    bad = []
    ia = {tuple(r[k] for k in key): r for r in ra}
    ib = {tuple(r[k] for k in key): r for r in rb}
    for k in sorted(set(ia) | set(ib)):
        if k not in ia or k not in ib:
            bad.append(f'{name} {k}: only in {"reference" if k in ia else "local"} run')
            continue
        for col in ia[k]:
            x, y = ia[k][col], ib[k].get(col, '')
            if cr.same(x, y):
                continue
            tol = ABSOLUTE.get((name, col))
            if tol is not None and x != '' and y != '' and abs(float(x) - float(y)) <= tol:
                continue
            bad.append(f'{name} {k} {col}: {x} vs {ib[k].get(col)}')
    return len(ia), bad


def compare(a, b):
    n, problems = 0, []
    for name, key in TABLES:
        if not (a / name).exists() or not (b / name).exists():
            problems.append(f'{name}: missing in {"the reference" if not (a / name).exists() else "the local"} run')
            continue
        m, bad = compare_tables(name, cr.rows(a / name), cr.rows(b / name), key)
        n, problems = n + m, problems + bad
    return n, problems


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    n, problems = compare(Path(sys.argv[1]), Path(sys.argv[2]))
    if problems:
        print(f'{len(problems)} differences:')
        for p in problems[:60]:
            print('  ' + p)
        sys.exit(1)
    print(f'ALL MATCH: {n} rows compared ({len(TABLES)} tables).')


if __name__ == '__main__':
    main()
