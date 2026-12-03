"""Compare two Stage 05 runs, e.g. the replica run and a local run.

  python SiltShuffle_stage05/compare_stage05.py <reference_dir> <local_dir>

Every number of metrics.csv, sweep_ws.csv, curve_low_share.csv, islands.csv, patches.csv,
stage04_comparison.csv and islands_by_size.csv is compared under the rules of
SiltShuffle_stage04/compare_runs.py (relative tolerance 1e-5; the files store 6 significant
digits). Both runs must use the same --points.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'SiltShuffle_stage04'))
import compare_runs as cr  # noqa: E402

TABLES = (('metrics.csv', ('w_m', 'case')),
          ('sweep_ws.csv', ('w_m', 'option', 'w_s_m_per_s', 'q_star')),
          ('curve_low_share.csv', ('w_m', 'd_q_m')),
          ('islands.csv', ('w_m', 'case', 'island')),
          ('patches.csv', ('w_m', 'case', 'rank')),
          ('stage04_comparison.csv', ('w_m', 'case')),
          ('islands_by_size.csv', ('w_m', 'case', 'size_class')))


def compare(a, b):
    n, problems = 0, []
    for name, key in TABLES:
        if not (a / name).exists() or not (b / name).exists():
            problems.append(f'{name}: missing in {"the reference" if not (a / name).exists() else "the local"} run')
            continue
        m, bad = cr.compare_tables(name, cr.rows(a / name), cr.rows(b / name), key)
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
    print(f'ALL MATCH: {n} rows compared (metrics, sweep, curve, islands, patches, comparison with Stage 04).')


if __name__ == '__main__':
    main()
