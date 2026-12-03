"""Compare two Stage 06 runs, e.g. the replica run and a local run.

  python SiltShuffle_stage06/compare_stage06.py <reference_dir> <local_dir>

Every number of metrics.csv, distribution.csv, deposition_by_distance.csv, islands.csv and
islands_by_size.csv is compared under the rules of SiltShuffle_stage04/compare_runs.py
(relative tolerance 1e-5; the files store 6 significant digits).
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'SiltShuffle_stage04'))
import compare_runs as cr  # noqa: E402

CASE = ('w_m', 'option', 'w_s_m_per_s')
TABLES = (('metrics.csv', CASE),
          ('distribution.csv', CASE + ('C',)),
          ('deposition_by_distance.csv', CASE + ('d_m',)),
          ('islands.csv', CASE + ('island',)),
          ('islands_by_size.csv', CASE + ('size_class',)))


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
    print(f'ALL MATCH: {n} rows compared (metrics, distribution, deposition by distance, islands, islands by size).')


if __name__ == '__main__':
    main()
