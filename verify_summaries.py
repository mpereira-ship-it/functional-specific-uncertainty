#!/usr/bin/env python3
"""Compare recomputed and archived summaries by key, independent of row order."""
import csv
import math
import sys
from pathlib import Path

FILES = {
    'metrics.csv': ('scenario', 'method', 'funcional'),
    'posterior_errors.csv': ('scenario', 'method', 'funcional'),
    'paired_differences.csv': ('scenario', 'funcional', 'method_a', 'method_b'),
    'timing.csv': ('scenario',),
}
ATOL, RTOL = 1e-12, 1e-8

def read(path, keys):
    with path.open(newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        columns = reader.fieldnames
        if not columns or len(columns) != len(set(columns)):
            raise ValueError(f'{path}: missing or duplicate headers')
        rows = {}
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f'{path}: malformed row')
            key = tuple(row[k] for k in keys)
            if key in rows:
                raise ValueError(f'{path}: duplicate key {key}')
            rows[key] = row
    return set(columns), rows

def compare(a, b):
    if a == b:
        return True, 0.0
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False, None
    if not (math.isfinite(x) and math.isfinite(y)):
        return (x == y or (math.isnan(x) and math.isnan(y))), None
    return math.isclose(x, y, rel_tol=RTOL, abs_tol=ATOL), abs(x-y)

def main():
    if len(sys.argv) != 3:
        raise SystemExit('Usage: python3 A1_verify_summaries.py ARCHIVED_DIR RECOMPUTED_DIR')
    original, regenerated = map(Path, sys.argv[1:])
    failures = 0
    for filename, keys in FILES.items():
        cols1, a = read(original / filename, keys)
        cols2, b = read(regenerated / filename, keys)
        if cols1 != cols2 or a.keys() != b.keys():
            print(f'FAIL {filename}: column differences {cols1 ^ cols2}, missing rows {len(a.keys()-b.keys())}, extra rows {len(b.keys()-a.keys())}')
            failures += 1
            continue
        bad, maxdiff = 0, 0.0
        for key in sorted(a):
            for col in sorted(cols1):
                equal, diff = compare(a[key][col], b[key][col])
                if diff is not None:
                    maxdiff = max(maxdiff, diff)
                if not equal:
                    bad += 1
                    if bad <= 5:
                        print(f'  mismatch {key} {col}: {a[key][col]} vs {b[key][col]}')
        failures += bad
        print(f'{"PASS" if bad == 0 else "FAIL"} {filename}: {len(a)} rows, {len(a)*len(cols1)} entries, max absolute difference {maxdiff:.3g}, mismatches {bad}')
    print(f'{"PASS" if failures == 0 else "FAIL"}: four summary files; abs_tol={ATOL:g}, rel_tol={RTOL:g}')
    return int(failures != 0)

if __name__ == '__main__':
    sys.exit(main())
