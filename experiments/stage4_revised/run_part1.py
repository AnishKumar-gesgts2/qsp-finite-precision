"""Revised Stage 4 part 1 (4.1-4.3): old/standard/fit grids, certified maxima, palindrome flags,
and a reproduction check of the 756 first-pass rows.

Run from repository root:
    .venv/Scripts/python.exe experiments/stage4_revised/run_part1.py [--workers 8]
Reads Stage 2/3 inputs and results/stage4/measurements.csv; writes only results/stage4_revised/.
"""
import argparse
import csv
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(HERE))
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
from qsp_finite_precision.stage3 import quantize  # noqa: E402
from revised_common import GRID_MODES, grid, certified_bounds, certified_factor, palindrome_info, baseline_asymmetry  # noqa: E402

BITS = (12, 16, 20, 24, 28, 32)
SCHEMES = ('nearest', 'corrected', 'sigma_delta')
METRICS = ('unitary', 'matrix_element', 'readout')
# Reproduction tolerance (same as the first-pass audit): |new-old| <= ATOL + RTOL*|old|.
ATOL, RTOL = 2e-12, 2e-9
# Cross-grid certificate slack for binary64 evaluation error.
CERT_ATOL, CERT_RTOL = 1e-12, 1e-9
OUT = ROOT / 'results/stage4_revised'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def metric_curves(u, a, v, b, readout):
    return (np.linalg.norm(v - u, ord=2, axis=(-2, -1)), np.abs(b - a),
            np.abs(getattr(b, readout) - getattr(a, readout)))


def run_group(args):
    case_id, solver, case_file = args
    case = json.loads((ROOT / case_file).read_text(encoding='utf8'))
    target = case['target']; d = target['degree']
    gap = target['parameters']['gap'] if target['family'] == 'sign' else None
    readout = 'imag' if solver == 'pyqsp' else 'real'
    p = np.array(case['full_phases'] if solver == 'pyqsp' else case['python_qsppack']['phases'])
    assert len(p) == d + 1
    grids = {}
    for mode in GRID_MODES:
        x, mask, n = grid(d, mode, gap)
        u, a = evaluate_qsp(p, x)
        grids[mode] = (x, mask, n, u, a)
    rows = []
    for bits in BITS:
        for scheme in SCHEMES:
            key = (case_id, solver, str(bits), scheme)
            qpath = ROOT / f'data/quantized/stage3/{"_".join(key)}.json'
            q = json.loads(qpath.read_text(encoding='utf8'))
            words, rounded, err = quantize(p, bits, scheme)
            np.testing.assert_array_equal(words, q['words'])
            np.testing.assert_array_equal(rounded, q['rounded_phases'])
            pal, mism = palindrome_info(words)
            row = dict(configuration_id='_'.join(key), case_id=case_id, family=target['family'], degree=d,
                       solver=solver, readout=readout, bits=bits, scheme=scheme,
                       application_gap=gap if gap is not None else 'not_applicable',
                       baseline_asymmetry=baseline_asymmetry(p), palindrome=pal,
                       palindrome_mismatch_fraction=mism, quantized_sha256=sha(qpath))
            for mode in GRID_MODES:
                x, mask, n, u, a = grids[mode]
                v, b = evaluate_qsp(rounded, x)
                row[f'{mode}_points'] = len(x); row[f'{mode}_lobatto_points'] = n
                row[f'{mode}_certified_factor'] = certified_factor(d, n)
                for name, c in zip(METRICS, metric_curves(u, a, v, b, readout)):
                    sg, sa = float(c.max()), float(c[mask].max())
                    cg, ca = certified_bounds(sg, sa, d, n)
                    row[f'{mode}_{name}_max'] = sg; row[f'{mode}_{name}_max_certified'] = float(cg)
                    row[f'{mode}_{name}_application_max'] = sa
                    row[f'{mode}_{name}_application_max_certified'] = float(ca)
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=8)
    args = ap.parse_args(); workers = min(max(args.workers, 1), 8)
    t0 = time.time()
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    jobs = []
    for e in manifest['cases']:
        assert sha(ROOT / e['file']) == e['sha256']
        jobs += [(e['case_id'], s, e['file']) for s in ('pyqsp', 'python_qsppack')]
    jobs.sort(key=lambda j: -int(j[0].split('_d')[1]))  # largest degree first
    with ProcessPoolExecutor(workers) as ex:
        rows = [r for group in ex.map(run_group, jobs) for r in group]
    rows.sort(key=lambda r: r['configuration_id'])
    assert len(rows) == 756 and len({r['configuration_id'] for r in rows}) == 756

    # (d) reproduction against first-pass results on the OLD grid
    old_table = ROOT / 'results/stage4/measurements.csv'
    old = {r['configuration_id']: r for r in csv.DictReader(old_table.open(encoding='utf8'))}
    assert set(old) == {r['configuration_id'] for r in rows}
    repro = dict(compared_values=0, failures=[], max_abs_diff=0.0, max_rel_diff=0.0, exact_equal_values=0,
                 point_count_mismatches=0)
    for r in rows:
        o = old[r['configuration_id']]
        if int(o['points']) != r['old_points']: repro['point_count_mismatches'] += 1
        for name in METRICS:
            for suf in ('_max', '_application_max'):
                ov, nv = float(o[name + suf]), r[f'old_{name}{suf}']
                diff = abs(nv - ov); repro['compared_values'] += 1
                repro['exact_equal_values'] += int(diff == 0)
                repro['max_abs_diff'] = max(repro['max_abs_diff'], diff)
                repro['max_rel_diff'] = max(repro['max_rel_diff'], diff / ov if ov else 0.0)
                if diff > ATOL + RTOL * abs(ov): repro['failures'].append((r['configuration_id'], name + suf, ov, nv))
    repro['passed'] = not repro['failures'] and not repro['point_count_mismatches']

    # old vs new grid comparison + cross-grid certificate consistency
    comp = {}
    cert_violations = []
    for name in METRICS:
        for suf in ('_max', '_application_max'):
            col = name + suf
            for mode in ('standard', 'fit'):
                ratio = np.array([r[f'{mode}_{col}'] / r[f'old_{col}'] for r in rows])
                comp[f'{mode}_over_old_{col}'] = dict(min=float(ratio.min()), median=float(np.median(ratio)),
                                                      max=float(ratio.max()), rows_changed=int(np.sum(ratio != 1)))
            for r in rows:
                for a in GRID_MODES:
                    for b in GRID_MODES:
                        s, c = r[f'{a}_{col}'], r[f'{b}_{col}_certified']
                        if s > c + CERT_ATOL + CERT_RTOL * c:
                            cert_violations.append((r['configuration_id'], col, a, b, s, c))
    fit_gain = np.array([r[f'fit_{n}_max'] / r[f'old_{n}_max'] for r in rows for n in METRICS])
    pal = dict(rounded_palindromic=sum(r['palindrome'] for r in rows), total=len(rows))
    for scheme in SCHEMES:
        sub = [r for r in rows if r['scheme'] == scheme]
        pal[scheme] = dict(palindromic=sum(r['palindrome'] for r in sub), of=len(sub),
                           max_mismatch_fraction=max(r['palindrome_mismatch_fraction'] for r in sub),
                           mean_mismatch_fraction=float(np.mean([r['palindrome_mismatch_fraction'] for r in sub])))
    for solver in ('pyqsp', 'python_qsppack'):
        sub = [r for r in rows if r['solver'] == solver]
        pal[f'{solver}_baseline_max_asymmetry'] = max(r['baseline_asymmetry'] for r in sub)
    factors = {mode: dict(min=min(r[f'{mode}_certified_factor'] for r in rows),
                          max=max(r[f'{mode}_certified_factor'] for r in rows)) for mode in GRID_MODES}

    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / 'part1_measurements.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    summary = dict(schema_version=1, configurations=len(rows), seconds=round(time.time() - t0, 1), workers=workers,
                   numpy=np.__version__,
                   reproduction=dict(repro, tolerance=dict(absolute=ATOL, relative=RTOL),
                                     reference=str(old_table.relative_to(ROOT)), reference_sha256=sha(old_table),
                                     failures=repro['failures'][:50]),
                   grid_comparison=comp, fit_over_old_global_max=dict(min=float(fit_gain.min()), max=float(fit_gain.max())),
                   certified_factors=factors,
                   cross_grid_certificate_check=dict(violations=len(cert_violations), examples=cert_violations[:20],
                                                     slack=dict(absolute=CERT_ATOL, relative=CERT_RTOL)),
                   palindrome=pal,
                   certificate_m='m = d (polynomial degree; d+1 phases), N = Lobatto points - 1',
                   source_hashes={p: sha(ROOT / p) for p in ('experiments/stage4_revised/run_part1.py',
                                  'experiments/stage4_revised/revised_common.py', 'src/qsp_finite_precision/stage1/forward.py',
                                  'src/qsp_finite_precision/stage3.py', 'results/stage2/summary.json')})
    (OUT / 'part1_summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf8')
    print(json.dumps(dict(seconds=summary['seconds'], reproduction_passed=repro['passed'],
                          max_abs=repro['max_abs_diff'], cert_violations=len(cert_violations), palindrome=pal), indent=1))


if __name__ == '__main__':
    main()
