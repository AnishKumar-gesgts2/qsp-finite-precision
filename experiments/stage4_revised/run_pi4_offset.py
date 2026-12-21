"""Revised Stage 4, first look at 4.10: reproduce Prof. Hen's pi/4-offset decimal-rounding test.

Recipe (revised project description, 4.10): store every phase with a constant offset c, round the
shifted value to k decimal places (radians), and convert back exactly: phi_hat = round(phi + c, k) - c.
Grid step h = 10^-k. Offsets c in {0, pi/8, pi/4, pi/3}; k in {2, 3, 4, 5}.

Metrics are the revised 4.3 ones (rounded vs unrounded circuit, global over [-1, 1]):
  M1 unitary operator-norm error, M2 |P_hat - P|, M3 readout error (Im P for pyqsp, Re P for qsppack),
evaluated on the 'fit' Chebyshev-Lobatto grid (33(d+1) points) with the certified factor of 4.2.
Ratios use the worst case (d+1) h / 2 (Q1 of the revised description: "the worst case (d+1)/2" in
units of h), plus the realised sum_j |delta_j| and the independent-error estimate h sqrt((d+1)/12).

Run from repository root:
    .venv/Scripts/python.exe experiments/stage4_revised/run_pi4_offset.py
Writes results/stage4_revised/pi4_offset.csv and pi4_offset_summary.json only.
"""
import csv
import json
import os
import sys
import time
from pathlib import Path

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '8')
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(HERE))
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
from revised_common import grid, certified_factor  # noqa: E402

CASES = ('sign_d0499', 'cosine_d0500')
SOLVERS = ('pyqsp', 'python_qsppack')
DECIMALS = (2, 3, 4, 5)
OFFSETS = (('0', 0.0), ('pi/8', np.pi / 8), ('pi/4', np.pi / 4), ('pi/3', np.pi / 3))
OUT = ROOT / 'results/stage4_revised'


def offset_round(p, k, c):
    return np.round(p + c, k) - c


def main():
    t0 = time.time()
    rows = []
    for case_id in CASES:
        case = json.loads((ROOT / f'data/phases/stage2/{case_id}.json').read_text(encoding='utf8'))
        d = case['target']['degree']
        for solver in SOLVERS:
            readout = 'imag' if solver == 'pyqsp' else 'real'
            p = np.array(case['full_phases'] if solver == 'pyqsp' else case['python_qsppack']['phases'])
            assert len(p) == d + 1
            x, _, n = grid(d, 'fit', None)
            fac = certified_factor(d, n)
            u, a = evaluate_qsp(p, x)
            for k in DECIMALS:
                h = 10.0 ** -k
                for cname, c in OFFSETS:
                    q = offset_round(p, k, c)
                    delta = q - p
                    assert np.max(np.abs(delta)) <= h / 2 + 1e-12
                    v, b = evaluate_qsp(q, x)
                    m1 = np.linalg.norm(v - u, ord=2, axis=(-2, -1))
                    m2 = np.abs(b - a)
                    m3 = np.abs(getattr(b, readout) - getattr(a, readout))
                    worst = (d + 1) * h / 2
                    sabs = float(np.abs(delta).sum())
                    indep = h * np.sqrt((d + 1) / 12)
                    # Diagnostics: endpoint value (fixed by the total phase error), interior maximum
                    # (|x| <= 0.99), and the maximum after a last-phase sum correction q[-1] -= sum(delta).
                    inner = np.abs(x) <= 0.99
                    qc = q.copy(); qc[-1] -= delta.sum()
                    vc, _ = evaluate_qsp(qc, x)
                    m1c = np.linalg.norm(vc - u, ord=2, axis=(-2, -1))
                    cells = np.round(p + c, k)
                    _, counts = np.unique(cells, return_counts=True)
                    r = dict(case_id=case_id, solver=solver, degree=d, decimals=k, h=h, offset=cname,
                             points=len(x), certified_factor=fac,
                             M1_max=float(m1.max()), M1_certified=float(m1.max() * fac),
                             M2_max=float(m2.max()), M2_certified=float(m2.max() * fac),
                             M3_max=float(m3.max()), M3_certified=float(m3.max() * fac),
                             argmax_x_M1=float(x[np.argmax(m1)]),
                             M1_at_x1_over_worst=float(m1[np.argmax(x)] / ((d + 1) * h / 2)),
                             M1_interior_over_worst=float(m1[inner].max() / ((d + 1) * h / 2)),
                             M1_sum_corrected_over_worst=float(m1c.max() / ((d + 1) * h / 2)),
                             worst_case=worst, sum_abs_delta=sabs, independent_estimate=indep,
                             M1_over_worst=float(m1.max() / worst),
                             M1_certified_over_worst=float(m1.max() * fac / worst),
                             M2_over_worst=float(m2.max() / worst),
                             M3_over_worst=float(m3.max() / worst),
                             M1_over_sum_abs_delta=float(m1.max() / sabs) if sabs else float('nan'),
                             M1_over_independent=float(m1.max() / indep),
                             mean_delta_over_h=float(delta.mean() / h),
                             sum_delta_over_h=float(delta.sum() / h),
                             rms_delta_over_h=float(np.sqrt(np.mean(delta ** 2)) / h),
                             largest_cell_fraction=float(counts.max() / len(p)),
                             distinct_words=int(len(counts)),
                             palindrome=bool(np.array_equal(q, q[::-1])))
                    rows.append(r)
                    print(f"{case_id} {solver} k={k} c={cname}: M1/worst={r['M1_over_worst']:.4f} "
                          f"x1={r['M1_at_x1_over_worst']:.4f} int={r['M1_interior_over_worst']:.4f} corr={r['M1_sum_corrected_over_worst']:.4f} "
                          f"M1/indep={r['M1_over_independent']:.2f} mean(d)/h={r['mean_delta_over_h']:+.3f}",
                          flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / 'pi4_offset.csv').open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    (OUT / 'pi4_offset_summary.json').write_text(json.dumps(dict(
        rows=len(rows), seconds=time.time() - t0, grid='fit (33(d+1) Lobatto)',
        recipe='phi_hat = round(phi + c, k) - c', worst_case='(d+1) h / 2'), indent=2), encoding='utf8')
    print('done', len(rows), 'rows', f'{time.time() - t0:.1f}s')


if __name__ == '__main__':
    main()
