"""Revised Stage 4 item 4.10: the offset-representation sweep (degree sweep of M1 for rounding on shifted grids).

Run from the repository root (resumable: a finished list chunk is skipped; chunks are written atomically):
    .venv/Scripts/python.exe experiments/stage4_revised/offsets_lists.py --workers 12      # derived lists, ~20 s
    .venv/Scripts/python.exe experiments/stage4_revised/run_offsets.py --workers 12        # the sweep
    .venv/Scripts/python.exe experiments/stage4_revised/run_offsets.py --aggregate-only
    .venv/Scripts/python.exe experiments/stage4_revised/fit_offsets.py                     # exponent fits
Writes only results/stage4_revised/offsets_chunks/*.csv, offsets_sweep.csv, offsets_lists_summary.json,
offsets_conversion_check.json, offsets_run.log (and offsets_lists/ from offsets_lists.py).

Per list: for every grid (rep, param, h) and offset c (5 named offsets + 16 seeded fractions of the cell), round the
convention's native phases as round_h(q + c) - c, rebuild the circuit, and record M1 = max over the 'fit' grid of
||U_hat - U||_2 against the list's own unrounded circuit. Library lists also run the conventions of offsets_common.
"""
import argparse
import csv
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(HERE))
from offsets_common import (CONV_SPECS, INTERIOR, N_SEEDS, TURN_BITS, all_offsets, certified_factor, gqsp_eval,  # noqa: E402
                            grid, grid_specs, independent_estimate, m1_su2, opnorm2x2, refl_shift, round_grid,
                            spec_h, su2_eval, su2_matrix, wx_to_gqsp, wx_to_refl, worst_case, gqsp_to_wx_unitary,
                            refl_unitary, wz_unitary)
import offsets_lists as OL  # noqa: E402

OUT = Path(os.environ.get('OFFSETS_SCRATCH', str(ROOT / 'results/stage4_revised')))
CHUNKS = OUT / 'offsets_chunks'
COLS = ['list_id', 'source', 'variant', 'family', 'degree', 'convention', 'rep', 'param', 'h', 'offset_kind',
        'offset_name', 'c', 'c_over_h_frac', 'n_params', 'points', 'certified_factor', 'M1', 'M1_certified',
        'M1_over_worst', 'M1_over_independent', 'sum_delta', 'sum_delta_over_worst', 'sum_abs_delta', 'max_abs_delta',
        'sum_delta_aux', 'M1_x1', 'M1_x1_over_worst', 'M1_interior_over_worst', 'argmax_x', 'frac_native_lt_half_h']
_CACHE = {}


def get_record(list_id):
    if list_id.startswith('lib_'):
        if 'lib' not in _CACHE:
            _CACHE['lib'] = {r['list_id']: r for r in OL.library_records()}
        return _CACHE['lib'][list_id]
    return OL.load_record(list_id)


def all_list_ids():
    ids = [r['list_id'] for r in OL.library_records()]
    ids += [s['list_id'] for s in OL.derived_specs()]
    return ids


def process_list(list_id):
    rec = get_record(list_id)
    p = np.asarray(rec['phases'], dtype=float)
    d = len(p) - 1
    is_lib = list_id.startswith('lib_')
    x, _, n = grid(d, 'fit', None)
    fac = certified_factor(d, n)
    theta = np.linspace(0, np.pi, n)
    z = np.exp(2j * theta)
    a0, b0 = su2_eval(p, x)
    interior = np.abs(x) <= INTERIOR
    sh = refl_shift(len(p))
    g = wx_to_gqsp(p)
    g0 = gqsp_eval(g['theta'], g['phig'], g['lam'], z)
    rows = []
    base = dict(list_id=list_id, source=rec['source'], variant=rec['variant'], family=rec['family'], degree=d,
                points=n, certified_factor=fac)

    def emit(conv, rep, param, h, kind, oname, c, m1, delta, n_params, native, aux=0.0, sdelta=None):
        worst = worst_case(d, h)
        i = int(np.argmax(m1))
        sd = float(np.sum(delta)) if sdelta is None else float(sdelta)
        rows.append(dict(base, convention=conv, rep=rep, param=param, h=h, offset_kind=kind, offset_name=oname, c=c,
                         c_over_h_frac=float((c / h) % 1.0), n_params=n_params, M1=float(m1[i]),
                         M1_certified=float(m1[i] * fac), M1_over_worst=float(m1[i] / worst),
                         M1_over_independent=float(m1[i] / independent_estimate(d, h)), sum_delta=sd,
                         sum_delta_over_worst=sd / worst, sum_abs_delta=float(np.sum(np.abs(delta))),
                         max_abs_delta=float(np.max(np.abs(delta))), sum_delta_aux=float(aux), M1_x1=float(m1[0]),
                         M1_x1_over_worst=float(m1[0] / worst), M1_interior_over_worst=float(m1[interior].max() / worst),
                         argmax_x=float(x[i]), frac_native_lt_half_h=float(np.mean(np.abs(native) < h / 2))))

    # --- Wx (and Wz, identical phases) on every grid
    specs = [(r, k, h) for r, k, h in grid_specs()]
    if True:
        specs += [('turn', b, spec_h('turn', b)) for b in TURN_BITS]
    for rep, param, h in specs:
        for kind, oname, c in all_offsets(h):
            q = round_grid(p, h, c)
            a, b = su2_eval(q, x)
            emit('wx', rep, param, h, kind, oname, c, m1_su2(a, b, a0, b0), q - p, len(p), p)
    if not is_lib:
        return rows
    # --- reflection and GQSP conventions on the six convention grids
    for rep, param in CONV_SPECS:
        h = spec_h(rep, param)
        for kind, oname, c in all_offsets(h):
            nat = p - sh
            qh = round_grid(nat, h, c)
            a, b = su2_eval(qh + sh, x)
            emit('refl', rep, param, h, kind, oname, c, m1_su2(a, b, a0, b0), qh - nat, len(p), nat)
            th_hat = round_grid(g['theta'], h, c)
            dth = th_hat - g['theta']
            u = gqsp_eval(th_hat, g['phig'], g['lam'], z)
            m1 = opnorm2x2(*(ui - u0 for ui, u0 in zip(u, g0)))
            emit('gqsp_theta', rep, param, h, kind, oname, c, m1, g['sign'] * dth, len(p), g['theta'])
            pg_hat = round_grid(g['phig'], h, c)
            lam_hat = float(round_grid(g['lam'], h, c))
            u = gqsp_eval(th_hat, pg_hat, lam_hat, z)
            m1 = opnorm2x2(*(ui - u0 for ui, u0 in zip(u, g0)))
            aux = float(np.sum(pg_hat - g['phig']) + (lam_hat - g['lam']))
            emit('gqsp_full', rep, param, h, kind, oname, c, m1, g['sign'] * dth, 2 * len(p) + 1,
                 np.concatenate([g['theta'], g['phig'], [g['lam']]]), aux=aux, sdelta=float(np.sum(g['sign'] * dth)))
    return rows


def fmt(v):
    return repr(float(v)) if isinstance(v, (float, np.floating)) else str(v)


def chunk_path(list_id):
    return CHUNKS / (list_id.replace(':', '__') + '.csv')


def run_one(list_id):
    path = chunk_path(list_id)
    if path.exists():
        return list_id, 'skipped', 0, 0.0
    t0 = time.time()
    rows = process_list(list_id)
    tmp = path.with_suffix('.tmp')
    with open(tmp, 'w', newline='', encoding='utf8') as f:
        w = csv.writer(f)
        w.writerow(COLS)
        for r in rows:
            w.writerow([fmt(r[c]) for c in COLS])
    os.replace(tmp, path)
    return list_id, 'done', len(rows), time.time() - t0


def conversion_check(N=1000):
    """Verify every convention map on every available list; the claim is <= 1e-12 (library and derived)."""
    from qsp_finite_precision.stage1.forward import evaluate_qsp
    j = np.arange(N + 1)
    th = np.pi * j / N
    x, s = np.cos(th), np.sin(th)
    H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    out = dict(grid='theta_j = pi j / N, N = %d (exact integer-reduced z and e^{-i d theta})' % N, lists=[], max={})
    worst = dict(su2_vs_evaluate_qsp=0.0, wz=0.0, refl=0.0, gqsp=0.0, refl_roundtrip=0.0)
    for lid in all_list_ids():
        rec = get_record(lid)
        p = np.asarray(rec['phases'], dtype=float)
        d = len(p) - 1
        U = su2_matrix(*su2_eval(p, x, s))
        e_ref = float(np.max(np.abs(U - evaluate_qsp(p, x)[0])))
        e_wz = float(np.max(np.abs(wz_unitary(p, x, s) - H @ U @ H)))
        qr = wx_to_refl(p)
        e_refl = float(np.max(np.abs(refl_unitary(qr, x, s) - (-1j) ** d * U)))
        e_rt = float(np.max(np.abs(qr + refl_shift(len(p)) - p)))
        g = wx_to_gqsp(p)
        e_g = float(np.max(np.abs(gqsp_to_wx_unitary(g, N) - U)))
        out['lists'].append(dict(list_id=lid, su2_vs_evaluate_qsp=e_ref, wz=e_wz, refl=e_refl, gqsp=e_g))
        for k, v in (('su2_vs_evaluate_qsp', e_ref), ('wz', e_wz), ('refl', e_refl), ('gqsp', e_g), ('refl_roundtrip', e_rt)):
            worst[k] = max(worst[k], v)
    out['max'] = worst
    out['all_within_1e-12'] = bool(all(v <= 1e-12 for k, v in worst.items() if k != 'su2_vs_evaluate_qsp'))
    return out


def aggregate(log=print):
    ids = sorted(all_list_ids())
    missing = [i for i in ids if not chunk_path(i).exists()]
    if missing:
        raise SystemExit(f'missing chunks: {missing[:5]} ... ({len(missing)})')
    n = 0
    tmp = OUT / 'offsets_sweep.tmp'
    with open(tmp, 'w', newline='', encoding='utf8') as f:
        for k, lid in enumerate(ids):
            with open(chunk_path(lid), encoding='utf8') as c:
                lines = c.readlines()
            assert lines[0].strip().split(',') == COLS
            f.writelines(lines if k == 0 else lines[1:])
            n += len(lines) - 1
    os.replace(tmp, OUT / 'offsets_sweep.csv')
    summary = {}
    for lid in ids:
        rec = get_record(lid)
        p = np.asarray(rec['phases'], dtype=float)
        meta = {k: v for k, v in rec.get('meta', {}).items()}
        summary[lid] = dict(source=rec['source'], variant=rec['variant'], family=rec['family'], degree=rec['degree'],
                            n_phases=len(p), phases_sha256=hashlib.sha256(p.tobytes()).hexdigest(), meta=meta)
    (OUT / 'offsets_lists_summary.json').write_text(json.dumps(summary, indent=1), encoding='utf8')
    log(f'aggregated {n} rows from {len(ids)} lists')
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--aggregate-only', action='store_true')
    ap.add_argument('--only', default=None, help='substring filter on list_id (smoke tests)')
    a = ap.parse_args()
    CHUNKS.mkdir(parents=True, exist_ok=True)
    logf = open(OUT / 'offsets_run.log', 'a', buffering=1, encoding='utf8')

    def log(msg):
        line = f'{time.strftime("%H:%M:%S")} {msg}'
        print(line, flush=True)
        logf.write(line + '\n')

    if not a.aggregate_only:
        ids = all_list_ids()
        if a.only:
            ids = [i for i in ids if a.only in i]
        ids.sort(key=lambda i: -get_record(i)['degree'])
        t0 = time.time()
        log(f'sweep start: {len(ids)} lists, {a.workers} workers, {N_SEEDS} seeded offsets')
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            futs = [ex.submit(run_one, i) for i in ids]
            done = 0
            for f in as_completed(futs):
                lid, st, nr, sec = f.result()
                done += 1
                log(f'{done}/{len(ids)} {st} {lid} rows={nr} {sec:.1f}s total={time.time() - t0:.0f}s')
        log('sweep finished')
    if a.only:
        return
    aggregate(log)
    chk = conversion_check()
    (OUT / 'offsets_conversion_check.json').write_text(json.dumps(chk, indent=1), encoding='utf8')
    log(f'conversion check: {chk["max"]} within 1e-12: {chk["all_within_1e-12"]}')


if __name__ == '__main__':
    main()
