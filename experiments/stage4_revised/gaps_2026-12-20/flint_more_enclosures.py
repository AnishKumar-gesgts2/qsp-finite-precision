"""Gap 4.8b (audit 2026-12-19): python-flint enclosures for the three 4.7 schemes and for M2/M3, every list d >= 320,
at 16 and 32 bits (exact binary grids h = 2pi/2^b).

Additive script (2026-12-20); it does not modify flint_enclosures.py or any saved output. It imports the existing 4.8
machinery (flint_enclosures: load_lists, load_baseline, load_rounded, cis_table, first_row, error_ball,
bernstein_factor_upper, float_up, exact_arb, arb_from_exact, precision_for_degree, grid_intervals, theta_ball, CHUNK)
and the 4.7 quantizer (new_schemes.quantize_new, dither_seed).

Enclosed metrics, for stored binary64 baseline p and rounded q taken as exact numbers, x = cos(theta), theta in [0, pi]:
  M1 = ||U_q - U_p||_2 = sqrt(|da|^2 + |db|^2)   (first row (da, db) of U_q - U_p; SU(2) structure; = flint_enclosures)
  M2 = |da| = |P_q - P_p|, P = U[0,0]           (the 'matrix_element' metric of part 1 / sens)
  M3 = |Im da| (pyqsp) or |Re da| (Python QSPPACK)  (the 'readout' metric of part 1 / sens)
Certificate: M2's da and M3's Re/Im da are scalar trigonometric polynomials of degree d in theta, even in theta
(U(-theta) = Z U(theta) Z leaves U[0,0] unchanged) and 2pi periodic, so Bernstein's inequality gives the same factor
1/(1 - d*pi/(2N)) on the nodes theta_k = k*pi/N, N = 33(d+1), as for M1 in flint_enclosures.py.

Configurations per list and bit depth b in (16, 32):
  nearest, corrected, sigma_delta   (Stage 3 words; M1 already in flint_enclosures.csv, recomputed here as a check, plus M2/M3)
  sym_corrected, sym_sigma_delta    (4.7, deterministic on the binary grid)
  dither                            (4.7, binary-grid realizations: r = 0 (pre-specified) and the realization with the
                                     largest saved fit-grid unitary_max in schemes_draws.csv; the other 58 are NOT enclosed)

Run from the repository root (resumable, checkpointed per 500 nodes):
    .venv/Scripts/python.exe experiments/stage4_revised/gaps_2026-12-20/flint_more_enclosures.py run --workers 2
    .venv/Scripts/python.exe experiments/stage4_revised/gaps_2026-12-20/flint_more_enclosures.py assemble
Outputs in results/stage4_revised/gaps_2026-12-20/: flint_more_chunks/, flint_more_enclosures.csv, flint_more_summary.json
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
from flint import acb, ctx

HERE = Path(__file__).resolve().parent
S4R = HERE.parent
ROOT = S4R.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(S4R))
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
import flint_enclosures as FE  # noqa: E402
from new_schemes import quantize_new, dither_seed, error_stats  # noqa: E402
from ensemble_common import MASTER_SEED  # noqa: E402

OUT = ROOT / 'results/stage4_revised/gaps_2026-12-20'
CHUNKS = OUT / 'flint_more_chunks'
CSV_PATH = OUT / 'flint_more_enclosures.csv'
SUMMARY_PATH = OUT / 'flint_more_summary.json'
BITS = (16, 32)
OLD = ('nearest', 'corrected', 'sigma_delta')
METRICS = ('M1', 'M2', 'M3')
SAVED_METRIC = dict(M1='unitary', M2='matrix_element', M3='readout')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def list_indices():
    """(case_id, solver) -> list_index in Stage 2 manifest order (cases, then pyqsp, python_qsppack), as in 4.4/4.7."""
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    out = {}
    for e in manifest['cases']:
        for s in ('pyqsp', 'python_qsppack'):
            out[(e['case_id'], s)] = len(out)
    return out


def saved_dither_rows():
    """{(list_index, bits): [rows of the 60 binary-grid dither realizations]} from schemes_draws.csv."""
    out = {}
    with (ROOT / 'results/stage4_revised/schemes_draws.csv').open(encoding='utf8') as f:
        for r in csv.DictReader(f):
            if r['design'] == 'binary_grid' and int(r['bits']) in BITS:
                out.setdefault((int(r['list_index']), int(r['bits']), r['scheme']), []).append(r)
    return out


def config_list(case_id, solver, saved=None):
    """[(bits, scheme, realization, rounded_array, check_info)] in a fixed order for one list."""
    li = list_indices()[(case_id, solver)]
    p = FE.load_baseline(case_id, solver)
    saved = saved_dither_rows() if saved is None else saved
    out = []
    for b in BITS:
        mod = 1 << b
        h = 2 * np.pi / mod
        for s in OLD:
            out.append((b, s, 'exact', FE.load_rounded(case_id, solver, b, s), dict(source='data/quantized/stage3')))
        for s in ('sym_corrected', 'sym_sigma_delta'):
            words, rounded, err = quantize_new(p, h, s, mod)
            sv = saved[(li, b, s)]
            assert len(sv) == 1
            st = error_stats(err, h)
            ok = all(abs(st[k] - float(sv[0][k + '_over_h'])) <= 1e-12 for k in ('max_abs_error', 'max_abs_running', 'abs_total'))
            out.append((b, s, 'exact', rounded, dict(source='quantize_new', error_stats_match_schemes_draws=ok,
                                                     saved_fit_unitary_max=float(sv[0]['unitary_max']))))
        rows = sorted(saved[(li, b, 'dither')], key=lambda r: int(r['draw']))
        assert len(rows) == 60
        worst = max(rows, key=lambda r: float(r['unitary_max']))
        picks = [0] + ([int(worst['draw'])] if int(worst['draw']) != 0 else [])
        for r in picks:
            seed = dither_seed(MASTER_SEED, li, b, r, 2)
            assert str(seed) == rows[r]['dither_seed'], (case_id, solver, b, r)
            words, rounded, err = quantize_new(p, h, 'dither', mod, seed)
            st = error_stats(err, h)
            ok = all(abs(st[k] - float(rows[r][k + '_over_h'])) <= 1e-12 for k in ('max_abs_error', 'max_abs_running', 'abs_total'))
            out.append((b, 'dither', r, rounded, dict(source='quantize_new', dither_seed=seed,
                                                       pick='prespecified_r0' if r == 0 else 'worst_saved_fit_unitary_max',
                                                       also_worst=(r == int(worst['draw'])),
                                                       error_stats_match_schemes_draws=ok,
                                                       saved_fit_unitary_max=float(rows[r]['unitary_max']))))
    return p, out


def metric_balls(row_q, row_p, readout):
    da, db = row_q[0] - row_p[0], row_q[1] - row_p[1]
    m1 = FE.error_ball(row_q, row_p)
    m2 = (da.real * da.real + da.imag * da.imag).nonnegative_part().sqrt()
    m3 = abs(da.imag if readout == 'imag' else da.real)
    return m1, m2, m3


def chunk_path(name, k0, k1):
    return CHUNKS / f'{name}_{k0:06d}_{k1:06d}.json'


def digest(arrays, N, prec):
    return FE.digest(arrays, N, prec)


def run_chunk(job):
    case_id, solver, k0, k1 = job
    name = FE.list_name(case_id, solver)
    readout = 'imag' if solver == 'pyqsp' else 'real'
    base, cfgs = config_list(case_id, solver)
    rounded = [c[3] for c in cfgs]
    d = len(base) - 1; N = FE.grid_intervals(d); prec = FE.precision_for_degree(d)
    dig = digest([base] + rounded, N, prec)
    path = chunk_path(name, k0, k1)
    if path.exists() and FE.chunk_valid(path, dig):
        return name, k0, 'skipped', 0.0
    ctx.prec = prec
    t0 = time.perf_counter()
    bt = FE.cis_table(base); rts = [FE.cis_table(r) for r in rounded]
    res = [{m: dict(upper=None, upper_k=None, mid_max=0.0, rad_max=0.0) for m in METRICS} for _ in rts]
    for k in range(k0, k1):
        th = FE.theta_ball(k, N)
        x, s = th.cos(), th.sin()
        i_s = acb(0, 1) * s
        row_p = FE.first_row(bt, x, i_s)
        for r, tab in zip(res, rts):
            for m, e in zip(METRICS, metric_balls(FE.first_row(tab, x, i_s), row_p, readout)):
                rm = r[m]
                up = e.upper()
                if rm['upper'] is None or up > rm['upper']:
                    rm['upper'], rm['upper_k'] = up, k
                rm['mid_max'] = max(rm['mid_max'], float(e.mid()))
                rm['rad_max'] = max(rm['rad_max'], float(e.rad()))
    dt = time.perf_counter() - t0
    out = dict(list=name, k0=k0, k1=k1, N=N, d=d, prec=prec, digest=dig, seconds=dt, complete=True,
               configs=[dict(bits=c[0], scheme=c[1], realization=c[2],
                             metrics={m: dict(upper=FE.exact_arb(r[m]['upper']), upper_k=r[m]['upper_k'],
                                              mid_max=r[m]['mid_max'], rad_max=r[m]['rad_max']) for m in METRICS})
                        for c, r in zip(cfgs, res)])
    CHUNKS.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(out), encoding='utf8')
    os.replace(tmp, path)
    return name, k0, 'done', dt


def chunk_jobs(lists=None):
    jobs = []
    for case_id, solver in (lists or FE.load_lists()):
        d = int(case_id.split('_d')[1]); N = FE.grid_intervals(d)
        for k0 in range(0, N + 1, FE.CHUNK):
            jobs.append((case_id, solver, k0, min(k0 + FE.CHUNK, N + 1)))
    return jobs


def cmd_run(workers, only=None):
    workers = min(max(int(workers), 1), 2)
    lists = [l for l in FE.load_lists() if only is None or FE.list_name(*l) in only]
    jobs = chunk_jobs(lists)
    jobs.sort(key=lambda j: (-int(j[0].split('_d')[1]), j[1], j[2]))
    print(f'{time.strftime("%H:%M:%S")} {len(jobs)} chunk jobs, {workers} workers', flush=True)
    n = 0; t0 = time.time()
    with ProcessPoolExecutor(workers) as ex:
        futs = [ex.submit(run_chunk, j) for j in jobs]
        for f in as_completed(futs):
            name, k0, status, dt = f.result(); n += 1
            print(f'{time.strftime("%H:%M:%S")} {n}/{len(jobs)} {name}@{k0} {status} {dt:.1f}s elapsed {time.time() - t0:.0f}s', flush=True)
    print('RUN COMPLETE', flush=True)


def sampled(base, cfgs, N, readout):
    """Binary64 maxima of M1, M2, M3 on the same nodes theta_k = k*pi/N."""
    x = np.cos(np.linspace(0, np.pi, N + 1))
    u0, a0 = evaluate_qsp(base, x)
    out = []
    for c in cfgs:
        u1, a1 = evaluate_qsp(c[3], x)
        da = a1 - a0
        curves = dict(M1=np.linalg.norm(u1 - u0, ord=2, axis=(-2, -1)), M2=np.abs(da),
                      M3=np.abs(da.imag if readout == 'imag' else da.real))
        out.append({m: (float(v.max()), float(x[int(v.argmax())])) for m, v in curves.items()})
    return out


def cmd_assemble(only=None):
    saved_flint = {(r['list'], int(r['bits']), r['scheme']): r
                   for r in csv.DictReader((ROOT / 'results/stage4_revised/flint_enclosures.csv').open(encoding='utf8'))}
    part1 = {r['configuration_id']: r
             for r in csv.DictReader((ROOT / 'results/stage4_revised/part1_measurements.csv').open(encoding='utf8'))}
    saved_dither = saved_dither_rows()
    rows, missing = [], []
    lists = [l for l in FE.load_lists() if only is None or FE.list_name(*l) in only]
    for case_id, solver in lists:
        name = FE.list_name(case_id, solver)
        readout = 'imag' if solver == 'pyqsp' else 'real'
        base, cfgs = config_list(case_id, solver, saved_dither)
        d = len(base) - 1; N = FE.grid_intervals(d); prec = FE.precision_for_degree(d)
        dig = digest([base] + [c[3] for c in cfgs], N, prec)
        paths = [chunk_path(name, k0, min(k0 + FE.CHUNK, N + 1)) for k0 in range(0, N + 1, FE.CHUNK)]
        if not all(FE.chunk_valid(p, dig) for p in paths):
            missing.append(name)
            continue
        chunks = [json.loads(p.read_text(encoding='utf8')) for p in paths]
        seconds = sum(c['seconds'] for c in chunks)
        ctx.prec = prec
        factor = FE.bernstein_factor_upper(d, N, prec)
        t1 = time.perf_counter()
        samp = sampled(base, cfgs, N, readout)
        samp_s = time.perf_counter() - t1
        for i, c in enumerate(cfgs):
            bits, scheme, real, _, info = c
            if scheme in OLD:
                p1 = part1[f'{case_id}_{solver}_{bits}_{scheme}']
            for m in METRICS:
                ups = [(FE.arb_from_exact(ch['configs'][i]['metrics'][m]['upper']), ch['configs'][i]['metrics'][m]['upper_k'])
                       for ch in chunks]
                upper, k_arg = ups[0]
                for u, k in ups[1:]:
                    if u > upper:
                        upper, k_arg = u, k
                cert = FE.float_up((upper * factor).upper())
                rad = max(ch['configs'][i]['metrics'][m]['rad_max'] for ch in chunks)
                mid = max(ch['configs'][i]['metrics'][m]['mid_max'] for ch in chunks)
                smax, sx = samp[i][m]
                if scheme in OLD:
                    saved_fit = float(p1[f'fit_{SAVED_METRIC[m]}_max'])
                else:
                    srow = [r for r in saved_dither[(list_indices()[(case_id, solver)], bits, scheme)]
                            if r['draw'] == ('exact' if real == 'exact' else str(real))]
                    saved_fit = float(srow[0][f'{SAVED_METRIC[m]}_max'])
                row = dict(list=name, case_id=case_id, solver=solver, d=d, bits=bits, scheme=scheme,
                           realization=real, metric=m, metric_name=SAVED_METRIC[m],
                           readout_part=readout if m == 'M3' else '',
                           sampled_max=repr(smax), certified_upper_bound=repr(cert),
                           certified_ge_sampled=bool(cert >= smax),
                           certified_over_sampled=repr(cert / smax) if smax > 0 else '',
                           saved_fit_grid_sampled_max=repr(saved_fit), certified_ge_saved_fit_sampled=bool(cert >= saved_fit),
                           ball_radius=repr(rad), binary64_minus_ball_mid=repr(smax - mid),
                           argmax_x_ball=repr(float(np.cos(np.pi * k_arg / N))), argmax_x_binary64=repr(sx),
                           grid_intervals_N=N, precision_bits_used=prec, bernstein_factor_upper=repr(FE.float_up(factor)),
                           runtime_s=round((seconds + samp_s) / (len(cfgs) * len(METRICS)), 3),
                           dither_pick=info.get('pick', ''), dither_seed=info.get('dither_seed', ''),
                           error_stats_match_schemes_draws=info.get('error_stats_match_schemes_draws', ''))
                if m == 'M1' and scheme in OLD:
                    sf = saved_flint[(name, bits, scheme)]
                    row['saved_flint_M1_certified'] = sf['certified_upper_bound']
                    row['equals_saved_flint_M1_certified'] = bool(float(sf['certified_upper_bound']) == cert)
                rows.append(row)
    if missing:
        raise SystemExit(f'missing or stale checkpoints for {missing}; run the run command first')
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with CSV_PATH.open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=cols, restval=''); w.writeheader(); w.writerows(rows)
    cnt = lambda pred: sum(1 for r in rows if pred(r))
    summary = dict(
        item='4.8b gap: flint enclosures for the 4.7 schemes and M2/M3, d >= 320, 16/32 bits',
        rows=len(rows), lists=sorted({r['list'] for r in rows}), bits=list(BITS),
        rows_by_scheme={s: cnt(lambda r, s=s: r['scheme'] == s) for s in sorted({r['scheme'] for r in rows})},
        rows_by_metric={m: cnt(lambda r, m=m: r['metric'] == m) for m in METRICS},
        certified_ge_sampled_all_rows=all(r['certified_ge_sampled'] for r in rows),
        certified_ge_saved_fit_sampled_all_rows=all(r['certified_ge_saved_fit_sampled'] for r in rows),
        min_certified_over_sampled=min(float(r['certified_over_sampled']) for r in rows if r['certified_over_sampled']),
        max_certified_over_sampled=max(float(r['certified_over_sampled']) for r in rows if r['certified_over_sampled']),
        max_ball_radius=max(float(r['ball_radius']) for r in rows),
        max_abs_binary64_minus_ball_mid=max(abs(float(r['binary64_minus_ball_mid'])) for r in rows),
        old_scheme_M1_rows_equal_to_saved_flint=cnt(lambda r: r.get('equals_saved_flint_M1_certified') is True),
        old_scheme_M1_rows=cnt(lambda r: r['metric'] == 'M1' and r['scheme'] in OLD),
        new_scheme_error_stats_match_schemes_draws=all(r['error_stats_match_schemes_draws'] in ('', True) for r in rows),
        dither_scope='binary-grid realizations r = 0 and the realization with the largest saved fit-grid unitary_max '
                     '(one row set if they coincide); the other realizations of the 60 are not enclosed',
        dither_realizations_enclosed={f'{r["list"]}_{r["bits"]}': sorted({str(q['realization']) for q in rows
                                      if q['list'] == r['list'] and q['bits'] == r['bits'] and q['scheme'] == 'dither'})
                                      for r in rows if r['scheme'] == 'dither'},
        chunk_seconds_total=round(sum(json.loads(p.read_text(encoding='utf8'))['seconds'] for p in CHUNKS.glob('*.json')), 1),
        python_flint=__import__('flint').__version__,
        source_hashes={str(q.relative_to(ROOT)).replace('\\', '/'): sha(q) for q in (
            HERE / 'flint_more_enclosures.py', S4R / 'flint_enclosures.py', S4R / 'new_schemes.py',
            ROOT / 'results/stage4_revised/schemes_draws.csv', ROOT / 'results/stage4_revised/flint_enclosures.csv')},
        csv_sha256=sha(CSV_PATH))
    assert summary['max_ball_radius'] < FE.MAX_BALL_RADIUS, 'ball radius too large'
    SUMMARY_PATH.write_text(json.dumps(summary, indent=1) + '\n', encoding='utf8')
    print(json.dumps({k: v for k, v in summary.items() if k not in ('dither_realizations_enclosed', 'source_hashes')}, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('run'); p.add_argument('--workers', type=int, default=2); p.add_argument('--only', default=None)
    q = sub.add_parser('assemble'); q.add_argument('--only', default=None)
    a = ap.parse_args()
    only = set(a.only.split(',')) if getattr(a, 'only', None) else None
    if a.cmd == 'run':
        cmd_run(a.workers, only)
    else:
        cmd_assemble(only)


if __name__ == '__main__':
    main()
