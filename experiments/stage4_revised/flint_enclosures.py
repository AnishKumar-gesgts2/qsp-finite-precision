"""Revised Stage 4 item 4.8: python-flint ball-arithmetic enclosures of the QSP unitary error, d >= 320.

Run from the repository root (long run: use a detached process, see README_flint.md):
    .venv/Scripts/python.exe experiments/stage4_revised/flint_enclosures.py run --workers 12
    .venv/Scripts/python.exe experiments/stage4_revised/flint_enclosures.py assemble
    .venv/Scripts/python.exe experiments/stage4_revised/flint_enclosures.py crosscheck

What is enclosed (see README_flint.md for the full list of assumptions and non-claims)
--------------------------------------------------------------------------------------
For a stored baseline phase list p and a stored rounded list q (both binary64 values, read from the Stage 2 and
Stage 3 files and taken as EXACT numbers), E(x) = || U_q(x) - U_p(x) ||_2 for x = cos(theta), theta in [0, pi].
For real x, U is in SU(2), so U_q - U_p = [[a, b], [-conj(b), conj(a)]] and ||.||_2 = sqrt(|a|^2 + |b|^2) exactly,
where (a, b) is the FIRST ROW of U_q - U_p. Only first rows are propagated (row vector times W(x) then D(phi)).

Certificate: each entry of U(cos(theta)) is a trigonometric polynomial of degree d in theta, so
T(theta) = U_q - U_p is a matrix-valued trigonometric polynomial of degree m = d. Bernstein's inequality holds
for Banach-space-valued trigonometric polynomials (apply it to every scalar functional l(T)), so
sup ||T'|| <= m sup ||T||. E is even in theta (Z W(theta) Z = W(-theta)) and 2pi periodic, so the sup over the real
line equals the sup over [0, pi]. The nodes theta_k = k*pi/N (k = 0..N) leave every theta in [0, pi] within
delta = pi/(2N) of a node, hence  sup E <= max_k E(theta_k) + m*delta*sup E, i.e.
    sup E <= max_k E(theta_k) / (1 - m*pi/(2N)).
max_k E(theta_k) is bounded above by ball (arb/acb) arithmetic: the nodes theta_k are enclosed as balls
(pi is a ball), every complex product is a ball product, and the upper endpoint of the resulting ball is used.
So 'certified_upper_bound' is a rigorous upper bound on the exact-arithmetic supremum over [-1, 1] for the stored
binary64 phases, conditional only on the inputs being read correctly and on python-flint's ball arithmetic.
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
from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402

D_MIN = 320
POINTS_PER_DEGREE = 33          # intervals N = 33*(d+1): same density as the 'fit' grid (factor about 1.05)
CHUNK = 500                     # grid nodes per checkpoint file
CORE_BITS = (16, 32)            # required by Prof. Hen's 4.8
ALL_SCHEMES = ('nearest', 'corrected', 'sigma_delta')
NEAREST_ONLY_BITS = (12, 20, 24, 28)   # extra: nearest rounding at all six exact binary grids
MAX_BALL_RADIUS = 1e-18         # refuse to report if the grid-ball radius is larger than this
OUT = ROOT / 'results/stage4_revised'
CHUNKS = OUT / 'flint_chunks'
CSV_PATH = OUT / 'flint_enclosures.csv'
SUMMARY_PATH = OUT / 'flint_summary.json'
CROSS_PATH = OUT / 'flint_mpmath_crosscheck.csv'
COLUMNS = ['list', 'd', 'bits', 'scheme', 'sampled_max', 'certified_upper_bound', 'ball_radius',
           'precision_bits_used', 'runtime_s',
           # context columns
           'case_id', 'solver', 'tier', 'grid_intervals_N', 'bernstein_factor_upper', 'grid_ball_max_upper',
           'binary64_minus_ball_mid', 'argmax_x', 'first_pass_sampled_max', 'certified_over_sampled']


# ----------------------------------------------------------------------------------------------
# inputs
# ----------------------------------------------------------------------------------------------
def precision_for_degree(d):
    """Ball radii grow by up to (|cos|+|sin|) * sqrt(2) <= 2 per product step (the sqrt(2) is the bounding box of a rotated complex ball), so about d bits are lost; keep 128 more."""
    return 64 * int(np.ceil((d + 128) / 64))


def configs():
    """[(bits, scheme, tier)] in a fixed order. 'core' = 16/32 bits x 3 schemes; 'extra' = nearest at 12/20/24/28."""
    out = [(b, s, 'core') for b in CORE_BITS for s in ALL_SCHEMES]
    out += [(b, 'nearest', 'extra') for b in NEAREST_ONLY_BITS]
    return out


def load_lists():
    """[(case_id, solver)] with d >= D_MIN, in Stage 2 manifest order (pyqsp then python_qsppack)."""
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    out = []
    for e in manifest['cases']:
        d = int(e['case_id'].split('_d')[1])
        if d >= D_MIN:
            for solver in ('pyqsp', 'python_qsppack'):
                out.append((e['case_id'], solver))
    return out


def list_name(case_id, solver):
    return f'{case_id}_{solver}'


def load_baseline(case_id, solver):
    case = json.loads((ROOT / 'data/phases/stage2' / f'{case_id}.json').read_text(encoding='utf8'))
    p = case['full_phases'] if solver == 'pyqsp' else case['python_qsppack']['phases']
    p = np.array(p, dtype=float)
    assert len(p) == case['target']['degree'] + 1
    return p


def load_rounded(case_id, solver, bits, scheme):
    path = ROOT / 'data/quantized/stage3' / f'{case_id}_{solver}_{bits}_{scheme}.json'
    return np.array(json.loads(path.read_text(encoding='utf8'))['rounded_phases'], dtype=float)


def phase_sets(case_id, solver):
    """Return (baseline, [rounded arrays in configs() order])."""
    return load_baseline(case_id, solver), [load_rounded(case_id, solver, b, s) for b, s, _ in configs()]


def grid_intervals(d):
    return POINTS_PER_DEGREE * (int(d) + 1)


def digest(arrays, N, prec):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(a, dtype='<f8').tobytes())
    h.update(f'N={N};prec={prec}'.encode())
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------
# ball arithmetic core
# ----------------------------------------------------------------------------------------------
def cis_table(phases):
    """(e^{i phi_j}, e^{-i phi_j}) as acb balls of the exact binary64 phases (acb(0, arb(phi)).exp())."""
    pos = [acb(0, arb(float(p))).exp() for p in phases]
    neg = [acb(0, arb(-float(p))).exp() for p in phases]
    return pos, neg


def first_row(tab, x, i_s):
    """First row (a, b) of D(p0) W D(p1) ... W D(pd) at W = [[x, i s], [i s, x]], x and i_s ball enclosures."""
    pos, neg = tab
    r0, r1 = pos[0], acb(0)
    for j in range(1, len(pos)):
        n0 = r0 * x + r1 * i_s
        n1 = r0 * i_s + r1 * x
        r0 = n0 * pos[j]
        r1 = n1 * neg[j]
    return r0, r1


def error_ball(row_q, row_p):
    """||U_q - U_p||_2 = sqrt(|da|^2 + |db|^2) for real x (SU(2) structure), as an arb ball."""
    da, db = row_q[0] - row_p[0], row_q[1] - row_p[1]
    # the sum of squares is >= 0 mathematically; nonnegative_part() keeps arb's sqrt from returning NaN when the
    # ball straddles 0 (e.g. identical lists)
    re_a, im_a, re_b, im_b = da.real, da.imag, db.real, db.imag
    # (x*x, not x**2: arb's general power returns NaN for a ball that straddles 0)
    return (re_a * re_a + im_a * im_a + re_b * re_b + im_b * im_b).nonnegative_part().sqrt()


def exact_arb(value):
    """Exact (man, exp) representation of an arb with zero radius, as strings, for JSON."""
    m, e = value.man_exp()
    return [str(m), str(e)]


def arb_from_exact(pair):
    from flint import fmpz
    return arb(fmpz(int(pair[0]))) * arb(2) ** int(pair[1])


def theta_ball(k, N):
    return arb.pi() * k / N


def enclose_nodes(base_tab, rounded_tabs, N, k0, k1):
    """Ball enclosures of E at nodes k0..k1-1 for every rounded set. Returns one dict per rounded set:
    upper (exact arb, max of upper endpoints), upper_k, mid_max, rad_max."""
    res = [dict(upper=None, upper_k=None, mid_max=0.0, rad_max=0.0) for _ in rounded_tabs]
    for k in range(k0, k1):
        th = theta_ball(k, N)
        x, s = th.cos(), th.sin()
        i_s = acb(0, 1) * s
        row_p = first_row(base_tab, x, i_s)
        for r, tab in zip(res, rounded_tabs):
            e = error_ball(first_row(tab, x, i_s), row_p)
            up = e.upper()
            if r['upper'] is None or up > r['upper']:
                r['upper'], r['upper_k'] = up, k
            r['mid_max'] = max(r['mid_max'], float(e.mid()))
            r['rad_max'] = max(r['rad_max'], float(e.rad()))
    return res


def bernstein_factor_upper(m, N, prec):
    """Upper endpoint (exact arb) of 1/(1 - m*pi/(2N)); raises if the grid is too coarse."""
    ctx.prec = prec
    t = arb(int(m)) * arb.pi() / (2 * int(N))
    den = 1 - t
    if not den.lower() > 0:
        raise ValueError(f'grid too coarse for a certificate: m*pi/(2N) = {float(t):.3f}')
    return (1 / den).upper()


def float_up(value):
    """Smallest binary64 >= an arb value (round to nearest, then step up one ulp if needed)."""
    f = float(value.upper())
    if arb(f) < value.upper():
        f = float(np.nextafter(f, np.inf))
    return f


def certify(base, rounded, N=None, prec=None, chunk=None):
    """Certified bound on max_x ||U_q - U_p||_2 (single process). Returns dict with the pieces used by the CSV.

    Intended for tests and small degrees; the long run uses run_chunk() for the same computation."""
    base = np.asarray(base, dtype=float); rounded = np.asarray(rounded, dtype=float)
    assert base.shape == rounded.shape and base.ndim == 1
    d = len(base) - 1
    N = grid_intervals(d) if N is None else int(N)
    prec = precision_for_degree(d) if prec is None else int(prec)
    ctx.prec = prec
    bt, rt = cis_table(base), cis_table(rounded)
    res = enclose_nodes(bt, [rt], N, 0, N + 1)[0]
    factor = bernstein_factor_upper(d, N, prec)
    cert = (res['upper'] * factor).upper()
    return dict(d=d, N=N, prec=prec, grid_upper=res['upper'], factor=factor, certified=cert,
                certified_float=float_up(cert), argmax_k=res['upper_k'], mid_max=res['mid_max'],
                rad_max=res['rad_max'])


# ----------------------------------------------------------------------------------------------
# checkpointed long run
# ----------------------------------------------------------------------------------------------
def chunk_path(name, k0, k1):
    return CHUNKS / f'{name}_{k0:06d}_{k1:06d}.json'


def chunk_jobs():
    jobs = []
    for case_id, solver in load_lists():
        d = int(case_id.split('_d')[1]); N = grid_intervals(d)
        for k0 in range(0, N + 1, CHUNK):
            jobs.append((case_id, solver, k0, min(k0 + CHUNK, N + 1)))
    return jobs


def chunk_valid(path, expect_digest):
    try:
        c = json.loads(path.read_text(encoding='utf8'))
        return c.get('digest') == expect_digest and c.get('complete') is True
    except (OSError, ValueError):
        return False


def run_chunk(job):
    case_id, solver, k0, k1 = job
    name = list_name(case_id, solver)
    base, rounded = phase_sets(case_id, solver)
    d = len(base) - 1; N = grid_intervals(d); prec = precision_for_degree(d)
    dig = digest([base] + rounded, N, prec)
    path = chunk_path(name, k0, k1)
    if path.exists() and chunk_valid(path, dig):
        return name, k0, 'skipped', 0.0
    ctx.prec = prec
    t0 = time.perf_counter()
    bt = cis_table(base); rts = [cis_table(r) for r in rounded]
    res = enclose_nodes(bt, rts, N, k0, k1)
    dt = time.perf_counter() - t0
    out = dict(list=name, k0=k0, k1=k1, N=N, d=d, prec=prec, digest=dig, seconds=dt, complete=True,
               configs=[dict(bits=b, scheme=s, upper=exact_arb(r['upper']), upper_k=r['upper_k'],
                             mid_max=r['mid_max'], rad_max=r['rad_max'])
                        for (b, s, _), r in zip(configs(), res)])
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(out), encoding='utf8')
    os.replace(tmp, path)
    return name, k0, 'done', dt


def cmd_run(workers):
    workers = min(max(int(workers), 1), 12)
    CHUNKS.mkdir(parents=True, exist_ok=True)
    jobs = chunk_jobs()
    # largest degree first so the longest lists start early
    jobs.sort(key=lambda j: (-int(j[0].split('_d')[1]), j[1], j[2]))
    print(f'{time.strftime("%H:%M:%S")} {len(jobs)} chunk jobs, {workers} workers', flush=True)
    done = skipped = 0; t0 = time.time()
    with ProcessPoolExecutor(workers) as ex:
        futs = [ex.submit(run_chunk, j) for j in jobs]
        for f in as_completed(futs):
            name, k0, status, dt = f.result()
            done += status == 'done'; skipped += status == 'skipped'
            if (done + skipped) % 20 == 0 or done + skipped == len(jobs):
                print(f'{time.strftime("%H:%M:%S")} {done + skipped}/{len(jobs)} (done {done}, resumed {skipped}) '
                      f'elapsed {time.time() - t0:.0f}s last {name}@{k0} {dt:.1f}s', flush=True)
    print('RUN COMPLETE', flush=True)


# ----------------------------------------------------------------------------------------------
# assembly: certified bounds + binary64 sampled maxima
# ----------------------------------------------------------------------------------------------
def sampled_max_float(base, rounded_list, N):
    """Binary64 sampled maxima of ||U_q - U_p||_2 on the SAME nodes theta_k = k*pi/N (first-pass method)."""
    x = np.cos(np.linspace(0, np.pi, N + 1))
    u0, _ = evaluate_qsp(base, x)
    out = []
    for r in rounded_list:
        u1, _ = evaluate_qsp(r, x)
        e = np.linalg.norm(u1 - u0, ord=2, axis=(-2, -1))
        out.append((float(e.max()), float(x[int(e.argmax())])))
    return out


def cmd_assemble():
    first_pass = {r['configuration_id']: r
                  for r in csv.DictReader((ROOT / 'results/stage4/measurements.csv').open(encoding='utf8'))}
    part1 = {r['configuration_id']: r
             for r in csv.DictReader((OUT / 'part1_measurements.csv').open(encoding='utf8'))}
    cfgs = configs()
    rows = []; comparisons = []
    for case_id, solver in load_lists():
        name = list_name(case_id, solver)
        base, rounded = phase_sets(case_id, solver)
        d = len(base) - 1; N = grid_intervals(d); prec = precision_for_degree(d)
        dig = digest([base] + rounded, N, prec)
        paths = [chunk_path(name, k0, min(k0 + CHUNK, N + 1)) for k0 in range(0, N + 1, CHUNK)]
        chunks = []
        for p in paths:
            if not chunk_valid(p, dig):
                raise SystemExit(f'missing or stale checkpoint {p.name}; run the run command first')
            chunks.append(json.loads(p.read_text(encoding='utf8')))
        seconds = sum(c['seconds'] for c in chunks)
        ctx.prec = prec
        factor = bernstein_factor_upper(d, N, prec)
        t1 = time.perf_counter()
        sampled = sampled_max_float(base, rounded, N)
        sampled_seconds = time.perf_counter() - t1
        for i, (bits, scheme, tier) in enumerate(cfgs):
            ups = [(arb_from_exact(c['configs'][i]['upper']), c['configs'][i]['upper_k']) for c in chunks]
            upper, k_arg = ups[0]
            for u, k in ups[1:]:
                if u > upper:
                    upper, k_arg = u, k
            cert = (upper * factor).upper()
            cert_f = float_up(cert)
            rad = max(c['configs'][i]['rad_max'] for c in chunks)
            mid = max(c['configs'][i]['mid_max'] for c in chunks)
            smax, sx = sampled[i]
            cid = f'{case_id}_{solver}_{bits}_{scheme}'
            fp = float(first_pass[cid]['unitary_max'])
            row = {'list': name, 'd': d, 'bits': bits, 'scheme': scheme, 'sampled_max': repr(smax),
                   'certified_upper_bound': repr(cert_f), 'ball_radius': repr(rad), 'precision_bits_used': prec,
                   'runtime_s': round((seconds + sampled_seconds) / len(cfgs), 3),
                   'case_id': case_id, 'solver': solver, 'tier': tier, 'grid_intervals_N': N,
                   'bernstein_factor_upper': repr(float_up(factor)),
                   'grid_ball_max_upper': repr(float_up(upper)),
                   'binary64_minus_ball_mid': repr(smax - mid),
                   'argmax_x': repr(float(np.cos(np.pi * k_arg / N))),
                   'first_pass_sampled_max': repr(fp), 'certified_over_sampled': repr(cert_f / smax)}
            rows.append(row)
            comparisons.append(dict(id=cid, certified=cert_f, sampled=smax, first_pass=fp,
                                    part1_fit_certified=float(part1[cid]['fit_unitary_max_certified']),
                                    rad=rad, diff=smax - mid))
    rows.sort(key=lambda r: (r['list'], int(r['bits']), r['scheme']))
    OUT.mkdir(parents=True, exist_ok=True)
    with CSV_PATH.open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS); w.writeheader(); w.writerows(rows)
    core = [r for r in rows if r['tier'] == 'core']
    summary = dict(
        rows=len(rows), core_rows=len(core), lists=len({r['list'] for r in rows}),
        lists_with_d_ge_320=[list_name(c, s) for c, s in load_lists()],
        core_bits_present={str(b): sum(1 for r in core if int(r['bits']) == b) for b in CORE_BITS},
        certified_ge_sampled_all_rows=all(float(r['certified_upper_bound']) >= float(r['sampled_max']) for r in rows),
        certified_ge_first_pass_sampled_all_rows=all(
            float(r['certified_upper_bound']) >= float(r['first_pass_sampled_max']) for r in rows),
        min_certified_over_sampled=min(float(r['certified_over_sampled']) for r in rows),
        max_certified_over_sampled=max(float(r['certified_over_sampled']) for r in rows),
        max_ball_radius=max(float(r['ball_radius']) for r in rows),
        max_abs_binary64_minus_ball_mid=max(abs(c['diff']) for c in comparisons),
        certified_over_part1_fit_certified_min=min(c['certified'] / c['part1_fit_certified'] for c in comparisons),
        certified_over_part1_fit_certified_max=max(c['certified'] / c['part1_fit_certified'] for c in comparisons),
        grid_points_per_degree=POINTS_PER_DEGREE, python_flint=__import__('flint').__version__)
    assert summary['max_ball_radius'] < MAX_BALL_RADIUS, 'ball radius too large; raise precision'
    SUMMARY_PATH.write_text(json.dumps(summary, indent=1), encoding='utf8')
    print(json.dumps(summary, indent=1))


# ----------------------------------------------------------------------------------------------
# cross-check against the first-pass mpmath 40/70-digit values (d = 499/500, 28 and 32 bits)
# ----------------------------------------------------------------------------------------------
def pointwise_ball(base, rounded, x_float, prec):
    """Ball enclosure of ||U_q - U_p||_2 at the exact binary64 abscissa x_float."""
    ctx.prec = prec
    x = arb(float(x_float))
    s = (1 - x * x).sqrt()
    i_s = acb(0, 1) * s
    return error_ball(first_row(cis_table(rounded), x, i_s), first_row(cis_table(base), x, i_s))


def cmd_crosscheck():
    cert = {}
    for r in csv.DictReader(CSV_PATH.open(encoding='utf8')):
        cert[(r['case_id'], r['solver'], int(r['bits']), r['scheme'])] = float(r['certified_upper_bound'])
    rows = [r for r in csv.DictReader((ROOT / 'results/stage4/high_precision_checks.csv').open(encoding='utf8'))
            if r['metric'] == 'unitary']
    PREC = 640
    out = []; cache = {}
    for r in rows:
        key = (r['id'], r['x'])
        if key in cache:
            continue
        case_id = r['id'].split('_' + r['solver'])[0]
        bits = int(r['bits']); scheme = r['scheme']
        base = cache.setdefault(('b', case_id, r['solver']), load_baseline(case_id, r['solver']))
        rounded = load_rounded(case_id, r['solver'], bits, scheme)
        x = float(r['x'])
        ball = pointwise_ball(base, rounded, x, PREC)
        ctx.prec = PREC
        mp70, mp40 = arb(r['mp70']), arb(r['mp40'])
        d70 = abs(float(ball.mid() - mp70.mid()))
        d40 = abs(float(ball.mid() - mp40.mid()))
        rad = float(ball.rad())
        cache[key] = True
        c = cert.get((case_id, r['solver'], bits, scheme))
        out.append(dict(id=r['id'], x=r['x'], ball_mid=ball.mid().str(40, radius=False), ball_radius=repr(rad),
                        mp70=r['mp70'][:50], abs_diff_vs_mp70=repr(d70), abs_diff_vs_mp40=repr(d40),
                        double=r['double'], abs_diff_vs_binary64=repr(abs(float(ball.mid()) - float(r['double']))),
                        mp70_within_ball_plus_1e_55=bool(d70 <= rad + 1e-55),
                        certified_upper_bound=repr(c) if c is not None else 'not_in_flint_csv',
                        certified_ge_point_value=('not_applicable' if c is None else bool(c >= float(ball.upper())))))
    with CROSS_PATH.open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    summary = dict(points=len(out), configs=len({o['id'] for o in out}),
                   all_mp70_within_ball=all(o['mp70_within_ball_plus_1e_55'] for o in out),
                   max_abs_diff_vs_mp70=max(float(o['abs_diff_vs_mp70']) for o in out),
                   max_abs_diff_vs_mp40=max(float(o['abs_diff_vs_mp40']) for o in out),
                   max_abs_diff_vs_binary64=max(float(o['abs_diff_vs_binary64']) for o in out),
                   max_ball_radius=max(float(o['ball_radius']) for o in out),
                   points_with_certified_bound=sum(o['certified_ge_point_value'] != 'not_applicable' for o in out),
                   certified_ge_every_point_where_available=all(o['certified_ge_point_value'] in (True, 'not_applicable') for o in out),
                   precision_bits=PREC)
    s = json.loads(SUMMARY_PATH.read_text(encoding='utf8')) if SUMMARY_PATH.exists() else {}
    s['mpmath_crosscheck'] = summary
    SUMMARY_PATH.write_text(json.dumps(s, indent=1), encoding='utf8')
    print(json.dumps(summary, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('run'); p.add_argument('--workers', type=int, default=12)
    sub.add_parser('assemble'); sub.add_parser('crosscheck')
    sub.add_parser('all').add_argument('--workers', type=int, default=12)
    a = ap.parse_args()
    if a.cmd == 'run':
        cmd_run(a.workers)
    elif a.cmd == 'assemble':
        cmd_assemble()
    elif a.cmd == 'crosscheck':
        cmd_crosscheck()
    else:
        cmd_run(a.workers); cmd_assemble(); cmd_crosscheck()


if __name__ == '__main__':
    main()
