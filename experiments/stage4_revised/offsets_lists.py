"""Revised Stage 4 item 4.10: the phase lists used by the offset sweep.

Library lists (Stage 2, 21 cases x {pyqsp symmetric, Python-QSPPACK}) are read, never modified. Derived lists are
generated here with the SAME code and settings as Stage 2 (pyqsp newton_solver, criteria 1e-12, maxiter 100, targets from
stage2.targets.build_target) and cached as JSON under results/stage4_revised/offsets_lists/. No new methodology:
  laurent  pyqsp's own laurent method (signal Wx, measurement x, eps 1e-8, suc 1-1e-8) on the library coefficients.
           NON-SYMMETRIC: first phase ~ -pi/2, last ~ 0, interior symmetric to ~1e-13 and mostly near 0.
           Its circuit reproduces the target as the <+|U|+> amplitude (not Im U00 as the library lists do).
  single   library coefficients cast to float32, newton_solver at criteria 1e-6 (what single precision can reach),
           phases cast to float32 and back: "phases solved in single precision".
  padded   target built for degree d_t (cos 20, sine/sign 21: tau or sign delta of that degree) and solved at degree d
           with the Chebyshev coefficients carried up to d (the extra coefficients are the target's own tiny tail).
  lowamp   hamiltonian_scale (cos, sine) or sign_scale (sign) in {1e-2, 1e-4} at the library degrees.
  narrow   sign family with sign_degree_per_delta in {3, 1.5, 1} (library: 6), i.e. gap 2/delta with delta = d/per.
Only d >= 20 (cos) / 21 (sine, sign) are generated for the derived families (the fits use d >= 20).
"""
import contextlib
import io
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
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402

OUT = ROOT / 'results/stage4_revised'
LISTS = Path(os.environ.get('OFFSETS_SCRATCH', str(OUT))) / 'offsets_lists'
FIT_DEGREES = {'cosine': (20, 40, 80, 160, 320, 500), 'sine': (21, 41, 81, 161, 321, 499),
               'sign': (21, 41, 81, 161, 321, 499)}
PAD_TARGET = {'cosine': 20, 'sine': 21, 'sign': 21}
LOWAMP = (1e-2, 1e-4)
NARROW = (3.0, 1.5, 1.0)


def library_records():
    """The 42 library lists, in manifest order (case, then pyqsp, then python_qsppack)."""
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    recs = []
    for e in manifest['cases']:
        case = json.loads((ROOT / e['file']).read_text(encoding='utf8'))
        t = case['target']
        for solver, key in (('pyqsp', 'lib_pyqsp'), ('python_qsppack', 'lib_qsppack')):
            ph = case['full_phases'] if solver == 'pyqsp' else case['python_qsppack']['phases']
            recs.append(dict(list_id=f'{key}:{e["case_id"]}', source=key, variant='library', family=t['family'],
                             degree=t['degree'], phases=np.asarray(ph, dtype=float), coefficients=t['coefficients'],
                             file=e['file'],
                             meta=dict(gap=t['parameters'].get('gap') if t['family'] == 'sign' else None)))
    return recs


def solve_sym(c, parity, crit=1e-12, maxiter=100):
    from pyqsp.sym_qsp_opt import newton_solver
    c = np.asarray(c, dtype=float)
    with contextlib.redirect_stdout(io.StringIO()):
        reduced, reported, iterations, protocol = newton_solver(c[parity::2], parity, crit=crit, maxiter=maxiter)
    full = protocol.full_phases.copy()
    returned, _ = protocol.gen_jacobian()
    return full, dict(reported_preupdate_residual=float(reported), iterations=int(iterations),
                      returned_coefficient_l1_residual=float(np.linalg.norm(returned - c[parity::2], ord=1)))


def synthesis_error(phases, coefficients, readout='imag'):
    x = np.cos(np.linspace(0, np.pi, 2049))
    _, P = evaluate_qsp(phases, x)
    ref = np.polynomial.chebyshev.chebval(x, np.asarray(coefficients, dtype=float))
    return float(np.max(np.abs(getattr(P, readout) - ref)))


def _asym(ph):
    ph = np.asarray(ph)
    return dict(asym_max=float(np.max(np.abs(ph - ph[::-1]))),
                asym_interior=float(np.max(np.abs((ph - ph[::-1])[1:-1]))) if len(ph) > 2 else 0.0)


def padded_coefficients(family, d_solve, d_target):
    from scipy.optimize import brentq
    from scipy.special import jv
    from qsp_finite_precision.stage2.targets import build_target
    if family == 'sign':
        t0 = build_target('sign', d_target)
        delta = t0['parameters']['delta']
        t = build_target('sign', d_solve, sign_degree_per_delta=d_solve / delta)
        assert abs(t['parameters']['delta'] - delta) < 1e-9
        return np.array(t['coefficients']), dict(delta=delta, target_degree=d_target)
    tau = build_target(family, d_target)['parameters']['tau']
    parity = 0 if family == 'cosine' else 1
    c = np.zeros(d_solve + 1)
    k = np.arange(parity, d_solve + 1, 2)
    c[k] = 2 * (-1.) ** ((k - parity) // 2) * jv(k, tau)
    if parity == 0:
        c[0] *= .5
    c *= .5
    return c, dict(tau=float(tau), target_degree=d_target)


def derived_specs():
    specs = []
    for fam, degs in FIT_DEGREES.items():
        for d in degs:
            cid = f'{fam}_d{d:04d}'
            specs.append(dict(list_id=f'laurent:{cid}', source='laurent', variant='laurent', family=fam, degree=d))
            specs.append(dict(list_id=f'single:{cid}', source='single', variant='float32', family=fam, degree=d))
            if d > PAD_TARGET[fam] + 1:
                specs.append(dict(list_id=f'padded:{cid}_dt{PAD_TARGET[fam]}', source='padded',
                                  variant=f'target_degree={PAD_TARGET[fam]}', family=fam, degree=d))
            for s in LOWAMP:
                specs.append(dict(list_id=f'lowamp:{cid}_s{s:.0e}', source='lowamp', variant=f'scale={s:g}',
                                  family=fam, degree=d, scale=s))
            if fam == 'sign':
                for per in NARROW:
                    specs.append(dict(list_id=f'narrow:{cid}_per{per:g}', source='narrow',
                                      variant=f'degree_per_delta={per:g}', family=fam, degree=d, per=per))
    return specs


def _cache_path(list_id):
    return LISTS / (list_id.replace(':', '__') + '.json')


def build_derived(spec):
    """Generate one derived list (no cache logic). Returns a record dict with JSON-able meta."""
    from qsp_finite_precision.stage2.targets import build_target
    fam, d, src = spec['family'], spec['degree'], spec['source']
    parity = 0 if fam == 'cosine' else 1
    t0 = time.perf_counter()
    meta = dict(generator=src)
    readout = 'imag'
    if src in ('laurent', 'single'):
        lib = json.loads((ROOT / f'data/phases/stage2/{fam}_d{d:04d}.json').read_text(encoding='utf8'))
        c = np.asarray(lib['target']['coefficients'], dtype=float)
        if src == 'laurent':
            from pyqsp.angle_sequence import QuantumSignalProcessingPhases
            with contextlib.redirect_stdout(io.StringIO()):
                ph = np.asarray(QuantumSignalProcessingPhases(c, signal_operator='Wx', method='laurent',
                                measurement='x', eps=1e-8, suc=1 - 1e-8, tolerance=1e-6), dtype=float)
            x = np.cos(np.linspace(0, np.pi, 2049))
            U, _ = evaluate_qsp(ph, x)
            pp = 0.5 * (U[:, 0, 0] + U[:, 0, 1] + U[:, 1, 0] + U[:, 1, 1])
            meta.update(synthesis_error_plus_amplitude=float(np.max(np.abs(pp - np.polynomial.chebyshev.chebval(x, c)))),
                        readout='<+|U|+> (real part equals target)', eps=1e-8, suc=1 - 1e-8)
        else:
            c32 = c.astype(np.float32).astype(float)
            ph64, info = solve_sym(c32, parity, crit=1e-6)
            ph = ph64.astype(np.float32).astype(float)
            meta.update(info, synthesis_error=synthesis_error(ph, c), criteria=1e-6, dtype='float32',
                        coefficient_cast_error=float(np.max(np.abs(c32 - c))))
        coeffs = c
    else:
        if src == 'padded':
            c, extra = padded_coefficients(fam, d, PAD_TARGET[fam])
            meta.update(extra)
        elif src == 'lowamp':
            kw = dict(sign_scale=spec['scale']) if fam == 'sign' else dict(hamiltonian_scale=spec['scale'])
            t = build_target(fam, d, **kw)
            c = np.array(t['coefficients'])
            meta.update(scale=spec['scale'])
        elif src == 'narrow':
            t = build_target('sign', d, sign_degree_per_delta=spec['per'])
            c = np.array(t['coefficients'])
            meta.update(per=spec['per'], gap=t['parameters']['gap'], delta=t['parameters']['delta'])
        else:
            raise ValueError(src)
        ph, info = solve_sym(c, parity)
        meta.update(info, synthesis_error=synthesis_error(ph, c), criteria=1e-12)
        coeffs = c
    meta.update(_asym(ph), seconds=time.perf_counter() - t0, max_abs_phase=float(np.max(np.abs(ph))),
                polynomial_max=float(np.max(np.abs(np.polynomial.chebyshev.chebval(
                    np.cos(np.linspace(0, np.pi, 4097)), coeffs)))))
    return dict(list_id=spec['list_id'], source=src, variant=spec['variant'], family=fam, degree=d,
                phases=np.asarray(ph, dtype=float), coefficients=np.asarray(coeffs).tolist(), meta=meta)


def save_record(rec):
    LISTS.mkdir(parents=True, exist_ok=True)
    out = dict(rec)
    out['phases'] = rec['phases'].tolist()
    path = _cache_path(rec['list_id'])
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(out), encoding='utf8')
    os.replace(tmp, path)


def load_record(list_id):
    d = json.loads(_cache_path(list_id).read_text(encoding='utf8'))
    d['phases'] = np.asarray(d['phases'], dtype=float)
    return d


def ensure_derived(spec):
    path = _cache_path(spec['list_id'])
    if path.exists():
        return 'cached', spec['list_id'], None
    try:
        save_record(build_derived(spec))
        return 'built', spec['list_id'], None
    except Exception as ex:  # a failed generation is recorded, never silently dropped
        return 'failed', spec['list_id'], repr(ex)[:300]


def generate_all(workers=12, log=print):
    specs = derived_specs()
    res = []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(ensure_derived, s) for s in specs]
        for f in as_completed(futs):
            res.append(f.result())
            log(f'{len(res)}/{len(specs)} {res[-1][0]} {res[-1][1]} {res[-1][2] or ""} t={time.time() - t0:.0f}s')
    failures = {lid: err for st, lid, err in res if st == 'failed'}
    (LISTS / 'failures.json').write_text(json.dumps(failures, indent=1), encoding='utf8')
    return failures


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args()
    f = generate_all(a.workers)
    print('failures:', json.dumps(f, indent=1))
