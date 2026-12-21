"""Revised Stage 4 item 4.9: fixed-degree sweep of the QSP target parameter tau and of the sign-function gap.

Prof. Hen's 4.9 (as written in notes/Stage 4 Revised Plan.md): at d = 160 and 320, vary tau and the sign gap over the
range that still meets baseline accuracy, and measure M1 at 16 and 32 bits. Our implementation choices:

Degrees. Cosine uses d = 160, 320 (even); sine and sign need odd degrees, so they use the library neighbours d = 161, 321.
Lists. Generated with the SAME tooling as Stage 2: stage2.targets.build_target -> stage2.library.generate_case (pyqsp
  sym newton_solver at criteria 1e-12 for the 'pyqsp' list, Python QSPPACK Newton for the 'python_qsppack' list), both
  with all Stage 2 acceptance checks. At the library parameters the generated lists are bit-identical to data/phases/stage2
  (tested), so the library list is one point of every sweep.
Sweeps (the knob is varied, everything else stays at the library setting):
  tau        cosine/sine: tau = f * tau_lib (f = .05 ... .9) and tau from tail_goal in {3e-7, 1e-6, 2e-6, 5e-6, 2e-5}
             (the library uses tail_goal 1e-7; the baseline goal 1e-6 is met up to roughly tail 2e-6).
             tau enters only through the Jacobi-Anger coefficients; the polynomial scale (.5) is unchanged.
  sign_per   sign: sign_degree_per_delta in {2,3,4,5,6 (library),8,10,15,20}: delta = d/per, gap = 2/delta, i.e. the gap
             and the transition sharpness move together at fixed degree (this is how the library already ties gap to d).
  sign_prod  sign: sign_gap_product in {1.2,1.4,1.6,1.8,2 (library),2.5,3,4,6}: delta stays at the library value, only the
             application gap = product/delta changes (accuracy at the gap edge is erf-limited).
Baseline-accuracy filter. A list 'meets baseline' when ALL Stage 2 acceptance checks pass for both solvers
  (solver converged, synthesis <= 1e-10, unitarity, package agreement, Python-QSPPACK check, bounded polynomial) and the
  application-domain error of the REALIZED circuit against the target is <= the library goal (1e-6 cosine/sine, 1e-2 sign).
  Lists that fail are still run and reported with meets_baseline = False, so the filter is auditable; the achieved
  approximation error (target vs polynomial), synthesis error and realized baseline error are recorded for every list.
M1 = max_x ||U_rounded - U||_2 on the 'fit' grid max(33(d+1), 1025) (+ exact gap edges), nearest rounding only; 40 seeded
  draws of h per list and bit depth (4.4 rule) plus the exact binary grid. Seeds: library lists reuse their 4.4 list index
  (so their numbers equal ensembles.csv); other lists use list_index = 1000 + 2*job + solver.
Run from repository root (resumable, detached for the full run):
    .venv/Scripts/python.exe experiments/stage4_revised/run_fixed_degree_sweep.py --workers 12
    .venv/Scripts/python.exe experiments/stage4_revised/run_fixed_degree_sweep.py --aggregate-only
Writes results/stage4_revised/sweep_chunks/*.json, sweep_summary.json and
experiments/stage4_revised/sweep_fixed_degree.csv, sweep_trends.csv.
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
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
from qsp_finite_precision.stage2.targets import build_target, global_bound  # noqa: E402
from qsp_finite_precision.stage2.library import generate_case  # noqa: E402
from revised_common import grid, certified_bounds  # noqa: E402
from ensemble_common import MASTER_SEED, N_DRAWS, octave, ensemble_steps, quantize_step, band  # noqa: E402
from correlation_common import signed_phase  # noqa: E402

OUT = Path(os.environ.get('SWEEP_SCRATCH', str(ROOT / 'results/stage4_revised')))
CHUNKS = OUT / 'sweep_chunks'
CSV_DIR = HERE if 'SWEEP_SCRATCH' not in os.environ else OUT
SWEEP_BITS = (16, 32)
FAMILY_DEGREES = {'cosine': (160, 320), 'sine': (161, 321), 'sign': (161, 321)}
TAU_FRACTIONS = (0.05, 0.1, 0.25, 0.5, 0.75, 0.9)
TAIL_GOALS = (3e-7, 1e-6, 2e-6, 5e-6, 2e-5)
SIGN_PER = (2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0)
SIGN_PROD = (1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0, 6.0)
LIB_TAIL, LIB_PER, LIB_PROD = 1e-7, 6.0, 2.0
GOALS = {'cosine': 1e-6, 'sine': 1e-6, 'sign': 1e-2}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jacobi_anger_coefficients(family, degree, tau, scale):
    """The cosine/sine branch of stage2.targets.build_target, for an explicit tau."""
    from scipy.special import jv
    parity = 0 if family == 'cosine' else 1
    c = np.zeros(degree + 1)
    k = np.arange(parity, degree + 1, 2)
    c[k] = 2 * (-1.) ** ((k - parity) // 2) * jv(k, tau)
    if parity == 0:
        c[0] *= .5
    c *= scale
    return c


def target_with_tau(family, degree, tau, tail_goal=None):
    """build_target's target dict with the Hamiltonian time replaced by tau (all other settings library)."""
    t = build_target(family, degree)
    scale = t['target_scale']
    c = jacobi_anger_coefficients(family, degree, tau, scale)
    t['parameters'] = dict(tau=float(tau))
    t['coefficients'] = c.tolist()
    t['boundedness'] = global_bound(c)
    t['construction'] = dict(t['construction'], method='truncated_Jacobi_Anger_explicit_tau', omitted_tail_goal=tail_goal)
    return t


def job_specs():
    """Deterministic list of unique generation jobs. 'sweeps' says which sweeps a job is a member of."""
    jobs = []

    def add(family, d, label, sweeps, **kw):
        jobs.append(dict(job=len(jobs), family=family, degree=d, label=label, sweeps=list(sweeps), **kw))

    for family in ('cosine', 'sine'):
        for d in FAMILY_DEGREES[family]:
            lib_tau = build_target(family, d)['parameters']['tau']
            add(family, d, f'{family}_d{d:04d}__library', ('tau',), tau=lib_tau, tau_over_lib=1.0, tail_goal=LIB_TAIL,
                kind='library')
            for f in TAU_FRACTIONS:
                add(family, d, f'{family}_d{d:04d}__tau_f{f:g}', ('tau',), tau=f * lib_tau, tau_over_lib=f,
                    tail_goal=None, kind='fraction')
            for tg in TAIL_GOALS:
                tau = build_target(family, d, tail_goal=tg)['parameters']['tau']
                add(family, d, f'{family}_d{d:04d}__tail_{tg:g}', ('tau',), tau=tau, tau_over_lib=tau / lib_tau,
                    tail_goal=tg, kind='tail_goal')
    for d in FAMILY_DEGREES['sign']:
        add('sign', d, f'sign_d{d:04d}__library', ('sign_per', 'sign_prod'), per=LIB_PER, prod=LIB_PROD, kind='library')
        for per in SIGN_PER:
            if per != LIB_PER:
                add('sign', d, f'sign_d{d:04d}__per_{per:g}', ('sign_per',), per=per, prod=LIB_PROD, kind='per')
        for prod in SIGN_PROD:
            if prod != LIB_PROD:
                add('sign', d, f'sign_d{d:04d}__prod_{prod:g}', ('sign_prod',), per=LIB_PER, prod=prod, kind='prod')
    return jobs


def library_index(case_id, solver):
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    ids = [e['case_id'] for e in manifest['cases']]
    return 2 * ids.index(case_id) + (0 if solver == 'pyqsp' else 1)


def build_job_target(spec):
    if spec['family'] == 'sign':
        return build_target('sign', spec['degree'], sign_degree_per_delta=spec['per'], sign_gap_product=spec['prod'])
    if spec['kind'] == 'library':
        return build_target(spec['family'], spec['degree'])
    return target_with_tau(spec['family'], spec['degree'], spec['tau'], spec['tail_goal'])


def list_index_for(spec, solver):
    s = 0 if solver == 'pyqsp' else 1
    if spec['kind'] == 'library':
        return library_index(f'{spec["family"]}_d{spec["degree"]:04d}', solver)
    return 1000 + 2 * spec['job'] + s


def m1_designs(p, family, d, gap, readout, solver, list_index):
    x, mask, n = grid(d, 'fit', gap)
    u, a = evaluate_qsp(p, x)
    out = {}
    for bits in SWEEP_BITS:
        designs = [('exact', None, 2 * np.pi / 2 ** bits, 1 << bits)]
        designs += [(k, s, h, None) for k, s, h in ensemble_steps(list_index, bits, N_DRAWS)]
        rec = []
        for draw, seed, h, modulus in designs:
            _, rounded, err = quantize_step(p, h, 'nearest', modulus)
            v, b = evaluate_qsp(rounded, x)
            c = np.linalg.norm(v - u, ord=2, axis=(-2, -1))
            sg, sa = float(c.max()), float(c[mask].max())
            cg, ca = certified_bounds(sg, sa, d, n)
            rec.append(dict(draw=draw, seed='' if seed is None else seed, h=float(h), m1=sg, m1_certified=float(cg),
                            m1_application=sa, m1_application_certified=float(ca),
                            m1_over_worst=sg / ((d + 1) * h / 2), max_abs_error_over_h=float(np.max(np.abs(err)) / h)))
        out[bits] = rec
    return out, len(x), n


def run_job(spec):
    t0 = time.time()
    target = build_job_target(spec)
    d = spec['degree']; family = spec['family']
    target['case_id'] = spec['label']
    t = dict(job=spec['job'], label=spec['label'], family=family, degree=d, sweeps=spec['sweeps'], kind=spec['kind'],
             parameters=target['parameters'], baseline_goal=target['baseline_accuracy_goal'], solvers={})
    try:
        case, _, _, _ = generate_case(target)
    except Exception as ex:  # a failed generation is recorded, never dropped silently
        t['generation_error'] = repr(ex)[:400]
        t['seconds'] = round(time.time() - t0, 1)
        return t
    gap = target['parameters'].get('gap')
    t['target_scale'] = target['target_scale']
    t['polynomial_max_estimate'] = target['boundedness']['upper_estimate']
    t['stage2_checks'] = case['acceptance']['checks']
    t['stage2_passed'] = bool(case['passed'])
    for solver in ('pyqsp', 'python_qsppack'):
        if solver == 'pyqsp':
            p = np.array(case['full_phases']); readout = 'imag'
            mets = case['metrics']; baseline = mets['baseline_application']['max_abs']
            synth = mets['synthesis']['max_abs']
        else:
            p = np.array(case['python_qsppack']['phases']); readout = 'real'
            q = case['python_qsppack']['metrics']; baseline = q['baseline_application']['max_abs']
            synth = q['synthesis']['max_abs']
        li = list_index_for(spec, solver)
        designs, npoints, nlob = m1_designs(p, family, d, gap, readout, solver, li)
        bh = {b: 2 * np.pi / 2 ** b for b in SWEEP_BITS}
        t['solvers'][solver] = dict(
            list_index=li, readout=readout, phases=p.tolist(), baseline_application_error=baseline, synthesis_error=synth,
            approximation_error=case['metrics']['approximation']['max_abs'],  # polynomial vs target, application domain
            solver_converged=bool(case['solver']['converged'] if solver == 'pyqsp' else case['python_qsppack']['converged']),
            phase_asymmetry_max=float(np.max(np.abs(p - p[::-1]))), max_abs_phase=float(np.max(np.abs(p))),
            near_zero_fraction_exact_grid={str(b): float(np.mean(np.abs(signed_phase(p)) < bh[b] / 2)) for b in SWEEP_BITS},
            points=npoints, lobatto_points=nlob, designs={str(b): v for b, v in designs.items()})
    t['seconds'] = round(time.time() - t0, 1)
    return t


def chunk_path(spec):
    return CHUNKS / f'{spec["label"]}.json'


def run_one(spec):
    path = chunk_path(spec)
    if path.exists():
        return spec['label'], 0.0
    res = run_job(spec)
    CHUNKS.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(res), encoding='utf8')
    os.replace(tmp, path)  # atomic: complete or absent
    return spec['label'], res['seconds']


def aggregate(specs):
    rows, failures, missing = [], [], []
    for spec in specs:
        path = chunk_path(spec)
        if not path.exists():
            missing.append(spec['label']); continue
        ch = json.loads(path.read_text(encoding='utf8'))
        if 'generation_error' in ch:
            failures.append((spec['label'], ch['generation_error'])); continue
        par = ch['parameters']; goal = ch['baseline_goal']
        for sweep in ch['sweeps']:
            for solver, s in ch['solvers'].items():
                meets = bool(ch['stage2_passed'] and s['baseline_application_error'] <= goal)
                for bits in SWEEP_BITS:
                    dr = s['designs'][str(bits)]
                    ex = [r for r in dr if r['draw'] == 'exact'][0]
                    ens = [r for r in dr if r['draw'] != 'exact']
                    assert len(ens) == N_DRAWS
                    lo, hi = octave(bits)
                    assert all(lo <= r['h'] <= hi for r in ens)
                    b1 = band([r['m1'] for r in ens]); bw = band([r['m1_over_worst'] for r in ens])
                    ba = band([r['m1_application'] for r in ens]); bc = band([r['m1_certified'] for r in ens])
                    rows.append(dict(
                        sweep=sweep, label=ch['label'], job=ch['job'], kind=ch['kind'], family=ch['family'], degree=ch['degree'],
                        solver=solver, list_index=s['list_index'], bits=bits,
                        tau=par.get('tau', ''), tau_over_library=spec.get('tau_over_lib', ''),
                        gap=par.get('gap', ''), delta=par.get('delta', ''),
                        sign_degree_per_delta=spec.get('per', ''), sign_gap_product=spec.get('prod', ''),
                        omitted_tail_goal=spec.get('tail_goal', '') if spec.get('tail_goal') is not None else '',
                        baseline_goal=goal, baseline_application_error=s['baseline_application_error'],
                        approximation_error=s['approximation_error'], synthesis_error=s['synthesis_error'],
                        solver_converged=s['solver_converged'], stage2_all_checks_passed=ch['stage2_passed'],
                        meets_baseline=meets, phase_asymmetry_max=s['phase_asymmetry_max'], max_abs_phase=s['max_abs_phase'],
                        near_zero_fraction_exact_grid=s['near_zero_fraction_exact_grid'][str(bits)],
                        grid='fit', points=s['points'], n_draws=len(ens),
                        m1_exact_grid=ex['m1'], m1_median=b1['median'], m1_p10=b1['p10'], m1_p90=b1['p90'],
                        m1_min=b1['min'], m1_max=b1['max'], m1_certified_median=bc['median'],
                        m1_application_median=ba['median'], m1_over_worst_median=bw['median'],
                        m1_over_worst_p10=bw['p10'], m1_over_worst_p90=bw['p90'],
                        m1_over_worst_exact_grid=ex['m1_over_worst']))
    if missing:
        raise SystemExit(f'{len(missing)} chunks missing, e.g. {missing[:3]}')
    rows.sort(key=lambda r: (r['sweep'], r['family'], r['degree'], r['solver'], r['bits'], r['job']))
    names = list(rows[0])
    with (CSV_DIR / 'sweep_fixed_degree.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=names); w.writeheader(); w.writerows(rows)
    trends = trend_rows(rows)
    with (CSV_DIR / 'sweep_trends.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(trends[0])); w.writeheader(); w.writerows(trends)
    summary = dict(schema_version=1, master_seed=MASTER_SEED, jobs=len(specs), rows=len(rows), generation_failures=failures,
                   rows_meeting_baseline=sum(r['meets_baseline'] for r in rows), numpy=np.__version__,
                   sweep_csv_sha256=sha(CSV_DIR / 'sweep_fixed_degree.csv'),
                   trends_csv_sha256=sha(CSV_DIR / 'sweep_trends.csv'),
                   source_hashes={q: sha(ROOT / q) for q in (
                       'experiments/stage4_revised/run_fixed_degree_sweep.py', 'experiments/stage4_revised/ensemble_common.py',
                       'experiments/stage4_revised/revised_common.py', 'src/qsp_finite_precision/stage2/targets.py',
                       'src/qsp_finite_precision/stage2/library.py', 'results/stage2/summary.json')})
    (OUT / 'sweep_summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf8')
    return rows, trends, summary


def _spearman(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if x.size < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return float('nan')
    rx = np.argsort(np.argsort(x)); ry = np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def trend_rows(rows):
    """Per (sweep, family, degree, solver, bits): M1 spread over the lists that meet the baseline."""
    groups = {}
    for r in rows:
        groups.setdefault((r['sweep'], r['family'], r['degree'], r['solver'], r['bits']), []).append(r)
    out = []
    for key, g in sorted(groups.items()):
        ok = [r for r in g if r['meets_baseline']]
        knob = 'tau' if key[0] == 'tau' else 'gap'
        o = dict(sweep=key[0], family=key[1], degree=key[2], solver=key[3], bits=key[4], knob=knob,
                 n_lists=len(g), n_meeting_baseline=len(ok))
        if len(ok) >= 2:
            m = np.array([r['m1_median'] for r in ok]); k = np.array([float(r[knob]) for r in ok])
            lib = [r for r in ok if r['kind'] == 'library']
            o.update(knob_min=float(k.min()), knob_max=float(k.max()), m1_median_min=float(m.min()),
                     m1_median_max=float(m.max()), m1_max_over_min=float(m.max() / m.min()),
                     m1_at_library=float(lib[0]['m1_median']) if lib else '',
                     spearman_knob_vs_m1=_spearman(k, m),
                     m1_over_worst_median_min=float(min(r['m1_over_worst_median'] for r in ok)),
                     m1_over_worst_median_max=float(max(r['m1_over_worst_median'] for r in ok)))
        out.append(o)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--aggregate-only', action='store_true')
    ap.add_argument('--limit', type=int, default=None, help='smoke test: only the first N jobs of the sorted order')
    a = ap.parse_args()
    specs = job_specs()
    order = sorted(specs, key=lambda s: -s['degree'])
    if a.limit:
        order = order[:a.limit]
        specs = order
    t0 = time.time()
    if not a.aggregate_only:
        with ProcessPoolExecutor(max_workers=min(a.workers, 12)) as ex:
            futs = [ex.submit(run_one, s) for s in order]
            for k, f in enumerate(as_completed(futs), 1):
                lab, sec = f.result()
                print(f'[{time.strftime("%H:%M:%S")}] {k}/{len(futs)} {lab} {sec}s total {time.time() - t0:.0f}s', flush=True)
    rows, trends, summary = aggregate(specs)
    print(f'aggregated {len(rows)} rows, {len(trends)} trend rows, meeting baseline {summary["rows_meeting_baseline"]}, '
          f'failures {len(summary["generation_failures"])}, {time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
