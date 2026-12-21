"""Revised Stage 4 item 4.6: sensitivity profiles (TV of g, first-order prediction, running sums) on the 4.5 subset.

Run from the repository root (resumable: finished (list, bits) chunks are skipped; run detached for the full run):
    .venv/Scripts/python.exe experiments/stage4_revised/run_sensitivities.py [--workers 6]
    .venv/Scripts/python.exe experiments/stage4_revised/run_sensitivities.py --aggregate-only

Lists: the six 4.5 covariance-subset lists (cosine d500 pyqsp, cosine d160 QSPPACK, sine d499 pyqsp, sine d161
QSPPACK, sign d499 pyqsp, sign d161 QSPPACK). Schemes: the three Stage 3 schemes (nearest, corrected, sigma_delta) and
the three 4.7 schemes (sym_corrected, sym_sigma_delta, dither). Designs per (list, bits), same seeds as 4.4/4.7:
  binary_grid  h = 2pi/2^b (one deterministic row; dither has 60 noise realizations, seeds as in run_new_schemes.py)
  h_ensemble   draws 0..39 of the 4.4 h rule (dither uses draws 0..59, each with its own noise)
Grid: 'standard' max(10(d+1), 1025) Chebyshev-Lobatto points plus the exact sign-gap edges (sensitivities are
evaluated on the same grid as the 4.5 covariance study). Writes:
    results/stage4_revised/sens_chunks/*.json  (checkpoints), results/stage4_revised/sens_summary.json
    experiments/stage4_revised/sensitivities.csv (per list x bits x scheme x design: exact value or median/10-90% band)
    experiments/stage4_revised/sensitivities_tv.csv (per list: TV and ceiling check of the unrounded phases)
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
from revised_common import grid  # noqa: E402
from ensemble_common import BITS, MASTER_SEED, N_DRAWS, ensemble_steps, quantize_step, band  # noqa: E402
from new_schemes import NEW_SCHEMES, N_DITHER, quantize_new, dither_seed  # noqa: E402
from correlation_common import sensitivities  # noqa: E402
from sens_common import (COV_SUBSET, tv_along_phases, list_level_tv, ceiling_summary, abel_bound_curve, first_order,  # noqa: E402
                         running_sum_stats)

OUT = Path(os.environ.get('SENS_SCRATCH', str(ROOT / 'results/stage4_revised')))
CHUNKS = OUT / 'sens_chunks'
CSV_DIR = HERE if 'SENS_SCRATCH' not in os.environ else OUT
OLD_SCHEMES = ('nearest', 'corrected', 'sigma_delta')
ALL_SCHEMES = OLD_SCHEMES + NEW_SCHEMES
STATS = ('s_max_over_h', 's_interior_max_over_h', 's_total_over_h', 'm1_actual',
         'm2_actual', 'm2_first_order', 'm2_pred_over_actual', 'm2_residual_rel', 'm2_abel_bound', 'm2_abel_over_actual',
         'readout_actual', 'readout_first_order', 'readout_pred_over_actual', 'readout_residual_rel',
         'readout_abel_bound', 'readout_abel_over_actual')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def subset_jobs():
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    jobs, want = [], set(COV_SUBSET)
    for e in manifest['cases']:
        assert sha(ROOT / e['file']) == e['sha256'], e['file']
        for s in ('pyqsp', 'python_qsppack'):
            li = len(jobs)
            jobs.append(dict(list_index=li, case_id=e['case_id'], solver=s, file=e['file']))
    return [j for j in jobs if (j['case_id'], j['solver']) in want]


def chunk_path(job, bits):
    return CHUNKS / f'{job["case_id"]}_{job["solver"]}_{bits}.json'


def load_list(job):
    case = json.loads((ROOT / job['file']).read_text(encoding='utf8'))
    t = case['target']
    p = np.array(case['full_phases'] if job['solver'] == 'pyqsp' else case['python_qsppack']['phases'])
    gap = t['parameters']['gap'] if t['family'] == 'sign' else None
    return p, t['family'], t['degree'], gap, ('imag' if job['solver'] == 'pyqsp' else 'real')


def design_specs(list_index, bits):
    """(design, scheme, draw, h, modulus, h_seed, dither_seed) for every row of this (list, bits)."""
    bh = 2 * np.pi / 2 ** bits
    steps = ensemble_steps(list_index, bits, max(N_DRAWS, N_DITHER))
    specs = [('binary_grid', s, 'exact', bh, 1 << bits, None, None) for s in ALL_SCHEMES if s != 'dither']
    for r in range(N_DITHER):
        specs.append(('binary_grid', 'dither', r, bh, 1 << bits, None, dither_seed(MASTER_SEED, list_index, bits, r, 2)))
    for r, hs, h in steps:
        if r < N_DRAWS:
            for s in ALL_SCHEMES:
                if s != 'dither':
                    specs.append(('h_ensemble', s, r, h, None, hs, None))
        specs.append(('h_ensemble', 'dither', r, h, None, hs, dither_seed(MASTER_SEED, list_index, bits, r, 1)))
    return specs


def quantize_any(p, h, scheme, modulus, dseed):
    if scheme in OLD_SCHEMES:
        return quantize_step(p, h, scheme, modulus)
    return quantize_new(p, h, scheme, modulus, dseed)


def run_chunk(job, bits):
    """All rows of one (list, bits) pair. Returns the JSON-able chunk."""
    p, family, d, gap, readout = load_list(job)
    x, mask, n = grid(d, 'standard', gap)
    u, a = evaluate_qsp(p, x)
    G = sensitivities(p, x)
    Gr = getattr(G, readout)
    curves = list_level_tv(G, readout)
    tv_g, tv_ro = curves['tv_g'], curves['tv_readout']
    rows = []
    for design, scheme, draw, h, modulus, hseed, dseed in design_specs(job['list_index'], bits):
        words, rounded, err = quantize_any(p, h, scheme, modulus, dseed)
        v, b = evaluate_qsp(rounded, x)
        delta = b - a
        pred = first_order(G, err)
        m2_act = float(np.max(np.abs(delta)))
        ro_act = float(np.max(np.abs(getattr(delta, readout))))
        ro_pred = getattr(pred, readout)
        m2_pred = float(np.max(np.abs(pred)))
        ro_pred_max = float(np.max(np.abs(ro_pred)))
        m2_abel = float(np.max(abel_bound_curve(G, tv_g, err)))
        ro_abel = float(np.max(abel_bound_curve(Gr, tv_ro, err)))
        row = dict(design=design, scheme=scheme, draw=draw, h=float(h), h_seed='' if hseed is None else hseed,
                   dither_seed='' if dseed is None else dseed,
                   m1_actual=float(np.max(np.linalg.norm(v - u, ord=2, axis=(-2, -1)))),
                   m2_actual=m2_act, m2_first_order=m2_pred,
                   m2_pred_over_actual=m2_pred / m2_act if m2_act > 0 else float('nan'),
                   m2_residual_rel=float(np.max(np.abs(delta - pred)) / m2_act) if m2_act > 0 else float('nan'),
                   m2_abel_bound=m2_abel, m2_abel_over_actual=m2_abel / m2_act if m2_act > 0 else float('nan'),
                   readout_actual=ro_act, readout_first_order=ro_pred_max,
                   readout_pred_over_actual=ro_pred_max / ro_act if ro_act > 0 else float('nan'),
                   readout_residual_rel=float(np.max(np.abs(getattr(delta, readout) - ro_pred)) / ro_act) if ro_act > 0 else float('nan'),
                   readout_abel_bound=ro_abel,
                   readout_abel_over_actual=ro_abel / ro_act if ro_act > 0 else float('nan'))
        row.update(running_sum_stats(err, h))
        rows.append(row)
    return dict(list_index=job['list_index'], case_id=job['case_id'], solver=job['solver'], family=family, degree=d,
                bits=bits, readout=readout, points=int(len(x)), rows=rows)


def run_one(job, bits):
    path = chunk_path(job, bits)
    if path.exists():
        return path.name, 0.0
    t0 = time.time()
    ch = run_chunk(job, bits)
    ch['seconds'] = round(time.time() - t0, 2)
    CHUNKS.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(ch), encoding='utf8')
    os.replace(tmp, path)  # atomic: a chunk file is either complete or absent
    return path.name, ch['seconds']


def tv_rows(jobs):
    out = []
    for job in jobs:
        p, family, d, gap, readout = load_list(job)
        x, mask, n = grid(d, 'standard', gap)
        G = sensitivities(p, x)
        summ, _ = ceiling_summary(G, x, d, readout)
        # application-domain version for sign lists: the gap is outside the application domain
        if gap is not None:
            summ_app, _ = ceiling_summary(G[mask], x[mask], d, readout)
            summ.update({f'app_{k}': v for k, v in summ_app.items() if k.startswith('tv_') and k.endswith('_over_ceiling')})
        # exact x = 0 (not on every Lobatto grid) and x = +-1: analytic check points for the ceiling
        for tag, xv in (('x0', 0.0), ('xp1', 1.0), ('xm1', -1.0)):
            g0 = sensitivities(p, np.array([xv]))
            summ[f'tv_g_at_{tag}_over_ceiling'] = float(tv_along_phases(g0)[0] / (2 * d))
            summ[f'max_abs_g_at_{tag}'] = float(np.max(np.abs(g0)))
        out.append(dict(list_index=job['list_index'], case_id=job['case_id'], solver=job['solver'], family=family,
                        degree=d, readout=readout, points=int(len(x)), **summ))
    return out


def aggregate(jobs):
    rows, missing = [], []
    for job in jobs:
        for bits in BITS:
            path = chunk_path(job, bits)
            if not path.exists():
                missing.append(path.name)
                continue
            ch = json.loads(path.read_text(encoding='utf8'))
            for r in ch['rows']:
                r.update(list_index=ch['list_index'], case_id=ch['case_id'], solver=ch['solver'], family=ch['family'],
                         degree=ch['degree'], bits=ch['bits'])
                rows.append(r)
    if missing:
        raise SystemExit(f'{len(missing)} chunks missing, e.g. {missing[:3]}')
    tvs = {(r['case_id'], r['solver']): r for r in tv_rows(jobs)}
    groups = {}
    for r in rows:
        groups.setdefault((r['list_index'], r['bits'], r['scheme'], r['design']), []).append(r)
    out = []
    for (li, bits, scheme, design), g in sorted(groups.items()):
        r0 = g[0]
        tv = tvs[(r0['case_id'], r0['solver'])]
        o = dict(configuration_id=f'{r0["case_id"]}_{r0["solver"]}_{bits}_{scheme}', case_id=r0['case_id'],
                 solver=r0['solver'], family=r0['family'], degree=r0['degree'], bits=bits, scheme=scheme,
                 design=design, n=len(g), tv_g_max=tv['tv_g_max'], tv_g_max_over_ceiling=tv['tv_g_max_over_ceiling'],
                 tv_readout_max_over_ceiling=tv['tv_readout_max_over_ceiling'],
                 tv_re_max_over_ceiling=tv['tv_re_max_over_ceiling'], ceiling_2d=tv['ceiling'])
        for name in STATS:
            vals = np.array([r[name] for r in g], dtype=float)
            fin = vals[np.isfinite(vals)]
            if fin.size:
                b = band(fin)
                o[f'{name}_median'] = b['median']; o[f'{name}_p10'] = b['p10']; o[f'{name}_p90'] = b['p90']
            else:
                o[f'{name}_median'] = o[f'{name}_p10'] = o[f'{name}_p90'] = ''
            o[f'{name}_n_defined'] = int(fin.size)
        out.append(o)
    with (CSV_DIR / 'sensitivities.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    tvl = list(tvs.values())
    with (CSV_DIR / 'sensitivities_tv.csv').open('w', encoding='utf8', newline='') as f:
        names = list(dict.fromkeys(k for r in tvl for k in r))
        w = csv.DictWriter(f, fieldnames=names, restval=''); w.writeheader(); w.writerows(tvl)
    summary = dict(schema_version=1, master_seed=MASTER_SEED, lists=[f'{c}_{s}' for c, s in COV_SUBSET],
                   schemes=list(ALL_SCHEMES), rows_per_design=len(rows), configurations=len(out), numpy=np.__version__,
                   sensitivities_csv_sha256=sha(CSV_DIR / 'sensitivities.csv'),
                   sensitivities_tv_csv_sha256=sha(CSV_DIR / 'sensitivities_tv.csv'),
                   source_hashes={q: sha(ROOT / q) for q in (
                       'experiments/stage4_revised/run_sensitivities.py', 'experiments/stage4_revised/sens_common.py',
                       'experiments/stage4_revised/correlation_common.py', 'experiments/stage4_revised/new_schemes.py',
                       'experiments/stage4_revised/ensemble_common.py', 'results/stage2/summary.json')})
    (OUT / 'sens_summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf8')
    return out, tvl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=6)
    ap.add_argument('--aggregate-only', action='store_true')
    a = ap.parse_args()
    jobs = subset_jobs()
    assert len(jobs) == 6
    t0 = time.time()
    if not a.aggregate_only:
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            # biggest lists first so the long chunks start early
            order = sorted(jobs, key=lambda j: -int(j['case_id'][-4:]))
            futs = [ex.submit(run_one, j, b) for j in order for b in BITS]
            for k, f in enumerate(as_completed(futs), 1):
                print(f'{k}/{len(futs)} chunk {f.result()[0]} {f.result()[1]}s total {time.time() - t0:.0f}s', flush=True)
    out, tvl = aggregate(jobs)
    print(f'aggregated {len(out)} configurations, {len(tvl)} lists, {time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
