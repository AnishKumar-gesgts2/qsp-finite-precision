"""Gap 4.6a (audit 2026-12-19): g_j = dP/dphi_j and TV[g] AT THE ERROR'S ARGMAX x, for the six 4.6 lists.

Additive script (2026-12-20). It does not modify any existing file. It reuses the 4.6 runner by import:
  run_sensitivities.subset_jobs / load_list / design_specs / quantize_any  (same lists, schemes, designs, seeds)
  sens_common.list_level_tv, correlation_common.sensitivities, revised_common.grid('standard')
so the error being studied is EXACTLY the one in sensitivities.csv:
  M1(x) = ||V(x) - U(x)||_2,   M2(x) = |P_q(x) - P(x)|,   readout(x) = |Im or Re of (P_q - P)|  (Im for pyqsp, Re for
  Python QSPPACK), on the 'standard' grid max(10(d+1), 1025) Chebyshev-Lobatto points plus the sign-gap edges.
For every row (list x bits x scheme x design x draw; 11,700 rows as in sens_chunks) it locates the argmax x of each of
the three error curves and reports there: TV[g], TV[Re g], TV[Im g], TV[readout part of g] (as defined in
sens_common: sum_j |g_(j+1) - g_j| along the phase index), their ratio to the ceiling 2d and to the grid maximum of the
same TV curve, max_j |g_j|, |g_0| and |g_d|. Each row's actual maxima are checked against the saved
results/stage4_revised/sens_chunks/*.json values (same definition, same grid).
g_j at the argmax (the whole vector) is saved for the exact-binary-grid rows of the five deterministic schemes in an npz.

Run from the repository root (resumable per (list, bits) chunk):
    .venv/Scripts/python.exe experiments/stage4_revised/gaps_2026-12-20/tv_at_argmax.py [--workers 2]
Outputs in results/stage4_revised/gaps_2026-12-20/:
    tv_argmax_chunks/*.json, tv_at_argmax_rows.csv (one row per design row), tv_at_argmax.csv (per list x bits x scheme x
    design: exact value or median / 10-90% band), tv_at_argmax_summary.json, g_at_argmax_binary_grid.npz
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
S4R = HERE.parent
ROOT = S4R.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(S4R))
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
from revised_common import grid  # noqa: E402
from ensemble_common import BITS, band  # noqa: E402
from correlation_common import sensitivities  # noqa: E402
from sens_common import list_level_tv  # noqa: E402
import run_sensitivities as RS  # noqa: E402

OUT = ROOT / 'results/stage4_revised/gaps_2026-12-20'
CHUNKS = OUT / 'tv_argmax_chunks'
SAVED_SENS = ROOT / 'results/stage4_revised/sens_chunks'
METRICS = ('m1', 'm2', 'readout')
TV_NAMES = ('tv_g', 'tv_re', 'tv_im', 'tv_readout')
DETERMINISTIC = ('nearest', 'corrected', 'sigma_delta', 'sym_corrected', 'sym_sigma_delta')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def chunk_path(job, bits):
    return CHUNKS / f'{job["case_id"]}_{job["solver"]}_{bits}.json'


def run_chunk(job, bits):
    p, family, d, gap, readout = RS.load_list(job)
    x, mask, n = grid(d, 'standard', gap)
    u, a = evaluate_qsp(p, x)
    G = sensitivities(p, x)
    curves = list_level_tv(G, readout)
    gridmax = {k: float(np.max(curves[k])) for k in TV_NAMES}
    saved = json.loads((SAVED_SENS / f'{job["case_id"]}_{job["solver"]}_{bits}.json').read_text(encoding='utf8'))['rows']
    specs = RS.design_specs(job['list_index'], bits)
    assert len(saved) == len(specs)
    rows, gvec = [], {}
    for (design, scheme, draw, h, modulus, hseed, dseed), sv in zip(specs, saved):
        assert (sv['design'], sv['scheme'], str(sv['draw'])) == (design, scheme, str(draw)), (sv, design, scheme, draw)
        _, rounded, err = RS.quantize_any(p, h, scheme, modulus, dseed)
        v, b = evaluate_qsp(rounded, x)
        delta = b - a
        err_curves = dict(m1=np.linalg.norm(v - u, ord=2, axis=(-2, -1)), m2=np.abs(delta),
                          readout=np.abs(getattr(delta, readout)))
        row = dict(design=design, scheme=scheme, draw=draw, h=float(h))
        for m in METRICS:
            c = err_curves[m]
            i = int(np.argmax(c))
            row[f'{m}_actual'] = float(c[i])
            row[f'{m}_x_argmax'] = float(x[i])
            row[f'{m}_argmax_at_endpoint'] = bool(abs(abs(x[i]) - 1.0) == 0.0)
            row[f'{m}_argmax_in_application_domain'] = bool(mask[i])
            for t in TV_NAMES:
                val = float(curves[t][i])
                row[f'{m}_{t}_at_argmax'] = val
                row[f'{m}_{t}_at_argmax_over_ceiling'] = val / (2 * d)
                row[f'{m}_{t}_at_argmax_over_grid_max'] = val / gridmax[t] if gridmax[t] > 0 else float('nan')
            gi = G[i]
            row[f'{m}_max_abs_g_at_argmax'] = float(np.max(np.abs(gi)))
            row[f'{m}_abs_g0_at_argmax'] = float(abs(gi[0]))
            row[f'{m}_abs_gd_at_argmax'] = float(abs(gi[-1]))
            if design == 'binary_grid' and scheme in DETERMINISTIC:
                gvec[f'{job["case_id"]}_{job["solver"]}_{bits}_{scheme}_{m}'] = gi.copy()
        # consistency with the saved 4.6 run (same error definition): exact maxima must agree
        row['saved_m1_actual'] = sv['m1_actual']; row['saved_m2_actual'] = sv['m2_actual']
        row['saved_readout_actual'] = sv['readout_actual']
        row['max_rel_diff_vs_saved'] = max(abs(row[f'{m}_actual'] - sv[f'{m}_actual']) / sv[f'{m}_actual']
                                           for m in METRICS if sv[f'{m}_actual'] > 0)
        rows.append(row)
    return dict(list_index=job['list_index'], case_id=job['case_id'], solver=job['solver'], family=family, degree=d,
                bits=bits, readout=readout, points=int(len(x)), ceiling_2d=2 * d, grid_max=gridmax,
                rows=rows), gvec


def run_one(job, bits):
    path = chunk_path(job, bits)
    gpath = path.with_suffix('.npz')
    if path.exists() and gpath.exists():
        return path.name, 0.0
    t0 = time.time()
    ch, gvec = run_chunk(job, bits)
    ch['seconds'] = round(time.time() - t0, 2)
    CHUNKS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(gpath, **gvec)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(ch), encoding='utf8')
    os.replace(tmp, path)
    return path.name, ch['seconds']


def aggregate(jobs):
    rows, gvec, chunks = [], {}, []
    for job in jobs:
        for bits in BITS:
            path = chunk_path(job, bits)
            ch = json.loads(path.read_text(encoding='utf8'))
            chunks.append(ch)
            with np.load(path.with_suffix('.npz')) as z:
                gvec.update({k: z[k] for k in z.files})
            for r in ch['rows']:
                r = dict(r)
                r.update(case_id=ch['case_id'], solver=ch['solver'], family=ch['family'], degree=ch['degree'],
                         bits=ch['bits'], readout=ch['readout'], points=ch['points'])
                rows.append(r)
    head = ['case_id', 'solver', 'family', 'degree', 'bits', 'readout', 'points']
    names = head + [k for k in rows[0] if k not in head]
    with (OUT / 'tv_at_argmax_rows.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=names); w.writeheader(); w.writerows(rows)
    np.savez_compressed(OUT / 'g_at_argmax_binary_grid.npz', **gvec)
    # per configuration: exact (deterministic binary grid) or median / 10-90% band (dither binary grid, h-ensemble)
    groups = {}
    for r in rows:
        groups.setdefault((r['case_id'], r['solver'], r['bits'], r['scheme'], r['design']), []).append(r)
    stats = [f'{m}_{s}' for m in METRICS for s in ('actual', 'x_argmax')] + \
            [f'{m}_{t}_at_argmax{q}' for m in METRICS for t in ('tv_g', 'tv_readout') for q in ('', '_over_ceiling', '_over_grid_max')] + \
            [f'{m}_max_abs_g_at_argmax' for m in METRICS]
    tvsaved = {(r['case_id'], r['solver']): r for r in csv.DictReader((S4R / 'sensitivities_tv.csv').open(encoding='utf8'))}
    out = []
    for (cid, solver, bits, scheme, design), g in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], kv[0][3], kv[0][4])):
        r0 = g[0]
        tv = tvsaved[(cid, solver)]
        o = dict(case_id=cid, solver=solver, family=r0['family'], degree=r0['degree'], bits=bits, scheme=scheme,
                 design=design, n=len(g), readout=r0['readout'],
                 grid_tv_g_max=float(tv['tv_g_max']), grid_tv_g_max_over_ceiling=float(tv['tv_g_max_over_ceiling']),
                 grid_tv_g_x_at_max=float(tv['tv_g_x_at_max']),
                 grid_tv_readout_max_over_ceiling=float(tv['tv_readout_max_over_ceiling']))
        for m in METRICS:
            o[f'{m}_argmax_endpoint_fraction'] = float(np.mean([r[f'{m}_argmax_at_endpoint'] for r in g]))
        for s in stats:
            vals = np.array([r[s] for r in g], dtype=float)
            if len(g) == 1:
                o[s] = vals[0]
            else:
                b = band(vals[np.isfinite(vals)])
                o[f'{s}_median'] = b['median']; o[f'{s}_p10'] = b['p10']; o[f'{s}_p90'] = b['p90']
        out.append(o)
    names = list(dict.fromkeys(k for o in out for k in o))
    with (OUT / 'tv_at_argmax.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=names, restval=''); w.writeheader(); w.writerows(out)
    # per-list summary vs the grid maximum
    per_list = {}
    for ch in chunks:
        key = f'{ch["case_id"]}_{ch["solver"]}'
        L = per_list.setdefault(key, dict(case_id=ch['case_id'], solver=ch['solver'], degree=ch['degree'],
                                          readout=ch['readout'], ceiling_2d=ch['ceiling_2d'],
                                          grid_max=ch['grid_max'], rows=0))
        L['rows'] += len(ch['rows'])
    for key, L in per_list.items():
        rs = [r for r in rows if f'{r["case_id"]}_{r["solver"]}' == key]
        tvs = tvsaved[(L['case_id'], L['solver'])]
        L['grid_tv_g_max_saved'] = float(tvs['tv_g_max'])
        L['grid_tv_g_max_recomputed'] = L['grid_max']['tv_g']
        L['grid_tv_g_x_at_max_saved'] = float(tvs['tv_g_x_at_max'])
        for m in METRICS:
            v = np.array([r[f'{m}_tv_g_at_argmax_over_grid_max'] for r in rs])
            c = np.array([r[f'{m}_tv_g_at_argmax_over_ceiling'] for r in rs])
            vr = np.array([r[f'{m}_tv_readout_at_argmax_over_grid_max'] for r in rs])
            ends = np.array([r[f'{m}_argmax_at_endpoint'] for r in rs])
            det = [r for r in rs if r['design'] == 'binary_grid' and r['scheme'] in DETERMINISTIC]
            L[m] = dict(tv_g_at_argmax_over_grid_max=dict(min=float(v.min()), median=float(np.median(v)), max=float(v.max())),
                        tv_g_at_argmax_over_ceiling=dict(min=float(c.min()), median=float(np.median(c)), max=float(c.max())),
                        tv_readout_at_argmax_over_grid_max=dict(min=float(vr.min()), median=float(np.median(vr)), max=float(vr.max())),
                        argmax_at_endpoint_fraction=float(ends.mean()),
                        binary_grid_deterministic_tv_g_at_argmax_over_ceiling={
                            f'{r["bits"]}_{r["scheme"]}': round(r[f'{m}_tv_g_at_argmax_over_ceiling'], 6) for r in det})
        L.pop('grid_max')
    summary = dict(
        schema_version=1, item='4.6a gap: TV[g] at the error argmax', lists=list(per_list),
        design_rows=len(rows), configurations=len(out), grid='standard (max(10(d+1),1025) Lobatto + sign-gap edges)',
        max_rel_diff_actual_vs_saved_sens_chunks=max(r['max_rel_diff_vs_saved'] for r in rows),
        rows_matching_saved_exactly=sum(r['max_rel_diff_vs_saved'] == 0.0 for r in rows),
        per_list=per_list, numpy=np.__version__,
        chunk_seconds_total=round(sum(c['seconds'] for c in chunks), 1),
        source_hashes={str(q.relative_to(ROOT)).replace('\\', '/'): sha(q) for q in (
            HERE / 'tv_at_argmax.py', S4R / 'run_sensitivities.py', S4R / 'sens_common.py', S4R / 'correlation_common.py',
            S4R / 'new_schemes.py', S4R / 'ensemble_common.py', S4R / 'sensitivities_tv.csv')},
        outputs_sha256={n: sha(OUT / n) for n in ('tv_at_argmax_rows.csv', 'tv_at_argmax.csv', 'g_at_argmax_binary_grid.npz')})
    (OUT / 'tv_at_argmax_summary.json').write_text(json.dumps(summary, indent=1) + '\n', encoding='utf8')
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=2)
    ap.add_argument('--aggregate-only', action='store_true')
    ap.add_argument('--only', default=None, help='case_id_solver_bits for a single test chunk')
    a = ap.parse_args()
    jobs = RS.subset_jobs()
    assert len(jobs) == 6
    t0 = time.time()
    if a.only:
        job = next(j for j in jobs if a.only.startswith(f'{j["case_id"]}_{j["solver"]}_'))
        print(run_one(job, int(a.only.rsplit('_', 1)[1])), flush=True)
        return
    if not a.aggregate_only:
        with ProcessPoolExecutor(max_workers=min(a.workers, 2)) as ex:
            order = sorted(jobs, key=lambda j: -int(j['case_id'][-4:]))
            futs = [ex.submit(run_one, j, b) for j in order for b in BITS]
            for k, f in enumerate(as_completed(futs), 1):
                name, s = f.result()
                print(f'{time.strftime("%H:%M:%S")} {k}/{len(futs)} {name} {s}s total {time.time() - t0:.0f}s', flush=True)
    s = aggregate(jobs)
    print(json.dumps({k: s[k] for k in ('design_rows', 'configurations', 'max_rel_diff_actual_vs_saved_sens_chunks',
                                         'rows_matching_saved_exactly', 'chunk_seconds_total')}), flush=True)
    print(f'done {time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
