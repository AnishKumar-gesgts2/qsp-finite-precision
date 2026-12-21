"""Revised Stage 4 item 4.7: run M1-M3 for the three new schemes on all 42 lists x 6 bit depths.

Run from repository root (resumable; finished (list, bits) chunks are skipped):
    .venv/Scripts/python.exe experiments/stage4_revised/run_new_schemes.py [--workers 12]
    .venv/Scripts/python.exe experiments/stage4_revised/run_new_schemes.py --aggregate-only

Designs per (list, bit depth):
  h_ensemble   draws r = 0..59 of h by the 4.4 rule (octave log-uniform, SeedSequence(master, (list, bits, r))).
               Draws 0..39 are exactly the 4.4 ensemble's h. sym_corrected and sym_sigma_delta use draws 0..39 (the paired
               40-draw ensemble); dither uses all 60 (each realization has its own h AND its own dither noise).
  binary_grid  h = 2pi/2^b: sym_corrected and sym_sigma_delta are deterministic (one 'exact' row); dither has 60 noise
               realizations. 'nearest' is recomputed as the paired reference in every design (and checked against the
               Stage 3 words on the exact grid, and against ensemble_draws.csv at aggregation).
Reads Stage 2 lists and Stage 3 quantized files. Writes only:
    results/stage4_revised/schemes_chunks/*.json, schemes_draws.csv, schemes_summary.json, schemes_run.log
    experiments/stage4_revised/ensembles_new_schemes.csv
Metrics: fit grid max(33(d+1), 1025) with the 4.2 certified factor, as in run_ensembles.py.
"""
import argparse
import csv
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
from revised_common import grid, certified_bounds, palindrome_info  # noqa: E402
from ensemble_common import BITS, MASTER_SEED, N_DRAWS, octave, ensemble_steps, quantize_step, band  # noqa: E402
from new_schemes import NEW_SCHEMES, N_DITHER, quantize_new, dither_seed, error_stats  # noqa: E402
from run_ensembles import list_jobs, metric_curves, sha, METRICS, GRID_MODE  # noqa: E402

OUT = ROOT / 'results/stage4_revised'
WOUT = Path(os.environ.get('SCHEMES_SCRATCH', str(OUT)))  # scratch dir only for smoke tests
CHUNKS = WOUT / 'schemes_chunks'
CSV_DIR = HERE if WOUT == OUT else WOUT
COLS = [m + s for m in METRICS for s in ('_max', '_application_max')]
ALL_SCHEMES = ('nearest',) + NEW_SCHEMES


def chunk_path(job, bits):
    return CHUNKS / f'{job["case_id"]}_{job["solver"]}_{bits}.json'


def run_list(job, n_draws, n_dither):
    case = json.loads((ROOT / job['file']).read_text(encoding='utf8'))
    target = case['target']; d = target['degree']; solver = job['solver']
    gap = target['parameters']['gap'] if target['family'] == 'sign' else None
    readout = 'imag' if solver == 'pyqsp' else 'real'
    p = np.array(case['full_phases'] if solver == 'pyqsp' else case['python_qsppack']['phases'])
    assert len(p) == d + 1
    x, mask, n = grid(d, GRID_MODE, gap)
    u, a = evaluate_qsp(p, x)
    done = []
    for bits in BITS:
        path = chunk_path(job, bits)
        if path.exists():
            continue
        t0 = time.time()
        binary_h = 2 * np.pi / 2 ** bits
        steps = ensemble_steps(job['list_index'], bits, max(n_draws, n_dither))
        assert [s[2] for s in steps[:n_draws]] == [s[2] for s in ensemble_steps(job['list_index'], bits, n_draws)]
        # (design, scheme, draw, h, modulus, h_seed, dither_seed)
        specs = [('binary_grid', 'nearest', 'exact', binary_h, 1 << bits, None, None),
                 ('binary_grid', 'sym_corrected', 'exact', binary_h, 1 << bits, None, None),
                 ('binary_grid', 'sym_sigma_delta', 'exact', binary_h, 1 << bits, None, None)]
        for r in range(n_dither):
            specs.append(('binary_grid', 'dither', r, binary_h, 1 << bits, None,
                          dither_seed(MASTER_SEED, job['list_index'], bits, r, 2)))
        for r, hs, h in steps:
            specs.append(('h_ensemble', 'nearest', r, h, None, hs, None))
            if r < n_draws:
                specs.append(('h_ensemble', 'sym_corrected', r, h, None, hs, None))
                specs.append(('h_ensemble', 'sym_sigma_delta', r, h, None, hs, None))
            if r < n_dither:
                specs.append(('h_ensemble', 'dither', r, h, None, hs,
                              dither_seed(MASTER_SEED, job['list_index'], bits, r, 1)))
        rows = []
        for design, scheme, draw, h, modulus, hseed, dseed in specs:
            if scheme == 'nearest':
                words, rounded, err = quantize_step(p, h, 'nearest', modulus)
                if modulus is not None:  # exact binary grid: nearest must equal the Stage 3 file
                    q = json.loads((ROOT / f'data/quantized/stage3/{job["case_id"]}_{solver}_{bits}_nearest.json')
                                   .read_text(encoding='utf8'))
                    np.testing.assert_array_equal(words, q['words'])
                    np.testing.assert_array_equal(rounded, q['rounded_phases'])
            else:
                words, rounded, err = quantize_new(p, h, scheme, modulus, dseed)
            pal, mism = palindrome_info(words)
            v, b = evaluate_qsp(rounded, x)
            st = error_stats(err, h)
            row = dict(list_index=job['list_index'], case_id=job['case_id'], solver=solver, family=target['family'],
                       degree=d, bits=bits, scheme=scheme, design=design, draw=draw,
                       h_seed='' if hseed is None else hseed, dither_seed='' if dseed is None else dseed,
                       h=repr(float(h)), h_hex=float(h).hex(), h_over_binary_step=float(h) / binary_h,
                       max_abs_error_over_h=st['max_abs_error'], max_abs_running_over_h=st['max_abs_running'],
                       abs_total_over_h=st['abs_total'], palindrome=pal, palindrome_mismatch_fraction=mism,
                       grid=GRID_MODE, points=len(x), lobatto_points=n)
            for name, c in zip(METRICS, metric_curves(u, a, v, b, readout)):
                sg, sa = float(c.max()), float(c[mask].max())
                cg, ca = certified_bounds(sg, sa, d, n)
                row[f'{name}_max'] = sg; row[f'{name}_max_certified'] = float(cg)
                row[f'{name}_application_max'] = sa; row[f'{name}_application_max_certified'] = float(ca)
            rows.append(row)
        CHUNKS.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix('.tmp')
        tmp.write_text(json.dumps(dict(n_draws=n_draws, n_dither=n_dither, master_seed=MASTER_SEED,
                                       seconds=round(time.time() - t0, 2), rows=rows)), encoding='utf8')
        os.replace(tmp, path)  # atomic
        done.append((path.name, round(time.time() - t0, 1)))
    return job['case_id'], solver, done


def _ratio_stats(num, den):
    r = np.array([a / b if b > 0 else np.nan for a, b in zip(num, den)])
    r = r[np.isfinite(r)]
    if not r.size:
        return dict(median='', p10='', p90='')
    return dict(median=float(np.median(r)), p10=float(np.quantile(r, .1)), p90=float(np.quantile(r, .9)))


def aggregate(jobs, n_draws, n_dither):
    rows, missing = [], []
    for job in jobs:
        for bits in BITS:
            path = chunk_path(job, bits)
            if not path.exists():
                missing.append(path.name); continue
            ch = json.loads(path.read_text(encoding='utf8'))
            assert ch['n_draws'] == n_draws and ch['n_dither'] == n_dither and ch['master_seed'] == MASTER_SEED, path
            rows += ch['rows']
    if not rows:
        raise SystemExit('no chunks yet')
    key = lambda r: (r['list_index'], r['bits'], r['design'], r['scheme'], -1 if r['draw'] == 'exact' else r['draw'])
    rows.sort(key=key)
    with (WOUT / 'schemes_draws.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    # cross-check the recomputed nearest rows and the parent schemes against the 4.4 ensemble file (read only)
    ens = {}
    with (OUT / 'ensemble_draws.csv').open(encoding='utf8') as f:
        for r in csv.DictReader(f):
            ens[(int(r['list_index']), int(r['bits']), r['scheme'], r['draw'])] = r
    by = {(r['list_index'], r['bits'], r['design'], r['scheme'], str(r['draw'])): r for r in rows}
    xdiff = 0.0; xcount = 0
    for (li, bits, design, scheme, draw), r in by.items():
        if scheme != 'nearest':
            continue
        e = ens.get((li, bits, 'nearest', draw if design == 'h_ensemble' else 'exact'))
        if e is None:
            continue  # draws 40..59 are new
        assert e['h'] == r['h'] or design == 'binary_grid', (li, bits, draw)
        for c in COLS:
            xdiff = max(xdiff, abs(float(e[c]) - r[c]) / max(abs(r[c]), 1e-300)); xcount += 1
    groups = {}
    for r in rows:
        if r['scheme'] != 'nearest':
            groups.setdefault((r['list_index'], r['bits'], r['scheme'], r['design']), []).append(r)
    parent = {'sym_corrected': 'corrected', 'sym_sigma_delta': 'sigma_delta'}
    out = []
    for (li, bits, scheme, design), g in sorted(groups.items()):
        r0 = g[0]
        nrefs = [by[(li, bits, design, 'nearest', 'exact' if design == 'binary_grid' else str(r['draw']))] for r in g]
        o = dict(configuration_id=f'{r0["case_id"]}_{r0["solver"]}_{bits}_{scheme}_{design}', case_id=r0['case_id'],
                 solver=r0['solver'], family=r0['family'], degree=r0['degree'], bits=bits, scheme=scheme, design=design,
                 n_draws=len(g), grid=GRID_MODE, points=r0['points'])
        for col in COLS:
            vals = [r[col] for r in g]
            bd = band(vals)
            o[f'{col}_median'] = bd['median']; o[f'{col}_p10'] = bd['p10']; o[f'{col}_p90'] = bd['p90']
            o[f'{col}_min'] = bd['min']; o[f'{col}_max'] = bd['max']
            o[f'{col}_nearest_median'] = float(np.median([n_[col] for n_ in nrefs]))
            rs = _ratio_stats(vals, [n_[col] for n_ in nrefs])
            o[f'{col}_ratio_vs_nearest_median'] = rs['median']
            o[f'{col}_ratio_vs_nearest_p10'] = rs['p10']; o[f'{col}_ratio_vs_nearest_p90'] = rs['p90']
        for col in COLS:  # ratio to the non-symmetric parent scheme on the same h (4.4 ensemble file)
            if scheme in parent:
                par = [ens.get((li, bits, parent[scheme], str(r['draw']))) for r in g]
                if all(par):
                    rs = _ratio_stats([r[col] for r in g], [float(q[col]) for q in par])
                    o[f'{col}_ratio_vs_parent_median'] = rs['median']
                    continue
            o[f'{col}_ratio_vs_parent_median'] = ''
        o['palindromic_draws'] = sum(r['palindrome'] for r in g)
        o['mismatch_fraction_median'] = float(np.median([r['palindrome_mismatch_fraction'] for r in g]))
        o['max_abs_error_over_h_max'] = max(r['max_abs_error_over_h'] for r in g)
        o['max_abs_running_over_h_max'] = max(r['max_abs_running_over_h'] for r in g)
        o['abs_total_over_h_max'] = max(r['abs_total_over_h'] for r in g)
        out.append(o)
    with (CSV_DIR / 'ensembles_new_schemes.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    octave_fail = sum(not (octave(r['bits'])[0] <= float(r['h']) <= octave(r['bits'])[1])
                      for r in rows if r['design'] == 'h_ensemble')
    seeds = {(r['list_index'], r['bits'], r['design'], r['scheme'], r['draw'], r['h_seed'], r['dither_seed'])
             for r in rows if r['scheme'] == 'dither'}
    summary = dict(schema_version=1, master_seed=MASTER_SEED, n_draws=n_draws, n_dither=n_dither,
                   lists=len(jobs), bits=list(BITS), schemes=list(NEW_SCHEMES), grid=GRID_MODE,
                   draw_rows=len(rows), configurations=len(out), missing_chunks=missing,
                   dither_realizations=len(seeds),
                   distinct_dither_seeds=len({s[6] for s in seeds}),
                   distinct_h_seeds_h_ensemble=len({(r['list_index'], r['bits'], r['h_seed']) for r in rows
                                                   if r['design'] == 'h_ensemble'}),
                   octave_violations=octave_fail, crosscheck_vs_ensemble_draws=dict(values=xcount, max_rel_diff=xdiff),
                   numpy=np.__version__,
                   seed_rule=('h: as 4.4, SeedSequence(master,(list_index,bits,draw)); dither noise: u~U[-1/2,1/2) '
                              'from default_rng(SeedSequence(master,(list_index,bits,draw,design)).generate_state(1,'
                              'uint64)[0]), design 1 = h_ensemble, 2 = binary_grid'),
                   source_hashes={p: sha(ROOT / p) for p in (
                       'experiments/stage4_revised/run_new_schemes.py', 'experiments/stage4_revised/new_schemes.py',
                       'experiments/stage4_revised/ensemble_common.py', 'experiments/stage4_revised/run_ensembles.py',
                       'experiments/stage4_revised/revised_common.py', 'src/qsp_finite_precision/stage1/forward.py',
                       'src/qsp_finite_precision/stage3.py', 'results/stage2/summary.json')},
                   ensembles_new_schemes_csv_sha256=sha(CSV_DIR / 'ensembles_new_schemes.csv'))
    (WOUT / 'schemes_summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf8')
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--draws', type=int, default=N_DRAWS)
    ap.add_argument('--dither', type=int, default=N_DITHER)
    ap.add_argument('--max-degree', type=int, default=None)
    ap.add_argument('--aggregate-only', action='store_true')
    a = ap.parse_args(); workers = min(max(a.workers, 1), 12)
    jobs = list_jobs()
    if a.max_degree is not None:
        jobs = [j for j in jobs if int(j['case_id'].split('_d')[1]) <= a.max_degree]
    t0 = time.time()
    if not a.aggregate_only:
        order = sorted(jobs, key=lambda j: -int(j['case_id'].split('_d')[1]))
        with ProcessPoolExecutor(workers) as ex:
            futs = [ex.submit(run_list, j, a.draws, a.dither) for j in order]
            for f in as_completed(futs):
                cid, s, done = f.result()
                print(f'[{time.strftime("%H:%M:%S")}] {cid} {s} done {done} elapsed {time.time() - t0:.0f}s', flush=True)
    s = aggregate(jobs, a.draws, a.dither)
    print(json.dumps(dict(seconds=round(time.time() - t0, 1), configurations=s['configurations'],
                          missing=len(s['missing_chunks']), octave_violations=s['octave_violations'],
                          dither_realizations=s['dither_realizations'],
                          distinct_dither_seeds=s['distinct_dither_seeds'],
                          crosscheck=s['crosscheck_vs_ensemble_draws'])), flush=True)


if __name__ == '__main__':
    main()
