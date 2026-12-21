"""Revised Stage 4 item 4.4: grid-step ensembles for nearest, corrected and sigma-delta.

Run from repository root (resumable; finished (list, bits) chunks are skipped):
    .venv/Scripts/python.exe experiments/stage4_revised/run_ensembles.py [--workers 8] [--draws 40] [--max-degree N]
    .venv/Scripts/python.exe experiments/stage4_revised/run_ensembles.py --aggregate-only

Reads Stage 2 phase lists and Stage 3 quantized files. Writes only:
    results/stage4_revised/ensemble_chunks/*.json   (checkpoints, one per list and bit depth)
    results/stage4_revised/ensemble_draws.csv       (one row per list x bits x scheme x draw, incl. exact grid)
    results/stage4_revised/ensemble_summary.json
    experiments/stage4_revised/ensembles.csv        (median and 10-90% band per configuration)
All metrics are on the 'fit' grid max(33(d+1), 1025) with the certified bound of 4.2.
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
from revised_common import grid, certified_bounds, palindrome_info  # noqa: E402
from ensemble_common import (BITS, SCHEMES, MASTER_SEED, N_DRAWS, octave, ensemble_steps,  # noqa: E402
                             quantize_step, band)

METRICS = ('unitary', 'matrix_element', 'readout')
OUT = ROOT / 'results/stage4_revised'
CHUNKS = OUT / 'ensemble_chunks'
GRID_MODE = 'fit'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def list_jobs():
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    jobs = []
    for e in manifest['cases']:
        assert sha(ROOT / e['file']) == e['sha256'], e['file']
        for s in ('pyqsp', 'python_qsppack'):
            jobs.append(dict(list_index=len(jobs), case_id=e['case_id'], solver=s, file=e['file']))
    return jobs


def chunk_path(job, bits):
    return CHUNKS / f'{job["case_id"]}_{job["solver"]}_{bits}.json'


def metric_curves(u, a, v, b, readout):
    return (np.linalg.norm(v - u, ord=2, axis=(-2, -1)), np.abs(b - a),
            np.abs(getattr(b, readout) - getattr(a, readout)))


def run_list(job, n_draws):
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
        rows = []
        designs = [('exact', None, 2 * np.pi / 2 ** bits, 1 << bits)]
        designs += [(k, s, h, None) for k, s, h in ensemble_steps(job['list_index'], bits, n_draws)]
        for draw, seed, h, modulus in designs:
            for scheme in SCHEMES:
                words, rounded, err = quantize_step(p, h, scheme, modulus)
                if modulus is not None:  # exact binary design point: must equal the Stage 3 words
                    q = json.loads((ROOT / f'data/quantized/stage3/{job["case_id"]}_{solver}_{bits}_{scheme}.json')
                                   .read_text(encoding='utf8'))
                    np.testing.assert_array_equal(words, q['words'])
                    np.testing.assert_array_equal(rounded, q['rounded_phases'])
                pal, mism = palindrome_info(words)
                v, b = evaluate_qsp(rounded, x)
                row = dict(list_index=job['list_index'], case_id=job['case_id'], solver=solver,
                           family=target['family'], degree=d, bits=bits, scheme=scheme, draw=draw,
                           seed='' if seed is None else seed, h=repr(float(h)), h_hex=float(h).hex(),
                           h_over_binary_step=float(h) / (2 * np.pi / 2 ** bits),
                           max_abs_error_over_h=float(np.max(np.abs(err)) / h),
                           palindrome=pal, palindrome_mismatch_fraction=mism,
                           grid=GRID_MODE, points=len(x), lobatto_points=n)
                for name, c in zip(METRICS, metric_curves(u, a, v, b, readout)):
                    sg, sa = float(c.max()), float(c[mask].max())
                    cg, ca = certified_bounds(sg, sa, d, n)
                    row[f'{name}_max'] = sg; row[f'{name}_max_certified'] = float(cg)
                    row[f'{name}_application_max'] = sa; row[f'{name}_application_max_certified'] = float(ca)
                rows.append(row)
        CHUNKS.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix('.tmp')
        tmp.write_text(json.dumps(dict(n_draws=n_draws, master_seed=MASTER_SEED, seconds=round(time.time() - t0, 2),
                                       rows=rows)), encoding='utf8')
        os.replace(tmp, path)  # atomic: a chunk file is either complete or absent
        done.append((path.name, round(time.time() - t0, 1)))
    return job['case_id'], solver, done


def aggregate(jobs, n_draws, max_degree):
    rows, missing = [], []
    for job in jobs:
        for bits in BITS:
            path = chunk_path(job, bits)
            if not path.exists():
                missing.append(path.name); continue
            ch = json.loads(path.read_text(encoding='utf8'))
            assert ch['n_draws'] == n_draws and ch['master_seed'] == MASTER_SEED, path
            rows += ch['rows']
    if not rows:
        raise SystemExit('no chunks yet')
    rows.sort(key=lambda r: (r['list_index'], r['bits'], r['scheme'], -1 if r['draw'] == 'exact' else r['draw']))
    with (OUT / 'ensemble_draws.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    groups = {}
    for r in rows:
        groups.setdefault((r['list_index'], r['bits'], r['scheme']), []).append(r)
    out, octave_fail = [], 0
    for (li, bits, scheme), g in sorted(groups.items()):
        ex = [r for r in g if r['draw'] == 'exact']; dr = [r for r in g if r['draw'] != 'exact']
        lo, hi = octave(bits)
        octave_fail += sum(not (lo <= float(r['h']) <= hi) for r in dr)
        r0 = g[0]
        o = dict(configuration_id=f'{r0["case_id"]}_{r0["solver"]}_{bits}_{scheme}', case_id=r0['case_id'],
                 solver=r0['solver'], family=r0['family'], degree=r0['degree'], bits=bits, scheme=scheme,
                 n_draws=len(dr), grid=GRID_MODE, points=r0['points'])
        for name in METRICS:
            for suf in ('_max', '_application_max'):
                col = name + suf
                bd = band([r[col] for r in dr])
                o[f'{col}_median'] = bd['median']; o[f'{col}_p10'] = bd['p10']; o[f'{col}_p90'] = bd['p90']
                o[f'{col}_min'] = bd['min']; o[f'{col}_max'] = bd['max']
                o[f'{col}_exact_grid'] = ex[0][col] if ex else ''
                o[f'{col}_certified_median'] = float(np.median([r[col + '_certified'] for r in dr]))
        o['palindromic_draws'] = sum(r['palindrome'] for r in dr)
        o['mismatch_fraction_median'] = float(np.median([r['palindrome_mismatch_fraction'] for r in dr]))
        o['max_abs_error_over_h_max'] = max(r['max_abs_error_over_h'] for r in dr)
        out.append(o)
    with (HERE / 'ensembles.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    seeds = sorted({(r['list_index'], r['bits'], r['draw'], r['seed']) for r in rows if r['draw'] != 'exact'})
    summary = dict(schema_version=1, master_seed=MASTER_SEED, n_draws=n_draws, max_degree=max_degree,
                   lists=len(jobs), bits=list(BITS), schemes=list(SCHEMES), grid=GRID_MODE,
                   draw_rows=len(rows), configurations=len(out), missing_chunks=missing,
                   distinct_seeds=len({s[3] for s in seeds}), seed_records=len(seeds),
                   octave_violations=octave_fail, numpy=np.__version__,
                   seed_rule='SeedSequence(master_seed, spawn_key=(list_index, bits, draw)).generate_state(1, uint64)[0]; '
                             'h = exp(default_rng(seed).uniform(log(2pi/2^(b+1)), log(2pi/2^b)))',
                   lists_order=[dict(list_index=j['list_index'], case_id=j['case_id'], solver=j['solver']) for j in jobs],
                   source_hashes={p: sha(ROOT / p) for p in (
                       'experiments/stage4_revised/run_ensembles.py', 'experiments/stage4_revised/ensemble_common.py',
                       'experiments/stage4_revised/revised_common.py', 'src/qsp_finite_precision/stage1/forward.py',
                       'src/qsp_finite_precision/stage3.py', 'results/stage2/summary.json')},
                   ensembles_csv_sha256=sha(HERE / 'ensembles.csv'))
    (OUT / 'ensemble_summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf8')
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--draws', type=int, default=N_DRAWS)
    ap.add_argument('--max-degree', type=int, default=None)
    ap.add_argument('--aggregate-only', action='store_true')
    a = ap.parse_args(); workers = min(max(a.workers, 1), 8)
    jobs = list_jobs()
    if a.max_degree is not None:
        jobs = [j for j in jobs if int(j['case_id'].split('_d')[1]) <= a.max_degree]
    t0 = time.time()
    if not a.aggregate_only:
        order = sorted(jobs, key=lambda j: -int(j['case_id'].split('_d')[1]))
        with ProcessPoolExecutor(workers) as ex:
            futs = [ex.submit(run_list, j, a.draws) for j in order]
            for f in as_completed(futs):
                cid, s, done = f.result()
                print(f'[{time.strftime("%H:%M:%S")}] {cid} {s} done {done} elapsed {time.time() - t0:.0f}s', flush=True)
    s = aggregate(jobs, a.draws, a.max_degree)
    print(json.dumps(dict(seconds=round(time.time() - t0, 1), configurations=s['configurations'],
                          missing=len(s['missing_chunks']), octave_violations=s['octave_violations'],
                          distinct_seeds=s['distinct_seeds'])), flush=True)


if __name__ == '__main__':
    main()
