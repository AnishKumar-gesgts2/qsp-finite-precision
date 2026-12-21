"""Revised Stage 4 item 4.5: half-list and mirror correlations, ensemble covariance ratio.

Part A (all 42 lists x 6 bit depths x 3 schemes): per design (exact binary grid + the 40 seeded 4.4 draws)
compute the r_j = eps_j / h statistics; write results/stage4_revised/correlation_draws.csv (one row per
design) and experiments/stage4_revised/correlations.csv (exact value + median and 10-90% band per config).

Part B (covariance subset, 6 lists over the 3 families): Sigma = Cov(r) over 400 draws (draws 0..399 of the
4.4 seed rule; the first 40 ARE the 4.4 ensemble), sensitivities g on the 'standard' grid (>= 10(d+1)
points), and the ratio g^H Sigma g / sum_j |g_j|^2 Sigma_jj. Written to
experiments/stage4_revised/covariance_ratios.csv.

Deterministic; no randomness beyond the recorded seeds. Run:
  .venv/Scripts/python.exe experiments/stage4_revised/run_correlations.py
"""
import csv
import hashlib
import json
import os
import sys
import time
from pathlib import Path

for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(v, '8')

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / 'src'))
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
from revised_common import grid, palindrome_info  # noqa: E402
from ensemble_common import BITS, SCHEMES, MASTER_SEED, N_DRAWS, octave, ensemble_steps, quantize_step, band  # noqa: E402
from correlation_common import (signed_phase, near_zero_mask, half_list, lag_summary, mirror_correlation,  # noqa: E402
                                mirror_equal_fraction, sensitivities, variance_ratio_terms)

OUT = ROOT / 'results/stage4_revised'
COV_DRAWS = 400
COV_SUBSET = [('cosine_d0500', 'pyqsp'), ('cosine_d0160', 'python_qsppack'),
              ('sine_d0499', 'pyqsp'), ('sine_d0161', 'python_qsppack'),
              ('sign_d0499', 'pyqsp'), ('sign_d0161', 'python_qsppack')]
STATS = ('near_zero_fraction', 'near_zero_negative_fraction', 'word0_fraction', 'r_mean', 'r_sum',
         'full_lag1', 'half_lag1', 'half_lag2', 'half_sum_1_10', 'half_lag1_without_near_zero',
         'half_sum_1_10_without_near_zero', 'mirror_corr', 'mirror_corr_without_near_zero', 'mirror_equal_fraction')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def list_jobs():
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    jobs = []
    for e in manifest['cases']:
        assert sha(ROOT / e['file']) == e['sha256'], e['file']
        case = json.loads((ROOT / e['file']).read_text(encoding='utf8'))
        for s in ('pyqsp', 'python_qsppack'):
            p = np.array(case['full_phases'] if s == 'pyqsp' else case['python_qsppack']['phases'])
            t = case['target']
            jobs.append(dict(list_index=len(jobs), case_id=e['case_id'], solver=s, family=t['family'],
                             degree=t['degree'], gap=t['parameters']['gap'] if t['family'] == 'sign' else None,
                             phases=p))
    return jobs


def r_stats(p, h, scheme, modulus):
    k, rounded, err = quantize_step(p, h, scheme, modulus)
    r = err / h
    nz = near_zero_mask(p, h)
    keep = ~nz
    full = lag_summary(r)
    half = lag_summary(half_list(r))
    half_nz = lag_summary(half_list(r), keep=half_list(keep))
    word0 = (np.mod(k, modulus) == 0) if modulus is not None else (k == 0)
    st = dict(near_zero_fraction=float(nz.mean()),
              near_zero_negative_fraction=float((nz & (signed_phase(p) < 0)).mean()),
              word0_fraction=float(word0.mean()), r_mean=float(r.mean()), r_sum=float(r.sum()),
              full_lag1=full['lag1'], half_lag1=half['lag1'], half_lag2=half['lag2'], half_sum_1_10=half['sum_1_10'],
              half_lag1_without_near_zero=half_nz['lag1'], half_sum_1_10_without_near_zero=half_nz['sum_1_10'],
              mirror_corr=mirror_correlation(r), mirror_corr_without_near_zero=mirror_correlation(r, keep),
              mirror_equal_fraction=mirror_equal_fraction(r))
    return st, k, r


def part_a(jobs):
    # cross-check the 4.4 draws as recorded on disk
    recorded = {}
    with (OUT / 'ensemble_draws.csv').open(encoding='utf8') as f:
        for row in csv.DictReader(f):
            if row['draw'] != 'exact' and row['scheme'] == 'nearest':
                recorded[(int(row['list_index']), int(row['bits']), int(row['draw']))] = (int(row['seed']), row['h_hex'])
    rows, h_mismatch = [], 0
    for job in jobs:
        p = job['phases']
        for bits in BITS:
            designs = [('exact', '', 2 * np.pi / 2 ** bits, 1 << bits)]
            for k, s, h in ensemble_steps(job['list_index'], bits, N_DRAWS):
                h_mismatch += recorded.get((job['list_index'], bits, k)) != (s, float(h).hex())
                designs.append((k, s, h, None))
            for draw, seed, h, modulus in designs:
                for scheme in SCHEMES:
                    st, k, r = r_stats(p, h, scheme, modulus)
                    pal, _ = palindrome_info(np.mod(k, modulus) if modulus is not None else k)
                    rows.append(dict(list_index=job['list_index'], case_id=job['case_id'], solver=job['solver'],
                                     family=job['family'], degree=job['degree'], bits=bits, scheme=scheme, draw=draw,
                                     seed=seed, h_hex=float(h).hex(), palindrome=pal, **st))
    with (OUT / 'correlation_draws.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    groups = {}
    for r in rows:
        groups.setdefault((r['list_index'], r['bits'], r['scheme']), []).append(r)
    out = []
    for (li, bits, scheme), g in sorted(groups.items()):
        ex = g[0]; dr = g[1:]
        assert ex['draw'] == 'exact' and len(dr) == N_DRAWS
        o = dict(configuration_id=f'{ex["case_id"]}_{ex["solver"]}_{bits}_{scheme}', case_id=ex['case_id'],
                 solver=ex['solver'], family=ex['family'], degree=ex['degree'], bits=bits, scheme=scheme,
                 n_draws=len(dr), exact_palindrome=ex['palindrome'], palindromic_draws=sum(r['palindrome'] for r in dr))
        for name in STATS:
            o[f'{name}_exact_grid'] = ex[name]
            vals = np.array([r[name] for r in dr], dtype=float)
            fin = vals[np.isfinite(vals)]
            o[f'{name}_n_defined'] = int(fin.size)
            if fin.size:
                b = band(fin)
                o[f'{name}_median'] = b['median']; o[f'{name}_p10'] = b['p10']; o[f'{name}_p90'] = b['p90']
            else:
                o[f'{name}_median'] = o[f'{name}_p10'] = o[f'{name}_p90'] = ''
        out.append(o)
    with (HERE / 'correlations.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    return rows, out, h_mismatch, len(recorded)


def part_b(jobs):
    by = {(j['case_id'], j['solver']): j for j in jobs}
    out = []
    for cid, solver in COV_SUBSET:
        job = by[(cid, solver)]; p = job['phases']; d = job['degree']
        readout = 'imag' if solver == 'pyqsp' else 'real'
        x, mask, n = grid(d, 'standard', job['gap'])
        G = sensitivities(p, x)
        Gr = getattr(G, readout)
        u, a = evaluate_qsp(p, x)
        for bits in BITS:
            lo, hi = octave(bits)
            steps = ensemble_steps(job['list_index'], bits, COV_DRAWS)
            assert all(lo <= h <= hi for _, _, h in steps)
            # phases near zero for at least one draw of the octave
            keep = ~near_zero_mask(p, hi)
            for scheme in SCHEMES:
                R = np.array([quantize_step(p, h, scheme)[2] / h for _, _, h in steps])
                # error argmax of the exact binary grid for this scheme
                _, rounded, _ = quantize_step(p, None, scheme, 1 << bits)
                v, b = evaluate_qsp(rounded, x)
                i2 = int(np.argmax(np.abs(b - a))); ir = int(np.argmax(np.abs(getattr(b, readout) - getattr(a, readout))))
                o = dict(case_id=cid, solver=solver, family=job['family'], degree=d, bits=bits, scheme=scheme,
                         n_draws=COV_DRAWS, grid='standard', points=len(x), x_argmax_m2=float(x[i2]),
                         x_argmax_readout=float(x[ir]), excluded_near_zero_fraction=float((~keep).mean()))
                for tag, RR in (('', R), ('_40draws', R[:N_DRAWS])):
                    S = np.cov(RR, rowvar=False)
                    if tag == '':
                        dg = np.diag(S)
                        o['sigma_diag_mean'] = float(dg.mean())
                        aa = np.arange((d + 1) // 2); bb = d - aa
                        with np.errstate(invalid='ignore', divide='ignore'):
                            mc = S[aa, bb] / np.sqrt(dg[aa] * dg[bb])
                        o['mirror_ensemble_corr_median'] = float(np.nanmedian(mc))
                        off = S - np.diag(dg)
                        sd = np.sqrt(dg); C = np.where(np.outer(sd, sd) > 0, S / np.where(np.outer(sd, sd) > 0, np.outer(sd, sd), 1), 0)
                        C[aa, bb] = C[bb, aa] = 0; np.fill_diagonal(C, 0)
                        o['nonmirror_abs_corr_mean'] = float(np.abs(C).sum() / max(1, (d + 1) * d - 2 * aa.size))
                    for kname, kp in (('', None), ('_without_near_zero', keep)):
                        if tag and kname:
                            continue
                        for mname, GG, idx in (('m2', G, i2), ('readout', Gr, ir)):
                            full, diag, mir = variance_ratio_terms(GG, S, kp)
                            with np.errstate(invalid='ignore', divide='ignore'):
                                rx = full / diag
                            pre = f'{mname}{kname}{tag}'
                            o[f'{pre}_ratio_at_argmax'] = float(full[idx] / diag[idx])
                            if not tag:
                                o[f'{pre}_mirror_only_ratio_at_argmax'] = float(mir[idx] / diag[idx])
                                o[f'{pre}_ratio_of_grid_max'] = float(full.max() / diag.max())
                                o[f'{pre}_ratio_grid_median'] = float(np.nanmedian(rx))
                                o[f'{pre}_ratio_grid_p10'] = float(np.nanquantile(rx, 0.1))
                                o[f'{pre}_ratio_grid_p90'] = float(np.nanquantile(rx, 0.9))
                out.append(o)
                print(f'  {cid} {solver} b={bits} {scheme}: m2 ratio@argmax {o["m2_ratio_at_argmax"]:.3f} '
                      f'grid-max {o["m2_ratio_of_grid_max"]:.3f} mirror-only {o["m2_mirror_only_ratio_at_argmax"]:.3f}',
                      flush=True)
    with (HERE / 'covariance_ratios.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    return out


def main():
    t0 = time.time()
    jobs = list_jobs()
    rows, summ, h_mismatch, n_rec = part_a(jobs)
    print(f'part A: {len(rows)} designs, {len(summ)} configurations, h/seed mismatches vs 4.4 record: {h_mismatch} '
          f'of {n_rec}, {time.time() - t0:.0f}s', flush=True)
    cov = part_b(jobs)
    summary = dict(schema_version=1, master_seed=MASTER_SEED, n_draws=N_DRAWS, cov_draws=COV_DRAWS,
                   cov_subset=[f'{c}_{s}' for c, s in COV_SUBSET], design_rows=len(rows), configurations=len(summ),
                   h_seed_mismatches_vs_ensemble_draws=h_mismatch, recorded_draws_checked=n_rec,
                   covariance_rows=len(cov), seconds=round(time.time() - t0, 1), numpy=np.__version__,
                   source_hashes={q: sha(ROOT / q) for q in (
                       'experiments/stage4_revised/run_correlations.py', 'experiments/stage4_revised/correlation_common.py',
                       'experiments/stage4_revised/ensemble_common.py', 'experiments/stage4_revised/revised_common.py',
                       'src/qsp_finite_precision/stage4_correlations.py', 'src/qsp_finite_precision/stage1/forward.py',
                       'results/stage2/summary.json', 'results/stage4_revised/ensemble_draws.csv')},
                   correlations_csv_sha256=sha(HERE / 'correlations.csv'),
                   covariance_ratios_csv_sha256=sha(HERE / 'covariance_ratios.csv'))
    (OUT / 'correlation_summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf8')
    print(json.dumps({k: summary[k] for k in ('design_rows', 'configurations', 'h_seed_mismatches_vs_ensemble_draws',
                                               'covariance_rows', 'seconds')}), flush=True)


if __name__ == '__main__':
    main()
