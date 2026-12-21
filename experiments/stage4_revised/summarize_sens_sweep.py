"""Headline numbers for README_sens_sweep.md (4.6 and 4.9). Reads the result CSVs/chunks, writes
results/stage4_revised/sens_sweep_headlines.json and prints it. Deterministic; no new randomness.

    .venv/Scripts/python.exe experiments/stage4_revised/summarize_sens_sweep.py
"""
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RES = ROOT / 'results/stage4_revised'
SCHEMES = ('nearest', 'corrected', 'sigma_delta', 'sym_corrected', 'sym_sigma_delta', 'dither')


def rows(path):
    return list(csv.DictReader(path.open(encoding='utf8')))


def q(a, p):
    return float(np.quantile(np.asarray(a, float), p))


def spearman(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if x.size < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return float('nan')
    return float(np.corrcoef(np.argsort(np.argsort(x)), np.argsort(np.argsort(y)))[0, 1])


def sens_headlines():
    tv = rows(HERE / 'sensitivities_tv.csv')
    out = dict(tv=[dict(list=f'{r["case_id"]}_{r["solver"]}', degree=int(r['degree']), ceiling=float(r['ceiling']),
                        tv_g_max=float(r['tv_g_max']), tv_g_max_over_ceiling=float(r['tv_g_max_over_ceiling']),
                        tv_g_at_x0_over_ceiling=float(r['tv_g_at_x0_over_ceiling']),
                        tv_re_max_over_ceiling=float(r['tv_re_max_over_ceiling']),
                        tv_im_max_over_ceiling=float(r['tv_im_max_over_ceiling']),
                        tv_readout_max_over_ceiling=float(r['tv_readout_max_over_ceiling']),
                        tv_g_median_over_ceiling=float(r['tv_g_median_over_ceiling']),
                        max_abs_g=float(r['max_abs_g'])) for r in tv])
    # draw-level paired data from the chunks
    per = {}
    for path in sorted((RES / 'sens_chunks').glob('*.json')):
        ch = json.loads(path.read_text(encoding='utf8'))
        for r in ch['rows']:
            per.setdefault((ch['case_id'], ch['solver'], ch['bits'], r['scheme'], r['design']), {})[r['draw']] = r
    schemes = {}
    for scheme in SCHEMES:
        pred, abel, smax, vs_nearest, ro_pred, resid = [], [], [], [], [], []
        pred12, pred20 = [], []
        for (cid, sol, bits, sc, design), dr in per.items():
            if sc != scheme or design != 'h_ensemble':
                continue
            nd = per[(cid, sol, bits, 'nearest', design)]
            for k, r in dr.items():
                pred.append(r['m2_pred_over_actual']); abel.append(r['m2_abel_over_actual']); smax.append(r['s_max_over_h'])
                ro_pred.append(r['readout_pred_over_actual']); resid.append(r['m2_residual_rel'])
                if bits == 12: pred12.append(r['m2_pred_over_actual'])
                if bits >= 20: pred20.append(r['m2_pred_over_actual'])
                if k in nd:  # paired on the same draw (same h); dither beyond draw 39 has no nearest partner
                    vs_nearest.append(r['m2_actual'] / nd[k]['m2_actual'])
        schemes[scheme] = dict(
            n_realizations=len(pred),
            s_max_over_h_median=float(np.median(smax)), s_max_over_h_p10=q(smax, .1), s_max_over_h_p90=q(smax, .9),
            m2_first_order_over_actual_median=float(np.median(pred)), m2_first_order_over_actual_p01=q(pred, .01),
            m2_first_order_over_actual_p99=q(pred, .99),
            first_order_ratio_p01_p99_at_12_bits=[q(pred12, .01), q(pred12, .99)],
            first_order_ratio_p01_p99_at_20plus_bits=[q(pred20, .01), q(pred20, .99)],
            m2_first_order_residual_rel_median=float(np.median(resid)), m2_first_order_residual_rel_p90=q(resid, .9),
            readout_first_order_over_actual_p01_p99=[q(ro_pred, .01), q(ro_pred, .99)],
            abel_bound_over_actual_median=float(np.median(abel)), abel_bound_over_actual_p10=q(abel, .1),
            abel_bound_over_actual_p90=q(abel, .9), abel_bound_over_actual_min=float(np.min(abel)),
            abel_bound_over_actual_max=float(np.max(abel)),
            m2_actual_over_nearest_median_paired=float(np.median(vs_nearest)),
            m2_actual_over_nearest_p10=q(vs_nearest, .1), m2_actual_over_nearest_p90=q(vs_nearest, .9))
    out['schemes_pooled_over_6_lists_6_bit_depths_h_ensemble'] = schemes
    # rank agreement: does a smaller Abel bound / smaller max|S| go with a smaller actual error across schemes?
    corr_s, corr_a = [], []
    s_rows = [r for r in rows(HERE / 'sensitivities.csv') if r['design'] == 'h_ensemble']
    groups = {}
    for r in s_rows:
        groups.setdefault((r['case_id'], r['solver'], r['bits']), []).append(r)
    for g in groups.values():
        if len(g) == 6:
            act = [float(r['m2_actual_median']) for r in g]
            corr_s.append(spearman([float(r['s_max_over_h_median']) for r in g], act))
            corr_a.append(spearman([float(r['m2_abel_bound_median']) for r in g], act))
    out['rank_correlation_across_the_6_schemes_per_list_and_bits'] = dict(
        n_groups=len(corr_s),
        smax_vs_actual_median=float(np.nanmedian(corr_s)), smax_vs_actual_p10_p90=[q(corr_s, .1), q(corr_s, .9)],
        abel_bound_vs_actual_median=float(np.nanmedian(corr_a)), abel_bound_vs_actual_p10_p90=[q(corr_a, .1), q(corr_a, .9)])
    return out


def sweep_headlines():
    sw = rows(HERE / 'sweep_fixed_degree.csv')
    out = dict(rows=len(sw), jobs=len({r['label'] for r in sw}))
    groups = {}
    for r in sw:
        groups.setdefault((r['sweep'], r['family'], int(r['degree']), r['solver'], int(r['bits'])), []).append(r)
    spread = []
    for key, g in sorted(groups.items()):
        ok = [r for r in g if r['meets_baseline'] == 'True']
        bad = [r for r in g if r['meets_baseline'] != 'True']
        m = np.array([float(r['m1_median']) for r in ok]); nz = np.array([float(r['near_zero_fraction_exact_grid']) for r in ok])
        w = np.array([float(r['m1_over_worst_median']) for r in ok])
        lib = [float(r['m1_median']) for r in ok if r['kind'] == 'library']
        keep = nz <= 0.5
        spread.append(dict(sweep=key[0], family=key[1], degree=key[2], solver=key[3], bits=key[4], n_lists=len(g),
                           n_meeting=len(ok), n_excluded=len(bad),
                           m1_median_min=float(m.min()), m1_median_max=float(m.max()), max_over_min=float(m.max() / m.min()),
                           max_over_min_if_near_zero_fraction_le_0p5=float(m[keep].max() / m[keep].min()) if keep.sum() >= 2 else None,
                           n_with_near_zero_fraction_le_0p5=int(keep.sum()),
                           m1_at_library=lib[0] if lib else None,
                           m1_over_worst_min=float(w.min()), m1_over_worst_max=float(w.max()),
                           spearman_near_zero_fraction_vs_m1_over_worst=spearman(nz, w),
                           excluded_baseline_error_min=min((float(r['baseline_application_error']) for r in bad), default=None),
                           included_baseline_error_max=max(float(r['baseline_application_error']) for r in ok)))
    out['per_sweep_family_degree_solver_bits'] = spread
    # pooled rank correlation between near-zero fraction and M1/worst over passing lists
    pooled = {}
    for bits in (16, 32):
        ok = [r for r in sw if r['meets_baseline'] == 'True' and int(r['bits']) == bits and r['sweep'] in ('tau', 'sign_per')]
        pooled[str(bits)] = dict(n=len(ok), spearman=spearman([float(r['near_zero_fraction_exact_grid']) for r in ok],
                                                              [float(r['m1_over_worst_median']) for r in ok]))
    out['pooled_near_zero_vs_m1_over_worst_tau_and_sign_per_sweeps'] = pooled
    # degree effect at the library parameters (the confound the sweep is meant to size)
    lib = {}
    for r in sw:
        if r['kind'] == 'library':
            lib[(r['family'], int(r['degree']), r['solver'], int(r['bits']))] = float(r['m1_median'])
    ratios = []
    for fam, (d1, d2) in dict(cosine=(160, 320), sine=(161, 321), sign=(161, 321)).items():
        for sol in ('pyqsp', 'python_qsppack'):
            for bits in (16, 32):
                ratios.append(dict(family=fam, solver=sol, bits=bits, d_low=d1, d_high=d2,
                                   library_m1_ratio_high_over_low=lib[(fam, d2, sol, bits)] / lib[(fam, d1, sol, bits)]))
    out['library_degree_doubling_m1_ratio'] = ratios
    # noise floor: sign_prod lists have bit-identical phases, so their spread is the seed-to-seed spread of the 40-draw median
    nf = []
    for key, g in sorted(groups.items()):
        if key[0] == 'sign_prod':
            m = np.array([float(r['m1_median']) for r in g])
            nf.append(dict(family=key[1], degree=key[2], solver=key[3], bits=key[4], n=len(g), max_over_min=float(m.max() / m.min()),
                           cv=float(m.std(ddof=1) / m.mean())))
    out['noise_floor_identical_phase_lists_sign_prod'] = nf
    return out


def main():
    res = dict(sensitivities_4_6=sens_headlines(), sweep_4_9=sweep_headlines())
    (RES / 'sens_sweep_headlines.json').write_text(json.dumps(res, indent=2) + '\n', encoding='utf8')
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
