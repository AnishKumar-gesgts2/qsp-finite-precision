"""Revised Stage 4 item 4.10: exponent fits of M1 against degree d at fixed grid step h.

Reads results/stage4_revised/offsets_sweep.csv (run_offsets.py). For every group
(source, variant, family, convention, rep, param) it fits log M1 = log C + alpha log d over the fit degrees
(d >= 20: cosine 20..500, sine/sign 21..499) for
  * the seeded-offset ensemble: the median over the 16 seeded offsets at each degree (offset = u_s * h, u_s from SEED_MASTER),
  * each named offset (0, pi/8, pi/4, pi/3, generic) separately (one deterministic value per degree).
Uncertainty: ensemble fits get a 95% percentile bootstrap interval (B = 2000 resamples of the 16 seeds, independently at each
degree) and the OLS standard error; named-offset fits get the OLS standard error and a Student-t 95% interval (n - 2 df).
A fit is VALID only if there are >= 5 degrees, every median M1 is above FLOOR (evaluation noise) and below SATURATION
(M1 is a distance between unitaries, <= 2; near 1 the linear regime is gone).
Also fitted: the slope of the median |sum of deltas| (the x = 1 coherent-bias diagnostic) against d, which is 0.5 for independent
errors and 1 for a common bias.

Writes results/stage4_revised/offsets_fit_summary.json and offsets_fits.csv. Everything is read from the sweep CSV.
"""
import csv
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = Path(os.environ.get('OFFSETS_SCRATCH', str(ROOT / 'results/stage4_revised')))
FLOOR = 1e-11
SATURATION = 0.3
MIN_DEGREES = 5
B_BOOT = 2000
BOOT_SEED = 2026121503
MIN_DEGREE = 20
NAMED = ('0', 'pi/8', 'pi/4', 'pi/3', 'generic')
FLOAT_COLS = ('M1', 'M1_over_worst', 'M1_over_independent', 'sum_delta', 'M1_x1', 'M1_x1_over_worst',
              'frac_native_lt_half_h', 'h')


def ols(logx, logy):
    """Slope, intercept, slope SE for y = a + s x (needs n >= 3)."""
    n = len(logx)
    xm, ym = logx.mean(), logy.mean()
    sxx = np.sum((logx - xm) ** 2)
    s = np.sum((logx - xm) * (logy - ym)) / sxx
    a = ym - s * xm
    res = logy - (a + s * logx)
    se = np.sqrt(np.sum(res ** 2) / (n - 2) / sxx) if n > 2 else float('nan')
    return float(s), float(a), float(se)


def boot_slopes(M, logx, rng, B=B_BOOT):
    """M: (n_deg, n_seeds) positive values. Bootstrap medians over seeds at each degree, return B slopes."""
    nd, ns = M.shape
    idx = rng.integers(0, ns, size=(B, nd, ns))
    med = np.median(np.take_along_axis(np.broadcast_to(M, (B, nd, ns)), idx, axis=2), axis=2)
    ly = np.log(med)
    xm = logx.mean()
    sxx = np.sum((logx - xm) ** 2)
    return ((logx - xm) * (ly - ly.mean(axis=1, keepdims=True))).sum(axis=1) / sxx


def read_sweep(path):
    cols = None
    data = {}
    with open(path, newline='', encoding='utf8') as f:
        rd = csv.DictReader(f)
        for r in rd:
            key = (r['source'], r['variant'], r['family'], r['convention'], r['rep'], int(r['param']))
            e = data.setdefault(key, {}).setdefault(int(r['degree']), {})
            e[(r['offset_kind'], r['offset_name'])] = {k: (float(r[k]) if k in FLOAT_COLS else r[k]) for k in
                                                       FLOAT_COLS + ('offset_name',) if k in r}
    return data


def validity(vals, degs):
    if len(degs) < MIN_DEGREES:
        return False, f'only {len(degs)} degrees'
    if np.min(vals) < FLOOR:
        return False, f'median M1 below the {FLOOR:g} evaluation floor (error is zero or round-off)'
    if np.max(vals) > SATURATION:
        return False, f'median M1 above {SATURATION} (saturated, not a small-error regime)'
    return True, ''


def fit_group(key, per_deg, rng):
    degs = sorted(d for d in per_deg if d >= MIN_DEGREE)
    src, var, fam, conv, rep, param = key
    logd = np.log(np.array(degs, dtype=float))
    h = next(iter(per_deg[degs[0]].values()))['h']
    recs = []
    base = dict(source=src, variant=var, family=fam, convention=conv, rep=rep, param=param, h=h, degrees=degs)

    def common(offset_group, vals, extra):
        ok, why = validity(vals, degs)
        r = dict(base, offset_group=offset_group, medians_M1=[float(v) for v in vals], valid=ok, invalid_reason=why)
        r.update(extra)
        if ok:
            s, a, se = ols(logd, np.log(vals))
            r.update(slope=s, log_C=a, slope_se=se)
            if src == 'padded':  # coherent run length is d - d_t, not d (d_t = the degree the target needs)
                dt = int(var.split('=')[1])
                s2, _, se2 = ols(np.log(np.array(degs, dtype=float) - dt), np.log(vals))
                r.update(slope_vs_d_minus_target_degree=s2, slope_vs_d_minus_target_degree_se=se2)
        return r

    # --- seeded ensemble
    seeds = [[per_deg[d][('seed', f'seed{i:02d}')] for i in range(16)] for d in degs]
    M = np.array([[e['M1'] for e in row] for row in seeds])  # (n_deg, 16)
    med = np.median(M, axis=1)
    sd = np.median(np.abs(np.array([[e['sum_delta'] for e in row] for row in seeds])), axis=1)
    worst_over = np.median(np.array([[e['M1_over_worst'] for e in row] for row in seeds]), axis=1)
    indep_over = np.median(np.array([[e['M1_over_independent'] for e in row] for row in seeds]), axis=1)
    x1share = np.median(np.array([[e['M1_x1'] / e['M1'] if e['M1'] > 0 else np.nan for e in row] for row in seeds]), axis=1)
    small = np.median(np.array([[e['frac_native_lt_half_h'] for e in row] for row in seeds]), axis=1)
    extra = dict(M1_over_worst_at_dmax=float(worst_over[-1]), M1_over_independent_at_dmax=float(indep_over[-1]),
                 x1_share_of_M1_at_dmax=float(x1share[-1]), frac_native_lt_half_h_at_dmax=float(small[-1]),
                 median_abs_sum_delta=[float(v) for v in sd], median_M1_over_worst_by_degree=[float(v) for v in worst_over],
                 median_M1_over_independent_by_degree=[float(v) for v in indep_over])
    r = common('seeded_median', med, extra)
    if r['valid']:
        bs = boot_slopes(M, logd, rng)
        r.update(slope_ci_lo=float(np.quantile(bs, 0.025)), slope_ci_hi=float(np.quantile(bs, 0.975)),
                 ci_method=f'percentile bootstrap over the 16 seeded offsets, B={B_BOOT}')
    if np.min(sd) > 0:
        s2, _, se2 = ols(logd, np.log(sd))
        r.update(sum_delta_slope=s2, sum_delta_slope_se=se2)
    recs.append(r)
    # --- named offsets
    tcrit = None
    for nm in NAMED:
        row = [per_deg[d][('named', nm)] for d in degs]
        vals = np.array([e['M1'] for e in row])
        sdv = np.abs(np.array([e['sum_delta'] for e in row]))
        extra = dict(M1_over_worst_at_dmax=row[-1]['M1_over_worst'], M1_over_independent_at_dmax=row[-1]['M1_over_independent'],
                     x1_share_of_M1_at_dmax=float(row[-1]['M1_x1'] / row[-1]['M1']) if row[-1]['M1'] > 0 else None,
                     frac_native_lt_half_h_at_dmax=row[-1]['frac_native_lt_half_h'],
                     median_abs_sum_delta=[float(v) for v in sdv],
                     median_M1_over_worst_by_degree=[e['M1_over_worst'] for e in row],
                     median_M1_over_independent_by_degree=[e['M1_over_independent'] for e in row])
        r = common('named:' + nm, vals, extra)
        if r['valid']:
            tcrit = stats.t.ppf(0.975, len(degs) - 2)
            r.update(slope_ci_lo=r['slope'] - tcrit * r['slope_se'], slope_ci_hi=r['slope'] + tcrit * r['slope_se'],
                     ci_method=f'OLS Student-t, {len(degs) - 2} df (one deterministic value per degree)')
        if np.min(sdv) > 0:
            s2, _, se2 = ols(logd, np.log(sdv))
            r.update(sum_delta_slope=s2, sum_delta_slope_se=se2)
        recs.append(r)
    return recs


def classify(ens, c0):
    """Our (heuristic) wording for 'does the exponent move from ~0.6 toward 1': needs both fits valid."""
    if not ens.get('valid'):
        return 'not_assessable'
    lo, hi, s = ens['slope_ci_lo'], ens['slope_ci_hi'], ens['slope']
    shift = None
    if c0 is not None and c0.get('valid'):
        shift = s - c0['slope']
    if lo >= 0.8:
        label = 'near_1'
    elif hi <= 0.75:
        label = 'near_0.5_to_0.7'
    else:
        label = 'intermediate'
    return label if shift is None else f'{label}; shift_vs_c0={shift:+.2f}'


def main():
    sweep = OUT / 'offsets_sweep.csv'
    data = read_sweep(sweep)
    rng = np.random.default_rng(np.random.SeedSequence(BOOT_SEED))
    fits = []
    for key in sorted(data):
        fits.extend(fit_group(key, data[key], rng))
    # attach c=0 reference and classification to every seeded-median record
    index = {}
    for f in fits:
        index[(f['source'], f['variant'], f['family'], f['convention'], f['rep'], f['param'], f['offset_group'])] = f
    for f in fits:
        if f['offset_group'] == 'seeded_median':
            c0 = index[(f['source'], f['variant'], f['family'], f['convention'], f['rep'], f['param'], 'named:0')]
            f['reference_slope_c0'] = c0.get('slope') if c0['valid'] else None
            f['class'] = classify(f, c0)
    # overview: valid ensemble fits grouped by (source, variant, convention, rep)
    over = {}
    for f in fits:
        if f['offset_group'] != 'seeded_median' or not f['valid']:
            continue
        k = f"{f['source']}|{f['variant']}|{f['convention']}|{f['rep']}"
        over.setdefault(k, []).append(f)
    overview = {}
    for k, lst in sorted(over.items()):
        sl = np.array([f['slope'] for f in lst])
        ref = np.array([f['reference_slope_c0'] for f in lst if f['reference_slope_c0'] is not None])
        by_fam = {}
        for fam in ('cosine', 'sine', 'sign'):
            v = [f['slope'] for f in lst if f['family'] == fam]
            if v:
                by_fam[fam] = dict(n=len(v), median=float(np.median(v)), min=float(np.min(v)), max=float(np.max(v)))
        overview[k] = dict(n_valid_fits=len(lst), seeded_median_slope=dict(median=float(np.median(sl)), min=float(sl.min()),
                           max=float(sl.max())), c0_slope=dict(n=int(len(ref)), median=float(np.median(ref)) if len(ref) else None),
                           slope_vs_d_minus_target_degree=({'median': float(np.median([f['slope_vs_d_minus_target_degree'] for f in lst])), 'min': float(min(f['slope_vs_d_minus_target_degree'] for f in lst)), 'max': float(max(f['slope_vs_d_minus_target_degree'] for f in lst))} if 'slope_vs_d_minus_target_degree' in lst[0] else None),
                           by_family=by_fam, n_ci_low_ge_0p8=int(sum(1 for f in lst if f['slope_ci_lo'] >= 0.8)),
                           n_ci_high_le_0p75=int(sum(1 for f in lst if f['slope_ci_hi'] <= 0.75)))
    n_total = len(fits)
    summary = dict(
        description=__doc__.strip().split('\n\n')[0],
        settings=dict(fit_degrees='d >= %d' % MIN_DEGREE, floor=FLOOR, saturation=SATURATION, min_degrees=MIN_DEGREES,
                      bootstrap=B_BOOT, bootstrap_seed=BOOT_SEED, n_seeded_offsets=16,
                      seed_note='offset c_s = u_s * h, u_s = default_rng(SeedSequence(2026121502)).uniform(16)'),
        counts=dict(fits=n_total, valid=int(sum(1 for f in fits if f['valid'])),
                    seeded_median_valid=int(sum(1 for f in fits if f['offset_group'] == 'seeded_median' and f['valid']))),
        overview=overview, fits=fits)
    (OUT / 'offsets_fit_summary.json').write_text(json.dumps(summary), encoding='utf8')
    cols = ['source', 'variant', 'family', 'convention', 'rep', 'param', 'h', 'offset_group', 'valid', 'slope', 'slope_se',
            'slope_ci_lo', 'slope_ci_hi', 'sum_delta_slope', 'M1_over_worst_at_dmax', 'M1_over_independent_at_dmax',
            'x1_share_of_M1_at_dmax', 'frac_native_lt_half_h_at_dmax', 'reference_slope_c0', 'class', 'invalid_reason']
    with open(OUT / 'offsets_fits.csv', 'w', newline='', encoding='utf8') as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in fits:
            w.writerow([repr(r[c]) if isinstance(r.get(c), float) else ('' if r.get(c) is None else r.get(c)) for c in cols])
    print(f'{n_total} fits, {summary["counts"]["valid"]} valid, {summary["counts"]["seeded_median_valid"]} valid seeded-median')


if __name__ == '__main__':
    main()
