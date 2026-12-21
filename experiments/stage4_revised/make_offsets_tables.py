"""Revised Stage 4 item 4.10: markdown tables from offsets_fit_summary.json (nothing is computed here, only formatted).

    .venv/Scripts/python.exe experiments/stage4_revised/make_offsets_tables.py
Writes results/stage4_revised/offsets_tables.md.
"""
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(os.environ.get('OFFSETS_SCRATCH', str(ROOT / 'results/stage4_revised')))
FAMS = ('cosine', 'sine', 'sign')
LIB_REPS = (('dec_rad', 3), ('dec_rad', 4), ('dec_rad', 5), ('dec_pi', 3), ('dec_pi', 4), ('fix_rad', 8), ('fix_rad', 10),
            ('fix_rad', 12), ('fix_rad', 16), ('fix_rad', 24), ('turn', 12), ('turn', 16))
CONV_REPS = (('dec_rad', 3), ('dec_rad', 4), ('fix_rad', 10), ('fix_rad', 14), ('turn', 10), ('turn', 14))
DER_REPS = (('dec_rad', 3), ('dec_rad', 4), ('fix_rad', 10), ('fix_rad', 14), ('turn', 14))


def load():
    s = json.loads((OUT / 'offsets_fit_summary.json').read_text(encoding='utf8'))
    F = {}
    for f in s['fits']:
        F[(f['source'], f['variant'], f['family'], f['convention'], f['rep'], f['param'], f['offset_group'])] = f
    return s, F


def sl(f, ci=False):
    if f is None or not f['valid']:
        return 'n/a'
    t = f"{f['slope']:.2f}"
    if ci:
        t += f" [{f['slope_ci_lo']:.2f}, {f['slope_ci_hi']:.2f}]"
    return t


def h_str(h):
    return f'{h:.3g}'


def row(F, src, var, fam, conv, rep, par):
    e = F.get((src, var, fam, conv, rep, par, 'seeded_median'))
    if e is None:
        return None
    c0 = F[(src, var, fam, conv, rep, par, 'named:0')]
    p4 = F[(src, var, fam, conv, rep, par, 'named:pi/4')]
    if not e['valid']:
        return f"| {fam} | {rep} {par} | {h_str(e['h'])} | n/a ({e['invalid_reason'].split(' (')[0]}) | {sl(c0)} | {sl(p4)} | | | | |"
    sd = e.get('sum_delta_slope')
    return (f"| {fam} | {rep} {par} | {h_str(e['h'])} | {sl(e, True)} ± {e['slope_se']:.2f} | {sl(c0)} | {sl(p4)} | "
            f"{e['M1_over_worst_at_dmax']:.3f} | {e['M1_over_independent_at_dmax']:.1f} | "
            f"{'' if sd is None else f'{sd:.2f}'} | {e['frac_native_lt_half_h_at_dmax']:.2f} |")


HEAD = ('| family | grid | h | seeded-median slope [95% CI] ± OLS SE | c=0 slope | π/4 slope | M1/worst at d_max | '
        'M1/indep at d_max | slope of median abs(Σδ) | fraction of phases < h/2 at d_max |\n|---|---|---|---|---|---|---|---|---|---|')


def main():
    s, F = load()
    out = ['# 4.10 offset sweep: generated tables (all values from offsets_fit_summary.json)\n',
           f"Fits: {s['counts']}. Fit degrees d >= 20. Slope = d log M1 / d log d at fixed h; independent errors give 0.5, a common bias 1. "
           'Seeded-median = median over 16 seeded offsets c = u h at each degree; c=0 and π/4 columns are single deterministic offsets '
           '(their uncertainty is the OLS SE, see offsets_fits.csv). "n/a" = invalid fit (zero/round-off or saturated error). '
           'M1/worst and M1/indep are medians over the seeded offsets at the largest degree.\n']
    for src in ('lib_pyqsp', 'lib_qsppack'):
        out.append(f'\n## Library lists, {src}, Wx (= Wz) phases\n\n{HEAD}')
        for fam in FAMS:
            for rep, par in LIB_REPS:
                r = row(F, src, 'library', fam, 'wx', rep, par)
                if r:
                    out.append(r)
    out.append('\n## Conventions on library pyqsp lists (reflection, GQSP)\n')
    for conv in ('refl', 'gqsp_theta', 'gqsp_full'):
        out.append(f'\n### {conv}\n\n{HEAD}')
        for fam in FAMS:
            for rep, par in CONV_REPS:
                r = row(F, 'lib_pyqsp', 'library', fam, conv, rep, par)
                if r:
                    out.append(r)
    variants = sorted({(f['source'], f['variant']) for f in F.values() if f['source'] not in ('lib_pyqsp', 'lib_qsppack')})
    out.append('\n## Other list families (Wx phases)\n')
    for src, var in variants:
        out.append(f'\n### {src}, {var}\n\n{HEAD}')
        for fam in FAMS:
            for rep, par in DER_REPS:
                r = row(F, src, var, fam, 'wx', rep, par)
                if r:
                    out.append(r)
    out.append('\n## Normalized error by degree (seeded median), library pyqsp, Wx\n')
    out.append('| family | grid | quantity | ' + ' | '.join(f'd={d}' for d in range(0, 0)) + ' |')
    out.pop()
    for fam in FAMS:
        for rep, par in (('dec_rad', 3), ('dec_rad', 4), ('fix_rad', 12)):
            e = F[('lib_pyqsp', 'library', fam, 'wx', rep, par, 'seeded_median')]
            degs = e['degrees']
            out.append(f"\n**{fam}, {rep} {par} (h = {h_str(e['h'])})**\n\n| quantity | " + ' | '.join(f'd={d}' for d in degs) + ' |\n|---|' + '---|' * len(degs))
            out.append('| M1 / ((d+1)h/2) | ' + ' | '.join(f'{v:.3f}' for v in e['median_M1_over_worst_by_degree']) + ' |')
            out.append('| M1 / (h sqrt((d+1)/12)) | ' + ' | '.join(f'{v:.2f}' for v in e['median_M1_over_independent_by_degree']) + ' |')
            out.append('| median abs(Σδ) / ((d+1)h/2) | ' + ' | '.join(
                f'{a / (((d + 1) * e["h"]) / 2):.3f}' for a, d in zip(e['median_abs_sum_delta'], degs)) + ' |')
    out.append('\n## Overview by list family and grid type (valid seeded-median fits)\n')
    out.append('| source | variant | convention | grid type | valid fits | median slope [min, max] | median c=0 slope | fits with CI low >= 0.8 | fits with CI high <= 0.75 |\n|---|---|---|---|---|---|---|---|---|')
    for k, v in s['overview'].items():
        src, var, conv, rep = k.split('|')
        m = v['seeded_median_slope']
        c0 = v['c0_slope']['median']
        out.append(f"| {src} | {var} | {conv} | {rep} | {v['n_valid_fits']} | {m['median']:.2f} [{m['min']:.2f}, {m['max']:.2f}] | "
                   f"{'n/a' if c0 is None else f'{c0:.2f}'} | {v['n_ci_low_ge_0p8']} | {v['n_ci_high_le_0p75']} |")
    (OUT / 'offsets_tables.md').write_text('\n'.join(out) + '\n', encoding='utf8')
    print('wrote', OUT / 'offsets_tables.md')


if __name__ == '__main__':
    main()
