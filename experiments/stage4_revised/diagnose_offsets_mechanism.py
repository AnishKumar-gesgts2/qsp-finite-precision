"""Revised Stage 4 item 4.10: where does the coherent bias come from? (a LEAD, supporting diagnostic only)

For library pyqsp lists (all three families, d >= 20), several grids and the 16 seeded offsets, split the total phase error
sum(delta) into the part carried by phases with |phi_j| < h/2 (those round to the central cell when c = 0) and the rest.
Reports per (family, degree, grid): the number of such phases, the median over offsets of
    share = |sum over near-zero phases of delta| / |sum of delta|   (can exceed 1 when the rest partly cancels),
    near-zero mean error / h  (a common offset gives a common error, so |mean| ~ O(0.25) with a sign set by the offset),
    rest mean error / h  (independent rounding should be ~0).
Run: .venv/Scripts/python.exe experiments/stage4_revised/diagnose_offsets_mechanism.py
Writes results/stage4_revised/offsets_mechanism.json
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / 'src'))
from offsets_common import all_offsets, round_grid, spec_h  # noqa: E402
import offsets_lists as OL  # noqa: E402

OUT = Path(os.environ.get('OFFSETS_SCRATCH', str(ROOT / 'results/stage4_revised')))
GRIDS = (('dec_rad', 3), ('dec_rad', 4), ('dec_rad', 5), ('fix_rad', 8), ('fix_rad', 12), ('fix_rad', 20))


def main():
    out = []
    for rec in OL.library_records():
        if rec['source'] != 'lib_pyqsp' or rec['degree'] < 20:
            continue
        p = rec['phases']
        for rep, par in GRIDS:
            h = spec_h(rep, par)
            near = np.abs(p) < h / 2
            shares, mnear, mrest = [], [], []
            for kind, name, c in all_offsets(h):
                if kind != 'seed':
                    continue
                delta = round_grid(p, h, c) - p
                tot = delta.sum()
                shares.append(abs(delta[near].sum()) / abs(tot) if tot != 0 else np.nan)
                mnear.append(delta[near].mean() / h if near.any() else np.nan)
                mrest.append(delta[~near].mean() / h if (~near).any() else np.nan)
            out.append(dict(list_id=rec['list_id'], family=rec['family'], degree=rec['degree'], grid=f'{rep}_{par}', h=h,
                            n_near_zero=int(near.sum()), n_phases=len(p),
                            median_share_of_sum_delta_from_near_zero=float(np.nanmedian(shares)),
                            median_abs_mean_delta_near_zero_over_h=float(np.nanmedian(np.abs(mnear))) if near.any() else None,
                            median_abs_mean_delta_rest_over_h=float(np.nanmedian(np.abs(mrest))) if (~near).any() else None))
    (OUT / 'offsets_mechanism.json').write_text(json.dumps(out, indent=1), encoding='utf8')
    for r in out:
        if r['degree'] in (499, 500) and r['grid'] in ('dec_rad_3', 'dec_rad_4', 'dec_rad_5', 'fix_rad_8', 'fix_rad_12'):
            print(r['family'], r['degree'], r['grid'], 'near0', r['n_near_zero'], '/', r['n_phases'],
                  'share', round(r['median_share_of_sum_delta_from_near_zero'], 2),
                  'near mean|d|/h', r['median_abs_mean_delta_near_zero_over_h'] and round(r['median_abs_mean_delta_near_zero_over_h'], 3),
                  'rest mean|d|/h', r['median_abs_mean_delta_rest_over_h'] and round(r['median_abs_mean_delta_rest_over_h'], 3))


if __name__ == '__main__':
    main()
