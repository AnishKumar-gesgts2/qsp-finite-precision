"""Gap 4.6a summary table: per list x scheme, pooled over bits, designs and draws, the median TV[g] at the error argmax
(relative to the grid maximum of TV[g] and to the ceiling 2d) and the fraction of rows whose argmax is x = +-1.

Reads results/stage4_revised/gaps_2026-12-20/tv_at_argmax_rows.csv (written by tv_at_argmax.py); writes
tv_at_argmax_by_scheme.csv next to it. Descriptive only.
    .venv/Scripts/python.exe experiments/stage4_revised/gaps_2026-12-20/summarize_tv_by_scheme.py
"""
import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / 'results/stage4_revised/gaps_2026-12-20'


def main():
    rows = list(csv.DictReader((OUT / 'tv_at_argmax_rows.csv').open(encoding='utf8')))
    groups = {}
    for r in rows:
        groups.setdefault((r['case_id'], r['solver'], r['scheme']), []).append(r)
    out = []
    for (cid, solver, scheme), g in sorted(groups.items()):
        o = dict(case_id=cid, solver=solver, degree=g[0]['degree'], scheme=scheme, rows=len(g))
        for m in ('m1', 'm2', 'readout'):
            med = lambda c: float(np.median([float(r[c]) for r in g]))
            o[f'{m}_tv_g_at_argmax_over_grid_max_median'] = round(med(f'{m}_tv_g_at_argmax_over_grid_max'), 4)
            o[f'{m}_tv_g_at_argmax_over_ceiling_median'] = round(med(f'{m}_tv_g_at_argmax_over_ceiling'), 4)
            o[f'{m}_tv_readout_at_argmax_over_grid_max_median'] = round(med(f'{m}_tv_readout_at_argmax_over_grid_max'), 4)
            o[f'{m}_argmax_endpoint_fraction'] = round(float(np.mean([r[f'{m}_argmax_at_endpoint'] == 'True' for r in g])), 4)
        out.append(o)
    with (OUT / 'tv_at_argmax_by_scheme.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    zero = [r for r in rows if float(r['m2_tv_g_at_argmax']) < 1e-9]
    print(f'{len(out)} list x scheme rows; {len(zero)} design rows with TV[g](argmax M2) = 0, all at x = +-1: '
          f'{all(r["m2_argmax_at_endpoint"] == "True" for r in zero)}')


if __name__ == '__main__':
    main()
