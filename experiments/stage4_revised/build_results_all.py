"""Revised Stage 4: the unified results table  results/stage4_revised/results_all.csv

One row per  list x scheme x bit depth x draw  (x design).  It is assembled ONLY from the saved
output CSVs of the individual parts; no source CSV is altered and nothing is recomputed.

Sources (all under results/stage4_revised/ unless noted)            documented in
  ensemble_draws.csv       3 Stage 3 schemes, exact binary grid + 40 h draws   README_part2.md (4.4), README_part1.md (4.1-4.3)
  part1_measurements.csv   same 756 binary-grid designs on the first-pass grid README_part1.md  (joined as firstpass_* columns)
  correlation_draws.csv    near-zero fraction and correlations per draw        README_part3.md (4.5)  (joined)
  schemes_draws.csv        3 new schemes (4.7); nearest re-run on 60 draws     README_schemes.md      (nearest draws 0-39 and the
                                                                               exact design are duplicates and are checked, not repeated)
  flint_enclosures.csv     ball-arithmetic enclosures, lists with d >= 320     README_flint.md (4.8)  (joined to the exact-grid rows)

NOT rows of this table (different units; see experiments/stage4_revised/README.md): 4.6 sensitivities,
4.9 fixed-degree sweep (medians over draws on new lists), 4.10 offset sweeps, the pi/4 first look,
and the 400-draw covariance study.  They keep their own CSVs.

Error layers.  Every row measures PHASE-STORAGE error only (rounded list against the same list stored
in binary64).  *_sampled columns are maxima over the stated sample grid in binary64.  *_bernstein is the
sampled maximum multiplied by the Bernstein factor 1/(1 - d*pi/(2N)); it is a bound on the polynomial
maximum for exact arithmetic on the sample grid, NOT a ball-arithmetic enclosure.  flint_* columns are the
only rigorous (ball-arithmetic) upper bounds and exist only for the exact-grid design at d >= 320.
Empty = not computed for that row (never zero).
"""
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RES = ROOT / 'results/stage4_revised'
OUT = RES / 'results_all.csv'
SCHEME_ORDER = ('nearest', 'corrected', 'sigma_delta', 'sym_corrected', 'sym_sigma_delta', 'dither')
METRICS = ('unitary', 'matrix_element', 'readout')
# source column -> unified column
VALUE_COLS = []
for _m in METRICS:
    for _dom, _suf in (('global', ''), ('application', '_application')):
        VALUE_COLS.append((f'{_m}{_suf}_max', f'{_m}_{_dom}_sampled'))
        VALUE_COLS.append((f'{_m}{_suf}_max_certified', f'{_m}_{_dom}_bernstein'))
UNIFIED_VALUE_NAMES = [v for _, v in VALUE_COLS]
FIRSTPASS_COLS = [(f'old_{m}{s}_max', f'firstpass_grid_{m}_{d}_sampled')
                  for m in METRICS for d, s in (('global', ''), ('application', '_application'))]
CORR_COLS = ('near_zero_fraction', 'near_zero_negative_fraction', 'word0_fraction', 'full_lag1', 'half_lag1',
             'half_lag1_without_near_zero', 'mirror_corr', 'mirror_corr_without_near_zero')
FIELDS = (['list_index', 'case_id', 'solver', 'family', 'degree', 'bits', 'scheme', 'design', 'draw', 'seed',
           'dither_seed', 'h', 'h_hex', 'h_over_binary_step', 'palindrome', 'palindrome_mismatch_fraction',
           'grid', 'points', 'lobatto_points']
          + UNIFIED_VALUE_NAMES
          + ['max_abs_error_over_h', 'max_abs_running_over_h', 'abs_total_over_h']
          + [u for _, u in FIRSTPASS_COLS] + list(CORR_COLS)
          + ['flint_unitary_certified_upper_bound', 'flint_unitary_sampled_max', 'flint_ball_radius',
             'flint_precision_bits', 'flint_tier',
             'source_csv', 'documented_in'])
DOC = {'ensemble_draws.csv': 'experiments/stage4_revised/README_part2.md (4.4); README_part1.md (grid, certificate, palindrome)',
       'schemes_draws.csv': 'experiments/stage4_revised/README_schemes.md (4.7)'}
FLINT_DOC = 'README_flint.md (4.8)'
CORR_DOC = 'README_part3.md (4.5)'
# a joined duplicate must agree to this relative tolerance (they come from the same code, so 0 is expected)
DUP_RTOL = 1e-12


def read(path):
    with Path(path).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def _close(a, b):
    if a == b:
        return True
    try:
        fa, fb = float(a), float(b)
    except ValueError:
        return False
    return abs(fa - fb) <= DUP_RTOL * max(abs(fa), abs(fb), 1e-300)


def _key(r):
    return (int(r['list_index']), int(r['bits']), r['scheme'], r['design'], r['draw'])


def build(res=RES, out=OUT, verbose=True):
    """Assemble the table. Returns a dict of counts and consistency checks. Raises on any inconsistency."""
    res = Path(res)
    ens = read(res / 'ensemble_draws.csv')
    p1 = {(r['case_id'], r['solver'], int(r['bits']), r['scheme']): r for r in read(res / 'part1_measurements.csv')}
    cor = {(int(r['list_index']), int(r['bits']), r['scheme'], r['draw']): r for r in read(res / 'correlation_draws.csv')}
    sch = read(res / 'schemes_draws.csv')
    fl = {}
    for r in read(res / 'flint_enclosures.csv'):
        k = (r['case_id'], r['solver'], int(r['bits']), r['scheme'])
        if k in fl:
            raise ValueError(f'duplicate flint row {k}')
        fl[k] = r

    rows = {}
    checks = dict(part1_exact_rows_matched=0, correlation_rows_joined=0, flint_rows_joined=0,
                  schemes_duplicates_checked=0, flint_vs_table_sampled_max_rel_diff=0.0)

    def base(r, source, design, seed, dither_seed, doc):
        o = dict.fromkeys(FIELDS, '')
        for c in ('list_index', 'case_id', 'solver', 'family', 'degree', 'bits', 'scheme', 'draw', 'h', 'h_hex',
                  'h_over_binary_step', 'palindrome', 'palindrome_mismatch_fraction', 'grid', 'points', 'lobatto_points'):
            o[c] = r[c]
        o['design'] = design
        o['seed'], o['dither_seed'] = seed, dither_seed
        for src, dst in VALUE_COLS:
            o[dst] = r[src]
        for c in ('max_abs_error_over_h', 'max_abs_running_over_h', 'abs_total_over_h'):
            o[c] = r.get(c, '')
        o['source_csv'], o['documented_in'] = source, doc
        return o

    # 1) the three Stage 3 schemes (4.4 ensembles; 'exact' = the exact binary grid design)
    for r in ens:
        design = 'binary_grid' if r['draw'] == 'exact' else 'h_ensemble'
        o = base(r, 'ensemble_draws.csv', design, r['seed'], '', DOC['ensemble_draws.csv'])
        k = _key(o)
        if k in rows:
            raise ValueError(f'duplicate key {k}')
        rows[k] = o
        if design == 'binary_grid':
            q = p1[(r['case_id'], r['solver'], int(r['bits']), r['scheme'])]
            for src, dst in FIRSTPASS_COLS:
                o[dst] = q[src]
            # the exact-grid design on the fit grid must equal part 1's fit-grid numbers
            for m in METRICS:
                for dom, suf in (('global', ''), ('application', '_application')):
                    a, b = r[f'{m}{suf}_max'], q[f'fit_{m}{suf}_max']
                    if not _close(a, b):
                        raise ValueError(f'ensemble exact row disagrees with part 1: {k} {m} {dom}: {a} vs {b}')
            if r['palindrome'] != q['palindrome']:
                raise ValueError(f'palindrome flag disagrees with part 1: {k}')
            checks['part1_exact_rows_matched'] += 1
        cr = cor.get((int(r['list_index']), int(r['bits']), r['scheme'], r['draw']))
        if cr is None:
            raise ValueError(f'no correlation row for {k}')
        if cr['palindrome'] != r['palindrome']:
            raise ValueError(f'palindrome flag disagrees with correlation_draws: {k}')
        for c in CORR_COLS:
            o[c] = cr[c]
        checks['correlation_rows_joined'] += 1

    # 2) new schemes (4.7)
    for r in sch:
        design = r['design']
        draw = r['draw']
        if r['scheme'] == 'nearest':
            # the reference rows duplicate 4.4 for the exact grid and for draws 0-39 (same h, same seed): check, keep one
            ek = (int(r['list_index']), int(r['bits']), 'nearest', design, draw)
            if ek in rows:
                e = rows[ek]
                for c in ('h', 'h_hex'):
                    if e[c] != r[c]:
                        raise ValueError(f'nearest reference row differs from 4.4 in {c}: {ek}')
                for src, dst in VALUE_COLS:
                    if not _close(e[dst], r[src]):
                        raise ValueError(f'nearest reference row differs from 4.4: {ek} {dst}')
                checks['schemes_duplicates_checked'] += 1
                continue
        o = base(r, 'schemes_draws.csv', design, r['h_seed'], r['dither_seed'], DOC['schemes_draws.csv'])
        k = _key(o)
        if k in rows:
            raise ValueError(f'duplicate key {k}')
        rows[k] = o

    # 3) ball-arithmetic enclosures (4.8), joined to the exact-grid design of the Stage 3 schemes
    for k, f in fl.items():
        case_id, solver, bits, scheme = k
        hit = [o for o in rows.values() if o['design'] == 'binary_grid' and o['case_id'] == case_id
               and o['solver'] == solver and int(o['bits']) == bits and o['scheme'] == scheme]
        if len(hit) != 1:
            raise ValueError(f'flint row {k} matches {len(hit)} table rows')
        o = hit[0]
        # different sample grids (flint: 33(d+1) equispaced theta nodes; table: 33(d+1) Lobatto points), so only a sanity check
        rel = abs(float(o['unitary_global_sampled']) - float(f['sampled_max'])) / float(f['sampled_max'])
        checks['flint_vs_table_sampled_max_rel_diff'] = max(checks['flint_vs_table_sampled_max_rel_diff'], rel)
        if rel > 0.02:
            raise ValueError(f'flint sampled maximum differs from the table by {rel:.3g}: {k}')
        o['flint_unitary_certified_upper_bound'] = f['certified_upper_bound']
        o['flint_unitary_sampled_max'] = f['sampled_max']
        o['flint_ball_radius'] = f['ball_radius']
        o['flint_precision_bits'] = f['precision_bits_used']
        o['flint_tier'] = f['tier']
        o['documented_in'] += '; ' + FLINT_DOC
        checks['flint_rows_joined'] += 1
    if o_cert_violation := [k for k, o in rows.items() if o['flint_unitary_certified_upper_bound']
                            and float(o['flint_unitary_certified_upper_bound']) < float(o['flint_unitary_sampled_max'])]:
        raise ValueError(f'flint certified bound below its own sampled maximum: {o_cert_violation[:3]}')

    order = sorted(rows.values(), key=lambda o: (int(o['list_index']), int(o['bits']), SCHEME_ORDER.index(o['scheme']),
                                                  o['design'], -1 if o['draw'] == 'exact' else int(o['draw'])))
    out = Path(out)
    tmp = out.with_suffix('.csv.tmp')
    with tmp.open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, lineterminator='\n')
        w.writeheader()
        w.writerows(order)
    tmp.replace(out)
    summary = dict(rows=len(order), columns=len(FIELDS), sha256=sha256(out), **checks,
                   by_scheme={s: sum(1 for o in order if o['scheme'] == s) for s in SCHEME_ORDER},
                   by_design={d: sum(1 for o in order if o['design'] == d) for d in ('binary_grid', 'h_ensemble')},
                   palindromic_rows=sum(o['palindrome'] == 'True' for o in order),
                   rows_with_flint=sum(1 for o in order if o['flint_unitary_certified_upper_bound']),
                   source_sha256={n: sha256(res / n) for n in ('ensemble_draws.csv', 'part1_measurements.csv',
                                  'correlation_draws.csv', 'schemes_draws.csv', 'flint_enclosures.csv')})
    if verbose:
        print(json.dumps(summary, indent=1))
    return summary


if __name__ == '__main__':
    build()
