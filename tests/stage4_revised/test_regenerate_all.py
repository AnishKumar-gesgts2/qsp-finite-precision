"""Tests for the revised Stage 4 unified table and the regenerate-everything entry point."""
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage4_revised'))
import build_results_all as B  # noqa: E402
import regenerate_all as RA  # noqa: E402

RES = ROOT / 'results/stage4_revised'
pytestmark = pytest.mark.skipif(not (RES / 'ensemble_draws.csv').is_file(), reason='revised Stage 4 outputs not generated')


@pytest.fixture(scope='module')
def table(tmp_path_factory):
    out = tmp_path_factory.mktemp('all') / 'results_all.csv'
    summary = B.build(out=out, verbose=False)
    return out, summary


def test_build_is_byte_identical_to_the_saved_table(table):
    out, summary = table
    saved = RES / 'results_all.csv'
    assert saved.is_file()
    assert hashlib.sha256(out.read_bytes()).hexdigest() == hashlib.sha256(saved.read_bytes()).hexdigest()


def test_row_counts_and_unique_keys(table):
    out, s = table
    rows = B.read(out)
    assert len(rows) == s['rows'] == 86940
    keys = {(r['list_index'], r['bits'], r['scheme'], r['design'], r['draw']) for r in rows}
    assert len(keys) == len(rows)
    assert s['by_scheme'] == dict(nearest=15372, corrected=10332, sigma_delta=10332, sym_corrected=10332,
                                  sym_sigma_delta=10332, dither=30240)
    assert {r['list_index'] for r in rows} == {str(i) for i in range(42)}
    assert {r['bits'] for r in rows} == {'12', '16', '20', '24', '28', '32'}
    # every one of the 756 Stage 3 configurations has its exact-grid row joined to the first-pass grid
    stage3 = [r for r in rows if r['design'] == 'binary_grid' and r['scheme'] in ('nearest', 'corrected', 'sigma_delta')]
    assert len(stage3) == 756 and all(r['firstpass_grid_unitary_global_sampled'] for r in stage3)


def test_every_row_has_its_required_fields_and_sources(table):
    out, _ = table
    required = ['case_id', 'solver', 'family', 'degree', 'bits', 'scheme', 'design', 'draw', 'h', 'palindrome', 'grid',
                'points', 'source_csv', 'documented_in'] + B.UNIFIED_VALUE_NAMES
    for r in B.read(out):
        assert all(r[c] != '' for c in required), r['case_id']
        assert r['documented_in'].startswith('experiments/stage4_revised/README')
        if r['design'] == 'h_ensemble':
            assert r['seed'] != ''  # every draw's seed is recorded
        if r['scheme'] == 'dither':
            assert r['dither_seed'] != ''


def test_sampled_never_above_bernstein_bound_and_flint_above_sampled(table):
    out, s = table
    n_flint = 0
    for r in B.read(out):
        for m in B.METRICS:
            for dom in ('global', 'application'):
                a, b = float(r[f'{m}_{dom}_sampled']), float(r[f'{m}_{dom}_bernstein'])
                assert b >= a * (1 - 1e-12), (r['case_id'], m, dom)
        if r['flint_unitary_certified_upper_bound']:
            n_flint += 1
            assert float(r['flint_unitary_certified_upper_bound']) >= float(r['flint_unitary_sampled_max'])
            assert int(r['degree']) >= 320 and r['design'] == 'binary_grid' and int(r['bits']) in (12, 16, 20, 24, 28, 32)
    assert n_flint == s['rows_with_flint'] == 120


def test_symmetric_schemes_keep_palindromes_in_the_table(table):
    out, _ = table
    sym = [r for r in B.read(out) if r['scheme'] in ('nearest', 'sym_corrected', 'sym_sigma_delta')]
    assert len(sym) == 15372 + 10332 + 10332
    assert all(r['palindrome'] == 'True' for r in sym)
    # the non-symmetric schemes do break it, so the flag is not trivially True
    assert any(r['palindrome'] == 'False' for r in B.read(out) if r['scheme'] in ('corrected', 'sigma_delta'))


def test_sources_are_not_altered_by_building(tmp_path):
    names = ('ensemble_draws.csv', 'part1_measurements.csv', 'correlation_draws.csv', 'schemes_draws.csv', 'flint_enclosures.csv')
    before = {n: B.sha256(RES / n) for n in names}
    B.build(out=tmp_path / 'x.csv', verbose=False)
    assert before == {n: B.sha256(RES / n) for n in names}


def test_build_refuses_inconsistent_sources(tmp_path):
    """A part-1 value that disagrees with the ensemble's exact row must stop the build, not be averaged away."""
    for n in ('ensemble_draws.csv', 'part1_measurements.csv', 'correlation_draws.csv', 'schemes_draws.csv', 'flint_enclosures.csv'):
        (tmp_path / n).write_bytes((RES / n).read_bytes())
    rows = B.read(tmp_path / 'part1_measurements.csv')
    rows[0]['fit_unitary_max'] = str(float(rows[0]['fit_unitary_max']) * 1.5)
    with (tmp_path / 'part1_measurements.csv').open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader(); w.writerows(rows)
    with pytest.raises(ValueError, match='disagrees with part 1'):
        B.build(res=tmp_path, out=tmp_path / 'y.csv', verbose=False)


def test_canonical_hash_ignores_timing_fields_only(tmp_path, monkeypatch):
    monkeypatch.setattr(RA, 'ROOT', tmp_path)
    (tmp_path / 'a.json').write_text(json.dumps(dict(x=1, seconds=3.1, nested=dict(workers=8, y=[1, dict(seconds=9)]))))
    (tmp_path / 'b.json').write_text(json.dumps(dict(x=1, seconds=99.0, nested=dict(workers=2, y=[1, dict(seconds=1)]))))
    (tmp_path / 'c.json').write_text(json.dumps(dict(x=2, seconds=3.1, nested=dict(workers=8, y=[1, dict(seconds=9)]))))
    assert RA.canon_sha('a.json') == RA.canon_sha('b.json') != RA.canon_sha('c.json')
    (tmp_path / 'a.csv').write_text('k,runtime_s,v\n1,5.0,10\n2,6.0,20\n')
    (tmp_path / 'b.csv').write_text('k,runtime_s,v\n1,9.9,10\n2,0.1,20\n')
    (tmp_path / 'c.csv').write_text('k,runtime_s,v\n1,5.0,10\n2,6.0,21\n')
    assert RA.canon_sha('a.csv', ('runtime_s',)) == RA.canon_sha('b.csv', ('runtime_s',)) != RA.canon_sha('c.csv', ('runtime_s',))
    assert RA.canon_sha('a.csv') != RA.canon_sha('b.csv')  # without the drop list the timing column counts


def test_stage_table_is_consistent():
    names = [s['name'] for s in RA.STAGES]
    assert len(set(names)) == len(names)
    for s in RA.STAGES:
        assert set(s['after']) <= set(names[:names.index(s['name'])])  # upstream stages come first
        assert s['full'] == 'BUILD' or all((ROOT / c[0]).is_file() for c in s['full'])
        q = s['quick']
        assert q is None or q == 'BUILD' or q == [] or all((ROOT / c[0]).is_file() for c in q)
    # no stage outputs overlap, and every table the README names is owned by a stage
    owned = [o for s in RA.STAGES for o in s['outputs']]
    assert len(owned) == len(set(owned))
    for rel in ('results/stage4_revised/part1_measurements.csv', 'results/stage4_revised/ensemble_draws.csv',
                'results/stage4_revised/schemes_draws.csv', 'results/stage4_revised/flint_enclosures.csv',
                'results/stage4_revised/results_all.csv', 'experiments/stage4_revised/sweep_fixed_degree.csv',
                'experiments/stage4_revised/sensitivities.csv', 'results/stage4_revised/offsets_sweep.csv'):
        assert rel in owned
    # the Stage 5 fits are never part of the regenerate path
    assert not any('stage5' in o for o in owned) and not any('stage5' in c[0] for s in RA.STAGES
                                                              if isinstance(s['full'], list) for c in s['full'])


def test_workers_are_capped_at_twelve():
    assert RA.MAX_WORKERS == 12
    assert RA.expand(['x.py', '--workers', '{w12}'], 12) == ['x.py', '--workers', '12']
    assert RA.expand(['x.py', '--workers', '{w8}'], 12) == ['x.py', '--workers', '8']
    assert RA.expand(['x.py', '--workers', '{w8}'], 3) == ['x.py', '--workers', '3']


def test_dry_run_and_list_run_nothing():
    for args in (['--list'], ['--quick', '--dry-run'], ['--full', '--dry-run', '--workers', '99']):
        r = subprocess.run([sys.executable, str(ROOT / 'experiments/stage4_revised/regenerate_all.py')] + args,
                           capture_output=True, text=True, cwd=ROOT)
        assert r.returncode == 0, r.stderr
        assert 'part1' in r.stdout and 'results_all' in r.stdout
        if '--workers' in args:
            assert '--workers 12' in r.stdout and '--workers 99' not in r.stdout


def test_checkpoint_digest_ignores_chunk_timing_but_not_content(tmp_path, monkeypatch):
    monkeypatch.setattr(RA, 'ROOT', tmp_path)
    for name, secs, val in (('a', 1.5, 7), ('b', 99.0, 7), ('c', 1.5, 8)):
        d = tmp_path / name
        d.mkdir()
        (d / 'chunk.json').write_text(json.dumps(dict(seconds=secs, rows=[dict(x=val)])))
        (d / 'other.csv').write_text('k,v\n1,2\n')
    assert RA.dir_digest('a')['digest'] == RA.dir_digest('b')['digest'] != RA.dir_digest('c')['digest']
    (tmp_path / 'b' / 'extra.csv').write_text('z\n')
    assert RA.dir_digest('a')['digest'] != RA.dir_digest('b')['digest']  # a missing or extra chunk is a difference
