"""Tests for revised Stage 4 items 4.6 (sensitivity TV / first-order model) and 4.9 (fixed-degree sweep).

Part of the tests read the committed-to-disk result files (sensitivities*.csv, sweep_fixed_degree.csv, chunks) and are
skipped with a clear reason if those files have not been generated yet.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage4_revised'))
sys.path.insert(0, str(ROOT / 'src'))
from correlation_common import sensitivities  # noqa: E402
from sens_common import (abel_bound_curve, ceiling_summary, first_order, list_level_tv, running_sum_stats,  # noqa: E402
                         tv_along_phases)
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402

EXP = ROOT / 'experiments/stage4_revised'
RES = ROOT / 'results/stage4_revised'


def _rows(path):
    return list(csv.DictReader(path.open(encoding='utf8')))


# ---------------------------------------------------------------- 4.6: definitions and identities
@pytest.mark.parametrize('d', [7, 20, 61, 160])
def test_sensitivity_matches_central_finite_difference(d):
    rng = np.random.default_rng(d)
    p = rng.uniform(-np.pi, np.pi, d + 1)
    x = np.array([-0.9, -0.3, 0.2, 0.77])
    G = sensitivities(p, x)
    for j in (0, d // 2, d):
        h = 1e-6
        a = p.copy(); b = p.copy(); a[j] += h; b[j] -= h
        fd = (evaluate_qsp(a, x)[1] - evaluate_qsp(b, x)[1]) / (2 * h)
        assert np.max(np.abs(fd - G[:, j])) < 1e-8


@pytest.mark.parametrize('d', [10, 11, 100, 161])
def test_g_is_bounded_by_one_and_tv_by_the_ceiling_2d(d):
    rng = np.random.default_rng(100 + d)
    p = rng.uniform(-np.pi, np.pi, d + 1)
    x = np.cos(np.linspace(0, np.pi, 400))
    G = sensitivities(p, x)
    assert np.max(np.abs(G)) <= 1 + 1e-12
    for name, v in list_level_tv(G, 'imag').items():
        assert np.max(v) <= 2 * d + 1e-9, name


@pytest.mark.parametrize('d', [8, 40, 160])
def test_tv_reaches_the_ceiling_exactly_at_x0_for_even_degree_and_vanishes_for_odd(d):
    # structural fact: at x = 0 the circuit is an alternating product of X-type factors, so g_j alternates in sign
    rng = np.random.default_rng(d)
    even = rng.uniform(-np.pi, np.pi, d + 1)
    odd = rng.uniform(-np.pi, np.pi, d + 2)
    assert abs(tv_along_phases(sensitivities(even, np.array([0.0])))[0] - 2 * d) < 1e-9
    assert np.max(np.abs(sensitivities(odd, np.array([0.0])))) < 1e-12
    # at x = +-1 every g_j is the same number: zero variation
    assert tv_along_phases(sensitivities(even, np.array([1.0, -1.0]))).max() < 1e-12


def test_tv_of_a_hand_sequence():
    g = np.array([[0.0, 1.0, -1.0, -1.0, 0.5]])
    assert tv_along_phases(g)[0] == pytest.approx(1 + 2 + 0 + 1.5)
    gc = np.array([[0, 1j, 1j, 0]], dtype=complex)
    assert tv_along_phases(gc)[0] == pytest.approx(2.0)


def test_abel_summation_identity_and_bound():
    rng = np.random.default_rng(5)
    d = 90
    p = rng.uniform(-np.pi, np.pi, d + 1)
    x = np.cos(np.linspace(0, np.pi, 301))
    G = sensitivities(p, x)
    eps = rng.uniform(-1, 1, d + 1)
    S = np.cumsum(eps)
    lhs = G @ eps
    rhs = (G[:, :-1] - G[:, 1:]) @ S[:-1] + S[-1] * G[:, -1]
    assert np.max(np.abs(lhs - rhs)) < 1e-10
    bound = abel_bound_curve(G, tv_along_phases(G), eps)
    assert np.all(np.abs(lhs) <= bound + 1e-10)
    # same for a real part (the readout)
    Gr = G.imag
    assert np.all(np.abs(Gr @ eps) <= abel_bound_curve(Gr, tv_along_phases(Gr), eps) + 1e-10)


def test_first_order_prediction_matches_actual_for_small_errors():
    rng = np.random.default_rng(7)
    d = 120
    p = rng.uniform(-np.pi, np.pi, d + 1)
    x = np.cos(np.linspace(0, np.pi, 500))
    G = sensitivities(p, x)
    eps = rng.uniform(-1, 1, d + 1) * 1e-8
    _, a = evaluate_qsp(p, x)
    _, b = evaluate_qsp(p + eps, x)
    actual = b - a
    pred = first_order(G, eps)
    assert np.max(np.abs(actual - pred)) / np.max(np.abs(actual)) < 1e-6


def test_running_sum_stats_hand_values():
    # partial sums / h: 0.5, 0.9, -0.6, -0.4
    st = running_sum_stats(np.array([0.5, 0.4, -1.5, 0.2]) * 0.1, 0.1)
    assert st['s_max_over_h'] == pytest.approx(0.9)
    assert st['s_interior_max_over_h'] == pytest.approx(0.9)
    assert st['s_total_over_h'] == pytest.approx(0.4)
    st2 = running_sum_stats(np.array([0.1, 0.1, 0.1, 0.9]) * 0.1, 0.1)  # sums .1 .2 .3 1.2: last term is the max
    assert st2['s_max_over_h'] == pytest.approx(1.2) and st2['s_interior_max_over_h'] == pytest.approx(0.3)


# ---------------------------------------------------------------- 4.6: result files
needs_sens = pytest.mark.skipif(not (EXP / 'sensitivities.csv').exists(), reason='run run_sensitivities.py first')


@needs_sens
def test_sensitivities_csv_covers_six_lists_six_schemes_all_bits():
    rows = _rows(EXP / 'sensitivities.csv')
    lists = {(r['case_id'], r['solver']) for r in rows}
    assert lists == {('cosine_d0500', 'pyqsp'), ('cosine_d0160', 'python_qsppack'), ('sine_d0499', 'pyqsp'),
                     ('sine_d0161', 'python_qsppack'), ('sign_d0499', 'pyqsp'), ('sign_d0161', 'python_qsppack')}
    assert {r['scheme'] for r in rows} == {'nearest', 'corrected', 'sigma_delta', 'sym_corrected', 'sym_sigma_delta', 'dither'}
    assert {int(r['bits']) for r in rows} == {12, 16, 20, 24, 28, 32}
    assert len(rows) == 6 * 6 * (5 * 2 + 2) == 432  # 5 deterministic schemes x 2 designs + dither x 2 designs
    for r in rows:
        assert int(r['n']) in (1, 40, 60)


@needs_sens
def test_tv_ceiling_check_is_reported_for_each_list_and_respects_the_ceiling():
    rows = _rows(EXP / 'sensitivities_tv.csv')
    assert len(rows) == 6
    for r in rows:
        assert float(r['tv_g_max_over_ceiling']) <= 1 + 1e-9
        assert float(r['max_abs_g']) <= 1 + 1e-9
        assert float(r['ceiling']) == 2 * int(r['degree'])
        if int(r['degree']) % 2 == 0:
            assert float(r['tv_g_at_x0_over_ceiling']) == pytest.approx(1.0, abs=1e-9)
        else:
            assert float(r['tv_g_at_x0_over_ceiling']) == pytest.approx(0.0, abs=1e-9)


@needs_sens
def test_scheme_bounds_hold_on_every_recorded_realization():
    # running-sum bounds from new_schemes.py's docstring, checked on all chunk rows (every draw, every list)
    chunks = sorted((RES / 'sens_chunks').glob('*.json'))
    assert len(chunks) == 36
    tol = 1e-9
    for path in chunks:
        ch = json.loads(path.read_text(encoding='utf8'))
        for r in ch['rows']:
            if r['scheme'] == 'sigma_delta':
                assert r['s_max_over_h'] <= 0.5 + tol
            elif r['scheme'] == 'corrected':
                assert r['s_total_over_h'] <= 0.5 + tol
            elif r['scheme'] == 'sym_corrected':
                assert r['s_total_over_h'] <= 1 + tol
            elif r['scheme'] == 'sym_sigma_delta':
                assert r['s_total_over_h'] <= 1 + tol and r['s_max_over_h'] <= 1.5 + tol
            # the Abel bound is a bound on the first-order term: never below the first-order error
            assert r['m2_abel_bound'] >= r['m2_first_order'] * (1 - 1e-9)


@needs_sens
def test_nearest_m1_agrees_with_the_44_ensemble_up_to_grid_effects():
    ens = {(r['case_id'], r['solver'], int(r['bits'])): float(r['unitary_max_median'])
           for r in _rows(EXP / 'ensembles.csv') if r['scheme'] == 'nearest'}
    rows = [r for r in _rows(EXP / 'sensitivities.csv') if r['scheme'] == 'nearest' and r['design'] == 'h_ensemble']
    assert len(rows) == 36
    for r in rows:  # sensitivities use the 'standard' grid, 4.4 the 'fit' grid (0.8% max effect at 4.1/4.2)
        ref = ens[(r['case_id'], r['solver'], int(r['bits']))]
        assert float(r['m1_actual_median']) == pytest.approx(ref, rel=0.02)


# ---------------------------------------------------------------- 4.9: generation and bookkeeping
def _sweep_module():
    import run_fixed_degree_sweep as m
    return m


def test_target_with_tau_reproduces_library_coefficients_exactly():
    m = _sweep_module()
    for fam, d in (('cosine', 160), ('sine', 161), ('cosine', 320)):
        lib = json.loads((ROOT / f'data/phases/stage2/{fam}_d{d:04d}.json').read_text(encoding='utf8'))['target']
        t = m.target_with_tau(fam, d, lib['parameters']['tau'])
        assert np.array_equal(np.array(t['coefficients']), np.array(lib['coefficients']))
        assert t['target_scale'] == lib['target_scale'] and t['baseline_accuracy_goal'] == lib['baseline_accuracy_goal']


def test_job_specs_are_deterministic_unique_and_cover_all_degrees():
    m = _sweep_module()
    a, b = m.job_specs(), m.job_specs()
    assert [s['label'] for s in a] == [s['label'] for s in b]
    assert len({s['label'] for s in a}) == len(a)
    assert {(s['family'], s['degree']) for s in a} == {('cosine', 160), ('cosine', 320), ('sine', 161), ('sine', 321),
                                                      ('sign', 161), ('sign', 321)}
    libs = [s for s in a if s['kind'] == 'library']
    assert len(libs) == 6
    sweeps = {sw for s in a for sw in s['sweeps']}
    assert sweeps == {'tau', 'sign_per', 'sign_prod'}
    # seeds are distinct for every non-library (list, solver) and different from every library index
    idx = {m.list_index_for(s, sv) for s in a if s['kind'] != 'library' for sv in ('pyqsp', 'python_qsppack')}
    assert len(idx) == 2 * sum(s['kind'] != 'library' for s in a)
    assert all(i >= 1000 for i in idx)


def test_library_job_regenerates_the_stage2_phases_bit_for_bit():
    m = _sweep_module()
    spec = [s for s in m.job_specs() if s['label'] == 'cosine_d0160__library'][0]
    from qsp_finite_precision.stage2.library import generate_case
    case, _, _, _ = generate_case(m.build_job_target(spec))
    lib = json.loads((ROOT / 'data/phases/stage2/cosine_d0160.json').read_text(encoding='utf8'))
    assert np.array_equal(np.array(case['full_phases']), np.array(lib['full_phases']))
    assert np.array_equal(np.array(case['python_qsppack']['phases']), np.array(lib['python_qsppack']['phases']))


needs_sweep = pytest.mark.skipif(not (EXP / 'sweep_fixed_degree.csv').exists(), reason='run run_fixed_degree_sweep.py first')


@needs_sweep
def test_sweep_csv_shape_and_baseline_filter_is_consistent():
    rows = _rows(EXP / 'sweep_fixed_degree.csv')
    assert {(r['family'], int(r['degree'])) for r in rows} == {('cosine', 160), ('cosine', 320), ('sine', 161), ('sine', 321),
                                                              ('sign', 161), ('sign', 321)}
    assert {int(r['bits']) for r in rows} == {16, 32}
    assert {r['solver'] for r in rows} == {'pyqsp', 'python_qsppack'}
    assert all(int(r['n_draws']) == 40 for r in rows)
    for r in rows:
        meets = r['meets_baseline'] == 'True'
        ok = r['stage2_all_checks_passed'] == 'True' and float(r['baseline_application_error']) <= float(r['baseline_goal'])
        assert meets == ok
        assert float(r['m1_p10']) <= float(r['m1_median']) <= float(r['m1_p90'])
    # the filter is not vacuous: some lists pass and some are excluded
    flags = {r['meets_baseline'] for r in rows}
    assert flags == {'True', 'False'}


@needs_sweep
def test_library_points_of_the_sweep_equal_the_44_ensemble_nearest_medians():
    ens = {(r['case_id'], r['solver'], int(r['bits'])): float(r['unitary_max_median'])
           for r in _rows(EXP / 'ensembles.csv') if r['scheme'] == 'nearest'}
    lib = [r for r in _rows(EXP / 'sweep_fixed_degree.csv') if r['kind'] == 'library']
    assert len(lib) >= 6 * 2 * 2
    for r in lib:
        cid = f'{r["family"]}_d{int(r["degree"]):04d}'
        assert float(r['m1_median']) == pytest.approx(ens[(cid, r['solver'], int(r['bits']))], rel=1e-9)


@needs_sweep
def test_sign_prod_sweep_changes_only_the_application_domain_not_the_phases():
    # sign_gap_product moves gap = product/delta at fixed delta: coefficients and phases are bit-identical to the library
    # list, so the spread of its M1 medians is seed-to-seed noise of the 40-draw median, not a parameter effect.
    chunks = RES / 'sweep_chunks'
    for d in (161, 321):
        lib = json.loads((chunks / f'sign_d{d:04d}__library.json').read_text(encoding='utf8'))['solvers']
        for p in ('1.2', '1.4', '1.6', '1.8', '2.5', '3', '4', '6'):
            ch = json.loads((chunks / f'sign_d{d:04d}__prod_{p}.json').read_text(encoding='utf8'))
            for solver in lib:
                assert ch['solvers'][solver]['phases'] == lib[solver]['phases']
                assert ch['solvers'][solver]['list_index'] != lib[solver]['list_index']
            assert ch['parameters']['gap'] != json.loads((chunks / f'sign_d{d:04d}__library.json').read_text(encoding='utf8'))['parameters']['gap']


@needs_sweep
def test_sweep_reports_the_achieved_error_of_every_list_and_the_excluded_ones_really_exceed_the_goal():
    rows = _rows(EXP / 'sweep_fixed_degree.csv')
    for r in rows:
        assert float(r['baseline_application_error']) >= 0 and float(r['synthesis_error']) >= 0
        if r['meets_baseline'] != 'True':
            assert (r['stage2_all_checks_passed'] != 'True') or float(r['baseline_application_error']) > float(r['baseline_goal'])
    # every sweep has at least one excluded and one included list per family/degree
    for fam, d in (('cosine', 160), ('cosine', 320), ('sine', 161), ('sine', 321), ('sign', 161), ('sign', 321)):
        flags = {r['meets_baseline'] for r in rows if r['family'] == fam and int(r['degree']) == d}
        assert flags == {'True', 'False'}, (fam, d)
