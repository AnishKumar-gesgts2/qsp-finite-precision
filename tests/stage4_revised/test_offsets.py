"""Tests for revised Stage 4 item 4.10 (offset representations): evaluators, convention conversions, rounding, fits."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage4_revised'))
sys.path.insert(0, str(ROOT / 'src'))
from offsets_common import (CONV_SPECS, GENERIC_C, N_SEEDS, NAMED_OFFSETS, all_offsets, gqsp_eval,  # noqa: E402
                            gqsp_to_wx_unitary, m1_su2, opnorm2x2, refl_shift, refl_to_wx, refl_unitary, round_grid,
                            seed_fractions, spec_h, su2_eval, su2_matrix, worst_case, wx_to_gqsp, wx_to_refl,
                            wz_unitary, grid_specs)
import offsets_lists as OL  # noqa: E402
import fit_offsets as FO  # noqa: E402
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402

N = 1000
TH = np.pi * np.arange(N + 1) / N
X, S = np.cos(TH), np.sin(TH)
H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
LIBS = {r['list_id']: r for r in OL.library_records()}


def _lists():
    ids = ['lib_pyqsp:cosine_d0040', 'lib_pyqsp:sign_d0161', 'lib_qsppack:sine_d0081', 'lib_qsppack:sign_d0041']
    return [(i, LIBS[i]['phases']) for i in ids]


def _random_phases(seed, n):
    rng = np.random.default_rng(seed)
    p = rng.uniform(-3, 3, size=n)
    p[::7] = 0.0                       # exact zeros (|sin| = 0) and exact +-pi/2 (cos = 0)
    p[3::11] = np.pi / 2
    p[5::13] = -np.pi / 2
    return p


def test_su2_evaluator_matches_library_evaluator():
    for _, p in _lists():
        U, _ = evaluate_qsp(p, X)
        a, b = su2_eval(p, X)
        assert np.max(np.abs(su2_matrix(a, b) - U)) < 1e-9  # library uses sqrt(1-x^2): looser near x = +-1
        assert np.max(np.abs(su2_matrix(*su2_eval(p, X, S)) - U)) < 1e-9


def test_m1_su2_is_the_operator_norm():
    rng = np.random.default_rng(3)
    for _, p in _lists():
        q = p + rng.normal(size=len(p)) * 1e-3
        U, _ = evaluate_qsp(p, X)
        V, _ = evaluate_qsp(q, X)
        ref = np.linalg.norm(V - U, ord=2, axis=(1, 2))
        a0, b0 = su2_eval(p, X)
        a, b = su2_eval(q, X)
        assert np.max(np.abs(m1_su2(a, b, a0, b0) - ref)) < 1e-12


def test_opnorm2x2_matches_svd():
    rng = np.random.default_rng(4)
    M = rng.normal(size=(50, 2, 2)) + 1j * rng.normal(size=(50, 2, 2))
    ref = np.linalg.norm(M, ord=2, axis=(1, 2))
    got = opnorm2x2(M[:, 0, 0], M[:, 0, 1], M[:, 1, 0], M[:, 1, 1])
    assert np.max(np.abs(got - ref)) < 1e-12


@pytest.mark.parametrize('which', ['library', 'random'])
def test_wz_convention_is_h_conjugation_with_same_phases(which):
    cases = _lists() if which == 'library' else [('rand', _random_phases(1, 30))]
    for _, p in cases:
        U = su2_matrix(*su2_eval(p, X, S))
        assert np.max(np.abs(wz_unitary(p, X, S) - H @ U @ H)) <= 1e-12
        # the library polynomial U00 is the <+|U_wz|+> amplitude of the same phases
        Uz = wz_unitary(p, X, S)
        plus = 0.5 * (Uz[:, 0, 0] + Uz[:, 0, 1] + Uz[:, 1, 0] + Uz[:, 1, 1])
        assert np.max(np.abs(plus - U[:, 0, 0])) <= 1e-12


@pytest.mark.parametrize('which', ['library', 'random'])
def test_reflection_conversion_reproduces_the_circuit(which):
    cases = _lists() if which == 'library' else [('rand', _random_phases(2, 30))]
    for _, p in cases:
        d = len(p) - 1
        U = su2_matrix(*su2_eval(p, X, S))
        q = wx_to_refl(p)
        assert np.max(np.abs(refl_to_wx(q) - p)) <= 1e-15
        assert np.max(np.abs(refl_unitary(q, X, S) - (-1j) ** d * U)) <= 1e-12
        assert abs(q[0] - (p[0] - np.pi / 4)) < 1e-15 and abs(q[1] - (p[1] - np.pi / 2)) < 1e-15
        assert np.allclose(refl_shift(len(p))[1:-1], np.pi / 2)


@pytest.mark.parametrize('which', ['library', 'random'])
def test_gqsp_conversion_reproduces_the_circuit(which):
    cases = _lists() if which == 'library' else [('rand', _random_phases(5, 41)), ('rand2', _random_phases(6, 12))]
    for _, p in cases:
        U = su2_matrix(*su2_eval(p, X, S))
        g = wx_to_gqsp(p)
        assert np.max(np.abs(gqsp_to_wx_unitary(g, N) - U)) <= 1e-12
        assert np.all((g['theta'] >= 0) & (g['theta'] <= np.pi / 2 + 1e-15))
        allowed = np.array([0.0, np.pi / 2, np.pi, -np.pi / 2])
        assert np.all(np.min(np.abs(g['phig'][:, None] - allowed[None, :]), axis=1) < 1e-15)
        assert min(abs(g['lam'] - a) for a in allowed) < 1e-15


def test_gqsp_first_order_sign_maps_theta_error_to_phase_error():
    p = _lists()[0][1]
    g = wx_to_gqsp(p)
    eps = 1e-7
    up = np.arctan2(np.abs(np.sin(p + eps)), np.abs(np.cos(p + eps)))
    assert np.allclose((up - g['theta']) / eps, g['sign'], atol=1e-5)


def test_round_grid_error_bounds_and_inverse():
    rng = np.random.default_rng(7)
    v = rng.uniform(-3, 3, size=2000)
    for h in (1e-3, 1e-5, 2.0 ** -10, np.pi * 1e-3, 2 * np.pi / 2 ** 12):
        for c in (0.0, np.pi / 8, np.pi / 4, np.pi / 3, GENERIC_C, 0.3 * h):
            q = round_grid(v, h, c)
            assert np.max(np.abs(q - v)) <= h / 2 * (1 + 1e-9) + 1e-15
            cells = (q + c) / h
            assert np.max(np.abs(cells - np.rint(cells))) < 1e-6 * max(1.0, np.abs(cells).max() / 1e6)
    # offset 0 on a dyadic grid is exact rounding to a multiple of h
    q = round_grid(v, 2.0 ** -10, 0.0)
    assert np.all(q * 2.0 ** 10 == np.rint(q * 2.0 ** 10))


def test_offset_ensemble_is_seeded_and_covers_the_cell():
    u = seed_fractions()
    assert len(u) == N_SEEDS >= 10 and np.array_equal(u, seed_fractions())
    assert np.all((u >= 0) & (u < 1)) and len(set(u)) == len(u)
    offs = all_offsets(1e-3)
    assert [o[1] for o in offs[:5]] == ['0', 'pi/8', 'pi/4', 'pi/3', 'generic']
    assert all(o[0] == 'seed' and 0 <= o[2] < 1e-3 for o in offs[5:]) and len(offs) == 5 + N_SEEDS
    assert dict((n, c) for n, c in NAMED_OFFSETS)['pi/4'] == np.pi / 4


def test_x1_coherent_bias_diagnostic():
    """At x = 1 W = I, so U(1) = D(sum p) and M1(1) = 2 |sin(sum(delta) / 2)| exactly."""
    p = LIBS['lib_pyqsp:sign_d0161']['phases']
    x = np.array([1.0])
    a0, b0 = su2_eval(p, x)
    for h, c in ((1e-3, np.pi / 4), (1e-2, 0.0), (2.0 ** -9, GENERIC_C)):
        q = round_grid(p, h, c)
        a, b = su2_eval(q, x)
        assert abs(m1_su2(a, b, a0, b0)[0] - 2 * abs(np.sin(np.sum(q - p) / 2))) < 1e-12


def test_pi4_first_look_is_reproduced_by_the_fast_evaluator():
    """Sign d = 499, pyqsp, 3 decimals, offset pi/4: M1/worst = 0.2701 in results/stage4_revised/pi4_offset.csv."""
    path = ROOT / 'results/stage4_revised/pi4_offset.csv'
    if not path.exists():
        pytest.skip('first-look CSV not present')
    from offsets_common import grid, INTERIOR
    rec = LIBS['lib_pyqsp:sign_d0499']
    p = rec['phases']
    x, _, n = grid(499, 'fit', None)
    a0, b0 = su2_eval(p, x)
    q = round_grid(p, 1e-3, np.pi / 4)
    a, b = su2_eval(q, x)
    mine = m1_su2(a, b, a0, b0).max() / worst_case(499, 1e-3)
    rows = [r for r in csv.DictReader(open(path, encoding='utf8'))
            if r['case_id'] == 'sign_d0499' and r['solver'] == 'pyqsp' and r['decimals'] == '3' and r['offset'] == 'pi/4']
    assert len(rows) == 1
    assert abs(mine - float(rows[0]['M1_over_worst'])) < 1e-10
    assert abs(mine - 0.27) < 0.005


def test_process_list_row_invariants():
    import run_offsets as RO
    rows = RO.process_list('lib_pyqsp:cosine_d0010')
    convs = {}
    for r in rows:
        convs.setdefault(r['convention'], 0)
        convs[r['convention']] += 1
        assert r['M1'] >= 0 and r['M1_certified'] >= r['M1'] >= r['M1_x1'] - 1e-15
        if r['convention'] in ('wx', 'refl', 'gqsp_theta'):
            assert r['max_abs_delta'] <= r['h'] / 2 * (1 + 1e-9) + 1e-12
            assert r['M1'] <= r['sum_abs_delta'] + 1e-9      # ||U_hat - U|| <= sum |delta_j|
        if r['convention'] in ('wx', 'refl'):
            assert abs(r['M1_x1'] - 2 * abs(np.sin(r['sum_delta'] / 2))) < 1e-9
    assert set(convs) == {'wx', 'refl', 'gqsp_theta', 'gqsp_full'}
    n_off = 5 + N_SEEDS
    assert convs['wx'] == n_off * (len(grid_specs()) + 8)
    assert convs['refl'] == convs['gqsp_theta'] == convs['gqsp_full'] == n_off * len(CONV_SPECS)
    # offset 0 on a binary turn grid containing pi/4 and pi/2 leaves the refl list on the same grid as the wx list
    wx = {(r['rep'], r['param'], r['offset_name']): r for r in rows if r['convention'] == 'wx'}
    rf = {(r['rep'], r['param'], r['offset_name']): r for r in rows if r['convention'] == 'refl'}
    for b in (10, 14):
        a, c = wx[('turn', b, '0')], rf[('turn', b, '0')]
        assert abs(a['M1'] - c['M1']) < 1e-9, 'pi/4 and pi/2 are on the turn grid, so reflection rounding equals Wx rounding'


def test_fit_recovers_known_exponents_and_bootstrap_interval():
    degs = np.array([20, 40, 80, 160, 320, 500], dtype=float)
    logd = np.log(degs)
    rng = np.random.default_rng(11)
    for alpha in (0.5, 1.0):
        M = 1e-3 * degs[:, None] ** alpha * np.exp(rng.normal(scale=0.05, size=(6, 16)))
        s, a, se = FO.ols(logd, np.log(np.median(M, axis=1)))
        assert abs(s - alpha) < 0.05
        bs = FO.boot_slopes(M, logd, np.random.default_rng(12), B=500)
        lo, hi = np.quantile(bs, [0.025, 0.975])
        assert lo < alpha < hi and hi - lo < 0.2
    ok, why = FO.validity(np.array([1e-14] * 6), list(range(6)))
    assert not ok and 'floor' in why
    ok, _ = FO.validity(np.array([0.9] * 6), list(range(6)))
    assert not ok


def test_derived_lists_and_sweep_outputs_cover_every_family():
    path = ROOT / 'results/stage4_revised/offsets_sweep.csv'
    if not path.exists():
        pytest.skip('sweep CSV not generated yet')
    seen = set()
    with open(path, newline='', encoding='utf8') as f:
        for r in csv.DictReader(f):
            seen.add((r['source'], r['convention'], r['rep']))
            assert np.isfinite(float(r['M1']))
    for src in ('lib_pyqsp', 'lib_qsppack', 'laurent', 'single', 'padded', 'lowamp', 'narrow'):
        for rep in ('dec_rad', 'dec_pi', 'fix_rad', 'turn'):
            assert (src, 'wx', rep) in seen, (src, rep)
    for conv in ('refl', 'gqsp_theta', 'gqsp_full'):
        assert ('lib_pyqsp', conv, 'dec_rad') in seen
    chk = json.loads((ROOT / 'results/stage4_revised/offsets_conversion_check.json').read_text(encoding='utf8'))
    assert chk['all_within_1e-12']
