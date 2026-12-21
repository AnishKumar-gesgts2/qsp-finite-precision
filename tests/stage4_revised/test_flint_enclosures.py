"""Tests for revised Stage 4 item 4.8 (python-flint ball-arithmetic enclosures)."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

flint = pytest.importorskip('flint')
from flint import arb, ctx  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage4_revised'))
sys.path.insert(0, str(ROOT / 'src'))
import flint_enclosures as fe  # noqa: E402
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
from qsp_finite_precision.stage3 import quantize  # noqa: E402


def _float_error_curve(p, q, x):
    u0, _ = evaluate_qsp(p, x)
    u1, _ = evaluate_qsp(q, x)
    return np.linalg.norm(u1 - u0, ord=2, axis=(-2, -1))


@pytest.mark.parametrize('d', [3, 12, 40])
def test_first_row_formula_matches_full_matrix_operator_norm(d):
    """sqrt(|da|^2+|db|^2) of the first rows equals the spectral norm of the full difference matrix."""
    rng = np.random.default_rng(d)
    p = rng.uniform(-np.pi, np.pi, d + 1)
    q = p + rng.uniform(-1e-3, 1e-3, d + 1)
    prec = fe.precision_for_degree(d)
    bt, rt = (fe.cis_table(a) for a in (p, q))
    ctx.prec = prec
    for x in (-1.0, -0.7, 0.0, 0.3, 0.99, 1.0):
        ball = fe.pointwise_ball(p, q, x, prec)
        want = _float_error_curve(p, q, np.array([x]))[0]
        assert abs(float(ball.mid()) - want) < 1e-12
        assert float(ball.rad()) < 1e-25


def test_known_case_d1_is_enclosed_exactly():
    """d = 1: E(x)^2 = x^2 |e^{iS'}-e^{iS}|^2 + (1-x^2) |e^{iT'}-e^{iT}|^2, S = p0+p1, T = p0-p1, so
    sup_x E = 2*max(|sin(dS/2)|, |sin(dT/2)|). The certified bound must enclose it and stay close."""
    p = np.array([0.7, -0.4]); q = np.array([0.7 + 3e-3, -0.4 - 1e-3])
    dS, dT = (q[0] + q[1]) - (p[0] + p[1]), (q[0] - q[1]) - (p[0] - p[1])
    ctx.prec = 200
    exact = 2 * max(abs((arb(dS) / 2).sin()), abs((arb(dT) / 2).sin()))
    res = fe.certify(p, q, N=400, prec=200)
    assert res['certified'] >= exact                    # enclosed from above
    assert float(res['certified'] / exact) < 1.01       # tight: only the Bernstein factor (N=400, m=1) is lost
    assert float(res['grid_upper']) <= float(exact.upper()) * (1 + 1e-12)   # node maximum cannot exceed the sup
    # the maximum is reached at x = 0 or x = +-1, which are nodes (N even)
    assert float(res['grid_upper'].lower()) <= float(exact.upper())


def test_identical_lists_give_zero_error_ball():
    p = np.linspace(-1, 1, 9)
    res = fe.certify(p, p.copy(), N=80, prec=128)
    assert float(res['certified_float']) < 1e-30


@pytest.mark.parametrize('d,bits,scheme', [(20, 16, 'nearest'), (40, 12, 'sigma_delta'), (60, 16, 'corrected')])
def test_certified_bounds_dense_sampling_and_is_not_wildly_loose(d, bits, scheme):
    rng = np.random.default_rng(100 + d)
    p = rng.uniform(-np.pi, np.pi, d + 1)
    _, q, _ = quantize(p, bits, scheme)
    N = 33 * (d + 1)
    res = fe.certify(p, q, N=N)
    dense = _float_error_curve(p, q, np.cos(np.linspace(0, np.pi, 20 * N + 1)))
    assert res['certified_float'] >= dense.max()
    assert res['certified_float'] <= dense.max() * 1.07     # about the Bernstein factor 1/(1 - d*pi/(2N)) = 1.05
    assert float(res['rad_max']) < 1e-20


def test_bernstein_factor_matches_revised_common_and_rejects_coarse_grid():
    from revised_common import certified_factor
    for m, n_points in ((500, 33 * 501 + 1), (320, 33 * 321 + 1), (40, 1025)):
        f = fe.bernstein_factor_upper(m, n_points - 1, 128)
        assert float(f) == pytest.approx(certified_factor(m, n_points), rel=1e-12)
    with pytest.raises(ValueError):
        fe.bernstein_factor_upper(500, 700, 128)


def test_precision_rule_covers_ball_growth():
    """Worst-case growth is sqrt(2)^d; a 128-bit ball at d=499 would be useless, the chosen precision is not."""
    d = 499
    p = np.random.default_rng(1).uniform(-np.pi, np.pi, d + 1)
    q = p + 1e-8
    for prec, ok in ((128, False), (fe.precision_for_degree(d), True)):
        ball = fe.pointwise_ball(p, q, np.cos(np.pi / 4), prec)
        assert (float(ball.rad()) < 1e-18) is ok


def test_chunk_digest_changes_with_inputs():
    a = np.arange(5.0)
    assert fe.digest([a], 10, 128) == fe.digest([a.copy()], 10, 128)
    assert fe.digest([a], 10, 128) != fe.digest([a], 11, 128)
    assert fe.digest([a], 10, 128) != fe.digest([a + 1e-16 * 0 + np.r_[0, 0, 0, 0, 1e-12]], 10, 128)


def test_lists_and_configs_cover_requirements():
    lists = fe.load_lists()
    assert len(lists) == 12 and {c.split('_d')[0] for c, _ in lists} == {'cosine', 'sine', 'sign'}
    assert all(int(c.split('_d')[1]) >= 320 for c, _ in lists)
    cfgs = fe.configs()
    for bits in (16, 32):
        assert {s for b, s, _ in cfgs if b == bits} == set(fe.ALL_SCHEMES)
    assert {b for b, s, _ in cfgs if s == 'nearest'} == {12, 16, 20, 24, 28, 32}


OUTPUT = ROOT / 'results/stage4_revised/flint_enclosures.csv'


@pytest.mark.skipif(not OUTPUT.exists(), reason='run flint_enclosures.py first')
def test_output_csv_complete_and_certified_dominates_sampled():
    rows = list(csv.DictReader(OUTPUT.open(encoding='utf8')))
    for col in ('list', 'd', 'bits', 'scheme', 'sampled_max', 'certified_upper_bound', 'ball_radius',
                'precision_bits_used', 'runtime_s'):
        assert col in rows[0]
    keys = {(r['list'], int(r['bits']), r['scheme']) for r in rows}
    assert len(keys) == len(rows)
    for case_id, solver in fe.load_lists():
        for bits in (16, 32):
            for scheme in fe.ALL_SCHEMES:
                assert (f'{case_id}_{solver}', bits, scheme) in keys
        for bits in (12, 16, 20, 24, 28, 32):
            assert (f'{case_id}_{solver}', bits, 'nearest') in keys
    for r in rows:
        assert float(r['certified_upper_bound']) >= float(r['sampled_max'])
        assert float(r['certified_upper_bound']) >= float(r['first_pass_sampled_max'])
        assert float(r['ball_radius']) < 1e-18
        assert 1.0 < float(r['certified_over_sampled']) < 1.06


CROSS = ROOT / 'results/stage4_revised/flint_mpmath_crosscheck.csv'


@pytest.mark.skipif(not CROSS.exists(), reason='run flint_enclosures.py crosscheck first')
def test_crosscheck_with_first_pass_mpmath_d499_d500():
    rows = list(csv.DictReader(CROSS.open(encoding='utf8')))
    assert rows and {r['id'].split('_d')[1][:4] for r in rows} == {'0499', '0500'}
    assert all(r['mp70_within_ball_plus_1e_55'] == 'True' for r in rows)
    assert max(float(r['abs_diff_vs_mp70']) for r in rows) < 1e-55
    assert max(float(r['abs_diff_vs_mp40']) for r in rows) < 1e-35
    # certified bounds exist only for the configurations in flint_enclosures.csv (28-bit nearest, not the
    # 28-bit corrected / sigma-delta); where one exists it must dominate the enclosed pointwise value
    flags = [r['certified_ge_point_value'] for r in rows]
    assert set(flags) <= {'True', 'not_applicable'} and flags.count('True') >= 40
