"""Tests for revised Stage 4 items 4.1-4.3 (grid size, certified factor, palindrome flag)."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage4_revised'))
from revised_common import (certified_bounds, certified_factor, grid, lobatto_count,  # noqa: E402
                            palindrome_info)
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
from qsp_finite_precision.stage3 import quantize  # noqa: E402


@pytest.mark.parametrize('d', [0, 10, 20, 101, 102, 499, 500])
def test_grid_sizes(d):
    assert lobatto_count(d, 'standard') >= 10 * (d + 1)
    assert lobatto_count(d, 'fit') >= 33 * (d + 1)
    assert lobatto_count(d, 'old') == max(10 * d + 1, 1025)
    for mode in ('old', 'standard', 'fit'):
        x, mask, n = grid(d, mode)
        assert len(x) == n and x[0] == 1 and x[-1] == -1 and mask.all()
        # equispaced in theta
        np.testing.assert_allclose(np.diff(np.arccos(np.clip(x, -1, 1))), np.pi / (n - 1), atol=1e-6)


def test_grid_sign_gap_edges():
    x, mask, n = grid(499, 'standard', gap=0.0123456)
    assert len(x) == n + 2 and 0.0123456 in x and -0.0123456 in x
    np.testing.assert_array_equal(mask, np.abs(x) >= 0.0123456)


def test_old_grid_matches_first_pass_construction():
    d = 160
    x, _, _ = grid(d, 'old')
    np.testing.assert_array_equal(x, np.cos(np.linspace(0, np.pi, max(10 * d + 1, 1025))))


def test_certified_factor_values():
    # Prof. Hen's quoted values: N = 10m -> 1.186, N ~ 33m -> 1.05.
    m = 500
    assert certified_factor(m, 10 * m + 1) == pytest.approx(1 / (1 - np.pi / 20))
    assert round(certified_factor(m, 10 * m + 1), 3) == 1.186
    assert round(certified_factor(m, 33 * m + 1), 2) == 1.05
    assert certified_factor(0, 2) == 1.0
    with pytest.raises(ValueError):
        certified_factor(10, 10)  # m*pi/(2N) >= 1


def test_certified_bounds_application_not_smaller_than_quotient():
    g, a = certified_bounds(2.0, 1.0, 100, 1001)
    f = certified_factor(100, 1001)
    assert g == pytest.approx(2.0 * f)
    assert a >= 1.0 * f and a <= g


def test_certificate_dominates_dense_sampling():
    rng = np.random.default_rng(7)
    d = 40
    p = rng.normal(size=d + 1)
    q = p + rng.normal(scale=1e-3, size=d + 1)
    x, _, n = grid(d, 'old')
    u, a = evaluate_qsp(p, x); v, b = evaluate_qsp(q, x)
    sampled = np.abs(b - a).max()
    cert = sampled * certified_factor(d, n)
    xd = np.cos(np.linspace(0, np.pi, 200 * (d + 1)))
    _, ad = evaluate_qsp(p, xd); _, bd = evaluate_qsp(q, xd)
    dense = np.abs(bd - ad).max()
    assert sampled <= dense * (1 + 1e-12) <= cert


def test_palindrome_flag():
    assert palindrome_info([1, 2, 3, 2, 1]) == (True, 0.0)
    assert palindrome_info([5]) == (True, 0.0)
    ok, frac = palindrome_info([1, 2, 3, 4, 1])
    assert not ok and frac == pytest.approx(2 / 5)
    with pytest.raises(ValueError):
        palindrome_info([])


def test_nearest_rounding_keeps_palindrome_and_sigma_delta_can_break_it():
    rng = np.random.default_rng(3)
    half = rng.uniform(-np.pi, np.pi, 30)
    p = np.r_[half, rng.uniform(-1, 1), half[::-1]]
    words, _, _ = quantize(p, 12, 'nearest')
    assert palindrome_info(words)[0]
    words, _, _ = quantize(p, 12, 'sigma_delta')
    assert not palindrome_info(words)[0]
