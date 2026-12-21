"""Tests for revised Stage 4 item 4.5 (half-list, mirror and covariance-ratio correlations)."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage4_revised'))
sys.path.insert(0, str(ROOT / 'src'))
from correlation_common import (half_list, masked_lag_correlation, mirror_correlation, mirror_equal_fraction,  # noqa: E402
                                near_zero_mask, sensitivities, variance_ratio_terms, lag_summary)
from ensemble_common import BITS, ensemble_steps, quantize_step  # noqa: E402
from qsp_finite_precision.stage1.forward import evaluate_qsp  # noqa: E402
from qsp_finite_precision.stage4_correlations import autocorrelation  # noqa: E402


def _lists():
    manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text(encoding='utf8'))
    out = []
    for e in manifest['cases']:
        case = json.loads((ROOT / e['file']).read_text(encoding='utf8'))
        for s in ('pyqsp', 'python_qsppack'):
            p = case['full_phases'] if s == 'pyqsp' else case['python_qsppack']['phases']
            out.append((e['case_id'], s, np.array(p)))
    return out


LISTS = _lists()


def _palindrome(rng, d):
    half = rng.uniform(-np.pi, np.pi, d // 2 + 1)
    return np.r_[half, half[: (d + 1) // 2][::-1]]


@pytest.mark.parametrize('d', [10, 11, 160, 499, 500])
def test_mirror_correlation_exactly_one_nearest_synthetic_palindrome(d):
    rng = np.random.default_rng(d)
    p = _palindrome(rng, d)
    assert np.array_equal(p, p[::-1])
    for bits in (12, 16, 32):
        for h in (2 * np.pi / 2 ** bits, 1.37 * np.pi / 2 ** bits):
            r = quantize_step(p, h, 'nearest', (1 << bits) if h == 2 * np.pi / 2 ** bits else None)[2] / h
            assert mirror_correlation(r) == 1.0
            assert mirror_equal_fraction(r) == 1.0


def test_mirror_correlation_not_one_for_generic_list():
    p = np.random.default_rng(1).uniform(-np.pi, np.pi, 301)
    r = quantize_step(p, 2 * np.pi / 2 ** 16, 'nearest', 1 << 16)[2] / (2 * np.pi / 2 ** 16)
    assert abs(mirror_correlation(r)) < 0.3


def test_mirror_correlation_exactly_one_nearest_every_library_list():
    for li, (cid, solver, p) in enumerate(LISTS):
        assert np.array_equal(p, p[::-1]), (cid, solver)
        for bits in BITS:
            h = 2 * np.pi / 2 ** bits
            r = quantize_step(p, h, 'nearest', 1 << bits)[2] / h
            assert mirror_correlation(r) == 1.0, (cid, solver, bits)
            assert mirror_correlation(r, ~near_zero_mask(p, h)) in (1.0,) or np.isnan(
                mirror_correlation(r, ~near_zero_mask(p, h)))
            for _, _, hd in ensemble_steps(li, bits, 3):
                rd = quantize_step(p, hd, 'nearest')[2] / hd
                assert mirror_correlation(rd) == 1.0, (cid, solver, bits)


def test_half_list_and_masked_lag_match_unmasked():
    rng = np.random.default_rng(7)
    for n in (11, 12, 200, 501):
        r = rng.normal(size=n)
        assert half_list(r).size == (n - 1) // 2 + 1
        a, _ = autocorrelation(r)
        m = masked_lag_correlation(r, np.ones(n, bool), 10)
        np.testing.assert_allclose(m, a[:11], rtol=0, atol=1e-13)
        assert lag_summary(r)['lag1'] == pytest.approx(a[1], abs=1e-15)


def test_near_zero_phases_round_to_word_zero_with_error_minus_phi_on_binary_grid():
    bits = 12; h = 2 * np.pi / 2 ** bits
    p = np.array([0.3 * h, -0.4 * h, 0.49 * h, 2 * np.pi - 0.2 * h, 0.51 * h, 1.0])
    nz = near_zero_mask(p, h)
    assert nz.tolist() == [True, True, True, True, False, False]
    words, _, err = quantize_step(p, h, 'nearest', 1 << bits)
    assert np.all(words[nz] == 0)
    signed = np.array([0.3 * h, -0.4 * h, 0.49 * h, -0.2 * h])
    np.testing.assert_allclose(err[nz], -signed, rtol=0, atol=1e-15)


def test_sensitivities_match_finite_differences_and_stage4_profile():
    sys.path.insert(0, str(ROOT / 'experiments/stage4'))
    from sensitivity_precision import profile
    cid, s, p = [t for t in LISTS if t[0] == 'sign_d0081' and t[1] == 'pyqsp'][0]
    x = np.array([-0.9, -0.2, 0.05, 0.6, 1.0])
    G = sensitivities(p, x)
    for i, xx in enumerate(x):
        np.testing.assert_allclose(G[i], profile(p, xx), rtol=0, atol=1e-12)
    eps = 1e-6
    for j in (0, 17, 40, 81):
        a = p.copy(); a[j] += eps; b = p.copy(); b[j] -= eps
        fd = (evaluate_qsp(a, x)[1] - evaluate_qsp(b, x)[1]) / (2 * eps)
        np.testing.assert_allclose(G[:, j], fd, rtol=0, atol=1e-8)
    # palindromic list -> mirror-symmetric sensitivities
    np.testing.assert_allclose(G, G[:, ::-1], rtol=0, atol=1e-12)


def test_variance_ratio_identity_and_perfect_mirror_pairing():
    rng = np.random.default_rng(3)
    for m in (12, 13):  # odd d (m even): every phase paired; even d: middle unpaired
        g = rng.normal(size=(4, m // 2 + m % 2))
        G = np.c_[g, g[:, : m // 2][:, ::-1]]
        I = np.eye(m) / 12
        full, dg, mir = variance_ratio_terms(G, I)
        np.testing.assert_allclose(full / dg, 1.0, atol=1e-14)
        S = I + np.fliplr(np.eye(m)) / 12
        if m % 2:
            S[m // 2, m // 2] = 1 / 12
        full, dg, mir = variance_ratio_terms(G, S)
        np.testing.assert_allclose(full, mir, rtol=1e-13)
        if m % 2 == 0:
            np.testing.assert_allclose(full / dg, 2.0, rtol=1e-13)
        else:
            assert np.all(full / dg < 2.0) and np.all(full / dg > 1.0)


def test_outputs_written_and_consistent():
    rows = list(csv.DictReader((ROOT / 'experiments/stage4_revised/correlations.csv').open(encoding='utf8')))
    assert len(rows) == 756
    for r in rows:
        if r['scheme'] == 'nearest':
            assert float(r['mirror_corr_exact_grid']) == 1.0
            assert float(r['mirror_corr_p10']) == 1.0
    cov = list(csv.DictReader((ROOT / 'experiments/stage4_revised/covariance_ratios.csv').open(encoding='utf8')))
    assert len(cov) == 6 * 6 * 3
    assert all(int(r['n_draws']) == 400 for r in cov)
