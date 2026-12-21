"""Tests for revised Stage 4 item 4.7 (symmetric sum correction, symmetric sigma-delta, additive dithering)."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage4_revised'))
from ensemble_common import BITS, MASTER_SEED, ensemble_steps, quantize_step  # noqa: E402
from new_schemes import (N_DITHER, NEW_SCHEMES, dither_noise, dither_seed, error_stats,  # noqa: E402
                         quantize_new)
from revised_common import palindrome_info  # noqa: E402
from qsp_finite_precision.stage3 import quantize  # noqa: E402

EPS = 1e-9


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


def test_there_are_42_lists_and_all_are_palindromic():
    assert len(LISTS) == 42
    for _, _, p in LISTS:
        assert np.array_equal(p, p[::-1])


@pytest.mark.parametrize('scheme', ['sym_corrected', 'sym_sigma_delta'])
def test_symmetric_schemes_keep_palindrome_on_all_42_lists_all_bits_exact_and_random_h(scheme):
    for li, (cid, solver, p) in enumerate(LISTS):
        for bits in BITS:
            w, r, e = quantize_new(p, 2 * np.pi / 2 ** bits, scheme, modulus=1 << bits)
            assert palindrome_info(w)[0], (cid, solver, bits, 'exact')
            for _, _, h in ensemble_steps(li, bits, 5):
                k, r, e = quantize_new(p, h, scheme)
                assert palindrome_info(k)[0], (cid, solver, bits, h)
                assert np.array_equal(r, r[::-1])


def test_dither_does_not_keep_palindrome_in_general():
    # a negative control: independent dither breaks the palindrome on most lists (it is not claimed to keep it)
    broken = 0
    for li, (_, _, p) in enumerate(LISTS):
        if len(p) < 30:
            continue
        k, _, _ = quantize_new(p, 2 * np.pi / 2 ** 16, 'dither', dither_seed_value=dither_seed(MASTER_SEED, li, 16, 0, 1))
        broken += not palindrome_info(k)[0]
    assert broken >= 20


def test_sym_corrected_bounds_total_and_perphase():
    for li, (cid, solver, p) in enumerate(LISTS):
        for bits in BITS:
            for h in [2 * np.pi / 2 ** bits] + [s[2] for s in ensemble_steps(li, bits, 4)]:
                k, r, e = quantize_new(p, h, 'sym_corrected')
                u = e / h
                near = np.floor(np.remainder(p, 2 * np.pi) / h + 0.5)
                c = int(k[0] - near[0])
                assert k[-1] - near[-1] == c  # the same correction on both ends
                np.testing.assert_array_equal(k[1:-1], near[1:-1])  # interior = nearest
                assert np.all(np.abs(u[1:-1]) <= 0.5 + EPS)
                assert abs(u[0]) <= 0.5 + abs(c) + EPS and abs(u[-1]) <= 0.5 + abs(c) + EPS
                assert abs(u.sum()) <= 1.0 + EPS


def test_sym_sigma_delta_bounds():
    for li, (cid, solver, p) in enumerate(LISTS):
        for bits in BITS:
            for h in [2 * np.pi / 2 ** bits] + [s[2] for s in ensemble_steps(li, bits, 4)]:
                k, r, e = quantize_new(p, h, 'sym_sigma_delta')
                u = e / h
                m = (len(p) + 1) // 2
                assert np.all(np.abs(u) <= 1.0 + EPS)
                assert np.max(np.abs(np.cumsum(u[:m]))) <= 0.5 + EPS      # half list: usual sigma-delta bound
                st = error_stats(e, h)
                assert st['abs_total'] <= 1.0 + EPS                       # total
                assert st['max_abs_running'] <= 1.5 + EPS                 # any prefix after mirroring


def test_sym_sigma_delta_rejects_non_palindromic_input():
    with pytest.raises(ValueError):
        quantize_new(np.array([0.1, 0.5, 0.9]), 0.01, 'sym_sigma_delta')


def test_dither_bounds_determinism_and_seeds():
    p = LISTS[13][2]
    h = 2 * np.pi / 2 ** 12
    s = dither_seed(MASTER_SEED, 13, 12, 7, 1)
    a = quantize_new(p, h, 'dither', dither_seed_value=s)
    b = quantize_new(p, h, 'dither', dither_seed_value=s)
    np.testing.assert_array_equal(a[0], b[0])
    assert np.all(np.abs(a[2] / h) <= 1.0 + EPS)
    with pytest.raises(ValueError):
        quantize_new(p, h, 'dither')
    # all dither seeds distinct over every list, bit depth, realization and design
    seeds = {dither_seed(MASTER_SEED, li, bits, r, d) for li in range(len(LISTS)) for bits in BITS
             for r in range(N_DITHER) for d in (1, 2)}
    assert len(seeds) == len(LISTS) * len(BITS) * N_DITHER * 2
    u = dither_noise(s, 100000)
    assert u.min() >= -0.5 and u.max() < 0.5 and abs(u.mean()) < 0.01


def test_dither_is_zero_mean_per_phase():
    # averaged over many realizations the per-phase error is ~0 (unbiased), unlike nearest rounding
    p = LISTS[12][2]
    h = 2 * np.pi / 2 ** 12
    errs = np.array([quantize_new(p, h, 'dither', dither_seed_value=1000 + i)[2] / h for i in range(4000)])
    assert np.abs(errs.mean(axis=0)).max() < 0.06  # ~ 4 sigma of 0.41/sqrt(4000) = 0.0065 is 0.026; loose
    nearest_bias = np.abs(quantize_step(p, h, 'nearest')[2] / h).max()
    assert nearest_bias > 0.2


def test_exact_binary_grids_reproduce_stage3_for_nearest_only():
    n_diff = {s: 0 for s in NEW_SCHEMES}
    for li, (cid, solver, p) in enumerate(LISTS):
        for bits in BITS:
            h = 2 * np.pi / 2 ** bits
            w_n, r_n, _ = quantize_step(p, h, 'nearest', modulus=1 << bits)
            w3, r3, _ = quantize(p, bits, 'nearest')
            np.testing.assert_array_equal(w_n, w3)
            np.testing.assert_array_equal(r_n, r3)
            # the new schemes are NOT Stage 3 schemes: compare with the Stage 3 words of their nearest parent
            ws, _, _ = quantize_new(p, h, 'sym_corrected', modulus=1 << bits)
            wd, _, _ = quantize_new(p, h, 'sym_sigma_delta', modulus=1 << bits)
            wz, _, _ = quantize_new(p, h, 'dither', modulus=1 << bits,
                                    dither_seed_value=dither_seed(MASTER_SEED, li, bits, 0, 2))
            for name, w in (('sym_corrected', ws), ('sym_sigma_delta', wd), ('dither', wz)):
                n_diff[name] += int(not np.array_equal(w, w3))
    n = len(LISTS) * len(BITS)
    # none of them is claimed to reproduce Stage 3 words; they differ from nearest on most configurations
    assert all(v > n // 2 for v in n_diff.values()), n_diff


def test_modulus_path_equals_nonreduced_path_modulo_2pi():
    p = LISTS[20][2]
    bits = 16
    h = 2 * np.pi / 2 ** bits
    for scheme in ('sym_corrected', 'sym_sigma_delta'):
        w, r, _ = quantize_new(p, h, scheme, modulus=1 << bits)
        k, r2, _ = quantize_new(p, h, scheme)
        np.testing.assert_array_equal(w, np.mod(k, 1 << bits))
