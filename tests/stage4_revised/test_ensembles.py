"""Tests for revised Stage 4 item 4.4 (grid-step ensemble generator)."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage4_revised'))
from ensemble_common import (BITS, SCHEMES, N_DRAWS, draw_seed, ensemble_steps, octave,  # noqa: E402
                             quantize_step)
from qsp_finite_precision.stage3 import quantize  # noqa: E402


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


def test_forty_draws_and_all_in_octave():
    assert N_DRAWS == 40
    for li in range(len(LISTS)):
        for bits in BITS:
            lo, hi = octave(bits)
            steps = ensemble_steps(li, bits)
            assert len(steps) == 40
            hs = np.array([h for _, _, h in steps])
            assert np.all(hs >= lo) and np.all(hs <= hi)


def test_deterministic_and_distinct_seeds():
    a = ensemble_steps(3, 16); b = ensemble_steps(3, 16)
    assert a == b
    seeds = {draw_seed(li, bits, k) for li in range(len(LISTS)) for bits in BITS for k in range(N_DRAWS)}
    assert len(seeds) == len(LISTS) * len(BITS) * N_DRAWS


def test_log_uniform_spread():
    # pooled log2(h / lower end) over many draws should be roughly uniform on [0, 1]
    u = np.array([np.log2(h / octave(b)[0]) for li in range(len(LISTS)) for b in BITS
                  for _, _, h in ensemble_steps(li, b)])
    assert abs(u.mean() - 0.5) < 0.02 and u.min() < 0.01 and u.max() > 0.99


@pytest.mark.parametrize('scheme', SCHEMES)
def test_exact_binary_grids_reproduce_stage3_bit_for_bit(scheme):
    for case_id, solver, p in LISTS:
        for bits in BITS:
            w, r, e = quantize_step(p, 2 * np.pi / 2 ** bits, scheme, modulus=1 << bits)
            w0, r0, e0 = quantize(p, bits, scheme)
            np.testing.assert_array_equal(w, w0); np.testing.assert_array_equal(r, r0)
            np.testing.assert_array_equal(e, e0)
            q = json.loads((ROOT / f'data/quantized/stage3/{case_id}_{solver}_{bits}_{scheme}.json')
                           .read_text(encoding='utf8'))
            np.testing.assert_array_equal(w, q['words'])
            np.testing.assert_array_equal(r, q['rounded_phases'])


def test_general_step_error_bounds():
    case_id, solver, p = LISTS[-1]
    for bits in (12, 20):
        for _, _, h in ensemble_steps(0, bits)[:5]:
            k, r, e = quantize_step(p, h, 'nearest')
            assert np.max(np.abs(e)) <= h / 2 * (1 + 1e-12)
            np.testing.assert_array_equal(r, k * h)
            # stored phase is within h/2 of the wrapped phase
            assert np.max(np.abs(r - np.remainder(p, 2 * np.pi))) <= h / 2 * (1 + 1e-9)
            k, r, e = quantize_step(p, h, 'sigma_delta')
            # sigma-delta keeps the running sum of errors within h/2
            assert np.max(np.abs(np.cumsum(e))) <= h / 2 * (1 + 1e-9)
            k, r, e = quantize_step(p, h, 'corrected')
            assert abs(np.sum(e)) <= h / 2 * (1 + 1e-9)
