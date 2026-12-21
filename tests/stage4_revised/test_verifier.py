"""Tests for the environment-tolerant Stage 2 verifier (revised Stage 4 item 4.1).

What they establish: (1) the real library verifies in strict and tolerant mode; (2) rounding-level
perturbations of the recomputed values (what a different libm/BLAS/numpy would do) pass the tolerant
mode but not strict mode; (3) every real defect (a changed phase, a changed saved value, a changed
file, a wrong mask, a missing case) is still rejected by the tolerant mode.
"""
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage2'))
_spec = importlib.util.spec_from_file_location('verify_library_stage2', ROOT / 'experiments/stage2/verify_library.py')
vl = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vl)
EPS = float(np.finfo(float).eps)


@pytest.fixture(scope='module')
def tree(tmp_path_factory):
    """A private copy of just the files the verifier reads, so tests may corrupt it."""
    dst = tmp_path_factory.mktemp('stage2_tree')
    (dst / 'results/stage2').mkdir(parents=True)
    (dst / 'data/phases/stage2').mkdir(parents=True)
    summary = json.loads((ROOT / 'results/stage2/summary.json').read_text())
    shutil.copy(ROOT / 'results/stage2/summary.json', dst / 'results/stage2/summary.json')
    for e in summary['cases']:
        shutil.copy(ROOT / e['file'], dst / e['file'])
        for suffix in ('response.csv', 'audit.csv', 'solver.log'):
            name = f"results/stage2/{e['case_id']}_{suffix}"
            shutil.copy(ROOT / name, dst / name)
    return dst


def test_real_library_passes_strict_and_tolerant():
    for strict in (True, False):
        r = vl.verify(ROOT, strict=strict)
        assert r['passed'] and r['verified_cases'] == 21 and r['full_precision_phases'] == 3421
        assert r['worst_observed']['response_fraction_of_tolerance'] <= 1.0
        assert r['worst_observed']['metric_fraction_of_tolerance'] <= 1.0
        assert r['mode'] == ('strict' if strict else 'tolerant')


def test_tolerant_limits_never_below_first_pass_limits():
    assert vl.RESPONSE_ATOL_FLOOR == vl.STRICT['response_atol_floor'] == 1e-15
    assert vl.METRIC_RTOL == vl.STRICT['metric_rtol'] == 1e-12
    for n in (11, 162, 322, 500):
        assert max(vl.RESPONSE_ATOL_FLOOR, vl.RESPONSE_EPS_PER_PHASE * EPS * n) >= 1e-15


def _noisy_evaluator(level_eps, seed=1):
    """evaluate_qsp with every output entry multiplied by 1 + u*level_eps*eps, u uniform in [-1, 1]."""
    real = vl.evaluate_qsp

    def noisy(phases, x):
        U, P = real(phases, x)
        rng = np.random.default_rng(seed)
        P = P * (1 + rng.uniform(-1, 1, size=P.shape) * level_eps * EPS)
        return U, P
    return noisy


def test_rounding_level_noise_passes_tolerant_but_not_strict(monkeypatch):
    monkeypatch.setattr(vl, 'evaluate_qsp', _noisy_evaluator(2.0))  # +-2 ulp-scale relative noise
    r = vl.verify(ROOT)
    assert r['passed'] and r['worst_observed']['response_abs'] > 0
    assert r['worst_observed']['response_fraction_of_tolerance'] < 1
    with pytest.raises(ValueError):
        vl.verify(ROOT, strict=True)


def test_noise_ten_times_the_tolerance_is_rejected(monkeypatch):
    # n=11 phases gives the smallest tolerance (4 * 11 * eps = 9.8e-15); 1e-12 relative noise is >> that
    monkeypatch.setattr(vl, 'evaluate_qsp', _noisy_evaluator(1e-12 / EPS))
    with pytest.raises(ValueError, match='deviation|Metric'):
        vl.verify(ROOT)


@pytest.mark.parametrize('delta', [1e-9, 1e-11])
def test_a_changed_phase_is_rejected_by_reconstruction(monkeypatch, delta):
    real = vl.load_case

    def bad(path):
        case = real(path)
        phases = np.array(case['full_phases'], dtype=float)
        phases[len(phases) // 2] += delta
        case['full_phases'] = phases
        return case
    monkeypatch.setattr(vl, 'load_case', bad)
    with pytest.raises(ValueError):
        vl.verify(ROOT)


def test_detection_floor_for_one_phase_change(monkeypatch):
    """Record (not assume) the smallest single-phase change the tolerant mode catches in every case."""
    found = {}
    real = vl.load_case
    for delta in (1e-13, 1e-12, 1e-11, 1e-10):
        def bad(path, delta=delta):
            case = real(path)
            phases = np.array(case['full_phases'], dtype=float)
            phases[len(phases) // 2] += delta
            case['full_phases'] = phases
            return case
        monkeypatch.setattr(vl, 'load_case', bad)
        try:
            vl.verify(ROOT)
            found[delta] = False
        except ValueError:
            found[delta] = True
    assert found[1e-10] and found[1e-11], found  # a 1e-11 rad change in the middle phase is always caught


def test_tampered_files_are_rejected(tree):
    summary = json.loads((tree / 'results/stage2/summary.json').read_text())
    assert vl.verify(tree)['passed']
    case_file = tree / summary['cases'][0]['file']
    original = case_file.read_bytes()
    case_file.write_bytes(original + b' ')
    with pytest.raises(ValueError, match='Archive hash mismatch'):
        vl.verify(tree)
    case_file.write_bytes(original)
    csv = tree / f"results/stage2/{summary['cases'][0]['case_id']}_response.csv"
    raw = csv.read_bytes()
    csv.write_bytes(raw.replace(b'1', b'2', 1))
    with pytest.raises(ValueError, match='Artifact hash mismatch'):
        vl.verify(tree)
    csv.write_bytes(raw)
    assert vl.verify(tree)['passed']


def test_incomplete_library_and_failures_are_rejected(tree):
    path = tree / 'results/stage2/summary.json'
    original = path.read_text()
    data = json.loads(original)
    try:
        data['cases'] = data['cases'][:-1]
        path.write_text(json.dumps(data))
        with pytest.raises(ValueError, match='incomplete'):
            vl.verify(tree)
        data = json.loads(original)
        data['failures'] = ['x']
        path.write_text(json.dumps(data))
        with pytest.raises(ValueError, match='incomplete'):
            vl.verify(tree)
    finally:
        path.write_text(original)


def test_changed_saved_metric_is_rejected(tree):
    """A saved metric is part of the case archive, so editing it must trip the hash (strict) check, and
    editing it AND re-hashing must still trip the recomputed-metric check."""
    import hashlib
    summary_path = tree / 'results/stage2/summary.json'
    original_summary = summary_path.read_text()
    summary = json.loads(original_summary)
    entry = summary['cases'][0]
    case_path = tree / entry['file']
    original_case = case_path.read_text()
    try:
        case = json.loads(original_case)
        case['metrics']['approximation']['max_abs'] *= 1.001
        text = json.dumps(case, indent=2)
        case_path.write_text(text)
        with pytest.raises(ValueError, match='Archive hash mismatch'):
            vl.verify(tree)
        entry['sha256'] = hashlib.sha256(case_path.read_bytes()).hexdigest()
        summary_path.write_text(json.dumps(summary))
        with pytest.raises(ValueError, match='Metric mismatch'):
            vl.verify(tree)
    finally:
        case_path.write_text(original_case)
        summary_path.write_text(original_summary)


def test_mask_mismatch_is_strict(monkeypatch):
    real = vl.application_mask
    monkeypatch.setattr(vl, 'application_mask', lambda t, x: ~real(t, x))
    with pytest.raises(ValueError, match='mask'):
        vl.verify(ROOT)


def test_nan_in_recomputed_values_is_rejected(monkeypatch):
    real = vl.evaluate_qsp

    def nan_eval(phases, x):
        U, P = real(phases, x)
        P = P.copy()
        P[0] = np.nan
        return U, P
    monkeypatch.setattr(vl, 'evaluate_qsp', nan_eval)
    with pytest.raises(ValueError):
        vl.verify(ROOT)


def test_documented_blind_spot_metrics_below_rounding_noise(monkeypatch):
    """Tolerant mode cannot see a saved metric that is wrong by less than its rounding tolerance
    (about 2e-14 absolute for the d=10 synthesis residual); strict mode still catches it in the pinned
    environment.  This is the price of environment tolerance and is stated in README_verifier.md."""
    real = vl.load_case

    def tweaked(path):
        case = real(path)
        if case['case_id'] == 'cosine_d0010':
            case['metrics']['synthesis']['max_abs'] *= 1.001
        return case
    monkeypatch.setattr(vl, 'load_case', tweaked)
    saved = real(ROOT / 'data/phases/stage2/cosine_d0010.json')['metrics']['synthesis']['max_abs']
    assert saved * 0.001 < 2 * 4 * 11 * EPS  # the tweak is below this case's metric tolerance
    assert vl.verify(ROOT)['passed']  # tolerant: not detected (documented limitation)
    with pytest.raises(ValueError, match='Metric mismatch'):
        vl.verify(ROOT, strict=True)  # strict: detected