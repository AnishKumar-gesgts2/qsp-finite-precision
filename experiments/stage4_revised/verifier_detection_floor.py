"""Smallest single-phase change (middle phase) that the tolerant verifier's response check detects, per case.

Usage: python experiments/stage4_revised/verifier_detection_floor.py > verifier_detection_floor.csv
The response check flags a case when max|saved - recomputed| > 4*eps*n_phases (floor 1e-15).
Detection is estimated at deltas of 1e-14..1e-9 rad added to the middle phase.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'experiments/stage2'))
import verify_library as vl  # noqa: E402
from qsp_finite_precision.stage1 import evaluate_qsp  # noqa: E402
from qsp_finite_precision.stage2 import load_case  # noqa: E402

DELTAS = [1e-14, 1e-13, 1e-12, 1e-11, 1e-10, 1e-9]
manifest = json.loads((ROOT / 'results/stage2/summary.json').read_text())
print('case_id,n_phases,response_tolerance,' + ','.join(f'dev@{d:g}' for d in DELTAS) + ',smallest_detected_delta')
for entry in manifest['cases']:
    case = load_case(ROOT / entry['file'])
    curve = np.genfromtxt(ROOT / f"results/stage2/{entry['case_id']}_response.csv", delimiter=',', names=True)
    phases = np.array(case['full_phases'], dtype=float)
    tol = max(vl.RESPONSE_ATOL_FLOOR, vl.RESPONSE_EPS_PER_PHASE * vl.EPS * len(phases))
    devs, first = [], None
    for d in DELTAS:
        q = phases.copy()
        q[len(q) // 2] += d
        _, P = evaluate_qsp(q, curve['x'])
        dev = max(float(np.max(np.abs(curve['readout'] - P.imag))), float(np.max(np.abs(curve['amplitude_real'] - P.real))))
        devs.append(dev)
        if first is None and dev > tol:
            first = d
    print(f"{entry['case_id']},{len(phases)},{tol:.3e}," + ','.join(f'{v:.3e}' for v in devs) + f",{first}")
