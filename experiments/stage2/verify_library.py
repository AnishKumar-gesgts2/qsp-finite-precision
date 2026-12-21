"""Verify hashes and reconstruct every saved baseline without re-running synthesis.

Revised 2026-12-15 (Stage 4 revised item 4.1) so that the verifier is tolerant of a change of
environment. See experiments/stage4_revised/README_verifier.md for the full list of tolerances.

Two kinds of check, kept apart:

* STRICT (exact in every environment): SHA256 of every archive, artifact and MATLAB artifact,
  phase counts, the library-completeness bookkeeping, and the application mask.  Nothing here
  depends on floating-point evaluation, so none of it has a tolerance.
* RECOMPUTED (equal up to floating-point rounding): the saved response curves and the saved
  baseline metrics are recomputed from the stored phases.  Libm / BLAS / numpy / scipy releases may
  change the last digits of those, so they are compared with explicit tolerances that scale with the
  number of phases.  ``--strict`` restores the original first-pass constants (atol 1e-15,
  metric rtol 1e-12, metric atol 1e-30) for a same-environment, bit-for-bit confirmation.

The result lists the largest deviation seen for each recomputed quantity and its fraction of the
tolerance, so the margin is visible rather than hidden behind a pass.
"""

import argparse
import hashlib
import json
import platform
import sys
from importlib import metadata
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # for verify_matlab when imported as a module

from qsp_finite_precision.stage1 import evaluate_qsp
from qsp_finite_precision.stage2 import load_case
from qsp_finite_precision.stage2.targets import application_mask, target_values

EPS = float(np.finfo(np.float64).eps)

# Tolerances (documented in experiments/stage4_revised/README_verifier.md).
#   Recomputed response values (readout, real amplitude, polynomial, target):
#       |saved - recomputed| <= max(RESPONSE_ATOL_FLOOR, RESPONSE_EPS_PER_PHASE * eps * n_phases)
#   A product of n unitary 2x2 factors, each evaluated to O(eps), has a worst-case forward error of
#   O(n * eps); the observed error is much smaller (see README).  The floor equals the first-pass
#   atol, so the tolerant limit never falls below the original one.
#   Recomputed metrics (max_abs, rmse of approximation / synthesis / baseline_application):
#       |saved - recomputed| <= METRIC_RTOL * |saved| + 2 * (response tolerance)
#   because a metric is built from at most two differenced response arrays, each off by at most the
#   response tolerance, and max / rms are 1-Lipschitz in the sup norm.
RESPONSE_EPS_PER_PHASE = 4.0
RESPONSE_ATOL_FLOOR = 1e-15
METRIC_RTOL = 1e-12
METRIC_ATOL_FACTOR = 2.0
STRICT = dict(response_eps_per_phase=0.0, response_atol_floor=1e-15, metric_rtol=1e-12, metric_atol_factor=0.0,
              metric_atol_floor=1e-30)
TOLERANT = dict(response_eps_per_phase=RESPONSE_EPS_PER_PHASE, response_atol_floor=RESPONSE_ATOL_FLOOR,
                metric_rtol=METRIC_RTOL, metric_atol_factor=METRIC_ATOL_FACTOR, metric_atol_floor=1e-30)


def environment():
    out = dict(python=platform.python_version(), platform=platform.platform())
    for name in ("numpy", "scipy", "pyqsp", "qsppack", "matplotlib", "mpmath"):
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            out[name] = None
    return out


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify(root, strict=False, tolerances=None):
    """Verify the Stage 2 library under ``root``.  Raises ValueError on the first failed check."""
    root = Path(root)
    tol = dict(STRICT if strict else TOLERANT)
    if tolerances:
        tol.update(tolerances)
    manifest = json.loads((root / "results/stage2/summary.json").read_text())
    verified = []
    worst = dict(response=0.0, response_fraction=0.0, metric=0.0, metric_fraction=0.0)
    for entry in manifest["cases"]:
        path = root / entry["file"]
        if _sha(path) != entry["sha256"]:
            raise ValueError(f"Archive hash mismatch: {entry['case_id']}")
        case = load_case(path)
        for rel, digest in case["artifact_sha256"].items():
            if _sha(root / rel) != digest:
                raise ValueError(f"Artifact hash mismatch: {rel}")
        curve = np.genfromtxt(root / f"results/stage2/{entry['case_id']}_response.csv", delimiter=",", names=True)
        x = curve["x"]
        phases = case["full_phases"]
        _, P = evaluate_qsp(phases, x)
        target = case["target"]
        p = np.polynomial.chebyshev.chebval(x, target["coefficients"])
        f = target_values(target, x)
        mask = application_mask(target, x)
        if not np.array_equal(mask, curve["application_mask"].astype(bool)):
            raise ValueError("Application mask mismatch")
        response_tol = max(tol["response_atol_floor"], tol["response_eps_per_phase"] * EPS * len(phases))
        for key, expected in [("readout", P.imag), ("amplitude_real", P.real), ("polynomial", p), ("target", f)]:
            deviation = float(np.max(np.abs(curve[key] - expected)))
            worst["response"] = max(worst["response"], deviation)
            worst["response_fraction"] = max(worst["response_fraction"], deviation / response_tol)
            if not deviation <= response_tol:  # also rejects NaN
                raise ValueError(f"{entry['case_id']}: {key}: max deviation {deviation:.3e} exceeds {response_tol:.3e}")
        for key, values in [("approximation", (p - f)[mask]), ("synthesis", P.imag - p),
                            ("baseline_application", (P.imag - f)[mask])]:
            expected = case["metrics"][key]
            actual = dict(max_abs=float(np.max(np.abs(values))), rmse=float(np.sqrt(np.mean(np.abs(values) ** 2))))
            for metric in actual:
                allowed = tol["metric_rtol"] * abs(expected[metric]) + max(tol["metric_atol_floor"],
                                                                              tol["metric_atol_factor"] * response_tol)
                deviation = abs(actual[metric] - expected[metric])
                worst["metric"] = max(worst["metric"], deviation)
                worst["metric_fraction"] = max(worst["metric_fraction"], deviation / allowed)
                if not deviation <= allowed:
                    raise ValueError(f"Metric mismatch: {entry['case_id']} {key} {metric}")
        verified.append(dict(case_id=entry["case_id"], phase_count=len(phases), validation_points=int(x.size)))
    if "configured_cases" in manifest and (len(verified) != manifest["configured_cases"] or manifest["failures"]):
        raise ValueError("The configured library is incomplete or has failures")
    for rel, digest in manifest.get("matlab_artifact_sha256", {}).items():
        if _sha(root / rel) != digest:
            raise ValueError(f"MATLAB artifact hash mismatch: {rel}")
    if manifest.get("stage2_complete"):
        if not manifest.get("technical_complete") or manifest["matlab_qsppack"].get("status") != "passed":
            raise ValueError("Stage 2 completion lacks MATLAB verification")
        from verify_matlab import verify_matlab
        verify_matlab(root, json.loads((root / manifest["matlab_qsppack"]["report_file"]).read_text()))
    return dict(passed=True, mode="strict" if strict else "tolerant", verified_cases=len(verified),
                full_precision_phases=sum(c["phase_count"] for c in verified),
                checks="archive and artifact SHA256; full phase counts; saved-response reconstruction; target/domain and metric consistency",
                tolerances=dict(response_eps_per_phase=tol["response_eps_per_phase"],
                                response_atol_floor=tol["response_atol_floor"], metric_rtol=tol["metric_rtol"],
                                metric_atol_factor=tol["metric_atol_factor"]),
                worst_observed=dict(response_abs=worst["response"], response_fraction_of_tolerance=worst["response_fraction"],
                                    metric_abs=worst["metric"], metric_fraction_of_tolerance=worst["metric_fraction"]),
                manifest_versions=manifest.get("versions"), environment=environment(), cases=verified)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--strict", action="store_true",
                        help="use the original first-pass constants (bit-for-bit within the pinned environment)")
    args = parser.parse_args()
    print(json.dumps(verify(Path(__file__).resolve().parents[2], strict=args.strict), indent=2))
