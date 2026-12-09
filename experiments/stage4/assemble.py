"""Assemble Stage 4 deliverables from saved measurements; never rerun experiments."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/stage4"
FIG = ROOT / "figures/stage4"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read_csv(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))

def correlation_summaries(r, constant, errors):
    """Short-lag centered sum and uncentered coherence; zero energy gives 0."""
    errors = np.asarray(errors, dtype=float)
    if errors.ndim != 1 or not errors.size or not np.isfinite(errors).all():
        raise ValueError("expected a nonempty finite phase-error vector")
    # Scale before squaring to avoid underflow/overflow in the energy.
    scale = float(np.max(np.abs(errors)))
    ratio = 0.0 if scale == 0 else float(abs(np.sum(errors / scale)) / np.linalg.norm(errors / scale))
    return dict(r_sum_1_10="undefined_constant" if constant else float(np.sum(r[1:11])),
                error_sum_ratio=ratio)


def joined():
    rows = read_csv(OUT / "audited_measurements.csv")
    audit = json.loads((OUT / "metrics_audit.json").read_text(encoding="utf8"))
    records = {r["id"]: r for r in audit["rows"]}
    meta = json.loads((OUT / "sensitivity_precision_metadata.json").read_text(encoding="utf8"))
    selected = {purpose: {r["id"] for r in meta["selection"] if r["purpose"] == purpose}
                for purpose in ("sensitivity", "precision")}
    hp = read_csv(OUT / "high_precision_checks.csv")
    assert {r["id"] for r in hp} == selected["precision"]
    profiles = np.load(OUT / "sensitivity_profiles.npz")
    correlations = np.load(OUT / "autocorrelations.npz")
    ids = set()
    for row in rows:
        rid = f"{row['case_id']}_{row['solver']}_{row['bits']}_{row['scheme']}"
        assert rid not in ids
        ids.add(rid)
        rec = records[rid]
        assert int(row["points"]) == rec["points"] >= 10 * int(row["degree"]) + 1
        assert float(row["phase_error_sum"]) == rec["sum"]
        r = correlations[rid]
        constant = rec["constant_sentinel"]
        quantized_path = ROOT / f"data/quantized/stage3/{rid}.json"
        assert sha(quantized_path) == rec["quantized_sha256"]
        errors = json.loads(quantized_path.read_text(encoding="utf8"))["phase_errors"]
        row.update(configuration_id=rid, application_domain=rec["domain"],
                   application_gap="not_applicable" if rec["gap"] is None else rec["gap"],
                   autocorrelation_key="autocorrelations.npz#" + rid,
                   r_1="undefined_constant" if constant else float(r[1]),
                   r_2="undefined_constant" if constant else float(r[2]),
                   constant_flag=constant, delta_phi_mean=rec["mean"], delta_phi_sum=rec["sum"],
                   baseline_sha256=rec["baseline_sha256"], quantized_sha256=rec["quantized_sha256"])
        row.update(correlation_summaries(r, constant, errors))
        for purpose in ("sensitivity", "precision"):
            is_selected = rid in selected[purpose]
            row[purpose + "_status"] = "selected" if is_selected else "not_selected"
            if purpose == "sensitivity":
                keys = [rid + "_" + state + "_" + metric for state in ("original", "rounded")
                        for metric in ("g", "tv", "readout_tv")]
                if is_selected:
                    assert all(k in profiles for k in keys)
                row["sensitivity_keys"] = ";".join("sensitivity_profiles.npz#" + k for k in keys) if is_selected else "not_selected"
            else:
                row["high_precision_key"] = "high_precision_checks.csv#id=" + rid if is_selected else "not_selected"
                row["high_precision_comparison_count"] = sum(r["id"] == rid for r in hp) if is_selected else "not_selected"
    assert len(rows) == len(ids) == 756
    assert ids == set(records) == set(correlations.files)
    assert len(selected["sensitivity"]) == 54 and len(selected["precision"]) == 36
    profiles.close(); correlations.close()
    return rows, audit

def build():
    rows, _ = joined()
    with (OUT / "measurements.csv").open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
    FIG.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
    schemes = ("nearest", "corrected", "sigma_delta")
    for i, scheme in enumerate(schemes):
        group = [r for r in rows if r["scheme"] == scheme and not r["constant_flag"]]
        values = [r["r_1"] for r in group]
        ax.scatter(np.full(len(values), i), values, s=9, alpha=.25)
        ax.plot([i-.16, i+.16], [np.median(values)]*2, color="black", linewidth=2)
    ax.set(xticks=range(3), xticklabels=schemes, ylabel="Centered biased lag-one correlation r_1",
           title="Saved phase-error correlations: all families, solvers and bit depths")
    ax.text(.01,.02,"Dots: configurations; black bars: medians. No performance ranking implied.", transform=ax.transAxes, fontsize=8)
    fig.savefig(FIG / "lag_one.png", dpi=160); plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    for ax, metric in zip(axes, ("unitary", "matrix_element", "readout")):
        for scheme in schemes:
            group = sorted([r for r in rows if r["family"] == "cosine" and r["solver"] == "pyqsp" and r["bits"] == "16" and r["scheme"] == scheme], key=lambda r:int(r["degree"]))
            ax.semilogy([int(r["degree"]) for r in group], [float(r[metric+"_max"]) for r in group], "o-", label=scheme)
        ax.set(title=metric.replace("_", " "), xlabel="Degree", ylabel="Sampled global maximum error"); ax.grid(alpha=.2)
    axes[-1].legend(fontsize=8)
    fig.suptitle("Cosine / pyqsp / 16 bits: distinct metrics (target time varies; no scaling fit)")
    fig.savefig(FIG / "three_metrics.png", dpi=160); plt.close(fig)
    rid = "cosine_d0010_pyqsp_32_nearest"
    with np.load(OUT / "sensitivity_profiles.npz") as z:
        g = z[rid+"_original_g"][3]; tv = float(z[rid+"_original_tv"][3])
    fig, ax = plt.subplots(figsize=(9, 4), layout="constrained")
    ax.plot(g.real, "o-", label="Real derivative"); ax.plot(g.imag, "o-", label="Imaginary derivative (readout)")
    ax.set(xlabel="Phase index j", ylabel="Derivative of complex upper-left entry",
           title=f"{rid}: original profile at x=0.5\nComplex TV={tv:.6g}")
    ax.legend(); ax.grid(alpha=.2)
    fig.savefig(FIG / "sensitivity_profile.png", dpi=160); plt.close(fig)
    print("Assembled 756 rows and 3 figures from saved artifacts.")

def check(record=False):
    expected, audit = joined()
    actual = read_csv(OUT / "measurements.csv")
    # CSV serialization is checked field-by-field, including every original metric.
    assert len(actual) == len(expected)
    for a, e in zip(actual, expected):
        assert a == {k:str(v) for k,v in e.items()}, e["configuration_id"]
    for path, digest in audit["source_hashes"].items():
        assert sha(ROOT / path) == digest, path
    run = subprocess.run([sys.executable, "-m", "unittest", "discover", "-s", "tests/stage4", "-v"],
                         cwd=ROOT, text=True, capture_output=True)
    print(run.stdout + run.stderr)
    assert run.returncode == 0, "Stage 4 tests failed"
    if record:
        inspection = json.loads((OUT / "figure_inspection.json").read_text(encoding="utf8"))
        assert {r["path"] for r in inspection["images"]} == {p.relative_to(ROOT).as_posix() for p in FIG.glob("*.png")}
        assert all(r["inspected"] and sha(ROOT/r["path"]) == r["sha256"] for r in inspection["images"])
        receipt = dict(timestamp_utc=datetime.now(timezone.utc).isoformat(), scope="Stage 4 assembly; whole-objective review remains pending",
                       numerical_experiments_recomputed=False, row_count=756, unique_configuration_count=756,
                       join_consistency="passed: all source fields, audit IDs, NPZ keys and precision IDs checked",
                       sensitivity_selected=54, precision_selected=36,
                       tests=dict(command=".venv/Scripts/python.exe -m unittest discover -s tests/stage4 -v", exit_code=run.returncode, output=run.stdout+run.stderr),
                       preserved_source_sha256=audit["source_hashes"],
                       assembled_output_sha256={p.relative_to(ROOT).as_posix():sha(p) for p in [OUT/"measurements.csv", *sorted(FIG.glob("*.png"))]},
                       figure_inspection="results/stage4/figure_inspection.json",
                       limitations=["Sampled evidence only", "MATLAB cross-check and supervisor review pending", "Stage 5 open"],
                       commands_executed=[".venv/Scripts/python.exe experiments/stage4/assemble.py", ".venv/Scripts/python.exe experiments/stage4/assemble.py --record-verification"])
        (OUT / "verification.json").write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf8")
        paths = set()
        for directory in (OUT, FIG, ROOT/"experiments/stage4", ROOT/"tests/stage4"):
            paths.update(p for p in directory.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.name != "manifest.json")
        paths.update(ROOT/p for p in ("README.md", "notes/Assignment Alignment.md", "notes/Roadmap.md", "notes/Research Log.md", "src/qsp_finite_precision/stage4_correlations.py"))
        manifest = dict(schema_version=1, algorithm="SHA256", excludes=["manifest.json (self-reference)", "__pycache__"],
                        artifacts={p.relative_to(ROOT).as_posix():sha(p) for p in sorted(paths)})
        (OUT/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf8")
    else:
        manifest = json.loads((OUT/"manifest.json").read_text(encoding="utf8"))
        for path, digest in manifest["artifacts"].items():
            assert sha(ROOT/path) == digest, path
    print("PASS: 756 rows, exact joins, subset keys, preserved inputs, tests and artifact hashes.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--record-verification", action="store_true")
    args = parser.parse_args()
    if args.check or args.record_verification: check(args.record_verification)
    else: build()
