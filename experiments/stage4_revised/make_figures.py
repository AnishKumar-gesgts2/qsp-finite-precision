"""Figures for the revised Stage 4 results.

Reads only saved outputs (no new experiments) and writes PNGs to
figures/stage4_revised/. Run from the repository root:

    .venv\\Scripts\\python experiments/stage4_revised/make_figures.py
"""
from __future__ import annotations

import csv
import math
import statistics as st
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiments" / "stage4_revised"
RES = ROOT / "results" / "stage4_revised"
OUT = ROOT / "figures" / "stage4_revised"
FAMILY_COLOR = {"cosine": "tab:blue", "sine": "tab:green", "sign": "tab:red"}


def rows(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def save(fig, name: str) -> None:
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=160)
    plt.close(fig)
    print("wrote", OUT / name)


def fig_error_bars_vs_bits(ens: list[dict]) -> None:
    """Median M1 and 10-90% band against bits (nearest, pyqsp, largest degree)."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for case, label in [("cosine_d0500", "cosine d=500"), ("sine_d0499", "sine d=499"), ("sign_d0499", "sign d=499")]:
        sel = sorted(
            (r for r in ens if r["case_id"] == case and r["solver"] == "pyqsp" and r["scheme"] == "nearest"),
            key=lambda r: int(r["bits"]),
        )
        b = [int(r["bits"]) for r in sel]
        med = [float(r["unitary_max_median"]) for r in sel]
        lo = [float(r["unitary_max_p10"]) for r in sel]
        hi = [float(r["unitary_max_p90"]) for r in sel]
        old = [float(r["unitary_max_exact_grid"]) for r in sel]
        c = FAMILY_COLOR[case.split("_")[0]]
        ax.fill_between(b, lo, hi, color=c, alpha=0.2)
        ax.plot(b, med, "o-", color=c, label=f"{label}: median, 10-90% band")
        ax.plot(b, old, "x", color=c, ms=7, alpha=0.8)
    ax.set_yscale("log")
    ax.set_xlabel("bits b")
    ax.set_ylabel("M1 = max unitary error (40 grid-step draws)")
    ax.set_title("4.4 Error bars: nearest rounding, pyqsp\n(x = old single binary grid)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    save(fig, "fig1_error_bars_vs_bits.png")


def fig_error_vs_degree(ens: list[dict], bits: int = 16) -> None:
    """Median M1 with bands against degree at fixed bits (nearest, pyqsp)."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for fam, c in FAMILY_COLOR.items():
        sel = sorted(
            (r for r in ens if r["family"] == fam and r["solver"] == "pyqsp" and r["scheme"] == "nearest" and int(r["bits"]) == bits),
            key=lambda r: int(r["degree"]),
        )
        d = [int(r["degree"]) for r in sel]
        med = [float(r["unitary_max_median"]) for r in sel]
        lo = [float(r["unitary_max_median"]) - float(r["unitary_max_p10"]) for r in sel]
        hi = [float(r["unitary_max_p90"]) - float(r["unitary_max_median"]) for r in sel]
        ax.errorbar(d, med, yerr=[lo, hi], fmt="o-", color=c, capsize=3, label=fam)
    # Reference slopes through the cosine d=10 point.
    ref = [r for r in ens if r["case_id"] == "cosine_d0010" and r["solver"] == "pyqsp" and r["scheme"] == "nearest" and int(r["bits"]) == bits]
    if ref:
        y0, d0 = float(ref[0]["unitary_max_median"]), 10
        ds = [10, 500]
        ax.plot(ds, [y0 * (x / d0) ** 0.5 for x in ds], "k--", lw=1, label="slope 1/2 (sqrt d)")
        ax.plot(ds, [y0 * (x / d0) ** 1.0 for x in ds], "k:", lw=1, label="slope 1 (d)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("degree d")
    ax.set_ylabel("median M1 (bars: 10-90%)")
    ax.set_title(f"Error vs degree at {bits} bits, nearest, pyqsp")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    save(fig, "fig2_error_vs_degree.png")


def fig_variance_ratio(cov: list[dict]) -> None:
    """Mirror-correlation variance ratio (g^T Sigma g / diagonal) vs bits, nearest."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for case in sorted({r["case_id"] for r in cov}):
        sel = sorted(
            (r for r in cov if r["case_id"] == case and r["scheme"] == "nearest" and r["solver"] == "pyqsp"),
            key=lambda r: int(r["bits"]),
        )
        if not sel:
            continue
        fam = case.split("_")[0]
        ax.plot(
            [int(r["bits"]) for r in sel],
            [float(r["m2_ratio_at_argmax"]) for r in sel],
            "o-",
            color=FAMILY_COLOR[fam],
            alpha=0.5 + 0.5 * ("d0499" in case or "d0500" in case),
            label=case,
        )
    ax.axhspan(1.8, 2.2, color="grey", alpha=0.15, label="paper range 1.8-2.2")
    ax.axhline(2.0, color="k", lw=0.8)
    ax.set_xlabel("bits b")
    ax.set_ylabel("M2 variance ratio at argmax (actual / independent)")
    ax.set_title("4.5 Mirror correlation doubles the variance\n(sign at 12 bits: many phases below h/2)")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(alpha=0.3, which="both")
    save(fig, "fig3_mirror_variance_ratio.png")


def fig_pi4(pi4: list[dict]) -> None:
    """Hen's offset test: M1 / worst case vs decimals for each offset."""
    cases = sorted({r["case_id"] for r in pi4})
    fig, axes = plt.subplots(1, len(cases), figsize=(5.2 * len(cases), 4.2), sharey=True, squeeze=False)
    styles = {"0": ("k", "o-"), "pi/8": ("tab:orange", "s--"), "pi/4": ("tab:red", "D-"), "pi/3": ("tab:purple", "^--")}
    for ax, case in zip(axes[0], cases):
        for off, (c, fmt) in styles.items():
            for solver, alpha in [("pyqsp", 1.0), ("python_qsppack", 0.45)]:
                sel = sorted(
                    (r for r in pi4 if r["case_id"] == case and r["offset"] == off and r["solver"] == solver),
                    key=lambda r: int(r["decimals"]),
                )
                if not sel:
                    continue
                ax.plot(
                    [int(r["decimals"]) for r in sel],
                    [float(r["M1_over_worst"]) for r in sel],
                    fmt,
                    color=c,
                    alpha=alpha,
                    label=f"offset {off} ({'pyqsp' if solver == 'pyqsp' else 'QSPPACK'})",
                )
        ax.axhline(0.27, color="tab:red", lw=0.6, ls=":")
        ax.set_title(case)
        ax.set_xlabel("decimal digits kept")
        ax.grid(alpha=0.3)
    axes[0][0].set_ylabel("M1 / worst-case bound")
    axes[0][-1].legend(fontsize=7)
    fig.suptitle("Prof. Hen's offset test reproduced (dotted line: his 0.27)")
    save(fig, "fig4_pi4_offset.png")


def fig_schemes(new: list[dict]) -> None:
    """Ratio of each new scheme's M1 to nearest on the same h (h-ensemble design)."""
    data = defaultdict(list)
    for r in new:
        if r["design"] != "h_ensemble":
            continue
        v = r["unitary_max_ratio_vs_nearest_median"]
        if v:
            data[r["scheme"]].append(float(v))
    names = ["sym_corrected", "sym_sigma_delta", "dither"]
    labels = ["split sum\ncorrection", "symmetric\nsigma-delta", "random\ndither"]
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    ax.boxplot([data[n] for n in names], showfliers=False)
    ax.set_xticks(range(1, len(names) + 1), labels)
    ax.axhline(1.0, color="k", lw=0.8)
    for i, n in enumerate(names, 1):
        ax.text(i, ax.get_ylim()[1] * 0.97, f"median {st.median(data[n]):.2f}", ha="center", va="top", fontsize=8)
    ax.set_ylabel("M1(scheme) / M1(nearest), same h")
    ax.set_title("4.7 New symmetric schemes vs nearest (above 1 = worse)")
    ax.grid(alpha=0.3, axis="y")
    save(fig, "fig5_new_schemes_vs_nearest.png")


def fig_exponents(fits: list[dict]) -> None:
    """Fitted growth exponent (slope of log M1 vs log d) against grid step h."""
    fig, ax = plt.subplots(figsize=(9.0, 4.8))
    groups = defaultdict(list)
    for r in fits:
        if r["valid"] != "True" or r["convention"] != "wx" or r["offset_group"] != "seeded_median":
            continue
        h = float(r["h"])
        if h <= 0:
            continue
        groups[(r["source"], r["family"])].append((h, float(r["slope"])))
    marker = {"lib_pyqsp": "o", "lib_qsppack": "s", "padded": "^", "lowamp": "v"}
    for (src, fam), pts in sorted(groups.items()):
        if src not in marker:
            continue
        pts.sort()
        filled = src.startswith("lib")
        ax.scatter(
            [p[0] for p in pts],
            [p[1] for p in pts],
            marker=marker[src],
            s=22,
            facecolors=FAMILY_COLOR[fam] if filled else "none",
            edgecolors=FAMILY_COLOR[fam],
            alpha=0.75,
            label=f"{src} / {fam}",
        )
    ax.axhline(0.5, color="k", ls="--", lw=0.8)
    ax.axhline(1.0, color="k", ls=":", lw=0.8)
    ax.text(ax.get_xlim()[0] if ax.get_xlim()[0] > 0 else 1e-9, 0.51, " 1/2: sqrt d", fontsize=8, va="bottom")
    ax.text(ax.get_xlim()[0] if ax.get_xlim()[0] > 0 else 1e-9, 1.01, " 1: coherent", fontsize=8, va="bottom")
    ax.set_xscale("log")
    ax.set_xlabel("grid step h (coarse = right)")
    ax.set_ylabel("fitted exponent of M1 in d")
    ax.set_title("4.10 Growth exponent vs grid step (wx convention, seeded offsets)")
    ax.legend(fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5))
    ax.grid(alpha=0.3, which="both")
    save(fig, "fig6_exponent_vs_grid_step.png")


def fig_certified(flint: list[dict]) -> None:
    """Certified upper bound over sampled maximum (python-flint enclosures)."""
    vals = [float(r["certified_over_sampled"]) for r in flint if r["certified_over_sampled"]]
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    ax.hist(vals, bins=30, color="tab:gray")
    ax.set_xlabel("certified upper bound / sampled max")
    ax.set_ylabel("count (lists x bits x schemes)")
    ax.set_title(f"4.8 Certified bounds, d >= 320: {min(vals):.4f} to {max(vals):.4f}")
    ax.grid(alpha=0.3)
    save(fig, "fig7_certified_over_sampled.png")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ens = rows(EXP / "ensembles.csv")
    fig_error_bars_vs_bits(ens)
    fig_error_vs_degree(ens)
    fig_variance_ratio(rows(EXP / "covariance_ratios.csv"))
    fig_pi4(rows(RES / "pi4_offset.csv"))
    fig_schemes(rows(EXP / "ensembles_new_schemes.csv"))
    fig_exponents(rows(RES / "offsets_fits.csv"))
    fig_certified(rows(RES / "flint_enclosures.csv"))


if __name__ == "__main__":
    main()
