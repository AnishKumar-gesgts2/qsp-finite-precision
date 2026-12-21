# Revised Stage 4, first look at 4.10: the π/4-offset decimal test

Status: **a lead, not a result** (Prof. Hen's words). This is one list family at one degree, and each configuration is a single deterministic rounding with no ensemble. Uncommitted.

## What he reported (revised description, 4.10)

> "The degree-499 sign list was stored with a constant offset of π/4, rounded to 3 decimals and converted back exactly. Its maximum unitary error rose from 0.07 to 0.27 of the worst-case bound, about 10 times the independent-error estimate. The effect was gone at 4 decimals and was small for cosine."

## What was run

- Script: `experiments/stage4_revised/run_pi4_offset.py` (sha256 `27b9b1dc…3d13018`).
- Output: `results/stage4_revised/pi4_offset.csv` (64 rows, sha256 `6088cc10…6bd15`) and `pi4_offset_summary.json`.
- Runtime: 157 s in the foreground.
- Inputs: `data/phases/stage2/sign_d0499.json` and `cosine_d0500.json`. Both the pyqsp list (`full_phases`) and the Python-QSPPACK list were used.
- Rounding: φ̂_j = round(φ_j + c, k) − c, rounding in radians to k decimals, so h = 10^−k. Offsets c ∈ {0, π/8, π/4, π/3}; k ∈ {2, 3, 4, 5}. The script asserts that every |δ_j| ≤ h/2.
- Metric: **M1**, the full-unitary operator-norm error max_x ‖Û(x) − U(x)‖₂. This compares the rounded circuit with the unrounded one, globally over [−1, 1]. M2 and M3 are also in the CSV.
- Grid: the revised `fit` grid, 33(d+1) = 16,500 Chebyshev–Lobatto points. The certified factor 1/(1 − dπ/2N) is 1.0499, so certified ratios are 5% higher than the sampled ones (column `M1_certified_over_worst`).
- **Worst-case bound: (d+1)·h/2**, which is 0.25 for d = 499 at 3 decimals. This is the bound named in his Q1 ("the worst case (d+1)/2" in units of h). Each of the d+1 phases contributes at most |δ_j| ≤ h/2 in operator norm.
- **Independent-error estimate: h·√((d+1)/12).** This is the RMS of a sum of d+1 independent uniform errors. Its ratio to the worst case is 2/√(12(d+1)) = 0.026 at d = 499.

The metric, bound and estimate are our reading of his text; he did not state them in 4.10. The fact that his "about 10 times" matches 0.27/0.026 supports this reading.

## Main table: sign d = 499, M1 sampled max / worst case (d+1)h/2

| decimals (h) | offset 0 | π/8 | π/4 | π/3 |
|---|---|---|---|---|
| **pyqsp list** | | | | |
| 2 (0.01) | 0.069 | 0.308 | 0.412 | 0.305 |
| **3 (0.001)** | **0.074** | 0.231 | **0.270** | 0.154 |
| 4 (1e-4) | 0.079 | 0.085 | 0.084 | 0.084 |
| 5 (1e-5) | 0.081 | 0.079 | 0.081 | 0.094 |
| **Python-QSPPACK list** | | | | |
| 2 | 0.072 | 0.282 | 0.401 | 0.308 |
| 3 | 0.071 | 0.238 | 0.273 | 0.160 |
| 4 | 0.079 | 0.079 | 0.079 | 0.080 |
| 5 | 0.079 | 0.073 | 0.096 | 0.091 |

Ratio to the independent estimate at 3 decimals, π/4: **10.5** for both lists (unshifted: 2.9 and 2.8).

### Comparison with Prof. Hen's numbers

| quantity | Hen | ours (pyqsp / QSPPACK) |
|---|---|---|
| π/4, 3 decimals, M1 / worst case | **0.27** | **0.270 / 0.273** (certified 0.284 / 0.286) |
| unshifted, 3 decimals | **0.07** | 0.074 / 0.071 |
| π/4 vs independent estimate | "about 10 times" | 10.5 / 10.6 |
| 4 decimals | "gone" | 0.084 / 0.079, the same as unshifted (0.079) |
| cosine d = 500, π/4, 3 decimals | "small" | 0.102 / 0.086 (unshifted 0.071 / 0.073) |

**The reproduction agrees** to the two digits he quoted. Our numbers are sampled maxima on a 16,500-point grid; his grid is unknown. A coarser grid could only lower a sampled maximum, and here the maximum is at x = 1, which every Lobatto grid contains. So the grid is unlikely to matter. We cannot tell which solver's list he used; both lists give the same answer.

## Cosine d = 500 (M1 / worst case)

| decimals | solver | 0 | π/8 | π/4 | π/3 |
|---|---|---|---|---|---|
| 2 | pyqsp | 0.066 | 0.102 | 0.149 | 0.099 |
| 2 | QSPPACK | 0.067 | 0.091 | 0.100 | 0.110 |
| 3 | pyqsp | 0.071 | 0.083 | 0.102 | 0.089 |
| 3 | QSPPACK | 0.073 | 0.080 | 0.086 | 0.076 |
| 4 | pyqsp | 0.082 | 0.082 | 0.080 | 0.080 |
| 4 | QSPPACK | 0.082 | 0.072 | 0.075 | 0.075 |

## Where the extra error sits (diagnostic, sign d = 499)

| decimals, offset | M1 / worst | at x = 1 | interior max, \|x\| ≤ 0.99 | after last-phase sum correction | mean δ / h | Σδ / h |
|---|---|---|---|---|---|---|
| 3, 0 (pyqsp) | 0.074 | 0.009 | 0.074 | 0.083 | +0.005 | +2.3 |
| 3, π/4 (pyqsp) | 0.270 | 0.259 | 0.070 | 0.369 | −0.130 | −64.8 |
| 3, π/8 (pyqsp) | 0.231 | 0.195 | 0.063 | 0.271 | +0.097 | +48.7 |
| 2, π/4 (pyqsp) | 0.412 | 0.412 | 0.144 | 0.520 | +0.216 | +108.1 |
| 3, π/4 (QSPPACK) | 0.273 | 0.273 | 0.078 | 0.364 | −0.136 | −68.1 |

What this shows, as observations rather than explanations:

1. **The shifted maximum sits at or near x = 1.** At 3 decimals with π/4, the error at x = 1 is 0.26 of the worst case, while the maximum over |x| ≤ 0.99 is 0.070, about the unshifted value. At x = 1 the walk W(x) is the identity, so the error there is set only by the total phase error Σδ_j. Here Σδ ≈ −0.065 rad, so 2|sin(Σδ/2)| ≈ 0.065 = 0.26 × 0.25.
2. **The coherent part is a nonzero mean rounding error.** Most of the 500 phases are near zero, and 48% of them share one grid cell after the shift (column `largest_cell_fraction`). Unshifted, 51% share one cell, but that cell is centered on 0, where the phases cluster, so they round with no common bias. With a common offset, they all round in the same direction, so mean δ/h = −0.13 instead of about 0. This is the mechanism 4.10 predicts: many phases in one cell whose center is away from where they cluster. At 4+ decimals the near-zero phases spread over many cells (only 32% share one cell), the mean drops to about 0.02h, and the effect disappears.
3. **A naive last-phase sum correction does not fix it. It makes M1 worse:** 0.37 instead of 0.27. Putting −Σδ, about 65h, on a single phase makes x = 1 exact, but the large kick then appears at other x. Note that this corrected list breaks |δ_j| ≤ h/2, so it is not a fair finite-precision scheme. It is only a diagnostic. The Stage 3 `corrected` scheme works on binary words and was not run on these decimal lists.
4. All rounded lists stayed palindromic (the `palindrome` column), as expected for nearest rounding of a symmetric list with a constant offset.

## Caveats and next steps

- These are single roundings. The 4.4 ensemble machinery (random h in an octave) has not been applied to the offset grids. The 0.27 could shift by some amount from draw to draw, because the mean bias depends on exactly where the cell boundaries fall.
- Only d ≈ 500 was run. 4.10 asks for the dependence on degree and whether the fitted exponent moves from about 0.6 toward 1. Because the effect is concentrated at the x = 1 endpoint and grows as Σδ ≈ (d+1)·mean δ, linear growth in d is plausible but **untested**.
- Units-of-π decimal grids, fixed-point radian words (h = 2^−b rad), Wz/reflection/GQSP conventions and the other 4.10 lists were not run tonight.
- It is worth asking Prof. Hen whether his 0.27 was also at x = 1. If it was, the "stress" is largely an endpoint/total-phase effect. A sum-preserving scheme that keeps |δ_j| ≤ h/2, such as sigma-delta or a symmetric split, should then remove most of it. That would be a testable prediction for 4.7 × 4.10.

Regenerate with `.venv/Scripts/python.exe experiments/stage4_revised/run_pi4_offset.py` from the repository root.
