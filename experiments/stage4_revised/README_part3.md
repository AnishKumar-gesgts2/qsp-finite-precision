# Revised Stage 4, part 3: correlation structure (item 4.5)

Written 2026-12-14 (overnight run). Nothing here is committed. Stage 5 is still on hold.

Requirement (from `notes/Stage 4 Revised Plan.md`, item 4.5): half-list lag autocorrelation (j ≤ d/2); mirror correlation r_j vs r_(d−j); ensemble covariance Σ and the ratio g†Σg / diagonal-only (the paper reports 1.8–2.2); fraction of phases with |φ_j| < h/2, with correlations reported with and without them. Its check: the mirror correlation is exactly 1 under nearest rounding of palindromic lists, built in as a test, and the g†Σg ratio is compared with 1.8–2.2.

All quantities use the scale-free errors r_j = ε_j / h.

## Files

| File | Contents |
|---|---|
| `experiments/stage4_revised/correlation_common.py` | Half list, masked lag correlation, mirror correlation, near-zero mask, prefix/suffix sensitivities g_j(x) = ∂P/∂φ_j, quadratic forms g†Σg |
| `experiments/stage4_revised/run_correlations.py` | Part A (all lists) and part B (covariance subset) |
| `experiments/stage4_revised/correlations.csv` | 756 rows (42 lists × 6 bit depths × 3 schemes): each statistic on the exact binary grid plus the median and 10–90% band over the 40 draws of 4.4 |
| `experiments/stage4_revised/covariance_ratios.csv` | 108 rows (6 lists × 6 bit depths × 3 schemes): Σ from 400 draws and the g†Σg ratios |
| `results/stage4_revised/correlation_draws.csv` | 30,996 rows, one per design (exact grid + 40 draws) |
| `results/stage4_revised/correlation_summary.json` | Counts, source hashes, CSV hashes |
| `results/stage4_revised/correlation_run.log` | Run log |
| `tests/stage4_revised/test_correlations_revised.py` | 12 tests (the filename avoids a pytest basename clash with `tests/stage4/test_correlations.py`) |

## Conventions (our choices)

- **Lag correlation:** the same centered, biased estimator as the first pass (`stage4_correlations.autocorrelation`), Σ y_j y_(j+k) / Σ y_j² with y = r − mean(r). **Half list** = r_0 … r_⌊d/2⌋, so a mirrored pair is never counted twice. Columns: `half_lag1`, `half_lag2`, `half_sum_1_10` (sum of lags 1–10); `full_lag1` is kept for contrast.
  - Caveat: when the half list has ≤ 11 entries (d ≤ 21), lags 1–10 cover every lag, and the sum is identically −1/2 by the same algebraic identity found in the first pass. `half_sum_1_10` is left blank when the half list has fewer than 11 entries; for d = 20–21 it is −1/2 by construction. Read it only for d ≥ 40.
- **Without near-zero phases:** the mean and energy use kept entries only, and a lag product counts only when both ends are kept. With everything kept it equals the unmasked value (tested).
- **Mirror correlation:** Pearson over the pairs (r_j, r_(d−j)) with j < d − j. The middle phase of an even-degree list pairs with itself and is excluded. The value is NaN if either side is constant.
- **Near-zero phase:** |φ̃_j| < h/2, with φ̃ the phase reduced to (−π, π]. This is the paper's definition. We also record `near_zero_negative_fraction` and `word0_fraction` (the share of phases actually stored as word 0); see the finding on negative phases below.
- **Σ and the ratio:** Σ = sample covariance (ddof = 1) of r over **400 draws** on 6 lists. The plan specifies 400 for the covariance; the 40-draw value is also reported (`*_40draws_*`).
  - The draws use the 4.4 seed rule for draw indices 0–399, so draws 0–39 are exactly the 4.4 ensemble.
  - To first order, δP(x) = h Σ_j g_j(x) r_j, so Var(δP/h) = g†Σg. The diagonal-only value is Σ_j |g_j|² Σ_jj.
  - For M2 (the complex amplitude) we use Re g and Im g; for the solver readout, Im g for pyqsp and Re g for QSPPACK.
  - Ratios are reported at the argmax of the exact-grid error for that scheme (`ratio_at_argmax`), as max_x g†Σg / max_x diag (`ratio_of_grid_max`), and as the median and 10–90% band over the grid. The grid is the `standard` grid of ≥ 10(d+1) points.
  - `mirror_only` keeps only the diagonal and the (j, d−j) entries of Σ.
  - `without_near_zero` drops every phase with |φ̃_j| < h_max/2, i.e. phases that are near zero for at least one draw in the octave.
- **Subset:** cosine d=500 pyqsp, cosine d=160 QSPPACK, sine d=499 pyqsp, sine d=161 QSPPACK, sign d=499 pyqsp and sign d=161 QSPPACK. That is two lists per family, both solvers and two degrees.
- **Sensitivities** use the prefix/suffix formula of `experiments/stage4/sensitivity_precision.py`. They agree with it to ≤ 5e-15 and with central finite differences to ≤ 1e-8 (tested). For these palindromic lists g_j = g_(d−j) to ≤ 3e-16.

## How to run

```
.venv/Scripts/python.exe experiments/stage4_revised/run_correlations.py
```
The script is deterministic. It took 65 s in the foreground with BLAS capped at 8 threads (part A 12 s), so it was not run detached.

Tests: same invocation as parts 1–2 (venv NumPy 2.4.6, user-site pytest appended after the venv). Result: **91 passed**, 79 before plus 12 new.

## Checks

- **Mirror sanity test (required):** under nearest rounding, the mirror correlation is **exactly 1.0** (bitwise, not within a tolerance) for:
  - synthetic palindromes at d = 10, 11, 160, 499 and 500, on binary and non-binary steps;
  - every one of the 42 library lists at all 6 exact binary grids, plus 3 draws each.
  - In the full run it is 1.0 in 252/252 exact-grid and 10,080/10,080 draw designs, and every mirrored pair is equal (`mirror_equal_fraction` = 1).
  - Every library list is an exact palindrome (max |φ_j − φ_(d−j)| = 0).
  - A control test confirms that a generic, non-palindromic list does *not* give 1.
- The draws' seeds and h values agree with `results/stage4_revised/ensemble_draws.csv`: **0 mismatches** in 10,080.
- The quadratic-form code returns exactly 1 for Σ = I/12 and exactly 2 for perfectly mirror-paired errors with symmetric g when d is odd (tested).

## Results

### g†Σg ratio vs the manuscript's 1.8–2.2

Summary over the 36 (list, bit depth) cells per scheme, M2, 400 draws:

| Scheme | ratio at argmax: median (min–max) | grid median of ratio: median (min–max) | mirror-only at argmax |
|---|---|---|---|
| nearest | **2.05** (1.81–3.02) | 1.99 (1.29–2.01) | 2.00 (1.99–2.00) |
| nearest + sum correction | 1.21 (0.97–1.59) | 1.28 (1.01–1.35) | 1.20 |
| sigma-delta | 1.82 (1.18–2.13) | 0.99 (0.91–1.16) | 1.00 |

- **Nearest agrees with the manuscript.** At 20–32 bits, all 24 subset cells have ratio at argmax in 1.81–2.26 and grid median 1.94–2.01.
- Mirror pairing alone accounts for it. The mirror-only ratio is 2.00, Σ's diagonal is ≈ 0.083 ≈ 1/12, and the ensemble correlation of each mirrored pair is 1.0000. The mean |correlation| of the other entries is 0.040, which is the sampling-noise level for 400 draws.
  - Reason: a palindrome under nearest rounding gives r_j = r_(d−j), and g_j = g_(d−j). Each mirrored pair therefore adds coherently, which doubles the variance. Away from that pairing the errors are close to independent.
- **Coarse words break it for sign lists.** sign d=499 pyqsp at 12 bits: ratio at argmax 3.02, grid-max ratio 21.5, readout ratio at argmax 33.9 (grid max 49.0). At 16 bits: 2.54, 6.09 and 11.5. sign d=161 QSPPACK at 12 bits: grid-max ratio 4.79, readout grid max 8.81.
  - **Dropping the near-zero phases restores ≈ 2.** sign d=499 at 12 bits becomes 1.64 at argmax and 1.58 at grid max; at 16 bits, 2.32 and 1.80.
  - So the extra inflation comes from the phases that round to word zero. Those are 55.6% (12 bits) and 32.0% (16 bits) of the degree-499 sign list, which matches the plan's "30–56%". Their errors −φ_j/h all scale with 1/h and so are correlated across the ensemble.
  - This is the regime where the paper expects coherent growth. Whether it moves the degree exponent is a Stage 5 question and was not tested here.
- **40 draws are too few for Σ.** With 40 draws the nearest ratio at argmax ranges 1.01–3.12 (median 1.90), against 1.81–3.02 with 400 draws. Use the 400-draw values.
- **Sum correction (≈ 1.2)** is lower only because the correction loads the summed error onto the last word. For cosine d=500 at 16 bits, Var(r_d) = 94.5 (vs ≈ 0.083 for the other phases), which is 70% of the diagonal sum. This is a property of the scheme, not evidence of cancellation. Its ratio is not comparable to the manuscript's value, which concerns nearest/mirror pairing.
- **Sigma-delta** has no mirror pairing (mirror-only 1.00). Its ratio varies with x (grid median 0.99, at argmax 1.82). The noise-shaping correlation helps at most x but not at the error's argmax.

### Half-list lag and mirror correlations, all 42 lists (40 draws each)

Medians over all draws, with the 10–90% band:

| Scheme | half_lag1 | full_lag1 | mirror_corr |
|---|---|---|---|
| nearest | −0.028 [−0.32, 0.17] | −0.019 | 1.000 [1.000, 1.000] |
| nearest + sum correction | −0.028 [−0.32, 0.17] | −0.010 | 0.61 [0.21, 1.00] |
| sigma-delta | −0.48 [−0.62, −0.26] | −0.49 | −0.13 [−0.56, 0.81] |

- **Nearest:** the half-list lag correlations are small at high degree. For d = 499–500, the median half_lag1 per configuration lies in −0.03…+0.02, with a band of about ±0.1. The exceptions are the sign lists at 12–16 bits, e.g. [−0.41, 0.14] at 12 bits. Short lists account for most of the wide all-list band.
- **Exact binary grid vs draws:** the exact grid can sit at the edge of the band. sign d=499 at 12 bits has half_lag1 = −0.476 on the exact grid against a draw median of −0.03 [−0.41, 0.14]. A single binary grid is therefore not representative, which is the case for the ensembles.
- **Near-zero phases add positive lag correlation in sign lists at coarse words.** For sign d=499 pyqsp, `half_sum_1_10` has median 1.03 at 12 bits and 0.36 at 16 bits. Without near-zero phases it is −0.08 at both depths. For QSPPACK: 0.71 and 0.29 with them, −0.07 without. Cosine and sine lists (≤ 8% near-zero) change little.
- **Sigma-delta:** half_lag1 ≈ −0.48 is the expected first-difference structure (r_j = c_j − c_(j−1) with a bounded carry). The sum of lags 1–10 is −0.50, the identity value.

### Finding to flag: negative near-zero phases on non-binary steps

On the exact binary grid, every phase with |φ̃| < h/2 is stored as word 0 with error exactly −φ̃ (tested). In the 4.4 draws, h does not divide 2π, and the quantizer leaves word indices unreduced (our 4.4 modelling choice). As a result, a small **negative** phase wraps to 2π − |φ̃| and is stored as k ≈ 2π/h, with error ≈ the fractional part of 2π/h. That error is the same for every such phase in a draw.
- Example, sign d=499 at 12 bits: 55.6% of phases are near zero (27.6–28.0% negative), but only a median 26% are stored as word 0 in the draws.
- These phases are therefore correlated with one another on non-binary steps. That is partly an artifact of how a non-binary grid represents 2π.
- Prof. Hen should confirm how the ensemble should treat wrap-around: reduce modulo the word, or store signed words. This sits alongside the open question of whether the 40 draws apply to every scheme.

## Limits

- The ratio uses the first-order (linear) error model and sampled grids. It describes ensemble variance, not the maximum error.
- Σ is estimated on 6 lists only, as the plan specifies. The near-zero exclusion for Σ uses the octave's largest h.
- The application-domain restriction is not applied to the ratios; the whole grid is used.
- Checks verify the stated properties; they do not establish a scaling law.
