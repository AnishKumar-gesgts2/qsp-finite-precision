# Revised Stage 4, items 4.6 (sensitivities) and 4.9 (fixed-degree sweep): 2026-12-15

Nothing here is committed or pushed, Stage 5 fits were not run, and none of it has been reviewed by Prof. Hen. First-pass results (`results/stage3`, `results/stage4`, `experiments/stage4`, `data`) were only read. The four error layers stay separate: the **target-approximation** error (polynomial vs target), the **solver/synthesis** error (circuit vs polynomial, about 1e-14 everywhere here), the **floating-point evaluation** error (binary64, about 1e-14), and the **phase-storage** error that M1 and the sensitivity model measure. Everything below is a sampled maximum on the stated grid unless it says "analytic"; none of it is a certified bound.

Files: `sensitivities.csv`, `sensitivities_tv.csv`, `sweep_fixed_degree.csv`, `sweep_trends.csv`, this note. Scripts: `sens_common.py`, `run_sensitivities.py`, `run_fixed_degree_sweep.py`, `summarize_sens_sweep.py`; tests `tests/stage4_revised/test_sens_sweep.py`. Run outputs and headline numbers: `results/stage4_revised/sens_chunks/`, `sens_summary.json`, `sweep_chunks/`, `sweep_summary.json`, `sens_sweep_headlines.json` (every number quoted below is in that JSON or in the CSVs).

## 4.6 Sensitivity profiles

**Setup.** Six lists, the 4.5 covariance subset: cosine d500 pyqsp, cosine d160 QSPPACK, sine d499 pyqsp, sine d161 QSPPACK, sign d499 pyqsp, sign d161 QSPPACK. g_j(x) = dP/dφ_j with P = U[0,0], computed by the prefix/suffix formula of `correlation_common.sensitivities` (checked here against central finite differences again, to 1e-8, in the tests). Grid: "standard", max(10(d+1), 1025) Chebyshev–Lobatto points plus the exact sign-gap edges. Schemes: the three Stage 3 schemes and the three 4.7 schemes (`run_new_schemes.py` already existed, so all six are included), at 12–32 bits, on the exact binary grid and on the 4.4 grid-step ensemble (40 draws; dither uses 60 dither realizations, as in 4.7). 432 configurations × design rows in `sensitivities.csv` (median and 10–90% band over draws; the binary-grid row is a single deterministic value except dither).

Definitions (ours, all stated in `sens_common.py`): TV[g](x) = Σ_j |g_{j+1} − g_j| along the phase index; TV[Re g] and TV[Im g] likewise; "readout TV" is the part the solver reads (Im for pyqsp, Re for QSPPACK). Max|S_k|/h is the largest running sum of the per-phase storage errors in units of h. The first-order model is P(rounded) − P(original) ≈ Σ_j g_j ε_j, with ε_j the actual per-phase storage error. The **Abel bound** (our derivation, summation by parts) is |Σ g_j ε_j| ≤ max_{k<d}|S_k|·TV[g](x) + |S_d|·|g_d(x)|; it is the bound that links "small running sums" and "variation of g" to the error.

### TV[g] and its ceiling 2d

|g_j(x)| ≤ 1 (a matrix element of a product of unitaries), so each increment is ≤ 2 and TV ≤ 2d. All six lists have max|g| = 1.000 on the grid.

| list | 2d | max_x TV[g] | max/2d | TV[g] at x = 0 | max TV[Re g]/2d | max TV[Im g]/2d | readout TV max/2d | median over x of TV/2d |
|---|---|---|---|---|---|---|---|---|
| cosine d160 QSPPACK | 320 | 318.7 | 0.996 | exactly 2d | 0.862 | 0.498 | 0.862 | 0.441 |
| cosine d500 pyqsp | 1000 | 995.9 | 0.996 | exactly 2d | 0.498 | 0.862 | 0.862 | 0.437 |
| sine d161 QSPPACK | 322 | 230.1 | 0.714 | 0 | 0.626 | 0.344 | 0.626 | 0.438 |
| sine d499 pyqsp | 998 | 720.4 | 0.722 | 0 | 0.358 | 0.627 | 0.627 | 0.434 |
| sign d161 QSPPACK | 322 | 212.4 | 0.660 | 0 | 0.584 | 0.553 | 0.584 | 0.466 |
| sign d499 pyqsp | 998 | 673.1 | 0.674 | 0 | 0.563 | 0.585 | 0.585 | 0.469 |

- **Does TV[g] hit its ceiling 2d?** Only for the cosine lists, and there it does so for a structural reason, not because of these phases: at x = 0 the circuit is a product of X-type factors, g_j alternates in sign, and TV = 2d **exactly for any even-degree phase list** (analytic; the tests check it on random phases at d = 8, 40, 160). The grid maximum 0.996 is just the nearest grid x to 0. The odd-degree families (sine, sign) have P(0) = 0 and g(0) = 0, and never get above 0.66–0.72 of the ceiling on the grid. At x = ±1 every g_j is the same number and TV = 0. The cosine lists spend only 0.1–0.4% of the grid above 0.9·ceiling; the typical (median) TV is about 0.44·2d for all three families.
- So TV[g] is a quantity of order d on the whole grid (median ≈ 0.44 · 2d), with no list reaching a value that the ceiling would make impossible. Not established: whether TV scales exactly like d for other degrees (only d ≈ 160 and ≈ 500 were computed here).

### First-order prediction against the actual error

Pooled over the six lists and the six bit depths (h-ensemble designs, 1,440 realizations per scheme; 2,160 for dither):

- The first-order matrix-element error max_x|Σ g_j ε_j| divided by the actual max_x|P(rounded) − P| has median 1.0000 for every scheme. At 12 bits the 1–99% range is 0.990–1.009 (worst scheme, symmetric sigma-delta; nearest 0.994–1.007). From 20 bits upward the ratio equals 1.0000 to the printed 4 decimals. The relative max-norm residual max|Δ − Σ g ε|/max|Δ| has a 90th percentile of 0.7–1.2% over all schemes.
- The readout version (real or imaginary part) is slightly looser: the 1–99% range is 0.96–1.03 (worst: symmetric sigma-delta), and 0.99–1.01 for nearest.
- So **the first-order model is accurate for every scheme** in this range, including the new ones. The error of these rounded circuits is, to about 1%, a linear function of the storage errors, so the question is how the ε_j line up with g_j(x), not whether the model holds. (First-order only: nothing is claimed for a bit depth below 12.)

### max_k |S_k|/h per scheme (pooled median over 6 lists × 6 depths × draws; 10–90% band)

| scheme | max\|S_k\|/h | Abel bound / actual matrix-element error (median; 10–90%; min–max) | actual error / nearest error (paired on the same h; median; 10–90%) |
|---|---|---|---|
| nearest | 6.2 (2.7–14.2) | 194 (66–529; 24–1074) | 1 |
| corrected (last word) | 6.2 (2.7–14.2) | 146 (61–368; 24–617) | 1.21 (0.99–1.66) |
| sigma_delta | 0.499 (0.495–0.500) | 13.7 (8.3–22.9; 4.7–36.7) | 1.09 (0.76–1.60) |
| sym_corrected (new) | 4.1 (2.1–8.0) | 100 (46–229; 19–423) | 1.20 (1.00–1.67) |
| sym_sigma_delta (new) | 0.89 (0.58–1.34) | 16.4 (9.6–27.8; 4.9–46.0) | 1.66 (1.29–2.11) |
| dither (new, 60 realizations) | 7.6 (4.0–14.9) | 236 (92–587; 34–1329) | 0.99 (0.78–1.24) |

(The "actual error" here is the matrix-element error M2 on the 'standard' grid, so the ratios are not the M1 ratios of `README_schemes.md`, which used another metric and the 'fit' grid.) The running-sum bounds of the schemes hold on every one of the recorded realizations (sigma-delta ≤ 1/2, symmetric sigma-delta ≤ 3/2 with total ≤ 1, symmetric sum correction total ≤ 1; tested on all chunk rows).

What the numbers say, and what they do not:

- Sigma-delta keeps max|S_k| at its guaranteed 1/2 h while nearest rounding reaches 6–14 h, and that makes the Abel bound about 14× instead of about 190× the actual error. That is the endpoint-type guarantee Prof. Hen mentioned; it is visible here.
- **But a smaller max|S_k| does not go with a smaller actual error.** Sigma-delta's matrix-element error is 1.09× nearest's (10–90% 0.76–1.60) and the symmetric version's is 1.66×. Across the six schemes of one (list, bit depth) the Spearman rank correlation between max|S|/h and the actual error has median **−0.60** (10–90%: −0.66 to −0.31; 36 groups), and the Abel bound has the same −0.60 against the actual error. The order of the schemes by this bound is, if anything, the reverse of their order by error.
- Over all realizations the Abel bound is 5–1300× the actual error (scheme medians 14–236×). That agrees with his remark that the bound built on oscillating sensitivities was loose by 10–1000× (Table 9 of his paper); we cannot say the same about his table itself, which we have not compared with our table entry by entry.
- **Not established:** why sigma-delta's interior error is not smaller. The data say only that the bound's ingredients (max|S|, TV[g]) do not order the schemes; they do not identify the mechanism. The sensitivities-oscillate explanation should stay unstated, as he asked. Also not tested: the continuous domain (grid maxima only), and the error profiles at specific x (we only have maxima).

## 4.9 Fixed-degree sweep

**Design.** Degrees d = 160 and 320 for cosine; sine and sign need odd degrees, so they use 161 and 321 (library degrees). Lists are generated with the Stage 2 tooling itself: `stage2.targets.build_target` and `stage2.library.generate_case`, which run pyqsp's symmetric Newton solver and the Python QSPPACK solver with all Stage 2 acceptance checks. At library parameters the regenerated lists equal the Stage 2 library bit for bit (tested for cosine d160). 82 distinct (family, degree, parameter) lists × 2 solvers = 164 phase lists, all generated; no failures.

Sweeps (knob changed, everything else at library settings):
- **tau (cosine, sine):** tau = f·τ_lib for f = 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, the library τ (omitted-tail goal 1e-7), and tau from tail goals 3e-7, 1e-6, 2e-6, 5e-6, 2e-5. Polynomial scale stays 0.5. tau runs from 0.05·τ_lib (τ ≈ 6.6 at d160, 14 at d320) up to 1.06·τ_lib.
- **sign_per (sign):** `sign_degree_per_delta` ∈ {2, 3, 4, 5, 6 (library), 8, 10, 15, 20}: delta = d/per and gap = 2/delta, so gap and transition sharpness move together at fixed degree. Gap range 0.012–0.25.
- **sign_prod (sign):** `sign_gap_product` ∈ {1.2, 1.4, 1.6, 1.8, 2 (library), 2.5, 3, 4, 6}: delta stays fixed and only the application gap = product/delta moves. **The coefficients and phases of these lists are bit-identical to the library list** (tested): this sweep changes which x count as "application" and the pass/fail verdict, nothing else. Its list-to-list spread of M1 is therefore the **seed-to-seed noise floor** of the 40-draw median (each list uses different seeds).

**Baseline-accuracy filter.** A list "meets baseline" when all Stage 2 acceptance checks pass for both solvers (convergence, synthesis ≤ 1e-10, unitarity, package agreement, QSPPACK check, bounded polynomial) **and** the application-domain error of the realized circuit against the target is ≤ the library's goal: 1e-6 for cosine/sine and 1e-2 for sign. Failing lists were still run and are in the CSV with `meets_baseline = False`, together with their achieved error (`baseline_application_error`; also `approximation_error` = polynomial vs target, and `synthesis_error` ≤ 4e-14 for every list), so the cut is checkable. Of 336 rows (sweep × list × solver × depth), 256 meet the baseline. Every exclusion is for target-approximation accuracy only: the only Stage 2 checks that fail are `baseline_accuracy` and the QSPPACK check (which contains the same accuracy test), in 20 of the 82 lists each; no list failed on solver convergence, synthesis, unitarity or boundedness. The two cosine tail-goal-2e-6 lists are marginal failures (error 1.0000000042e-6 and 1.0000000108e-6 against the goal 1e-6), because the tail goal 2e-6 times the scale 0.5 sits exactly on the goal. Admissible range found:

| sweep | d | passes | fails | largest passing error | smallest failing error |
|---|---|---|---|---|---|
| tau, cosine | 160 | τ/τ_lib 0.05 … 1.025 | ≥ 1.032 | 5.0e-7 | 1.0000000042e-6 (marginal: the goal is 1e-6) |
| tau, cosine | 320 | 0.05 … 1.015 | ≥ 1.020 | 5.0e-7 | 1.0000000108e-6 (marginal) |
| tau, sine | 161 | 0.05 … 1.032 | ≥ 1.043 | 9.98e-7 | 2.49e-6 |
| tau, sine | 321 | 0.05 … 1.020 | ≥ 1.026 | 9.999e-7 | 2.50e-6 |
| sign_per | 161 | gap 0.050 … 0.248 (per ≥ 4) | gap 0.025, 0.037 (per 2, 3) | 5.3e-3 | 1.3e-2 |
| sign_per | 321 | gap 0.025 … 0.125 | 0.012, 0.019 | 5.3e-3 | 1.3e-2 |
| sign_prod | 161 | gap 0.067 … 0.224 (product ≥ 1.8) | 0.045, 0.052, 0.060 | 9.8e-3 | 2.1e-2 |
| sign_prod | 321 | gap 0.034 … 0.112 | 0.022, 0.026, 0.030 | 9.8e-3 | 2.1e-2 |

Observation that matters for reading the sweep: **the library τ already sits at the top of the admissible tau range** (the goal 1e-6 is crossed between 1.5% and 4% above τ_lib at d = 160–321: last passing / first failing τ/τ_lib is 1.025/1.032 at d160, 1.015/1.020 at d320, 1.032/1.043 at d161 and 1.020/1.026 at d321). Fixed-degree variation of tau that "still meets baseline accuracy" can therefore only go *down* from the library, to arbitrarily small τ; there is no room above. For the sign function the library per = 6 is mid-range (per 4 – 20 pass).

M1 = max_x ‖U_rounded − U‖₂ on the 'fit' grid max(33(d+1), 1025), nearest rounding only, ensemble median of 40 seeded draws of h (4.4 rule), plus the exact binary-grid value, at 16 and 32 bits. The library list of every sweep reuses its 4.4 list index, so its row **equals** the corresponding median in `ensembles.csv` (tested to 1e-9 relative). `m1_over_worst` is M1/((d+1)h/2) per draw (median reported), the normalization used for the π/4 first look.

### What the numbers say

- **Degree doubling at library parameters** raises the M1 median by 1.42–1.69× (12 combinations of family × solver × depth), as the library lists also change τ and gap with d. This is the factor against which the fixed-degree spread should be read.
- **Spread of M1 at fixed degree over the passing lists** (16 bits; 32 bits is similar), max/min of the median:
  - tau sweeps, pyqsp lists: 1.6× (cosine d160), 3.0× (cosine d320), 3.0× (sine d161), 2.9× (sine d321); the QSPPACK lists give 1.6–2.7×. The largest values occur at the smallest τ (f = 0.05–0.25), where 72–93% of the phases are within h/2 of zero (`near_zero_fraction_exact_grid`).
  - sign_per sweeps, pyqsp: 1.6× (d161), 2.0× (d321), QSPPACK 1.5×/1.9×; the largest M1 is at per = 15 (67–69% of phases near zero).
  - If the lists with more than half of the phases near zero are set aside (a **post-hoc** restriction, chosen after seeing this pattern; 4–7 of 7–10 passing lists remain), the spread is 1.1–1.34× (16 and 32 bits, both solvers pooled in `sens_sweep_headlines.json`; the pyqsp 16-bit values are 1.11–1.25×). The noise floor measured from the bit-identical sign_prod lists is 1.10–1.28× (coefficient of variation 3–8%). So over the lists that are not dominated by near-zero phases, **the M1 median at fixed d varies by about as much as the seed noise of the 40-draw median does** (the largest restricted spread, 1.34× at d161 sign_per, 32 bits, is slightly above the largest noise-floor value); that is a narrower statement than "independent of tau and gap".
  - Across the tau and sign_per passing lists, the Spearman correlation between the near-zero fraction and `m1_over_worst` is 0.74 at 16 bits and 0.52 at 32 bits (104 list × solver rows each). M1/worst is 0.10–0.14 near the library settings and reaches 0.2–0.34 at the smallest τ. This agrees in direction with the 4.5 finding for the first-pass sign lists (near-zero phases, wrap-around, coherent error) but was not tested as a mechanism.
- In short: at fixed degree, changing tau or the gap within the accuracy-passing range moves M1 by up to 2–3×, but nearly all of that comes from lists whose phases are mostly near zero. Away from that corner the spread is comparable to the draw-to-draw noise, and well below the 1.4–1.7× that doubling the degree produces at library settings.

### Not established / limits

- **Not** a degree-scaling result and not an exponent: two degrees only, one per family, and nothing was fitted (Stage 5 stays on hold). The comparison "spread at fixed d against the factor for doubling d" is descriptive.
- Because the passing tau range is one-sided, we cannot say how M1 depends on tau *above* τ_lib; that region fails the 1e-6 goal. "Meets baseline accuracy" is the library's own goal (1e-6 / 1e-2); a stricter reading of "baseline" (the library's achieved 5e-8) would shrink the range to τ ≤ τ_lib, which is a subset of what was run (the f ≤ 1 rows).
- The sign_per sweep moves gap and transition sharpness together, so gap alone is not isolated; sign_prod isolates the gap definition but it does not alter the phases, so by construction it cannot show a gap effect on M1 (only on the application-domain M1, `m1_application_median`, which was recorded but not analysed here).
- Seeds: non-library lists use list indices 1000 + 2·job + solver, so their draws differ from the library draws; a few-percent difference in medians is draw noise.
- The 40-draw median only; no covariance, no other schemes, no exact-grid design analysis beyond the recorded exact-grid column.
- Everything is a sampled maximum, binary64, on the stated grid; the certified bound of 4.2 is stored (`m1_certified_median`) but not used in the discussion.

## Checks run (2026-12-15)

- `tests/stage4_revised/test_sens_sweep.py`: 26 tests pass. They check g against central finite differences, |g| ≤ 1 and TV ≤ 2d on random phases, TV exactly 2d at x = 0 for even d and 0 for odd d, the Abel identity and bound, the first-order model against actual errors at ε ~ 1e-8 (agreement 1e-6), the running-sum bounds on every recorded realization of all 36 chunks, `m1` agreement with `ensembles.csv` (within the standard-vs-fit grid effect, 2%), the tau-coefficient reproduction of the library, bit-for-bit library regeneration, the job table, the filter's consistency in the CSV, the library rows equal to `ensembles.csv`, and the bit-identical sign_prod phases.
- Full `tests/stage4_revised` suite: 114 passed (the whole folder, run from the repo root with `.venv/Scripts/python.exe -m pytest tests/stage4_revised -q`).
- Compute: 4.6 ran in the foreground in a few minutes (6 workers); the 4.9 sweep ran detached through WMI with 12 workers in 304 s, checkpointed per list (atomic chunk files; resumable).

## Regenerate

```
.venv/Scripts/python.exe experiments/stage4_revised/run_sensitivities.py --workers 6
.venv/Scripts/python.exe experiments/stage4_revised/run_fixed_degree_sweep.py --workers 12   # detached for a full run
.venv/Scripts/python.exe experiments/stage4_revised/summarize_sens_sweep.py
```

`--aggregate-only` rebuilds the CSVs from the chunks.
