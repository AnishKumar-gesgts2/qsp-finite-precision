# Revised Stage 4, part 2: item 4.4 grid-step ensembles

Run 2026-12-14 (overnight). Follows `notes/Stage 4 Revised Plan.md` and Prof. Hen's revised description (Dec 13, 2026; local private copy, not committed). **Not committed.** Stage 3 data, first-pass Stage 4 results and part-1 outputs were only read.

## Scope: full, nothing cut
- **Lists:** all 21 Stage 2 targets × 2 solvers (pyqsp, Python qsppack) = 42 phase lists, the same lists behind the 756 Stage 3/4 configurations.
- **Bit depths and schemes:** 6 bit depths (12–32) × 3 schemes (nearest, nearest + sum correction, sigma-delta).
- **Draws:** 40 draws of h per list and bit depth, plus the exact binary grid h = 2π/2^b as a fixed design point.
- **Rows:** 756 configurations × 41 = 30,996 evaluations.
- **Not done here:** the 400-draw covariance subset (it belongs to 4.5) and the three new schemes (4.7). Whether Prof. Hen wants the 40 draws for every scheme or only for nearest is still an open question to him. We ran all three.

## Design
- **h distribution:** h is log-uniform over the octave [2π/2^(b+1), 2π/2^b]. The upper end is the b-bit binary step.
- **Seeds:** each draw has its own seed, `SeedSequence(2026121404, spawn_key=(list_index, bits, draw)).generate_state(1, uint64)[0]`, and h = exp(`default_rng(seed)`.uniform(log lo, log hi)).
  - `list_index` is the list's position in `ensemble_summary.json → lists_order`: Stage 2 manifest order, pyqsp before python_qsppack.
  - Every seed and h is in `results/stage4_revised/ensemble_draws.csv`, with h given as repr and as float hex. There are 10,080 distinct seeds.
- **Paired draws (our choice):** the same h is used for all three schemes, so scheme comparisons are paired.
- **Quantizer with a general step:** `ensemble_common.quantize_step` is the Stage 3 quantizer with step h.
  - A non-binary h does not divide 2π, so word indices are not reduced mod 2^b. The stored phase is k·h, with k = round(wrap(φ)/h).
  - With h = 2π/2^b and modulus 2^b, it performs the same operations as `stage3.quantize`.
- **Metrics:** M1 (unitary), M2 (matrix element) and M3 (readout), each global and on the application domain. All use the part-1 `fit` grid, max(33(d+1), 1025) Chebyshev–Lobatto points, and the certified bound of 4.2.

## Files
| File | Content |
|---|---|
| `experiments/stage4_revised/ensemble_common.py` | Octave, seed rule, h draw, general-step quantizer, band statistics |
| `experiments/stage4_revised/run_ensembles.py` | Resumable parallel runner and aggregator |
| `tests/stage4_revised/test_ensembles.py` | 7 tests (below) |
| `experiments/stage4_revised/ensembles.csv` | 756 rows, one per list × bits × scheme. For each metric (global and application): median, p10, p90, min and max over the 40 draws, the exact-grid value, and the median certified bound. Also the number of palindromic draws, the median mismatch fraction and the largest per-phase \|error\|/h |
| `results/stage4_revised/ensemble_draws.csv` | 30,996 raw rows (one per draw, exact grid included): seed, h, h/(binary step), all metrics and certified bounds, palindrome flag |
| `results/stage4_revised/ensemble_summary.json` | Seed rule, list order, counts, octave violations, source hashes, ensembles.csv hash |
| `results/stage4_revised/ensemble_chunks/` | Checkpoints: 252 JSON files, one per list and bit depth, written atomically |

## How to run
```
.venv/Scripts/python.exe experiments/stage4_revised/run_ensembles.py --workers 8
```
- **Launch:** started detached through WMI `Win32_Process.Create`, with 8 worker processes and 1 BLAS thread each. Log: `results/stage4_revised/ensemble_run.log`.
- **Runtime:** 1,545 s (25.8 min), 22:01–22:27 PT.
- **Resume:** an existing chunk is skipped, so a crash resumes instead of restarting.
  - Test: one chunk was removed and the run repeated. Only that chunk was recomputed (9 s), and its rows were identical to the original's.
  - The aggregate `ensembles.csv` was regenerated with sha256 `2fbbd120…5868cd`.
- **Options:** `--draws N` and `--max-degree D` exist for reduced runs but were not used. `--aggregate-only` rebuilds the CSVs from the chunks.

## Checks
- **Tests:** `tests/stage4_revised/test_ensembles.py`, 7 passed. Full suite: **79 passed** in 23 s, run the same way as part 1 (venv NumPy 2.4.6 with the user-site pytest appended).
  - 40 draws for every list and bit depth, all inside the octave.
  - Determinism, and all 10,080 seeds distinct.
  - Pooled log2(h/lo) roughly uniform.
  - Exact binary grids reproduce `stage3.quantize`, and the saved `data/quantized/stage3` words and rounded phases, bit for bit for all 756 configurations.
  - Per-phase error bounds for a general h: nearest \|e\| ≤ h/2; sigma-delta running sum ≤ h/2; corrected total ≤ h/2.
- **Inside the run:** every exact-grid row was asserted equal to its Stage 3 file.
  - The aggregator found 0 octave violations.
  - The exact-grid metric values equal the part-1 `fit` columns exactly (relative difference 0).

## First results (numbers only; interpretation is for the checkpoint with Prof. Hen)
- **Width of the band:** the 10–90% band of the sampled M1 spans a factor p90/p10 of 1.89 (median over configurations; max 3.71) for nearest. For corrected it is 2.18 (max 4.28) and for sigma-delta 2.09 (max 3.62). Part of this width is h itself varying over a factor of 2.
- **The exact grid compared with the draws:** the draws' h is on average about 0.72 of the binary step, so raw medians sit below the exact-grid value (median ratio 0.73 for nearest).
  - After dividing each draw's M1 by h/(binary step), the median/exact ratio is 1.00 for nearest (range 0.58–2.06), 1.00 for corrected and 0.98 for sigma-delta.
  - On that normalized scale, the exact grid falls outside the draws' 10–90% band in 82/252 (nearest), 50/252 (corrected) and 63/252 (sigma-delta) configurations. By chance alone you would expect about 50.
  - So a single binary grid is a typical draw on average, but not always. This is why the single-sample Stage 5 fits are a first pass.
- **Scaling with bit depth:** the median M1 follows the step.
  - Slope of log2(median M1) per bit: nearest −0.997 (range −1.023 to −0.980), sigma-delta −0.996 (−1.006 to −0.983) across the 42 lists.
- **Example, cos d = 500 pyqsp, nearest, M1 median [10%, 90%]:**

  | Bits | Median | 10–90% band |
  |---|---|---|
  | 12 | 0.0245 | [0.0169, 0.0289] |
  | 16 | 1.42e-3 | [1.13e-3, 1.92e-3] |
  | 24 | 5.54e-6 | [4.26e-6, 7.83e-6] |
  | 32 | 2.41e-8 | [1.70e-8, 3.06e-8] |

- **Paired scheme ratios** (median M1 against nearest on the same h, over list × bits):
  - Corrected is 1.04–1.62× (median 1.23×), never below 1.
  - Sigma-delta is 0.82–1.76× (median 1.35×), below 1 in 0.8% of cases.
  - These are global maxima. The first-pass endpoint advantage of sigma-delta is a separate, application-domain question.
- **Palindrome:** nearest keeps the palindrome in all 10,080 draws. Corrected keeps it in 1,340 and sigma-delta in 674.
- **Error bounds:** the largest per-phase \|error\|/h is 0.49999 for nearest and 0.9995 for sigma-delta. For corrected it is up to 55.5, because the last word absorbs the rounded total, as in Stage 3.

## Limitations
- These are sampled maxima on the fit grid with the 4.2 certificate. That certificate is for exact arithmetic; binary64 evaluation error is a separate layer, and no ball-arithmetic check was done (4.8).
- The 10–90% band is an empirical quantile of 40 draws, so each quantile has noticeable sampling error.
- The general-step quantizer leaves k unreduced. For a non-binary h this is a modelling choice, not a hardware word format.
