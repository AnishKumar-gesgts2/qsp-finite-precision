# Revised Stage 4, part 1: items 4.1–4.3

Run 2026-12-14 (overnight). Follows `notes/Stage 4 Revised Plan.md` and Prof. Hen's revised description (Dec 13, 2026; local private copy, not committed). Item numbers are his. **Not committed.** First-pass Stage 4 outputs (`results/stage4/`, `experiments/stage4/`) were only read; none of them was modified.

## What was implemented

| File | Purpose |
|---|---|
| `experiments/stage4_revised/revised_common.py` | Grid builder (three modes), certified factor and bounds, palindrome flag |
| `experiments/stage4_revised/run_part1.py` | Evaluates all 756 Stage 3 configurations on three grids, then runs the reproduction and comparison checks |
| `tests/stage4_revised/test_part1.py` | pytest tests: grid sizes, certified factor, palindrome flag |
| `results/stage4_revised/part1_measurements.csv` | 756 rows: M1–M3 sampled maxima and certified bounds, globally and on the application domain, for each grid, plus the palindrome flag and mismatch fraction |
| `results/stage4_revised/part1_summary.json` | Reproduction result, grid comparison, certificate check, palindrome counts and source hashes |

**Grids** (Chebyshev–Lobatto points, equispaced in θ with x = cos θ; sign targets also get the exact gap edges ±gap, as in the first pass):
- `old`: max(10d+1, 1025) points. This is the first-pass grid, kept only to reproduce the first-pass numbers.
- `standard`: max(10(d+1), 1025) points (4.1). The 1025-point floor is our choice; it keeps small-degree cases at least as dense as before.
- `fit`: max(33(d+1), 1025) points. This is the grid for anything that enters a Stage 5 fit (4.2).

**Certified bound (4.2).** We used m = d, the polynomial degree (d+1 phases), and N = (number of Lobatto points) − 1 intervals. Here is why m = d. With x = cos θ, every entry of U(x) is a trigonometric polynomial of degree d in θ. That includes the √(1−x²)·Q(x) entries, because sin θ · Q(cos θ) has degree d. So each metric (operator norm, modulus or real/imaginary part of a difference) is a norm of a degree-d trigonometric polynomial. Every θ lies within π/(2N) of a sample, and Bernstein's inequality then gives max ≤ sampled max / (1 − dπ/(2N)). Global columns use exactly this formula. The gap edges only shrink the spacing, so using N from the Lobatto points alone is conservative.

The plain quotient is not rigorous on an application sub-domain, because the derivative bound uses the *global* maximum. So the `*_application_max_certified` columns use s_app + (dπ/2N)·(global certified bound) instead. This value is never smaller than s_app/(1 − dπ/2N). This is our choice; it is worth asking Prof. Hen whether he wants the plain quotient there.

The certificate covers exact arithmetic on the stored phases. Binary64 evaluation error (about 1e-14, see the first-pass mpmath checks) is a separate error layer.

**Palindrome flag (4.1).** `palindrome` is true when the rounded words satisfy w_j = w_{d−j} for every j. `palindrome_mismatch_fraction` is the fraction of positions j with w_j ≠ w_{d−j}. `baseline_asymmetry` is max_j |φ_j − φ_{d−j}| for the full-precision list.

## How to run

```
.venv/Scripts/python.exe experiments/stage4_revised/run_part1.py --workers 8
```
This took 62 s with 8 worker processes (one BLAS thread each).

pytest is not installed in `.venv`, and nothing was installed. The suite was run with the existing user-site pytest 8.4.2, appended *after* the venv's site-packages so the venv's NumPy 2.4.6 is still the one imported:
```
.venv/Scripts/python.exe -c "import sys; sys.path.append(r'C:/Users/notso/AppData/Local/Packages/PythonSoftwareFoundation.Python.3.11_qbz5n2kfra8p0/LocalCache/local-packages/Python311/site-packages'); import pytest; sys.exit(pytest.main(['tests','-q','-p','no:cacheprovider']))"
```
Result: **72 passed** (the whole suite, stages 1–5 including the 14 new tests), in 20.5 s.

An earlier attempt put the user site *first* on PYTHONPATH. That loaded the user-site NumPy 2.3.3 and failed one test, the stage 5 `test_tables_regenerate_identically`, by a last-digit difference in `q1_fits.csv`. That failure comes from the environment, not the code. Don't run the suite that way.

## Results

**(d) Reproduction on the old grid.** All 756 configurations were re-quantized, and their words and rounded phases match the saved Stage 3 files bit for bit. We compared 4,536 values (3 metrics × global/application × 756 rows) with `results/stage4/measurements.csv` (sha256 `de5d22e6…9cb9f31f`) at tolerance |Δ| ≤ 2e-12 + 2e-9·|old|, the same tolerance as the first-pass audit:
- **PASS: 0 failures, 0 point-count mismatches.**
- Largest absolute difference: 3.99e-15.
- Largest relative difference: 2.85e-7. This occurs at 32-bit values around 1e-8, where 4e-15 is binary64 noise.
- 416 of the 4,536 values match exactly. The rest differ only at roundoff level, because the first pass computed its curves with a different evaluation path.

**Old grid compared with the new grids** (ratio of sampled maxima over all 756 rows):

| Metric (global max) | standard / old: min, median, max | fit / old: min, median, max |
|---|---|---|
| M1 unitary | 0.9942, 1.0000, 1.0045 | 0.99959, 1.000005, 1.0054 |
| M2 matrix element | 0.9936, 1.0000, 1.0058 | 0.99963, 1.000023, 1.0064 |
| M3 readout | 0.9919, 1.0000, 1.0079 | 0.99931, 1.000072, 1.0080 |

The application-domain ratios are similar (all within 0.9933–1.0064). Rows with d ≤ 101 have identical old and standard grids because of the 1025-point floor, so their ratio is exactly 1. In short, moving to the new grid changes any sampled maximum by at most 0.8%. That is a grid effect.

**Cross-grid certificate check.** We checked every sampled maximum on every grid against the certified bound from every grid (including the application columns), allowing 1e-12 + 1e-9 × bound for evaluation error. **Violations: 0.** So the denser grids never exceed the coarse-grid certificates, as the lemma predicts.

**Certified factors actually used:**

| Grid | Factor range |
|---|---|
| old | 1.0156 to 1.1864 (d = 500, N = 5000 = 10m, matching his 1.186) |
| standard | 1.0156 to 1.1860 |
| fit | 1.0156 to 1.0499 (his ≈1.05) |

Example rows (pyqsp, 16 bits, M1 unitary global; each cell is sampled max → certified bound):

| Configuration | old (5001 pts) | standard | fit (≈16.5k pts) |
|---|---|---|---|
| cos d=500 nearest | 0.002351 → 0.002789 | 0.002353 → 0.002790 | 0.002352 → 0.002470 |
| cos d=500 corrected | 0.002431 → 0.002884 | 0.002437 → 0.002890 | 0.002437 → 0.002559 |
| cos d=500 sigma-delta | 0.003553 → 0.004216 | 0.003569 → 0.004233 | 0.003570 → 0.003748 |
| sign d=499 nearest | 0.001775 → 0.002105 | 0.001774 → 0.002104 | 0.001775 → 0.001863 |
| sine d=499 sigma-delta | 0.003189 → 0.003783 | 0.003197 → 0.003791 | 0.003197 → 0.003356 |

**Palindrome flags.** Both solvers' full-precision lists are exactly palindromic (baseline asymmetry 0.0).

| Scheme | Still palindromic | Mismatch fraction, mean | Mismatch fraction, max |
|---|---|---|---|
| nearest | 252 / 252 | 0 | 0 |
| corrected (last-phase sum fix) | 38 / 252 | 3.7% | 18.2% |
| sigma-delta | 20 / 252 | 31.1% | **65.9%** |

The 65.9% maximum matches his "breaks the palindrome in up to 66% of word positions". Overall, 310 of 756 configurations are still palindromic.

## Limitations and not done here
- These are still sampled values. The certificate bounds the continuous maximum only for exact arithmetic on the stored words; binary64 evaluation is separate. Ball-arithmetic enclosures (4.8) need python-flint, which is not installed and needs approval.
- 4.1's "Stage 2 verifier tolerant of environment change, tested in a fresh venv" was **not** done in this task. It is outside this node's assignment and would need a fresh venv.
- The application-domain certificate formula is our conservative choice (see above).
- 4.4 ensembles, 4.5 correlations and 4.10 belong to later tasks.
