# Revised Stage 4, item 4.8: ball-arithmetic enclosures at d >= 320

Prof. Hen's 4.8 asks for python-flint ball-arithmetic enclosures for every list at d >= 320, at 16 and 32 bits. This note
describes what `flint_enclosures.py` computes, which assumptions it uses, and what it does **not** show. Nothing here has
been reviewed by Prof. Hen. Nothing is committed or pushed. The enclosure is one layer (phase storage). It does not
certify the target approximation, the solver, or the binary64 evaluator used elsewhere.

## What was run

- **Lists:** the 12 library lists with d >= 320 (cosine d = 320 and 500, sine d = 321 and 499, sign d = 321 and 499, each
  from pyqsp and from Python QSPPACK).
- **Configurations per list (10):** the three existing schemes (nearest, last-phase sum correction, sigma-delta) at 16 and
  32 bits, plus nearest rounding at 12, 20, 24 and 28 bits, so nearest covers all six exact binary grids. The first six
  are the requested "core" tier, the other four are tagged `extra` in the `tier` column. No other scheme exists yet in
  `experiments/stage4_revised` (the 4.7 schemes are not built), so none was added.
- **Quantity:** the unitary error `E(x) = ||U_q(x) - U_p(x)||_2` over x in [-1, 1], where p is the stored baseline list
  and q the stored rounded list. Matrix-element and readout errors are **not** enclosed.
- **Inputs:** baseline phases from `data/phases/stage2` (`full_phases` for pyqsp, `python_qsppack.phases` for QSPPACK).
  Rounded phases are the stored binary64 `rounded_phases` in `data/quantized/stage3`. They are treated as exact numbers
  (every binary64 value is an exact dyadic rational). They are never requantized.

## Method

1. **First rows only.** For real x, `U(x)` is in SU(2), so `U_q - U_p = [[a, b], [-conj(b), conj(a)]]` and
   `||U_q - U_p||_2 = sqrt(|a|^2 + |b|^2)`. Here `(a, b)` is the first row of the difference. Only the first row of each
   product is propagated (row vector times `W(x)`, then times `D(phi)`), in the same order as `evaluate_qsp`.
   The test `test_first_row_formula_matches_full_matrix_operator_norm` checks this against the full 2x2 operator norm.
2. **Ball evaluation at nodes.** The nodes are `theta_k = k*pi/N` (k = 0..N), `x_k = cos(theta_k)`, with N = 33(d+1)
   (d = 500 gives N = 16533). The angle is a ball (`arb.pi()*k/N`). Cosine, sine, `e^(+-i phi)` and every product are
   `arb`/`acb` balls. The upper endpoint of the ball for `E(x_k)` is used, so `max_k upper(E(x_k))` is a rigorous upper
   bound on the node maximum in exact arithmetic.
3. **Bernstein step.** Each entry of `U(cos(theta))` is a trigonometric polynomial of degree d in theta, so `T = U_q - U_p`
   is a matrix-valued trigonometric polynomial of degree m = d. Bernstein's inequality holds for Banach-space-valued
   trigonometric polynomials (apply the scalar inequality to every linear functional), so `sup ||T'|| <= m sup ||T||`.
   `E` is even in theta (`Z W(theta) Z = W(-theta)` with `Z` diagonal, so `U(-theta) = Z U(theta) Z`) and `2 pi`-periodic.
   Therefore the supremum over the real line equals the supremum over [0, pi]. Every theta in [0, pi] is within
   `pi/(2N)` of a node, so
   `sup E <= max_k E(theta_k) / (1 - m*pi/(2N))`. The factor is computed in ball arithmetic and rounded up. For
   d = 500 it is 1.0499, for d = 320 and d = 499 also 1.0499 (see the CSV, `certified_over_sampled` 1.04982-1.04987).
   This is the same construction as `revised_common.certified_factor`, but now every node value is a ball.
4. **Precision.** The working precision is `64*ceil((d+128)/64)` bits (640 for d = 499 and 500, 448 for d = 320 and 321).
   Ball radii grow by up to a factor 2 per product step (|cos|+|sin| up to sqrt(2), times sqrt(2) for the bounding box of a
   rotated complex ball). A 128-bit ball at d = 499 reaches radius > 1e11, so the rule matters
   (`test_precision_rule_covers_ball_growth`). The run requires the largest grid-ball radius to be < 1e-18.
5. **Checkpoints.** Work is split into 336 chunks of 500 nodes, one JSON file each in `results/stage4_revised/flint_chunks/`.
   Each file stores a digest of all phase lists, N and the precision, and the exact upper endpoint as an integer pair
   (mantissa, exponent). `run` skips chunks whose digest matches, so it can be interrupted and resumed.

## Columns of `results/stage4_revised/flint_enclosures.csv`

| Column | Meaning |
|---|---|
| `list`, `d`, `bits`, `scheme` | the configuration (`list` = case_id + solver) |
| `sampled_max` | **(b) sampled:** binary64 `evaluate_qsp` + `np.linalg.norm(..., 2)`, maximum over the same N+1 nodes. A lower estimate of the supremum, not rigorous. |
| `certified_upper_bound` | **(a) certified:** `max_k upper(E_k)` divided by the Bernstein factor, rounded up to a binary64. Rigorous under the assumptions below. |
| `ball_radius` | largest radius of any node ball for E (width of the evaluation enclosure, not of the Bernstein gap) |
| `precision_bits_used` | ball working precision |
| `runtime_s` | CPU seconds of ball arithmetic for the list plus the binary64 sampling, divided evenly over its 10 configurations (one sweep serves all 10) |
| `tier` | `core` (16/32 bits, 3 schemes) or `extra` (nearest at 12/20/24/28) |
| `grid_ball_max_upper`, `argmax_x`, `bernstein_factor_upper` | the pieces of the certificate and the node where the ball maximum sits |
| `binary64_minus_ball_mid` | sampled value minus the largest ball midpoint (a check on the binary64 evaluator at the nodes) |
| `first_pass_sampled_max`, `certified_over_sampled` | the Stage 3/4 first-pass sampled value (old grid) and the ratio certified/sampled |

The sampled and certified columns are different quantities and are kept apart on purpose.

## Results (executed 2026-12-15, python-flint 0.9.0, 12 workers, 192 s wall for the ball sweep)

- **Coverage:** 120 rows = 12 lists x 10 configurations. The 72 core rows give 36 rows at 16 bits and 36 at 32 bits.
- **certified >= sampled in every row**, and certified >= the first-pass sampled value in every row. The ratio
  certified/sampled is 1.04982 to 1.04987.
- **Ball width:** the largest node-ball radius is 5.6e-83, far below any error in the table (smallest about 1e-8).
- **Binary64 evaluator at the nodes:** the largest |sampled - largest ball midpoint| is 3.0e-15.
- **Against the part 1 fit-grid certified maximum** (`part1_measurements.csv`, binary64 evaluation, 33(d+1) points, so
  N differs by one): ratio 0.99953 to 1.00033. So the binary64 certified numbers of part 1 were not off by more than
  about 0.05% for these 120 configurations. This is a comparison, not a requirement; it is not a rigorous statement
  about binary64 evaluation.
- **Cross-check with the first-pass mpmath 40/70-digit values** (`flint_enclosures.py crosscheck`, output
  `flint_mpmath_crosscheck.csv`): all 184 pointwise unitary values at the d = 499/500 spot-check abscissae (36
  configurations, 28 and 32 bits, same stored phases, same x) were recomputed with balls at 640 bits.
  - Every mp70 value lies inside its ball (radius at most 4.3e-115) widened by 1e-55. The largest difference between
    the ball midpoint and mp70 is 3.0e-70, which is about mp70's own rounding level.
  - Largest difference to mp40: 2.8e-40, matching the first pass's reported 40-versus-70-digit change of 5e-40.
  - Largest difference to the binary64 value stored in the first pass: 3.9e-15.
  - Where a certified bound exists (122 of the 184 points: all schemes at 32 bits and nearest at 28 bits; the 28-bit corrected and sigma-delta configurations are
    not in the table), the bound is at or above the enclosed pointwise value in every case.

## Assumptions (what the certificate depends on)

1. **The stored binary64 phases are the phases.** The rounded list is the `rounded_phases` value stored by Stage 3
   (`words * step` in binary64), not the ideal real `k*2pi/2^b`. The two differ by up to about 1e-16 per phase, which
   is far below the error being measured but is not zero.
2. The signal is the exact `x = cos(theta)`, `sqrt(1-x^2) = sin(theta)` on [0, pi], with the Wx signal / Z phase
   convention of `stage1/forward.py`. Other conventions (4.10) are separate runs.
3. Trusted components: python-flint 0.9.0 / Arb ball arithmetic, the JSON inputs, Bernstein's inequality for
   vector-valued trigonometric polynomials, the SU(2) norm identity, and the evenness argument above.
4. Degree m = d is the true trigonometric degree. A smaller effective degree would only make the bound conservative.

## What this does NOT prove

- It does **not** prove anything about the target approximation error, the solver output, or the binary64 evaluator's
  error elsewhere. It encloses the quantization error of the **stored** lists only.
- It is an **upper bound**. It is about 5% above the sampled values by construction (the Bernstein factor), not a
  sharp supremum. The true supremum lies between the largest node value and the certified bound, but only the upper
  side is rigorous here (the `sampled_max` column is not).
- It covers only the unitary spectral-norm metric on the global domain [-1, 1]. The matrix-element and readout errors
  and the application-domain maxima are not enclosed.
- It is not an enclosure of any ensemble draw (4.4); the six exact binary grids and the stored words only.
- It does not show any scaling law and does not carry a Stage 5 interpretation.
- Passing `certified >= sampled` is a consistency check of the two columns. It does not certify that the sampled value
  is correct.

## Reproducing

```
.venv/Scripts/python.exe -m pip install python-flint==0.9.0   # already present in .venv
.venv/Scripts/python.exe experiments/stage4_revised/flint_enclosures.py all --workers 12   # about 5 min; run detached
```
`all` = `run` (checkpointed, resumable, about 3 min wall) + `assemble` (CSV, binary64 sampling) + `crosscheck`.
The detached form used was `Win32_Process.Create` with the output in `results/stage4_revised/flint_run.log`.
Outputs: `results/stage4_revised/flint_enclosures.csv`, `flint_summary.json`, `flint_mpmath_crosscheck.csv`,
`flint_chunks/` (336 checkpoint files).
Tests: `.venv/Scripts/python.exe -m pytest tests/stage4_revised/test_flint_enclosures.py` (14 tests, including
`test_known_case_d1_is_enclosed_exactly`, where the closed-form supremum `2 max(|sin(dS/2)|, |sin(dT/2)|)` for d = 1
is enclosed from above and the bound exceeds it by under 1%).
`python-flint` is not in `pyproject.toml`; adding it to the `validation` extra is left to Anish.
