# Revised Stage 4, item 4.10: offset representations (run 2026-12-15)

Item 4.10 of Prof. Hen's Dec 13 plan asks whether storing phases on a grid that misses their resting values (0, π/4, π/2) moves the fitted error exponent from about 0.6 toward 1. This note covers everything in 4.10 beyond the π/4 first look in `pi4_offset.md`. Nothing here is committed or pushed. No first-pass result (`results/stage3`, `results/stage4`, `experiments/stage4`, `data`) was touched. No Stage 5 fit was run. Prof. Hen has not seen any of it. These are numbers to bring to the checkpoint, not conclusions he has accepted.

**Words used.** *Result* = a number that the commands below regenerate, with its definition stated. *Lead* = an explanation or reading of those numbers that we have supported only partly, or that depends on a choice we made. Sampled maxima on a finite grid are not proofs, and nothing here is a scaling law.

## What was run

- **Error:** M1 = max over the 4.2 "fit" grid (33(d+1) Chebyshev–Lobatto points) of the operator-norm distance between the rounded circuit and the same list's own unrounded circuit (full 2×2 unitary, global x ∈ [−1, 1]). The CSV also has M1 × the 4.2 certified factor (1.05 at d ≥ 160), M1/((d+1)h/2), M1/(h√((d+1)/12)), the x = 1 value, and the interior (|x| ≤ 0.99) value.
- **Rounding:** native phases q are replaced by round_h(q + c) − c (nearest, ties up), then the circuit is rebuilt. Phases are not wrapped.
- **Grids (all rows):** decimal in radians k = 1…6 (h = 10⁻ᵏ); decimal in units of π k = 1…6 (h = π·10⁻ᵏ); fixed-point radian words b = 8…32 (h = 2⁻ᵇ); control: a binary word spanning one turn, b ∈ {8, 10, 12, 14, 16, 20, 24, 32} (h = 2π/2ᵇ, contains π/4 and π/2).
- **Offsets c (each grid):** 0, π/8, π/4, π/3 and "generic" = e/10 rad (chosen once, not tuned), plus **16 seeded offsets** c = u·h with u from `default_rng(SeedSequence(2026121502))`, the same 16 fractions for every list and grid.
- **Lists (147):**

| source | what | lists | degrees |
|---|---|---|---|
| `lib_pyqsp`, `lib_qsppack` | Stage 2 library, pyqsp symmetric and Python-QSPPACK | 21 + 21 | cos 10…500, sine/sign 11…499 |
| `laurent` | pyqsp `method="laurent"` (Wx, measurement x, eps 1e-8) on the library coefficients | 18 | d ≥ 20 |
| `single` | coefficients cast to float32, newton_solver at criteria 1e-6, phases stored as float32 | 18 | d ≥ 20 |
| `padded` | target built for degree 20 (cos) / 21 (sine, sign) but solved at a higher degree | 15 | 40…500 |
| `lowamp` | hamiltonian_scale or sign_scale 10⁻² and 10⁻⁴ | 36 | d ≥ 20 |
| `narrow` | sign with degree-per-δ 3, 1.5, 1 (library: 6), i.e. gap 2/δ down to 0.004 at d = 499 | 18 | 21…499 |

  Derived lists use the Stage 2 code and settings (`build_target`, `newton_solver`, criteria 1e-12), cached in `results/stage4_revised/offsets_lists/`. All 105 were generated without a failure. Synthesis error against each list's own target polynomial is in `offsets_lists_summary.json` (≤ 4e-14 for the symmetric ones, ≈ 1e-8 laurent, ≈ 4e-8 single precision, as its tolerance sets).
- **Sweep size:** 154,791 rows in `results/stage4_revised/offsets_sweep.csv` (65 MB; untracked, decide before any commit). Runtime 148 s on 12 worker processes (1 BLAS thread each), started detached through WMI `Win32_Process.Create`, one checkpoint chunk per list. Removing one chunk and re-running recomputed only that chunk and reproduced the same file hash.
- **Fast evaluator:** every library circuit is in SU(2), so ‖U − V‖₂ = √(|Δa|² + |Δb|²) for the first columns (a, b). This is checked against `np.linalg.norm(V − U, 2)` to 1e-12 (test), and against `evaluate_qsp` to ≤ 4e-12 on a grid that includes x close to ±1, where `evaluate_qsp`'s own √(1 − x²) loses digits (the conversion check below uses the exact sin θ). M1 compares two circuits built with the same x, so that loss does not enter M1.

### Fits

For each (list family, family, convention, grid) the exponent is the OLS slope of log M1 against log d at fixed h, over d ≥ 20 (6 degrees). Two kinds of fit:
- **Seeded-median:** the median over the 16 seeded offsets at each degree. Uncertainty: 95% percentile bootstrap over the 16 offsets (B = 2000, resampled independently at each degree), plus the OLS standard error.
- **Named offset:** one deterministic value per degree. Uncertainty: OLS SE and a Student-t interval (4 df). These intervals reflect scatter around a line only, not the offset-to-offset spread.

A fit is **valid** only if every median M1 is above 1e-11 (above evaluation noise) and below 0.3 (not saturated); otherwise it is listed as not assessable with the reason. 7,128 fits; 6,381 valid; 1,032 of the 1,188 seeded-median fits valid. The bootstrap covers offset-to-offset spread at six fixed lists. It does not cover list-to-list variation (each degree is a different list), so the intervals are narrower than the true uncertainty about "the exponent of the family".

The independent-error exponent is 0.5 and a common bias gives 1. Our wording thresholds, not Prof. Hen's: "toward 1" = point estimate above 0.75; "clearly near 1" = bootstrap lower end ≥ 0.8.

## Conventions and how each maps the library phases

Library list p (d + 1 phases, pyqsp symmetric or QSPPACK, Wx): U(x) = D(p₀) W D(p₁) … W D(p_d). Each map below was checked on all 147 lists on 1,001 points θ = πj/1000 (`offsets_conversion_check.json`):

| convention | map from the library list | max deviation of the rebuilt circuit |
|---|---|---|
| Wx | native = p | — |
| **Wz** (pyqsp: signal diag(e^{iθ}, e^{−iθ}), gates e^{ipX}) | the **same phases**: U_Wz = H U_Wx H, and the library polynomial is the ⟨+\|U_Wz\|+⟩ amplitude | 3.7e-14 |
| **reflection** (R = [[x, s], [s, −x]], gates e^{iqZ}) | q = p − (π/4, π/2, …, π/2, π/4); U_refl(q) = (−i)^d U_Wx(p) | 1.1e-13 |
| **GQSP** (A = diag(z, 1), R(θ, φ, λ)) | gauge-fixed form: θ_j = atan2(\|sin p_j\|, \|cos p_j\|) ∈ [0, π/2]; φ_j ∈ {0, ±π/2, π}; λ ∈ {0, ±π/2, π}; U_Wx = e^{−idθ_x} H (±1) U_G H | 2.8e-13 |

All three are within the 1e-12 required. Wz has the same phases as Wx, so rounding them gives identical M1; **Wz rows are not duplicated in the CSV** (the Wx rows are the Wz rows). The conversion with offsets is: convert exactly, round the native phases on the shifted grid, convert back (reflection) or evaluate the GQSP circuit directly.

GQSP angles are not unique. Ours is a gauge-fixed choice derived in `offsets_common.wx_to_gqsp`; a GQSP solver would return different φ_j, so **GQSP rows test our construction, not a solver's output**. We also do not know how Prof. Hen's description defines these conventions, only that he says interior phases sit near ±π/2 in them. Two variants: `gqsp_theta` stores and rounds only θ_j (φ, λ kept exactly as sign flags, d + 1 numbers); `gqsp_full` also rounds φ_j and λ (2d + 3 numbers, still normalized by (d + 1)h/2).

Convention rows run on six grids (decimal 3 and 4, fixed-point b = 10 and 14, one-turn words b = 10 and 14), all 21 offsets, on the 42 library lists.

## Results

### 1. The π/4 first look is reproduced by the sweep (result)
Sign d = 499, 3 decimals, π/4: M1/worst = **0.2701** (pyqsp), **0.2725** (QSPPACK), 0.2674 (laurent), against 0.270 and 0.273 in `pi4_offset.md` (his 0.27). Unshifted: 0.0739, 0.0713. The test `test_pi4_first_look_is_reproduced_by_the_fast_evaluator` checks the pyqsp number against `pi4_offset.csv` to 1e-10.

### 2. Cosine and sine: the exponent stays near 0.6 on every representation (result)
Library lists (pyqsp and QSPPACK), Wx, seeded-median exponent over all valid grids: cosine **0.62** (n = 41, range 0.54–0.68), sine **0.61** (0.47–0.66); QSPPACK 0.61 and 0.61. Named offsets give the same: π/4 median 0.61 (cosine) and 0.64 (sine); c = 0, 0.63 and 0.61. M1/worst at d = 500 is about 0.08–0.09 and M1/independent about 3.0–3.7 on every grid. At fixed h ≈ 10⁻³, cosine d = 500: 0.090 (seeded median), 0.071 (c = 0), 0.102 (π/4); the seeded range over the 16 offsets is 0.070–0.099. So random shifts of the grid do not move the cosine or sine exponent toward 1 here.

### 3. Sign family at coarse words: the exponent does move toward 1 (result), because of near-zero phases (lead)
For the library sign lists at coarse steps (h ≥ 2.4e-4, 10 valid grids), the seeded-median exponent is **0.86** (median; range 0.78–0.96) for pyqsp and **0.86** (0.82–0.97) for QSPPACK; every one of the 20 point estimates is above 0.75 and 8 have a bootstrap lower end ≥ 0.8. At fine steps (h < 2.4e-4, 29 grids) it is **0.63** (0.58–0.76) for pyqsp, i.e. back at the baseline. Examples (pyqsp, sign, seeded median [95% CI]): 3 decimals 0.86 [0.77, 0.93]; 3 decimals in units of π **0.96 [0.90, 1.05]**; b = 8 radians **0.95 [0.87, 1.04]**; b = 12 0.78; b = 16 0.67; b = 24 0.61. The matching M1/worst at d = 499 rises to 0.20–0.24 at the coarse grids (against 0.08 for cosine). Laurent and single-precision sign lists give the same (0.88 and 0.86 at coarse steps).

At 3 decimals, sign d = 499, the 16 seeded offsets give M1/worst between **0.073 and 0.271** (median **0.205**); π/4 (0.270) is at the top of that range and the unshifted value (0.074) at the bottom. So the π/4 value is not special: a typical shift of the 3-decimal grid already gives about three times the unshifted error for this list, and π/4 is near the worst of the 16 offsets we drew.

**Lead (supported by `offsets_mechanism.json`):** the sign lists have many phases with |φ| < h/2 (51% at 3 decimals, 66% at b = 8, 17% at 5 decimals). With the grid shifted off zero they all round to the same cell, so they share one error. Their mean error is 0.11–0.19 h in magnitude while the other phases average 0.01 h (0.006–0.018), and they carry about 1.0 of the total Σδ (0.97–1.34 in the cases above). The median |Σδ| grows with slope 0.99–1.21 at the coarse grids (0.35–0.58 at the finest), and at x = 1 the whole M1 comes from Σδ (x = 1 share of M1 = 1.00). This matches the coherent-growth picture in 4.10, but we have not tested it by an intervention (for example, moving only the near-zero phases).

Cosine and sine have only 0–12% of phases below h/2 in these grids, which fits their exponent staying at 0.6 (lead, same status).

### 4. Narrow-gap sign lists do not move the exponent (result), and their phases are not near zero (lead for the reason)
`narrow` (degree-per-δ 3, 1.5, 1): median exponent **0.62** for each, ranges 0.52–0.88, at coarse steps about 0.63. Their largest phase magnitude is 0.60–0.74 and almost none are near zero (0 to 15%), so this is consistent with 3.

### 5. Padded and low-amplitude lists: coherent growth, exponent about 1 (result; reading is a lead)
- **Padded** (target needs degree 20/21, solved at d = 40…500): 90–97% of the phases are within h/2 of zero at coarse steps. Seeded-median exponent against d is **1.15–1.17** (medians over the 8 coarse grids per family; ranges 1.03–1.22) and up to 1.3 in the full table, **above 1**. Against d − d_t it is **0.91–0.98** (median over grids). Lead: the coherent run is the d − d_t padding phases, not d, so the log-log slope against d exceeds 1 at these degrees. M1/worst at d = 500 is 0.48 at coarse steps. With c = 0 the exponent is about 0 (the error comes from the few structured phases and does not grow with d).
- **Low amplitude 10⁻⁴** (all phases below 5e-4): exponent **0.99** (all three families, coarse steps), M1/worst **0.50** at d_max, i.e. about the half of the worst case (every phase rounds into one cell with error up to h/2; plain independent rounding gives 0.08).
- **Low amplitude 10⁻²:** cosine 0.68, sine 0.65 (coarse steps), sign **1.09** (96% near zero); M1/worst 0.09–0.10 for cosine/sine and 0.44 for sign.

### 6. Conventions (result for our maps; GQSP reading is a lead)
Library pyqsp lists, seeded-median exponents on the six convention grids (medians over the 5–6 valid ones; the sign family is invalid on the saturated one-turn b = 10 grid):

| convention | cosine | sine | sign |
|---|---|---|---|
| Wx (= Wz) | 0.62 | 0.61 | 0.84 |
| reflection | 0.62 | 0.61 | 0.84 |
| `gqsp_theta` | 0.62 | 0.61 | 0.85 |
| `gqsp_full` | **0.93** (4/5 fits with CI low ≥ 0.8) | **0.93** (2/5) | **0.95** (5/5) |

- **Reflection** behaves like Wx under random offsets. At the named offset c = 0 it differs from Wx on decimal and 2⁻ᵇ grids, because the shifts π/4 and π/2 are an effective offset for that grid. On the binary one-turn grids the shifts are multiples of h, so reflection and Wx coincide exactly (tested at b = 10 and 14, c = 0). Reflection does not cause coherent growth by itself.
- **`gqsp_full`** (cosine and sine included) reaches an exponent of 0.9–1.0 and M1/worst ≈ 0.5 at d = 500. Lead: in our gauge, φ_j and λ are constants (π, ±π/2, 0). On a shifted grid they all carry the same error, so their errors add up coherently. At c = 0 on the b = 14 one-turn grid (which contains π and π/2) the exponent is back at 0.53–0.61. We have not checked what a solver-generated GQSP list looks like; its φ_j may vary and behave differently.
- On the one-turn grids the named offsets π/8 and π/4 give exactly the c = 0 result (they are multiples of h), which is the "a binary word contains 0, π/4 and π/2 exactly" remark in the description.

### 7. Other solver lists
- **pyqsp laurent** (18 lists): interior is symmetric to ≈ 1e-13, the first phase is ≈ −π/2 and the last ≈ 0. Exponents are the same as the library's: cosine 0.62, sine 0.62, sign 0.65 overall (0.88 at coarse steps). That is **not** an independent non-symmetric stress test, as only the two end phases break the palindrome.
- **Single precision** (18 lists): the same as the library at the usual steps (cosine 0.62, sine 0.61, sign 0.86 coarse). At b = 31–32 three fits reach 1.01–1.10 (intervals 0.93–1.23); there h is below the float32 spacing of the stored phases (lead: not investigated).

## Not possible, or only partly done
- **Wz as separate rows:** identical to Wx by construction (same phases), so not duplicated.
- **Non-symmetric lists other than laurent:** `method="tf"` needs TensorFlow, which is not installed. QSPPACK's Newton solver returns symmetric phases. pyqsp laurent with signal Wx and measurement z fails (`CompletionError` or an error in the root finder) on these polynomials. We did not write a new completion method (the plan says no new methodology). Item 4.10's "non-symmetric" is therefore covered only by the laurent lists above, which are non-symmetric at the two end phases only.
- **GQSP** is our gauge-fixed construction (see above), not a solver's output.
- **Hen's own conventions:** we could not check how his Wz/reflection/GQSP are defined, only that the interior phases are near ±π/2.
- **Degrees:** six per family (library degrees), so the fitted exponents rest on 6 points each. Padded lists have 5. No degrees above 500.
- **Hardware relevance:** whether fixed-point words or a shifted grid are realistic on his target hardware is still open (an open question for him).

## Leads vs results in one place

| claim | status |
|---|---|
| sweep numbers, fitted exponents and intervals, conversion identities (≤ 3e-13), π/4 reproduction | result (as defined above) |
| cosine/sine exponent stays ≈ 0.6 on all representations | result |
| library sign exponent 0.86 at coarse steps, 0.63 at fine steps | result |
| the reason is a common error on near-zero phases | **lead** (diagnostic supports it; no intervention test) |
| padded exponent above 1 is a (d − d_t) effect | **lead** (the d − d_t slope is 0.91–0.98) |
| `gqsp_full` exponent 0.9–1.0 comes from constant φ, λ on a shifted grid | **lead**, and tied to our gauge |
| single-precision excess at b ≥ 31 | unexplained |
| anything about Prof. Hen's hardware or manuscript | not tested |

## Tests and checks
- `tests/stage4_revised/test_offsets.py`: 17 tests, all pass. They cover the SU(2) evaluator and operator-norm identity against the library evaluator, the Wz/reflection/GQSP conversions to 1e-12 on library and random phases (including exact 0 and ±π/2), rounding bounds, the seeded offsets, the x = 1 identity M1(1) = 2|sin(Σδ/2)|, the π/4 reproduction, row invariants for `process_list` (|δ| ≤ h/2, M1 ≤ Σ|δ|, row counts), the fit code on synthetic exponents 0.5 and 1.0 with its bootstrap interval, and that the CSV covers every list family and convention.
- Whole suite: `.venv/Scripts/python.exe -m pytest tests -q` → **146 passed** (the 17 new plus the earlier suites). `results/stage4_revised/offsets_conversion_check.json` records the conversion deviations per list.
- These checks verify the stated properties. They do not establish scaling laws.

## How to regenerate (repository root)
```
.venv/Scripts/python.exe experiments/stage4_revised/run_offsets_pipeline.py --workers 12   # about 3 min in total
```
Or step by step: `offsets_lists.py` (about 20 s), `run_offsets.py` (about 2.5 min; resumable; `--aggregate-only` rebuilds the CSV and the conversion check), `fit_offsets.py` (6 s), `make_offsets_tables.py`, `diagnose_offsets_mechanism.py`.

Outputs in `results/stage4_revised/`: `offsets_sweep.csv`, `offsets_fit_summary.json` (settings, overview, every fit), `offsets_fits.csv`, `offsets_tables.md` (the full generated tables, including the per-degree M1/worst and M1/independent), `offsets_conversion_check.json`, `offsets_lists_summary.json`, `offsets_mechanism.json`, `offsets_run.log`; plus `offsets_chunks/` and `offsets_lists/`.

## Questions for Prof. Hen
- How exactly are his Wz, reflection and GQSP conventions defined, and which list does he mean for GQSP (a solver output, or a gauge choice like ours)?
- Is a constant shift of the grid (rather than a fixed hardware word) the right model for a decimal or 2⁻ᵇ-radian store?
- Is the d − d_t scaling for padded lists the behaviour he expects, or should the padded family be normalized differently?
