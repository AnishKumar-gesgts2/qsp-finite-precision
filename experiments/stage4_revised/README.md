# Revised Stage 4 (Prof. Hen's Dec 13 plan): results, updated 2026-12-15

This is the overview. The details are in `README_part1.md` (4.1–4.3), `README_part2.md` (4.4), `README_part3.md` (4.5), `README_verifier.md` (4.1 verifier), `README_sens_sweep.md` (4.6 and 4.9), `README_schemes.md` (4.7), `README_flint.md` (4.8), `README_offsets.md` and `pi4_offset.md` (4.10). It follows `notes/Stage 4 Revised Plan.md` and Prof. Hen's revised description (`references/QSP_project_revised_2026-12.pdf`, private: never commit or copy). Item numbers are his.

**Status.** Nothing here is committed or pushed. Stage 5 is on hold, as he asked, and no Stage 5 fit was run or pushed. Stage 3 data and first-pass Stage 4 outputs were only read. On 2026-12-15 Anish authorized installing libraries: python-flint 0.9.0 and pytest are in `.venv`, and two throwaway venvs for the verifier test are under `HAAV-Starter/Machine/HAAV/Temp/`. python-flint is not yet in `pyproject.toml`; adding it to the `validation` extra is Anish's call. None of this has been reviewed by Prof. Hen. It is a set of numbers to bring to the checkpoint, not conclusions he has accepted. The report stays Anish's own writing.

## Scope: what ran and what did not

"Done" means the item's requested outputs exist, their checks pass, and the limits are written down in the item's README. It does not mean Prof. Hen agrees with our reading of his description. "First look" means a partial study. "Not done" means nothing was run.

| Item | Status | Honest notes |
|---|---|---|
| 4.1 grid ≥ 10(d+1), palindrome flag | **Done** | All 756 configurations (Dec 14). |
| 4.1 Stage 2 verifier tolerant of environment change, tested in a fresh venv | **Done** | Passes in the pinned `.venv` and in a fresh unpinned venv; full pytest 104 passed in each at that time. All three environments we tried (including numpy 2.1.3 / scipy 1.14.1) agree bit for bit on this machine, so the tolerances were never needed. Other operating systems and CPUs are untested. A Stage 5 regeneration test fails in the numpy 2.1.3 venv (16th digit), left alone because Stage 5 is on hold. |
| 4.2 ~33(d+1) fit grid + certified bound | **Done** | Bernstein factor 1/(1 − dπ/2N). The application-domain version is our conservative choice. |
| 4.3 reproduce the 756-row first pass on the old grid | **Done, PASS** | 0 failures in 4,536 values. |
| 4.4 grid-step ensembles (40 draws) | **Done, full scope** | 42 lists × 6 bit depths × 3 existing schemes. |
| 4.5 half-list + mirror correlations, Σ, g†Σg ratio, near-zero fraction | **Done** | 400-draw covariance on 6 lists. |
| 4.6 sensitivity / TV study | **Done** | 6 lists (3 families, 2 solvers), all 6 schemes, 12–32 bits. Empirical findings are in the key numbers below. Its "why" question (why sigma-delta's interior error is not smaller) is **not answered**. |
| 4.7 three new schemes | **Done** | Symmetric sum correction, symmetry-preserving sigma-delta, additive dithering (60 realizations). All 42 lists × 6 bit depths. The symmetric split and the mirrored half-list sigma-delta are our readings of one-line descriptions. |
| 4.8 ball-arithmetic enclosures, d ≥ 320, 16 and 32 bits | **Done** | 12 lists × 10 configurations = 120 rows, with the three existing schemes. **The three 4.7 schemes are not enclosed**, and only the unitary error (not M2/M3) is enclosed. |
| 4.9 fixed-degree τ / gap sweep at d = 160 and 320 | **Done** | 82 lists × 2 solvers = 336 sweep rows (cosine 160/320; sine and sign use the odd neighbours 161/321). Exploratory: no exponent was fitted. |
| 4.10 π/4-offset decimal test | **Done** (reproduced) | Sign d = 499, 3 decimals, π/4: M1/worst 0.270 (pyqsp), 0.273 (QSPPACK). |
| 4.10 rest: decimal grids in radians and units of π, fixed-point radian words, Wz/reflection/GQSP, padded / low-amplitude / narrow-gap lists, pyqsp laurent / single-precision lists, degree sweep, exponent | **Done, with gaps** | 147 lists, 154,791 rows, 7,128 fits. **Gaps:** a truly non-symmetric list source is missing (pyqsp `laurent` breaks the palindrome only at the two end phases; the `tf` method needs TensorFlow, which is not installed). Wz, reflection and GQSP use our own definitions of his conventions. Each fit rests on 5–6 degrees. No intervention test for the mechanism. |
| One regenerate-everything command | **Done** | `regenerate_all.py` (below). |
| Single results CSV (one row per list × scheme × bit depth × draw) | **Done** | `results/stage4_revised/results_all.csv`, 86,940 rows. 4.6, 4.9, 4.10 and the covariance study are separate tables (different units). |
| Short Stage 4 note | **Done** | This file; the Dec 15 numbers are also in `notes/learning/16`. |
| Stage 5 fits | **On hold** | Not run, not pushed, as he asked. |

## Key numbers

### 4.1–4.3 (part 1)
- **Reproduction:** all 756 configurations re-quantize bit for bit. On the old grid, the 4,536 metric values match `results/stage4/measurements.csv` with 0 failures. The largest absolute difference is 3.99e-15.
- **Grid effect:** moving to the standard or fit grid changes any sampled maximum by at most 0.8% (ratio range 0.9919–1.0080).
- **Certified factors:** 1.0156 to 1.186 on the old grid (d = 500 gives 1.186, his value) and 1.0156 to 1.0499 on the fit grid (his ≈1.05). No sampled maximum on any grid exceeds any grid's certified bound.
- **Palindrome after rounding:** nearest keeps it in 252/252, the sum correction in 38/252 and sigma-delta in 20/252. Sigma-delta breaks up to **65.9%** of word positions; he said "up to 66%".

### 4.1 verifier (`README_verifier.md`)
- Strict checks stay exact (SHA256 of every archive and artifact, phase counts, case bookkeeping, application mask). Recomputed values use documented tolerances: responses `max(1e-15, 4·eps·n_phases)`, metrics `1e-12·|saved|` plus twice the response tolerance. `--strict` restores the first-pass constants.
- Verifier PASS in all three environments (21 cases, 3,421 phases). Worst recomputed deviation 0.0 in all three.
- Cost of the tolerance: a saved metric wrong by less than its rounding tolerance goes undetected in tolerant mode. The hash checks are the primary line. The response reconstruction alone flags a 1e-12 rad change to the middle phase in all 21 lists.
- Side effect: `results/stage5/stage1_4_hashes.json` pins the Stage 1–4 file hashes, so it was updated for the authorized verifier edit (old hash kept under `amendments`, backup `.bak-2026-12-15`). No Stage 5 fit was touched.

### 4.4 ensembles (part 2)
- 30,996 evaluations: 756 configurations × (40 draws + the exact binary grid). The seed for each draw is recorded, and all 10,080 seeds are distinct. Every h lies in its octave, and the exact grids reproduce the Stage 3 words bit for bit.
- **Band width:** the median p90/p10 of M1 is 1.89 for nearest (max 3.71), 2.18 for the sum correction and 2.09 for sigma-delta. Part of that comes from h itself varying by a factor of 2.
- **Example, cos d = 500, pyqsp, nearest, M1 median [10–90%]:** 12 bits 0.0245 [0.0169, 0.0289]; 16 bits 1.42e-3 [1.13e-3, 1.92e-3]; 32 bits 2.41e-8 [1.70e-8, 3.06e-8].
- **Is the binary grid a typical draw?** After normalizing each draw by its h, the median/exact ratio is 1.00 for nearest. But the exact grid falls outside the 10–90% band in 82/252 nearest configurations, where chance alone would give about 50.
- **Bit scaling:** log2(median M1) falls by 0.997 per bit for nearest.
- **Paired scheme ratios (median M1 against nearest on the same h):** the sum correction is 1.23× (never below 1) and sigma-delta 1.35×. These are global maxima.

### 4.5 correlations (part 3)
- **Sanity test passes:** the mirror correlation is exactly 1.0 under nearest rounding. That holds for every palindromic list, design and draw (252/252 exact designs, 10,080/10,080 draws).
- **Variance ratio g†Σg / diagonal (M2, 400 draws, nearest):** median **2.05** at the error argmax, and 1.81–2.26 across all cells at 20–32 bits. The paper reports 1.8–2.2. The mirror-only ratio is 2.00, so mirror pairing alone explains it.
- **Outliers at 12–16 bits on sign lists:** for sign d = 499 at 12 bits the grid-max ratio is 21.5 and the readout ratio up to 49. Removing the phases with |φ| < h/2 (55.6% of that list at 12 bits, 32.0% at 16) brings the M2 ratios back to about 1.6–2.3 and the readout ratios to 1.10–1.42.
- **Half-list lag-1 correlation (nearest):** median −0.028, a band of about ±0.1 at d ≈ 500. For sigma-delta it is about −0.48.
- **Item for Prof. Hen:** with a non-binary h, our quantizer leaves word indices unreduced. Small negative phases therefore wrap to 2π − |φ| instead of word 0, and they all share one common error. At 12 bits only about 26% of the sign d = 499 phases become word 0, while 55.6% are near zero. He needs to confirm how the ensemble should treat this wrap-around.

### 4.6 sensitivities (`README_sens_sweep.md`)
- **TV[g] ceiling 2d:** reached (0.996 of 2d, exactly 2d at x = 0) only for the two cosine lists. That is analytic for any even-degree phase list, not a property of these phases (tested on random phases). Sine and sign lists reach 0.66–0.72 of 2d, and TV is 0 at x = 0 for odd degree.
- **First-order model:** first-order error over actual error has median 1.0000 for every scheme (1–99% range 0.990–1.009 at 12 bits, 1.0000 from 20 bits).
- **max_k|S_k|/h** (pooled medians): nearest 6.2, corrected 6.2, sigma-delta 0.499, symmetric corrected 4.1, symmetric sigma-delta 0.89, dither 7.6.
- **A smaller max|S| does not go with a smaller error.** Sigma-delta M1 is 1.09× nearest on the same h, and the symmetric version 1.66×. The rank correlation across schemes between max|S| and error has median −0.60. Our own Abel bound is 14–236× the actual error. What sigma-delta guarantees is the endpoint: its total phase error stays within h/2, so the error at x = ±1 is bounded by construction (Theorem I.4(ii) of the manuscript), which is not a finding of ours. It guarantees nothing in the interior. The data do not identify why its interior error is not smaller; "oscillating sensitivities" is one possible explanation, not established, so it is not stated as the reason.

### 4.7 new schemes (`README_schemes.md`)
- Median paired M1 ratio against nearest on the same h (>1 is worse): symmetric sum correction **1.19** (range 1.00–1.56, below 1 in 0 of 252 configurations, 0.999 against Stage 3's last-word correction, so the symmetric split costs about the same and gains the palindrome); symmetric sigma-delta **1.56** (1.00–1.84, below 1 in 0 of 252, about 1.13× the non-symmetric sigma-delta); dither **1.12** (0.64–1.31, below 1 in 9% of configurations, 25% on the fixed binary grid).
- Both symmetric schemes keep the palindrome in 10,080/10,080 h-ensemble rows and 252/252 binary-grid rows. Dither keeps it in 268/15,120 and 346/15,120 rows, only on lists with d ≤ 41.
- None of the three beats nearest on these sampled global maxima. Example, cos d = 500 pyqsp, M1 median at 32 bits: dither 2.58e-8 [1.83e-8, 3.26e-8], symmetric corrected 2.88e-8, symmetric sigma-delta 4.06e-8.
- Open: whether the 40 draws should cover every scheme (dither uses 60); an odd correction unit in the centre word, triangular dither and subtractive dither were not tried.

### 4.8 ball-arithmetic enclosures (`README_flint.md`)
- python-flint 0.9.0, 12 lists with d ≥ 320, 120 rows: 36 core rows at 16 bits and 36 at 32 bits, plus nearest at 12, 20, 24 and 28 bits. Certified bound ≥ sampled maximum in all 120 rows (ratio 1.04982–1.04987, which is the Bernstein factor by construction).
- At d = 499/500, the 184 pointwise values agree with the first-pass mpmath 40/70-digit checks (largest ball-vs-mp70 difference 3.0e-70; largest binary64 − ball midpoint 3.0e-15).
- **What it does not show:** only the unitary metric on [−1, 1], only the stored binary64 phase values taken as exact, only an upper bound (about 5% above the sampled maximum). It certifies nothing about the target approximation, the solver or the evaluator, and it is not an enclosure of an ensemble draw.

### 4.9 fixed-degree sweep (`README_sens_sweep.md`)
- 336 sweep rows; 256 pass the baseline filter (all Stage 2 checks pass and application error ≤ the library goal), 80 do not. The library τ sits at the top of the admissible range: τ can only be varied downward.
- M1 at fixed d (nearest, median over 40 draws): up to 3.0× across τ and 2.0× across the sign gap, almost all from lists that are mostly near-zero phases (Spearman 0.74 at 16 bits). Without those lists the spread is 1.1–1.34×, against a noise floor of 1.10–1.28×. Doubling the degree at library settings raises M1 by 1.42–1.69×. This is not a degree-scaling result.

### 4.10 offsets (`pi4_offset.md`, `README_offsets.md`)
- **π/4 first look reproduced.** Sign d = 499, 3 decimals, π/4 offset, M1 / worst case (d+1)h/2: **0.270** (pyqsp), **0.273** (QSPPACK), **0.267** (laurent). His number is 0.27. Unshifted it is 0.074 and 0.071 (his 0.07). At 4 and 5 decimals the effect is gone (0.073–0.096). The extra error sits at x = 1 and is set by the total phase error Σδ (a lead, not a result).
- **Does the fitted exponent move from about 0.6 toward 1?** (slope of log M1 against log d at fixed h, d ≥ 20; seeded-offset medians; intervals are bootstrap over 16 offsets plus the OLS standard error, not list-to-list variation):
  - **Cosine and sine, every representation:** 0.62 / 0.61. **No move.**
  - **Library sign lists, coarse steps (h ≥ 2.4e-4, 10 grids):** median 0.86 (pyqsp 0.78–0.96, QSPPACK 0.82–0.97), up to 0.95–0.96 on the coarsest grids. **Yes, partly, but it falls back to 0.63 at fine steps.** Lead: 33–66% of sign phases are within h/2 of zero and share one error (about 0.11–0.19 h each); no intervention test.
  - **Narrow-gap sign lists:** 0.62, almost no near-zero phases.
  - **Padded lists:** about 1.15–1.17 against d (up to 1.31), 0.91–0.98 against d minus the target degree. M1/worst at d = 500 is 0.48.
  - **Very low amplitude (1e-4):** 0.99 at coarse steps for all three families, M1/worst 0.50.
  - **GQSP with all angles rounded:** about 0.93–0.95 (cosine and sine 0.93, sign 0.95). Lead: in our gauge the constants φ and λ carry one common error. GQSP θ-only behaves like Wx; reflection behaves like Wx under random offsets.
  - **Single precision:** the same as the library at usual steps; three fits at b = 31–32 reach 1.01–1.10 with intervals 0.93–1.23, unexplained.
- Conversions between Wx, Wz, reflection and GQSP agree to 1e-12 on all 147 lists (our definitions).

## The unified table: `results/stage4_revised/results_all.csv`

86,940 rows × 55 columns, built by `build_results_all.py` from the saved part CSVs only (no source CSV is altered, nothing is recomputed). One row per list × scheme × bit depth × draw (and design). Rows: 15,372 nearest (10,332 from 4.4 plus 5,040 extra reference draws 40–59 from 4.7), 10,332 each for the sum correction, sigma-delta and the two symmetric schemes, and 30,240 dither realizations; 16,380 `binary_grid` rows and 70,560 `h_ensemble` rows.

- **Sampled vs certified, kept separate.** `*_sampled` = maximum over the stated binary64 sample grid. `*_bernstein` = sampled × the Bernstein factor (a bound for exact arithmetic on the sample grid, not a ball enclosure). `flint_*` = the only rigorous enclosures, present on 120 exact-grid rows. Empty means not computed for that row, never zero.
- Columns also carry the palindrome flag and mismatch fraction, the h seed (and dither seed), `h` and `h_hex`, `max_abs_error_over_h`, running and total error in units of h (new schemes), the near-zero fraction and correlations (4.5), the first-pass-grid maxima (exact rows), `source_csv` and `documented_in` (which README documents the row).
- Consistency checks run at every build: 756 exact rows equal part 1 on the fit grid; palindrome flags agree between sources; 10,332 nearest reference rows from 4.7 equal 4.4's rows (same h, same seed) and are kept only once; each flint row matches one table row, and every certified bound is ≥ its own sampled maximum.
- Not rows of this table (different units): 4.6 sensitivities, 4.9 sweep (medians over draws on new lists), 4.10 offset sweeps and π/4 look, the 400-draw covariance study.

## Tests and checks (fresh run 2026-12-15)
- Full pytest suite (`.venv/Scripts/python.exe -m pytest tests -q`): **184 passed, 15 subtests passed** (45 s; it also ran as the last step of `regenerate_all.py --quick --tests`). Of these, 126 are in `tests/stage4_revised/`: part 1 14, ensembles 7, correlations 12, verifier 13, flint 14, new schemes 11, offsets 17, sensitivities and sweep 26, results table and regenerate entry point 12. The other 58 are Stages 1–5 (Stage 5 tests were only run, never changed).
- Earlier counts, for the record: 91 after part 3 on Dec 14 (pytest was then in the user site), 104 after the verifier work and 118 after 4.8 (each measured at that point, before later additions).
- These checks verify the stated properties (reproduction, determinism, octave bounds, bitwise identities and error bounds, the table's consistency). They do not establish scaling laws.

## How to regenerate (from the repository root)
One command, using the pinned `.venv`:
```
.venv/Scripts/python.exe experiments/stage4_revised/regenerate_all.py --quick          # about 3.5 min: verifier, re-run part 1 and correlations, re-aggregate every checkpointed stage, rebuild results_all.csv
.venv/Scripts/python.exe experiments/stage4_revised/regenerate_all.py --full --detach  # every stage through its runner, resumable; detached through WMI
.venv/Scripts/python.exe experiments/stage4_revised/regenerate_all.py --full --fresh ensembles,schemes,flint,sens,sweep,offsets --detach   # also recompute the checkpoint chunks from scratch (estimated 1.5-2 h on 12 workers; not timed end to end)
.venv/Scripts/python.exe experiments/stage4_revised/regenerate_all.py --list           # stages, outputs, rough times
```
It never runs Stage 5. At most 12 worker processes. Every recompute is compared with the saved outputs (timing fields ignored); a stage that does not reproduce is reported MISMATCH and the saved files are restored (`--accept-changes` keeps the new ones). It prints a manifest with the sha256 of every output and writes `results/stage4_revised/regenerate_manifest.json`; `--record-baseline` stores the hashes in `regenerate_baseline.json` so later runs report any drift. Per-part commands (`run_part1.py`, `run_ensembles.py`, `run_correlations.py`, `run_new_schemes.py`, `flint_enclosures.py`, `run_sensitivities.py`, `run_fixed_degree_sweep.py`, `run_offsets_pipeline.py`, `run_pi4_offset.py`) still work on their own.

## Proof that the one command runs (2026-12-15, all in `Machine/HAAV/Temp/qsp-regen-scratch-*` logs and the detached logs in `results/stage4_revised/`)
- **`--quick`, end to end (about 3.5 min):** verifier PASS (21 cases, 3,421 phases, worst deviation 0.0); part 1 and correlations recomputed from the Stage 2 library; ensembles, new schemes, flint, sensitivities, sweep and offsets re-aggregated from their checkpoints; `results_all.csv` rebuilt. **Every stage reproduced its saved outputs** (CSV and JSON byte for byte, timing fields ignored). The one exception on the first attempt was `flint_summary.json`, because `assemble` alone drops the mpmath cross-check key; the quick path now runs `assemble` then `crosscheck`, and it reproduces.
- **`--full` (resumable path, 11 stages, about 5 min because the checkpoint chunks were reused):** all 11 stages reproduced, including π/4 (re-run, 112 s) and the 4.10 pipeline.
- **`--full --fresh ensembles`, from scratch:** the 252 ensemble chunks were set aside, recomputed on 8 workers in 789 s, and the draws, ensembles, summary, chunk contents, correlations and `results_all.csv` were all identical to the saved ones. The first attempt reported a mismatch only because chunk files record their own run time; the checkpoint digest now ignores timing fields.
- **Not repeated from scratch:** the other checkpointed stages (new schemes about 34 min, flint, sensitivities, sweep, offsets) were re-aggregated from their chunks but their sampling jobs were not rerun in this check. Each was run once from scratch when it was built (the offsets runner also reproduced the same hash after one chunk was deleted and recomputed), but this check did not repeat them, so there is no end-to-end timing of `--full --fresh` for all of them; the 1.5–2 h figure above is the sum of the original run times.
- `results_all.csv`: sha256 `7a3fd2bfa8dc5589b939ab7f89e938b15f6b0a8adffc42dd9c3dff34bfb05ca9`, 86,940 rows. The manifest of all 51 outputs is `results/stage4_revised/regenerate_manifest.json`; the baseline is `regenerate_baseline.json`.

## Still open
- **Checkpoint:** with Prof. Hen before any Stage 5 fit. Stage 5 stays on hold.
- **Figures:** see `figures/stage4_revised/README.md` (seven plots made from the saved results by `make_figures.py`).
- **Questions for Prof. Hen** (trimmed 2026-12-20 to the three that matter for the Dec 21 meeting):
  1. Does a sign-list exponent of about 0.86–0.96 at coarse steps (falling back to 0.63 at fine steps), and about 1 for padded or very low amplitude lists, count as "moving toward 1"? Cosine and sine never move.
  2. Are our readings of the three new schemes what he meant: the odd correction unit split between both end words (versus the centre word), sigma-delta on the first half then mirrored, rectangular non-subtractive dither (versus triangular or subtractive)?
  3. How should the ensemble treat the word wrap-around for a non-binary h (small negative phases go to 2π − |φ|; dither can send a near-zero phase to word −1)?
- **Note (manuscript):** the revised description's "companion manuscript" is probably the draft of "Finite-Precision Phase Synthesis in QSP and QSVT" that Prof. Hen attached on 2026-10-23 ("the latest version of the draft"). Confirm in person if it comes up; no email needed.
- **Decisions for Anish:** add python-flint to the `validation` extra in `pyproject.toml`; `offsets_sweep.csv` (65 MB) and the chunk folders are untracked and large, so decide what to commit; the repo-hygiene item below.
- **Repo hygiene before any commit:** `references/QSP_project_revised_2026-12.pdf` shows as untracked and is not in `.gitignore`. Add `/references/QSP_project_revised_2026-12.pdf` (or `references/`) to `.gitignore` or `.git/info/exclude` first. The independent review added `/references/` to the local, uncommitted `.git/info/exclude` so a careless `git add` cannot pick up the private PDF; `.gitignore` itself was not changed, and whether to add a `.gitignore` entry is still Anish's call. Commits go through the `github` skill.
