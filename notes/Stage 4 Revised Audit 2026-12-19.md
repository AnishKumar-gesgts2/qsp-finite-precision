# Stage 4 (revised) audit, 2026-12-19

Backlog item QSP-S4R-AUDIT. This is an audit of `experiments/stage4_revised` and `results/stage4_revised` against Prof. Hen's revised description (`references/QSP_project_revised_2026-12.pdf`, Dec 13, 8 pages, private: only short paraphrases appear here) and `notes/Stage 4 Revised Plan.md`. Item numbers (4.1–4.10) are his.

**Scope of this audit.** Nothing was committed, staged or pushed. Compute was light: at most 2 BLAS threads (OMP/MKL/OPENBLAS_NUM_THREADS=2, plus a 1-thread run), BelowNormal priority, daytime, about 10 minutes of CPU in total. The only tracked-tree edit is one sentence in `experiments/stage4_revised/README.md` (diff below), and this note is new. Every saved output that a rerun rewrote was restored to its saved bytes; see "Commands rerun". Prof. Hen has not reviewed any of this. "Done" below means that the requested output exists and its checks pass. It does not mean he accepts our reading of the item.

Status words: **done**, **partial** (part of the request is missing or rests on our own interpretation), **missing** (not done).

## 1. Brief items (revised description, Stage 4)

| # | Request (paraphrased) | Status | Evidence |
|---|---|---|---|
| 4.1a | Use at least 10(d+1) sample points | done | `results/stage4_revised/part1_summary.json` → `certified_factors.standard` (max 1.18595, i.e. N ≈ 10(d+1)); `results_all.csv` column `points`; `README_part1.md` |
| 4.1b | Make the Stage 2 verifier tolerant of a change of environment and confirm that it passes outside the pinned one | done (this machine only) | `experiments/stage4_revised/verifier_transcripts/verify_fresh_tolerant.json`, `pytest_fresh.txt` last line "104 passed, 15 subtests passed in 29.13s". Rerun today: `stage2_verify ... reproduced mode=tolerant, cases=21, phases=3421, worst={'response_abs': 0.0, ...}` (log `regen_quick.out.log`). Other OS/CPU untested |
| 4.1c | Palindrome flag for every configuration | done | `part1_summary.json` → `palindrome`: nearest 252/252, corrected 38/252, sigma_delta 20/252, `max_mismatch_fraction` 0.6585 (his "up to 66%"); `results_all.csv` columns `palindrome`, `palindrome_mismatch_fraction` |
| 4.2 | Points equispaced in θ; sampled max plus certified bound (sampled / (1 − mπ/2N)) per metric; about 33(d+1) points for anything entering a Stage 5 fit | done | `results_all.csv` columns `{unitary,matrix_element,readout}_{global,application}_{sampled,bernstein}`; `part1_summary.json` → `certified_factors.fit` 1.01558–1.04988, `cross_grid_certificate_check.violations` 0. The application-domain bound is our own conservative construction (`revised_common.certified_bounds`) |
| 4.3 | M1, M2, M3 separately, over [−1, 1] and over the application domain, rounded against unrounded | done | `part1_summary.json` → `reproduction`: 4,536 values compared, `failures` [], `max_abs_diff` 3.99e-15 against `results/stage4/measurements.csv` |
| 4.4a | 40 draws of h per list and bit depth, log-uniform over one octave; median and 10–90% band; keep the six binary grids | done | `ensemble_summary.json`: `n_draws` 40, `lists` 42, `draw_rows` 30996, `distinct_seeds` 10080, `octave_violations` 0; `experiments/stage4_revised/ensembles.csv` columns `unitary_max_median/p10/p90`; `results_all.csv` 16,380 `binary_grid` rows |
| 4.4b | 400 draws on about six lists for covariance | done | `correlation_summary.json`: `cov_draws` 400, `cov_subset` 6 lists (cos d500/d160, sine d499/d161, sign d499/d161), `covariance_rows` 108 |
| 4.5a | Lag autocorrelation over half the list | done | `results_all.csv` `half_lag1`; `experiments/stage4_revised/correlations.csv` |
| 4.5b | Mirror correlation r_j vs r_(d−j), exactly 1 under nearest for a palindrome | done | Checked today: all 10,332 nearest rows with `mirror_corr` in `results_all.csv` equal 1.0 (252 binary-grid + 10,080 ensemble); test `test_mirror_correlation_exactly_one_nearest_*` passes |
| 4.5c | Ensemble covariance Σ and the g†Σg / diagonal ratio (paper: 1.8–2.2) | done | `covariance_ratios.csv`, recomputed today from the file: nearest `m2_ratio_at_argmax` median 2.047 over all 36 nearest cells (12–32 bits; median 2.019 over the 24 cells at 20–32 bits), range 1.806–2.257 at 20–32 bits (README: 2.05, 1.81–2.26) *[qualifier corrected in review, see §7]*. Its byte-level reproduction depends on the thread count (§3) |
| 4.5d | Fraction with \|φ_j\| < h/2 (which should round to word zero with error −φ_j); correlations with and without them | partial | Columns `near_zero_fraction`, `word0_fraction`, `half_lag1_without_near_zero`, `mirror_corr_without_near_zero`, and the `*_without_near_zero_*` covariance columns all exist. With a non-binary h, our quantizer does not reduce word indices, so small negative phases wrap to 2π − \|φ\| instead of word 0. Today, sign d499 pyqsp at 12 bits: binary grid near-zero 0.556 = word0 0.556, but over the h-ensemble the medians are near-zero 0.526 and word0 0.262. The brief's "error exactly −φ_j" therefore holds only on the binary grid. This needs his ruling (README question 4) |
| 4.6a | About six lists over three families; g_j = ∂P/∂φ_j at the error argmax and on the whole grid | partial | Six lists, three families, two solvers (`sens_summary.json` → `lists`), g on the whole standard grid (`sensitivities_tv.csv`). The TV of g at **the error's argmax** is not reported: only TV maxima over x and the values at x = 0, ±1 (`sens_common.ceiling_summary`) |
| 4.6b | TV[g] and TV[Re g]; first-order prediction vs actual; max_k\|S_k\|/h for every scheme | done | `sensitivities_tv.csv` (`tv_g_*`, `tv_re_*`), `sensitivities.csv` (`m2_pred_over_actual_*`, `s_max_over_h_*`, all six schemes, 432 configurations) |
| 4.6c | Does TV[g] saturate 2d? | done | `README_sens_sweep.md` table: cosine 0.996 (analytic at x = 0 for even d), sine/sign 0.66–0.72 |
| 4.7 | Add symmetric split sum correction, symmetry-preserving sigma-delta, additive dither over 60 realizations | done (readings open) | `schemes_summary.json`: schemes `sym_corrected`, `sym_sigma_delta`, `dither`; `n_dither` 60; `dither_realizations` 30240; `octave_violations` 0. The three constructions are our readings of one-line descriptions (README question 6) |
| 4.8a | Keep the d = 499–500 mpmath checks | done | `flint_summary.json` → `mpmath_crosscheck`: 184 points, `max_abs_diff_vs_mp70` 2.98e-70, `all_mp70_within_ball` true |
| 4.8b | python-flint enclosures for every list with d ≥ 320 at 16 and 32 bits | partial | `flint_summary.json`: 12 lists with d ≥ 320, `core_bits_present` {16: 36, 32: 36}, `certified_ge_sampled_all_rows` true. Today in `results_all.csv`: the 120 rows with a flint bound cover only the schemes nearest/corrected/sigma_delta. **The three 4.7 schemes are not enclosed, and only M1 is enclosed** (not M2/M3) |
| 4.8c | One results CSV, a row per list × scheme × bit depth × draw | done | `results/stage4_revised/results_all.csv`: 86,940 rows × 55 columns (counted today); sha256 `7a3fd2bf…5ca9` unchanged |
| 4.8d | Covariance and sensitivity files for the subset | done | `covariance_ratios.csv`, `sensitivities.csv`, `sensitivities_tv.csv` |
| 4.8e | A short Stage 4 note | done | `experiments/stage4_revised/README.md` (overview plus nine part READMEs) serves as the note |
| 4.9a | Fixed-degree sweep at d = 160 and 320 over the τ / gap range that still meets baseline accuracy, generated with the Stage 2 code | done | `sweep_summary.json`: `jobs` 82, `rows` 336, `rows_meeting_baseline` 256, `generation_failures` []. Odd neighbours 161/321 are used for sine and sign |
| 4.9b | …and run through 4.2–4.8 | partial | Nearest rounding only, 40-draw median M1 at 16 and 32 bits (`README_sens_sweep.md`: "no covariance, no other schemes"); no 4.5 correlations, no 4.7 schemes, no 4.8 enclosures. The phase lists sit in `results/stage4_revised/sweep_chunks/*.json` (`solvers.pyqsp.phases`), not in the `data/phases` library |
| 4.10a | First test: sign d = 499, π/4 offset, 3 decimals, max unitary error 0.07 → 0.27 of worst case; gone at 4 decimals | done; reproduced today | §2 below |
| 4.10b | Decimal grids in radians and in units of π; fixed-point radian words h = 2^−b | done | `README_offsets.md` "Grids": decimal k = 1…6, π·10^−k, h = 2^−b for b = 8…32; `offsets_sweep.csv` 154,791 rows |
| 4.10c | Conventions with interior phases near ±π/2 (Wz/reflection, GQSP), converted exactly | partial | `offsets_conversion_check.json` (Wz 3.7e-14, refl 1.1e-13, gqsp 2.8e-13; re-logged today in `offsets_run.log`). The maps are our definitions, and GQSP is our gauge-fixed construction, not solver output (README question 7) |
| 4.10d | Padded lists, very low amplitude, sign at narrow gaps | done | `README_offsets.md` §§4–5; list sources `padded` 15, `lowamp` 36, `narrow` 18 |
| 4.10e | Other solvers: pyqsp laurent, non-symmetric lists, single-precision phases | partial | laurent 18 lists and single 18 lists are done. **A truly non-symmetric source is missing**: laurent breaks the palindrome only at the end phases, and the `tf` method needs TensorFlow, which is not installed |
| 4.10f | Report whether the fitted exponent moves from about 0.6 toward 1 | done (thin fits) | `offsets_fit_summary.json` `counts`: 7,128 fits, 6,381 valid. Sign at coarse steps 0.86, cosine/sine 0.62/0.61. Each fit rests on 5–6 degrees, and there is no intervention test of the near-zero mechanism |
| Done-criterion | One results table and the 4.8 files regenerate from the Stage 2 library with a single command | partial | `regenerate_all.py` exists. Today `--quick --workers 2` **exited 1**: correlations reported MISMATCH, caused by last-ulp BLAS-thread roundoff (§3). `--full --fresh` from scratch has been verified only for `ensembles` (README "Not repeated from scratch") |
| Checkpoint | After Stage 4 and before Stage 5: supervisor reviews the results table, the ensemble design and one certified high-degree check | **missing** | No reply or review from Prof. Hen on record. The ISI meeting is Mon 2026-12-21 |
| Stage 5 | Hold off until the checkpoint | complied | No Stage 5 fit run (README "Status"; nothing in `results/stage5` is newer than 12-15) |

## 1b. Items in `notes/Stage 4 Revised Plan.md`

| Plan item | Status | Evidence / note |
|---|---|---|
| Header says "Status: plan only. Nothing here has been run yet." | **stale** | Contradicted by everything above. Update the header when Anish next edits the plan (not changed here) |
| Step 1 checks: 756 rows reproduce on the old grid; new-grid numbers differ only by grid effects | done | 0 failures in 4,536; grid ratio 0.9919–1.0080 (README part 1) |
| Step 1: verifier fixed and tested in a fresh venv | done | 4.1b row |
| Step 2: seeded, deterministic generator with a seed per draw; h in octave; binary grids reproduce Stage 3 words bit for bit | done | `ensemble_summary.json` `distinct_seeds` 10080, `octave_violations` 0; tests `test_exact_binary_grids_reproduce_stage3_bit_for_bit`, `test_forty_draws_and_all_in_octave` pass |
| Step 3: mirror = 1 sanity test; compare the ratio with 1.8–2.2 | done | 4.5b and 4.5c rows |
| Step 4: unit tests that the symmetric schemes keep the palindrome and that per-phase errors stay within bound | done | `test_symmetric_schemes_keep_palindrome_on_all_42_lists_*`, `test_sym_corrected_bounds_total_and_perphase`, `test_sym_sigma_delta_bounds` pass |
| Step 5: reproduce the single π/4 test first, then sweep; reuse `stress_explore` code where it fits | done / not reused | π/4 reproduced (§2). No `experiments/stage4_revised/*.py` imports `stress_explore` (grep). The plan made reuse optional |
| Step 6: enclosures, CSV, files, note, one command | partial | 4.8b and done-criterion rows |
| Step 7: 4.6 and 4.9 if time allows | partial | 4.6a and 4.9b rows |
| Step 8: checkpoint before any Stage 5 fit | **missing** | Checkpoint row |
| Step 9: revised Stage 5 (ensemble medians, paired tests with Holm, agree/disagree/not-tested framing) | not started (correctly on hold) | — |
| Open questions for Prof. Hen (3 in the plan, 11 in the README) | **missing** (not yet asked) | README "Still open" |
| python-flint added as a dependency | partial | Installed in `.venv` (0.9.0, authorized 12-15). `pyproject.toml` has no `flint` entry (grep) |
| Private PDF never committed | partial | `.git/info/exclude` contains `/references/` (local only). `.gitignore` lists only `QSP_project.docx` and `QSP_project.pdf`, not the revised PDF |

## 2. π/4-offset reproduction (4.10 first test)

Independent script `HAAV-Starter/Machine/HAAV/Temp/qsp-audit-2026-12-19/repro_pi4.py`, outside the repository. It uses its own 2×2 product evaluator in the convention U = D(φ₀)W(x)D(φ₁)…W(x)D(φ_d), its own 33(d+1)-point Chebyshev–Lobatto grid, its own rounding φ̂ = round(φ + c, k) − c, and the operator norm from an SVD. It reads only `data/phases/stage2/*.json` and the saved `results/stage4_revised/pi4_offset.csv`. At x = 1 it also checks the closed form ‖V(1) − U(1)‖ = \|e^{iΣδ} − 1\|. Worst case = (d+1)h/2.

| list, solver | decimals | offset | M1/worst today | saved | argmax x | (x = 1)/worst | Σδ/h |
|---|---|---|---|---|---|---|---|
| sign d499, pyqsp | 3 | 0 | 0.0739 | 0.0739 | −0.115 | 0.0090 | +2.26 |
| sign d499, pyqsp | 3 | π/4 | **0.2701** | 0.2701 | +1.000 | 0.2592 | −64.82 |
| sign d499, pyqsp | 4 | 0 | 0.0786 | 0.0786 | +0.110 | 0.0343 | +8.58 |
| sign d499, pyqsp | 4 | π/4 | 0.0838 | 0.0838 | −0.529 | 0.0310 | +7.76 |
| sign d499, QSPPACK | 3 | 0 | 0.0713 | 0.0713 | −0.114 | 0.0122 | −3.05 |
| sign d499, QSPPACK | 3 | π/4 | **0.2725** | 0.2725 | +1.000 | 0.2725 | −68.14 |
| sign d499, QSPPACK | 4 | 0 | 0.0788 | 0.0788 | −0.110 | 0.0342 | −8.54 |
| sign d499, QSPPACK | 4 | π/4 | 0.0788 | 0.0788 | +0.110 | 0.0026 | +0.64 |
| cos d500, pyqsp | 3 | π/4 | 0.1024 | 0.1024 | +1.000 | 0.0428 | −10.73 |
| cos d500, QSPPACK | 3 | π/4 | 0.0863 | 0.0863 | +0.513 | 0.0280 | −7.02 |

- All 16 rows (2 lists × 2 solvers × {3, 4} decimals × {0, π/4}) match the saved `M1_max` with relative difference 0.0. The argmax, Σδ/h and x = 1 values also match. At x = 1 the closed form agrees with the evaluated value in every row. Runtime 8.6 s, exit 0.
- **Agreement with his numbers:** 3 decimals, π/4: 0.270 / 0.273 (his 0.27); unshifted 0.074 / 0.071 (his 0.07); at 4 decimals the shifted value drops to 0.079–0.084, the same as unshifted, so the effect is gone, as he says. For cosine the 3-decimal shift gives 0.086–0.102, small, as he says.
- **Reading (a lead, not a result):** at 3 decimals with π/4, the maximum sits at x = 1, and for QSPPACK the endpoint carries the whole M1. Σδ is about −65h to −68h against ±2–3h unshifted, so this is a phase-sum (endpoint) effect. A scheme that controls the sum should remove most of it, which is untested. It is still worth asking whether his 0.27 was also at x = 1 (README question 5).

## 3. Commands rerun

All of these ran from the repository root with `.venv/Scripts/python.exe`, through `run_one.ps1` (PowerShell `Start-Process`, `PriorityClass = BelowNormal`, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS = 2 unless stated otherwise). Logs and a `commands.jsonl` record are in `HAAV-Starter/Machine/HAAV/Temp/qsp-audit-2026-12-19/`.

| Command | Exit | Runtime | Result |
|---|---|---|---|
| `python -I repro_pi4.py <repo> repro_pi4.json` (audit script, §2) | 0 | 8.6 s | 16/16 rows match the saved CSV |
| `python -m pytest tests -q -p no:cacheprovider` (full suite, before the README edit) | 0 | 59.3 s | 184 passed, 15 subtests passed (same count as the README's 12-15 run) |
| `python experiments/stage4_revised/regenerate_all.py --quick --workers 2 --scratch <temp>` | **1** | 303.7 s | stage2_verify, part1, ensembles, schemes, flint, sens, sweep, offsets and results_all **reproduced**. pi4 skipped (not in --quick; covered by §2). **correlations: MISMATCH** in `covariance_ratios.csv` and `correlation_summary.json`. The tool restored the saved files itself |
| `python experiments/stage4_revised/run_correlations.py` at 2 threads (diagnosis) | 0 | 69.8 s | `covariance_ratios.csv` differs from saved in 147 of 4,428 cells, max relative difference 6.3e-16 |
| the same at 1 thread (diagnosis) | 0 | 69.7 s | 502 cells differ, max relative difference 8.9e-16 (`cosine_d0500` 24-bit sigma_delta `readout_ratio_at_argmax` 1.7555741140525216 → 1.75557411405252). The 1- and 2-thread outputs also differ from each other. `correlations.csv` and `correlation_draws.csv` are identical at both thread counts. The summary JSON differs only in `seconds` and the CSV hash |
| `python -m pytest tests/stage4_revised tests/stage4 -q -p no:cacheprovider` (after the README edit) | 0 | 41.8 s | 136 passed |

**Diagnosis of the MISMATCH.** `run_correlations.py` sets the BLAS thread count with `os.environ.setdefault(..., '8')`, and the saved baseline came from the default 8 threads. The covariance products are not bit-reproducible across thread counts, so the byte-exact comparison fails at roundoff level (≤ 9e-16 relative). No reported number changes at any printed precision. This is a reproducibility-check defect, not a scientific discrepancy. Not fixed here (out of scope); see gaps.

**Restoration.** `--quick` rewrote `part1_summary.json` (only `seconds`, `workers`), `flint_enclosures.csv` (only `runtime_s`) and `regenerate_manifest.json`. I restored all three from the tool's backups or my own pre-run copy. The new versions are kept in the temp folder (`regen_new_timing/`, `regenerate_manifest.audit_run.json`). The sha256 of all 34 JSON/CSV files under `results/stage4_revised/*.{json,csv}` and `experiments/stage4_revised/*.csv` is identical before and after (`hashes.before.txt` = `hashes.final.txt`). The append-only log `results/stage4_revised/offsets_run.log` gained two lines from the 12:40 aggregation; that is an accurate record and was left in place. Skipped as heavy: `--full`, and `--full --fresh` for any stage. `git diff --cached` is empty; nothing was staged.

## 4. README sigma-delta wording (local edit)

The overview README stated that the interior "why" is unknown but never stated that the endpoint advantage is guaranteed. Smallest edit, one bullet in the 4.6 key numbers, so that it matches Thm I.4(ii) (sigma-delta guarantees the endpoint, not anything in the interior, and the oscillation story is unestablished):

```diff
--- experiments/stage4_revised/README.md (before, copy in Machine/HAAV/Temp/qsp-audit-2026-12-19/README.stage4_revised.before.md)
+++ experiments/stage4_revised/README.md
@@ -63 +63 @@
-... Our own Abel bound is 14–236× the actual error. The data do not identify why sigma-delta's interior error is not smaller, so the "oscillating sensitivities" explanation stays unstated.
+... Our own Abel bound is 14–236× the actual error. What sigma-delta guarantees is the endpoint: its total phase error stays within h/2, so the error at x = ±1 is bounded by construction (Theorem I.4(ii) of the manuscript), which is not a finding of ours. It guarantees nothing in the interior. The data do not identify why its interior error is not smaller; "oscillating sensitivities" is one possible explanation, not established, so it is not stated as the reason.
```

(The full diff is in `readme.diff` in the temp folder. The first part of the line is unchanged.) Related wording not edited, left for Anish: `README_part2.md:76` and `README_schemes.md:53` call it "the first-pass endpoint advantage of sigma-delta" as if it were an empirical finding; `README_sens_sweep.md:52` is consistent. `experiments/stage5/README.md:234-240` and `notes/Research Log.md:74` still give "g oscillates" as the reason for sigma-delta's missing interior gain. That is Stage 5 material on hold, but it contradicts his instruction and must not reach the report as stated.

## 5. Gaps (what is missing or partial)

1. **Supervisor checkpoint (missing):** results table, ensemble design and one certified high-degree check, not yet reviewed. It blocks Stage 5.
2. **Regeneration is not bit-stable across thread counts:** `--quick` fails on `correlations` when BLAS threads ≠ 8. Either force the thread count (assign instead of `setdefault`) for that stage, or compare covariance outputs within a stated tolerance. Separately, `--full --fresh` from scratch has been verified only for `ensembles`.
3. **4.8 enclosures:** not for the three 4.7 schemes, and only M1 (no M2/M3).
4. **4.10 non-symmetric list source:** missing (laurent breaks only the end phases; `tf` needs TensorFlow).
5. **4.10 conventions:** Wz/reflection/GQSP use our own definitions; GQSP is a gauge-fixed construction, not a solver's output.
6. **4.5 word-zero rule for non-binary h:** wrap-around makes `word0_fraction` (0.262) differ from `near_zero_fraction` (0.526) on sign d499 at 12 bits. He needs to rule on how the ensemble should treat it.
7. **4.9 only partly run through 4.2–4.8:** nearest only; no correlations, new schemes or enclosures; sweep lists are not added to the phase library.
8. **4.6:** g and TV are not reported at the error's argmax, only as grid maxima and at x = 0, ±1. The interior "why" for sigma-delta stays unanswered (correctly unstated).
9. **4.10 fits:** 5–6 degrees per fit, bootstrap over offsets only, and no intervention test of the near-zero mechanism.
10. **Repository hygiene:** the revised PDF is excluded only through the local `.git/info/exclude`; `python-flint` is not in `pyproject.toml`; large untracked outputs (`offsets_sweep.csv` 65 MB, chunk folders) need a commit decision.
11. **Documentation drift:** the plan header still says "plan only"; the sigma-delta phrasing in `README_part2.md`, `README_schemes.md`, the Stage 5 README and the Research Log (§4).

## 6. Next steps before the Stage 4 checkpoint

1. Bring to the Dec 21 meeting: `results_all.csv` (structure and row counts), the 4.4 ensemble design (octave rule, seeds, 40/60 draws), one certified high-degree check (flint d = 499/500 rows with the mpmath cross-check), and the 11 open questions in the README, especially items 4 (wrap-around), 6 (scheme readings), 7 (conventions and non-symmetric lists), 9 (enclosure scope) and 5 (was his 0.27 at x = 1).
2. Fix the thread dependence in the correlations stage, then rerun `regenerate_all.py --quick` and confirm exit 0. This is a small code change; it needs Anish's go-ahead.
3. Anish's decisions: the `.gitignore` entry for the revised PDF, python-flint in the `validation` extra, and what to commit of the large outputs (through the Robotics `github` handoff only).
4. Optional before the checkpoint, otherwise after his rulings: enclose the 4.7 schemes and M2/M3 at d ≥ 320 for 16/32 bits; run 4.9 lists through 4.5/4.7; add a non-symmetric source if he names one; test the near-zero mechanism by intervention.
5. Update the plan header and the remaining sigma-delta phrasing (§4) when those files are next edited. Keep Stage 5 on hold until he replies.

## 7. Review (independent check, 2026-12-19)

This is an independent review of this note (workflow task `q_review`). I read the brief in full (`pdftotext -layout`, 8 pages), and compared the claims below directly against the result files with my own short scripts (`review_spot.py`, `review_csv.py`, `review_cov2.py` in `HAAV-Starter/Machine/HAAV/Temp/qsp-audit-2026-12-19/`). They were run with `.venv` Python and read only.

**Spot checks of "done" claims** (claim, then the value found today):

| Row | Claim in this note | Found in the file | OK |
|---|---|---|---|
| 4.3 | 4,536 compared, 0 failures, max abs diff 3.99e-15 | `part1_summary.json` → `reproduction`: `compared_values` 4536, `failures` [], `max_abs_diff` 3.9915e-15, `passed` true | yes |
| 4.1c | nearest 252/252, corrected 38/252, sigma_delta 20/252, max mismatch 0.6585 | `part1_summary.json` → `palindrome`: the same, `max_mismatch_fraction` 0.65854 (brief p. 1: "up to 66%") | yes |
| 4.2 | fit factors 1.01558–1.04988, 0 cross-grid violations | `certified_factors.fit` 1.015579–1.049877; `cross_grid_certificate_check.violations` 0. Standard max 1.18595 agrees with the brief's 1.186 at N = 10m | yes |
| 4.4a | 40 draws, 42 lists, 30,996 rows, 10,080 seeds, 0 octave violations | `ensemble_summary.json`: the same | yes |
| 4.4b | 400 covariance draws, 6 lists, 108 rows | `correlation_summary.json`: `cov_draws` 400, the same 6 lists, `covariance_rows` 108; `covariance_ratios.csv` has 108 rows × 41 columns = 4,428 cells (the §3 cell count) | yes |
| 4.5b | all 10,332 nearest rows with `mirror_corr` equal 1.0 | `results_all.csv`: 10,332 nearest rows with a value, all exactly 1.0 | yes |
| 4.5c | median 2.047, range 1.806–2.257 "at 20–32 bits" | The range is right (24 nearest cells at 20–32 bits: 1.8059–2.2574). **The median 2.047 is over all 36 nearest cells (12–32 bits, max 3.02); at 20–32 bits it is 2.019.** The README line 54 is worded correctly ("median 2.05 at the argmax, and 1.81–2.26 across all cells at 20–32 bits"). I corrected the qualifier in the 4.5c row. No conclusion changes: both medians are inside his 1.8–2.2 | corrected |
| 4.5d | sign d499 pyqsp 12 bits: binary grid near-zero = word0 = 0.556; ensemble medians 0.526 vs 0.262 | binary grid 0.556 / 0.556; h-ensemble (40 rows) medians 0.526 / 0.262 | yes |
| 4.7 | 3 schemes, `n_dither` 60, 30,240 realizations, 0 octave violations | `schemes_summary.json`: the same; `results_all.csv` has 30,240 dither rows | yes |
| 4.8a | mpmath 184 points, max diff 2.98e-70, all inside the ball | `flint_summary.json` → `mpmath_crosscheck`: 184, 2.9787e-70, `all_mp70_within_ball` true | yes |
| 4.8b (partial) | 120 flint rows; nearest/corrected/sigma_delta only; M1 only | 120 rows (nearest 72, corrected 24, sigma_delta 24); flint columns are `flint_unitary_*` only | yes |
| 4.8c | 86,940 × 55; sha256 `7a3fd2bf…5ca9` | 86,940 × 55; sha256 `7a3fd2bfa8dc5589b939ab7f89e938b15f6b0a8adffc42dd9c3dff34bfb05ca9` matches | yes |
| 4.9a | 82 jobs, 336 rows, 256 at baseline, no failures | `sweep_summary.json`: the same | yes |
| 4.10b/f | `offsets_sweep.csv` 154,791 rows; 7,128 fits, 6,381 valid | 154,791 data rows; `offsets_fit_summary.json` `counts` fits 7128, valid 6381 | yes |
| 1b | `pyproject.toml` has no flint; `.gitignore` lacks the revised PDF; `.git/info/exclude` has `/references/`; plan header "plan only" | all four confirmed (grep / head) | yes |

**Rerun.** I reran the audit's own π/4 script (`repro_pi4.py`) through `run_one.ps1` at 2 BLAS threads and BelowNormal priority: exit 0, 9.7 s (logged as `review_repro_pi4` in `commands.jsonl`). All 16 rows match the saved `pi4_offset.csv` with relative difference 0.0. `review_repro_pi4.json` differs from the audit's `repro_pi4.json` only in the `seconds` field. The script imports only csv/json/sys/time/pathlib/numpy, not the repository package, so it is independent of the code under test. That makes it an independent check of the CSV, though it does not independently check the brief's 0.07/0.27, which came from Prof. Hen's own apparatus.

**README edit.** `experiments/stage4_revised/README.md` differs from the saved pre-edit copy (`README.stage4_revised.before.md`) in exactly one line, line 63. The opening of the bullet is unchanged. The new wording agrees with `notes/Stage 4 Revised Plan.md` line 17 and learning note 16 (lines 13 and 111): the endpoint advantage is guaranteed by Theorem I.4(ii), and the oscillating-sensitivities story is a hypothesis. It is also consistent with `README_part2.md` ("sigma-delta running sum ≤ h/2"). At x = ±1 the error is |e^{iΣδ} − 1| (checked in §2), so bounding the total by h/2 bounds the endpoint error. The edit is accurate and minimal. Two caveats: the whole `experiments/stage4_revised/` folder is untracked, so `git diff` cannot show this edit, and the saved copy is its only before-record. Theorem I.4(ii) itself is cited from his email via the notes. I did not read it in the manuscript (README open question 1).

**Git and saved outputs.** `git status --porcelain` shows no staged entries; `git diff --cached` is empty; HEAD is still `75ce86a` (2026-12-08). The sha256 of all 34 files in `hashes.before.txt` still matches today (`hashes.review.txt`), so the review left the outputs unchanged.

**Assessment of the gap list.** The two "missing" items (checkpoint; non-symmetric source) and the "partial" readings are supported by the files. The thread-dependence diagnosis (§3) agrees with the recorded logs. I did not rerun those 70 s jobs. I found no "done" claim that overstates the files, apart from the 4.5c median qualifier, which is now corrected. One follow-on: `HAAV-Starter/Research/Hen ISI meeting 2026-12-21.md` quotes the same "2.047, 1.81–2.26" pair, so read that pair as "median over all bit depths; range at 20–32 bits". I did not edit that file.

Verdict: PASS, with the one wording correction above.

## 8. Addendum 2026-12-20: gaps closed without Hen's ruling

Backlog item QSP-S4R-GAPS (Claude workflow task `g_gaps`, run on the evening of 2026-12-19, local time). This is additive work. **No existing code or result file was edited**: every new script is under `experiments/stage4_revised/gaps_2026-12-20/`, every new output is under `results/stage4_revised/gaps_2026-12-20/`, the patch is at `notes/patches/regenerate-thread-fix-2026-12-20.patch`, and this section is appended. Nothing was committed, staged or pushed. `references/` was not touched. Compute used at most 2 threads at BelowNormal priority (`gaps_2026-12-20/run_bn.ps1`: either 2 worker processes with 1 BLAS thread each, or 1 process with 2 BLAS threads). Every command is recorded with its exit code in `results/stage4_revised/gaps_2026-12-20/logs/commands.jsonl` (logs `*.out.log` / `*.err.log` alongside). Prof. Hen has still reviewed none of this.

### 8.1 Updated statuses

| # | Status 12-19 | Status 12-20 | Evidence |
|---|---|---|---|
| 4.6a | partial | **done** (our reading of "the error's argmax": reported for all three metrics) | `results/stage4_revised/gaps_2026-12-20/tv_at_argmax_rows.csv` (11,700 design rows: every row of `sens_chunks`), `tv_at_argmax.csv` (432 configurations: exact value, or median and 10–90% band), `tv_at_argmax_by_scheme.csv`, `tv_at_argmax_summary.json`, `g_at_argmax_binary_grid.npz` (the whole g_j vector at the argmax for every exact-binary-grid row of the five deterministic schemes, 540 vectors) |
| 4.8b | partial | **done for the deterministic schemes; dither is a stated subset** | `results/stage4_revised/gaps_2026-12-20/flint_more_enclosures.csv` (498 rows), `flint_more_summary.json` |
| Done-criterion | partial (`--quick` exit 1) | **fix verified in a scratch copy (exit 0); not applied to the repository** | `notes/patches/regenerate-thread-fix-2026-12-20.patch`; §8.4 |

### 8.2 4.6a: TV[g] at the error's argmax

Script: `experiments/stage4_revised/gaps_2026-12-20/tv_at_argmax.py`. It imports `run_sensitivities` (the same six lists, six schemes, designs and seeds), `sens_common.list_level_tv`, `correlation_common.sensitivities` and the `standard` grid. For every row it finds the argmax x of M1, M2 (|ΔP|) and the readout error. At each argmax it reports TV[g], TV[Re g], TV[Im g] and TV[readout g], both over the ceiling 2d and over the grid maximum of the same curve, plus max_j|g_j|, |g_0| and |g_d|. **Check:** all 11,700 recomputed maxima equal the saved `sens_chunks` values exactly (`max_rel_diff_actual_vs_saved_sens_chunks` 0.0), so the error is the same quantity that `sensitivities.csv` reports.

Headline (M2 argmax, pooled over bits, designs and draws; medians from `tv_at_argmax_by_scheme.csv`). The grid maxima of TV[g]/2d are unchanged from `sensitivities_tv.csv`: cosine 0.996, sine 0.714/0.722, sign 0.660/0.674.

| List | nearest | corrected | sigma_delta | sym_corrected | sym_sigma_delta | dither |
|---|---|---|---|---|---|---|
| cosine d160 QSPPACK | 0.459 | 0.466 | 0.590 | 0.469 | 0.594 | 0.421 |
| cosine d500 pyqsp | 0.374 | 0.415 | 0.590 | 0.415 | 0.591 | 0.403 |
| sine d161 QSPPACK | 0.529 | 0.611 | 0.814 | 0.601 | 0.811 | 0.531 |
| sine d499 pyqsp | 0.593 | 0.566 | 0.814 | 0.566 | 0.813 | 0.530 |
| sign d161 QSPPACK | 0.670 | 0.645 | 0.929 | 0.669 | 0.917 | 0.635 |
| sign d499 pyqsp | 0.670 | 0.624 | 0.922 | 0.624 | 0.920 | 0.667 |

(Entries are median TV[g](x\*)/max_x TV[g], where x\* is the M2 argmax.)

- **What it shows:**
  - The error maximum does not sit where TV[g] is largest. For nearest, corrected and dither, TV[g] at x\* is typically 0.37–0.67 of the grid maximum.
  - For both sigma-delta variants it is higher, 0.59–0.93.
  - Per-row ranges run from 0 to 1.0 (`tv_at_argmax_summary.json` → `per_list`).
- **Endpoint rows:**
  - 261 design rows have x\* = ±1. There TV[g] = 0 in exact arithmetic: U(±1) = ±D(Σφ), so g_j is the same for every j. The saved values are roundoff only, 1.4e-14 to 3.6e-14, against at least 2.6 on every interior row. All 261 near-zero-TV rows are endpoint rows. *(Wording corrected by the review, §8.7.)*
  - Endpoint argmaxima occur only for nearest (2.8–7.7% of rows) and dither (2.6–6.2%), never for corrected, sigma-delta or the symmetric schemes.
- **Not a finding:** this is descriptive only. It does not establish why sigma-delta's interior error is not smaller, and the "oscillating sensitivities" explanation stays unstated, as in §4.
- **Commands:**
  - `tv_at_argmax.py --only cosine_d0160_python_qsppack_12` (smoke test): exit 0, 9.8 s.
  - `tv_at_argmax.py --workers 2`: exit 0, 1230.4 s (2,453 CPU-s).
  - `summarize_tv_by_scheme.py`: exit 0, 0.5 s.

### 8.3 4.8b: flint enclosures for the 4.7 schemes and for M2/M3

Script: `experiments/stage4_revised/gaps_2026-12-20/flint_more_enclosures.py`.
- **Reuse:** it imports the 4.8 machinery from `flint_enclosures.py`: inputs, ball first-row product, precision rule, nodes θ_k = kπ/N with N = 33(d+1), Bernstein factor and checkpoint digest.
- **M2 and M3:** M2 = |P_q − P_p| and M3 = |Im| (pyqsp) or |Re| (QSPPACK) of the same first-row difference are enclosed with the same certificate. Each is a degree-d trigonometric polynomial in θ, and it is even in θ because U(−θ) = Z U(θ) Z.
- **Coverage:** all 12 lists with d ≥ 320, at 16 and 32 bits on the exact binary grids:
  - M1, M2 and M3 for nearest, corrected, sigma_delta, sym_corrected and sym_sigma_delta.
  - Dither realization r = 0 (pre-specified) plus the realization with the largest saved fit-grid `unitary_max` in `schemes_draws.csv`. These coincide for sign d499 at 16 bits (both solvers), which leaves 46 dither row sets.
- **Results:**
  - 498 rows (166 per metric).
  - **certified ≥ sampled on every row** (`certified_ge_sampled_all_rows` true; certified/sampled 1.04982–1.04987).
  - certified ≥ the saved fit-grid sampled maxima on every row.
  - Max ball radius 5.6e-83; max |binary64 − ball midpoint| 4.2e-15.
- **Consistency checks:**
  - The 72 recomputed M1 rows for the three old schemes equal the saved `flint_enclosures.csv` certified bounds exactly (72/72).
  - The 4.7 phase lists reproduce the per-phase and running-sum error statistics saved in `schemes_draws.csv` (all rows), and every dither seed equals the saved `dither_seed`.
- **Example (sign d499 pyqsp, 32 bits, certified M1 / M2 / M3):**

| Scheme | M1 | M2 | M3 |
|---|---|---|---|
| nearest | 3.53e-8 | 3.51e-8 | 1.51e-8 |
| sym_corrected | 6.00e-8 | 5.95e-8 | 3.51e-8 |
| sym_sigma_delta | 5.56e-8 | 5.02e-8 | 2.34e-8 |
| dither r = 24 (worst) | 4.47e-8 | 3.53e-8 | 1.88e-8 |

- **Commands:**
  - `flint_more_enclosures.py run --workers 2`: exit 0, 1626.3 s (336 chunks, 3,085 CPU-s).
  - `flint_more_enclosures.py assemble`: exit 0, 112 s.
- **Not enclosed (remaining, for his ruling on scope, README question 9):**
  - The other 58 dither realizations per (list, bits) at 16/32 bits. This is about 1,400 more row sets, estimated at about 6–7 CPU-hours: a night run, not a daytime 2-thread job.
  - The h-ensemble (non-binary h) designs of every scheme.
  - Bits other than 16/32 for anything except nearest (whose M1 is already in `flint_enclosures.csv`).
  - The 4.9 sweep lists.
  - These sit outside the "16 and 32 bits" request as we read it.

### 8.4 Done-criterion: regenerate_all.py --quick thread fix (patch, verified in scratch)

- **Cause (confirmed in the code):**
  - `run_correlations.py` sets `os.environ.setdefault(v, '8')` for OMP/OPENBLAS/MKL, so a caller's thread setting wins (2 in the audit).
  - `np.cov` and gᴴΣg are not bit-identical across BLAS thread counts.
  - `regenerate_all.py` compares outputs byte for byte (canonical sha256), so `covariance_ratios.csv` differs at the last ulp. So does the `covariance_ratios_csv_sha256` key inside `correlation_summary.json`.
- **Fix (patch, not applied):**
  - `regenerate_all.py` gains an opt-in per-stage roundoff tolerance, used only by `correlations`.
  - `covariance_ratios.csv` is accepted when its header, row count and every non-numeric cell are identical, and every numeric cell agrees within 1e-15 + 1e-12·max(|a|, |b|).
  - Only its hash key is ignored in `correlation_summary.json`.
  - On acceptance the **saved** files are restored, so saved bytes and `results_all.csv` never change.
  - Real changes still give MISMATCH.
- **Rejected alternative:** forcing 8 threads (assignment instead of `setdefault`). It would not make other CPUs or BLAS builds bit-identical, and it conflicts with the daytime 2-thread limit.
- **Patch contents:** `run_correlations.py` is unchanged. The patch also adds `tests/stage4_revised/test_regenerate_tolerance.py` (4 tests: ulp accepted; real, text, header, row-count and NaN changes rejected; JSON hash key; end-to-end `do_stage` with a fake one-ulp runner, plus a real change still giving MISMATCH).
- **Scratch verification:**
  - The scratch copy is `HAAV-Starter/Machine/HAAV/Scratch/qsp_gaps/repo`: experiments, src, data, tests, `pyproject.toml`, results/stage1–4 and results/stage4_revised. It excludes `.venv`, `references` and `.git`, and uses the repo `.venv` Python.
  - `git apply --check` and `git apply` on a pristine copy: exit 0. The patched file is byte-identical to the verified scratch file.

| Command (in the scratch copy) | BLAS threads | Exit | Runtime | Result |
|---|---|---|---|---|
| unpatched `regenerate_all.py --quick --only correlations --workers 2` (control) | 2 | **1** | 77.4 s | correlations MISMATCH (reproduces the audit failure) |
| patched `regenerate_all.py --quick --only correlations --workers 2` | 2 | **0** | 68.8 s | reproduced: 147 cells differ by roundoff only (max relative difference 6.3e-16); summary identical apart from the hash key |
| patched `regenerate_all.py --quick --workers 2` (all stages) | 1 | **0** | 430.4 s | stage2_verify, part1, ensembles, correlations (502 cells, max 8.9e-16), schemes, flint, sens, sweep, offsets and results_all all **reproduced**; pi4 skipped (not in --quick); "result: OK" |
| `pytest tests/stage4_revised/test_regenerate_tolerance.py tests/stage4_revised/test_regenerate_all.py -q -p no:cacheprovider` | 2 | 0 | 28.6 s | 16 passed (4 new + 12 existing) |

The 147- and 502-cell counts and the maxima of 6.3e-16 and 8.9e-16 match the audit's 2- and 1-thread diagnosis in §3. The full run used 1 BLAS thread with 2 workers, to stay within 2 threads.

### 8.5 Repository checks after this work

- `python -m pytest tests/stage4_revised tests/stage4 -q -p no:cacheprovider` in the repository (2 threads, BelowNormal): **exit 0, 136 passed**, 74.4 s (the same count as §3).
- All 34 saved Stage 4 revised JSON/CSV files still match the audit's `hashes.final.txt` (`sha256sum -c`: 34 OK, exit 0).
- `regenerate_manifest.json` in the repository is unchanged (dated 12-19 12:44). The four runner scripts that were imported keep their recorded hashes (`run_correlations.py` e1dc347b…, `run_sensitivities.py` e1696d32…).
- `git status`: nothing staged, `git diff --cached` empty, HEAD still `75ce86a`. The tracked modifications are the same six notes/stage2 files as before this work. The new files are untracked.

### 8.6 Still open

- **Anish's go-ahead:**
  - Apply the patch (from the repo root: `git apply notes/patches/regenerate-thread-fix-2026-12-20.patch`).
  - Then run `regenerate_all.py --quick` in the repository and confirm exit 0. Only then is the done-criterion row **done**.
  - Decide whether to keep or commit the new `gaps_2026-12-20` outputs (the rows CSV is 13.7 MB), through the Robotics `github` handoff only.
- **Hen's ruling (unchanged):**
  - 4.5d (word-zero rule for non-binary h).
  - 4.7 scheme readings (README question 6).
  - 4.10c conventions and 4.10e non-symmetric source.
  - The scope of 4.8 enclosures (all 60 dither realizations? h-ensembles?).
  - Whether "the error's argmax" in 4.6a means M1, M2 or the readout error (all three are reported).
- **Not done here:** 4.9b (run the sweep lists through 4.5/4.7/4.8), `--full --fresh` from scratch for stages other than ensembles, and the supervisor checkpoint.

### 8.7 Review of addendum

This is an independent review of §8, done 2026-12-20 for workflow task `g_review` as a skeptical numerics check.
- **Scripts:** I wrote my own scripts in `HAAV-Starter/Machine/HAAV/Scratch/qsp_gaps_review/`: `review_recompute.py` (sha256 fef781da…) and `repr_check.py` (48dc0782…).
- **Independence:** these import no repository module. They read the phase lists in `data/phases/stage2/*.json` directly and build their own Lobatto grid, quantizers (nearest; symmetric sigma-delta), 2×2 QSP product, g_j (prefix/suffix matrices, checked by central differences to ≤ 7e-10) and python-flint enclosure.
- **Compute:** `.venv` Python, 1 BLAS thread per process, BelowNormal priority, at most 2 processes.
- **Repository writes:** this subsection and a one-line wording fix in §8.2.

**1. Output spot-checks (all ✅ except the wording fix)**

- **Row counts:**
  - `tv_at_argmax_rows.csv` has 11,700 rows, and `max_rel_diff_vs_saved` is 0.0 on every row.
  - `flint_more_enclosures.csv` has 498 rows: 166 each of M1/M2/M3, 12 lists, every d ≥ 320, bits {16, 32}.
- **Recomputed TV/argmax row 1** (cosine d160 Python QSPPACK, 16 bits, nearest, binary grid). Same 1,610 grid points. For M1, M2 and the readout error, my argmax x (−0.495484…) and maxima are identical to the saved values. TV[g] 169.6388, TV/grid max 0.53230, TV[readout] 159.6295 and max|g| agree to ≤ 5e-16 relative.
- **Recomputed TV/argmax row 2** (sign d499 pyqsp, 32 bits, sym_sigma_delta, binary grid). Same 5,002 points.
  - M2: x\* −0.068760, max 4.7794e-8, TV[g] 668.080, TV/grid max 0.99253. These agree to ≤ 9e-16.
  - Readout error: x\* 0.345594, TV[readout] 258.638. These agree to ≤ 7e-16.
  - M1: the maxima at x = ±0.346183 tie within 5e-16 absolute. My script picks −x and the saved row picks +x; TV there is the same to 1.4e-14. This is a harmless tie.
- **Recomputed flint enclosure** (cosine d320 pyqsp, 16 bits, sym_sigma_delta; M2 and M3).
  - Method: ball arithmetic at 160 bits on θ_k = kπ/N, N = 10,593, times the Bernstein factor 1/(1 − dπ/(2N)).
  - Results: my certified bounds are M2 0.00274996673330 and M3 0.00238334972820, both at x = 1.48e-4. They agree with the saved 0.00274996673331 and 0.00238334972821 to 9.6e-13 relative, and the ball radii are ~1e-43.
  - Source of the 2.5e-15 gap: `repr_check.py` shows that it comes entirely from how the rounded phases are represented. The saved run takes the binary64 values `words·2π/2^b` as exact (its docstring says so). With those, my midpoint equals the saved one to every digit printed.
  - The saved bound also covers the exact-grid value at this row. The difference is 1e-12 relative, against a ~5% Bernstein margin, so it is immaterial. Strictly, though, the certificate is for the binary64-stored rounded list.
  - Side note: in python-flint 0.9, `abs()` of one accumulated `acb` ball returned a spurious radius of ~9e3 (`flint_check_abs_quirk.json`). The saved script computes M2 as √(re² + im²) and is not affected. Its max radius is 5.6e-83.
- **CSV-level claims:**
  - certified ≥ sampled and ≥ saved fit-grid samples on all 498 rows; the ratio is 1.049815–1.049874.
  - 72 of 72 old-scheme M1 rows equal the saved `flint_enclosures.csv`.
  - The §8.2 medians re-derived from the rows CSV match: cosine d160 nearest 0.459, sign d499 sigma_delta 0.922, sine d161 corrected 0.611, cosine d500 dither 0.403.
  - There are 261 endpoint argmaxima of M2, only for nearest (72) and dither (189).
- **Wording fix in §8.2:** no saved TV value is exactly 0. At the 261 endpoint rows TV[g] is 1.4e-14 to 3.6e-14 (roundoff; it is 0 in exact arithmetic), and every interior row has TV[g] ≥ 2.6. I corrected the sentence.

**2. Patch (`notes/patches/regenerate-thread-fix-2026-12-20.patch`)**

- **Applies cleanly:**
  - `git apply --check` in the repository exits 0 (check only; nothing applied).
  - Applying it to a copy of the repository's `regenerate_all.py` gives a file byte-identical to the scratch file that was run. The new test file is identical apart from CRLF line endings.
  - The scratch control `regenerate_all_unpatched.py` is byte-identical to the repository file.
- **Scope:**
  - Only `regenerate_all.py` changes (about 70 lines), plus one new test file. `run_correlations.py` is untouched (sha256 e1dc347b…).
  - The tolerance is opt-in for exactly one stage and one CSV. It ignores exactly one JSON hash key, and a test pins this.
  - Header, row count, text cells, NaN/inf and length changes are still rejected.
- **What it does to the cause:** it does not remove the cause. The covariance products still depend on the BLAS thread count, because `setdefault` lets the caller's thread setting win. What it changes is the comparison, and not silently:
  - An accepted run is reported as "identical up to floating-point roundoff", with a cell count and the maximum difference, and it is recorded in `within_tolerance`.
  - The saved bytes are restored.
- **Tolerance headroom:** rtol 1e-12 is about 1,000× the observed 9e-16. A genuine change smaller than 1e-12 relative in `covariance_ratios.csv` would pass, which is acceptable for these quantities.
- **Alternative:** assigning (rather than `setdefault`-ing) 8 threads would remove the cause on this machine only. The choice stays with Anish, as §8.4 says.
- **Recorded runs:** the scratch logs support the result. `commands.jsonl` and `*.out.log` show:
  - the unpatched control at 2 threads: exit 1, correlations MISMATCH;
  - patched, correlations only: exit 0, 147 cells;
  - patched, full `--quick --workers 2` at 1 BLAS thread: exit 0, "result: OK", every stage reproduced and pi4 skipped;
  - scratch pytest: 16 passed;
  - repository pytest: 136 passed.
- **Not yet met in the repository:** the done-criterion is met only once Anish applies the patch. This is stated correctly in §8.6.

**3. Repository state**

- **Git:**
  - `git diff --cached` is empty, and HEAD is still `75ce86a`.
  - `git diff --stat` lists only the six files that were already modified before this work. Their mtimes are 12-08 to 12-15, before the gap work began on 12-19 at 22:37.
  - Everything new is untracked, including this note and `notes/patches/`.
- **references/:** git-ignored, so I checked mtimes instead. No file there is newer than 12-19 22:00; the newest is from 12-13.
- **Side effect:** the only file written outside the declared output folders is a new `experiments/stage4_revised/__pycache__/run_sensitivities.cpython-311.pyc` from the import. That directory is untracked and already held other `.pyc` files. It is harmless and no source was edited.

**Verdict:** PASS. The deliverables match independent recomputation, the patch is scoped and visible, and the repository constraints held. The two caveats are wording-level and are recorded above: the endpoint TV is roundoff rather than exactly 0, and the enclosures are for the binary64-stored rounded phases.
