# Stage 4 revised plan (from Prof. Hen's Dec 13, 2026 description)

**Status: plan only. Nothing here has been run yet.**

**Sources**
- Prof. Hen's email of 2026-12-13, 7:15 PM PT, in the main thread "Student interested in quantum algorithms".
- His attachment, saved locally as `references/QSP_project_revised_2026-12.pdf` (8 pages, dated Dec 13, 2026). Its Stage 4 and Stage 5 sections replace the original brief's. Stages 1–3 and the rest of the original brief still stand.

**Do not commit the PDF.** It is the supervisor's private project description and it cites his unpublished manuscript. `references/` is currently untracked but not ignored, so add it to `.gitignore` or `.git/info/exclude` before any commit.

Section numbers below (4.1–4.10, Q1–Q5) are his.

## What his email says, in short
- Stage 4 first pass: "a really good job … exactly what I wanted to see." That work stands and is reused (his PDF, p. 4).
- **Hold off on Stage 5 fits until the ensembles are in.** The current Stage 5 (uncommitted) was fitted to single samples, so treat it as a first pass. Do not push it as final.
- "Errors near the independent rate" agrees with the paper's Eq. (24). Two things are needed to make it solid: error bars (4.4) and the mirror correlation (4.5).
- "Sigma-delta helps at the endpoints" is guaranteed by Theorem I.4(ii), so it isn't new. The "oscillating sensitivities" explanation for the interior is not established; the bound built on that idea was loose by 10–1000× (Table 9). Do not state it as the reason.
- The stress test should target representations whose grid misses the phases' resting values (4.10). He tested a π/4 shift with 3-decimal rounding at d = 499: max error went from 0.07 to 0.27 of the worst case. He calls this "a lead, not a result."

## What already exists and what changes

| Item | Current state | What his revision needs |
|---|---|---|
| Grid | `max(10*d+1, 1025)` Chebyshev–Lobatto (`experiments/stage4/audit_metrics.py:80`, also `stage5/common.py`, `stage5/bit_sweep.py`) | ≥ 10(d+1) points. Use about 33(d+1) for anything that enters a Stage 5 fit, and report the certified bound = sampled max / (1 − mπ/2N) next to each sampled max (4.2) |
| Metrics M1–M3 | Measured globally and on application domains for all 756 configs | Keep. Recompute on the new grid and add the certified bound |
| Realizations | One deterministic rounding per (list, b) | **Grid-step ensemble (4.4):** 40 draws of h, log-uniform over [2π/2^(b+1), 2π/2^b]; 400 draws on about 6 lists for covariance. Report median and 10–90% band. Keep the 6 exact binary grids as fixed design points |
| Correlations | Full-list lag autocorrelation (`src/qsp_finite_precision/stage4_correlations.py`) | Half-list lag autocorrelation (j ≤ d/2); mirror correlation r_j vs r_(d−j); ensemble covariance Σ and the ratio g†Σg / diagonal-only (paper reports 1.8–2.2); fraction of phases with \|φ_j\| < h/2, with correlations reported with and without them (4.5) |
| Palindrome | Not recorded | Record for every configuration whether the rounded list is still palindromic (4.1) |
| Sensitivities | Profiles at 5 x values, 32 bits | About 6 lists across the 3 families: TV[g], TV[Re g], first-order prediction vs actual, max_k \|S_k\|/h per scheme. Check whether TV[g] hits its ceiling 2d (4.6) |
| Schemes | Nearest, nearest + sum correction, ΣΔ | Add: symmetric sum correction (split between first and last words), symmetry-preserving ΣΔ, additive dithering over 60 realizations (4.7) |
| Certified checks | mpmath at 40/70 digits, d = 499–500 | Keep. Add python-flint ball-arithmetic enclosures for every list at d ≥ 320, at 16 and 32 bits (4.8) |
| Verifier | Stage 2 verifier tied to the pinned environment | Make it tolerant of a change of environment, and confirm it passes outside the pinned one (4.1) |
| Fixed-degree sweep | None | At d = 160 and 320, vary τ and the sign gap over the range that still meets baseline accuracy (4.9) |
| Offset representations | `experiments/stress_explore` (Dec 12, uncommitted) covered biased and adversarial rounding only | Decimal grids in radians and in units of π; fixed-point radian words (h = 2^−b rad); Wz/reflection/GQSP conventions; padded, low-amplitude and narrow-gap lists; pyqsp laurent, non-symmetric and single-precision lists. Report whether the fitted exponent moves from about 0.6 toward 1 (4.10) |

## Order of work
His time budget (p. 8) assumes about 10 h/week, which makes about 10 weeks remaining. His stated core, if time is short, is 4.1–4.5, 4.7, 4.8 and 4.10, plus Q1, Q2 and Q5.

1. **4.1–4.3: fixes, new grid and certified maxima (about 1 week).**
   - Change the point count to ≥ 10(d+1). Add an ~33(d+1) mode and the certified factor.
   - Add the palindrome flag.
   - Fix the Stage 2 verifier and test it in a fresh venv.
   - Check: the existing 756-row results reproduce within tolerance on the old grid, and the new-grid numbers differ only by grid effects.
2. **4.4: ensembles.**
   - Build a seeded, deterministic ensemble generator; record the seed for every draw.
   - Check: every draw's h lies in the stated octave. Each exact binary grid reproduces the Stage 3 words bit for bit.
3. **4.5: correlation structure.**
   - Half-list lag correlation, mirror correlation, Σ, g†Σg ratio, near-zero fraction.
   - Check: the mirror correlation is exactly 1 under nearest rounding of palindromic lists, a built-in sanity test. Compare the g†Σg ratio with the paper's 1.8–2.2.
4. **4.7: three new schemes.**
   - Unit tests: the symmetric schemes keep the palindrome. Each scheme's per-phase error stays within its allowed bound.
5. **4.10: offset representations.** This is the stress test he cares most about.
   - First reproduce his single test: d = 499 sign list, π/4 offset, 3 decimals; expect max unitary error ≈ 0.27 of the worst case versus 0.07 unshifted.
   - Then sweep the grid and convention list above as a function of degree.
   - Reuse the `stress_explore` sensitivity code where it fits.
6. **4.8: certified checks and outputs.**
   - Ball-arithmetic enclosures at d ≥ 320. One results CSV (a row per list × scheme × bit depth × draw), covariance and sensitivity files, and a short Stage 4 note.
   - One command regenerates everything from the Stage 2 library.
7. **4.6 and 4.9** if time allows; otherwise they become extensions.
8. **Checkpoint with Prof. Hen before any Stage 5 fit.** He reviews the results table, the ensemble design and one certified high-degree check. Bring this to the in-person ISI meeting if the timing works.
9. **Stage 5 (revised Q1–Q5)** after the checkpoint.
   - Fits use ensemble medians. Scheme comparisons are paired tests on shared grid steps, with a Holm correction.
   - Every answer is framed as "agrees with the manuscript", "disagrees" or "not tested there".
   - The current Stage 5 code (`experiments/stage5`, `stage5_quantize.py`) is the starting point.

## Open questions to ask Prof. Hen
- Is the "companion manuscript" the paper he already sent? Theorem I.4(ii), Eq. (24), Table 9, Figure 4 and the Bernstein-grid lemma need to be located in it.
- In 4.4, should "40 draws per list and bit depth" apply to all six schemes, or only to nearest?
- Is fixed-point or biased phase storage realistic on his target hardware? That decides whether the Dec 12 truncation result belongs in 4.10.

## Compute notes
- The full ensemble is 21 lists × 6 bit depths × 6 schemes × 40 draws ≈ 30k evaluations, plus dithering, the 400-draw subset and grids of about 33(d+1) points. That's heavier than the first pass, so run long jobs detached.
- python-flint is not installed yet. Installing it needs an OK, because it's a new dependency.

## Repository rules that still apply
- Keep the four error layers separate (approximation, solver, evaluation, phase storage).
- Keep sampled checks separate from certified bounds.
- Never claim supervisor approval without his reply.
- Commits go through the Robotics GitHub handoff.
- The report is the student's own writing.
