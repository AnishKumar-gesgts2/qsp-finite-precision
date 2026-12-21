# Revised Stage 4, item 4.7: three new rounding schemes

Run 2026-12-15. Follows `notes/Stage 4 Revised Plan.md` (item 4.7) and Prof. Hen's Dec 13 description. **Not committed.** Stage 3 data, first-pass Stage 4 results and the part-2 ensemble outputs were only read. Prof. Hen has not reviewed any of this. The schemes below are our implementation choices of his one-line descriptions, and the numbers are sampled binary64 values, not conclusions he has accepted.

## The schemes (module `new_schemes.py`)
Everything is in units of the step h on the wrapped phase: `scaled_j = (φ_j mod 2π)/h`, stored phase `k_j·h`, per-phase error `e_j = (k_j − scaled_j)·h`. Same conventions as 4.4 (round half up, words not reduced mod 2^b for a non-binary h, reduced exactly like Stage 3 on the binary grid).

| Scheme | Definition | Allowed bound (units of h; tested on all 42 lists, 6 bit depths, exact and random h) |
|---|---|---|
| `sym_corrected` | Nearest rounding. S = Σ(scaled − k) is corrected by c = round(S/2), added to **both** the first and the last word | Interior \|e\| ≤ 1/2. End words \|e\| ≤ 1/2 + \|c\|. **Total \|Σe\| ≤ 1** (the original last-word correction gives ≤ 1/2; the price of an even split is the odd unit that cannot be split) |
| `sym_sigma_delta` | First-order sigma-delta over the first ⌈L/2⌉ entries (centre included when L is odd), then mirrored. Needs a palindromic input | Every \|e\| < 1. Half-list running sum ≤ 1/2. After mirroring: total ≤ 1, every prefix sum ≤ 3/2 |
| `dither` | Non-subtractive rectangular dither: k = round(scaled + u), u ~ U[−1/2, 1/2) i.i.d. per phase | Every \|e\| ≤ 1. Zero-mean error per phase (tested). **No bound on the running sum**, and nothing is palindromic |

Observed maxima over all 66,276 rows (units of h): sym_corrected total 0.99998, end word 27.5 (it absorbs c, like Stage 3's corrected scheme); sym_sigma_delta per-phase 0.9995, running sum 1.499, total 0.99998; dither per-phase 0.9999, running sum up to 36 (a random walk, not bounded by design).

## Design
- **Lists:** all 42 (21 targets × pyqsp / Python qsppack). **Bit depths:** 12, 16, 20, 24, 28, 32. **Metrics:** M1 unitary, M2 matrix element, M3 readout, each global and on the application domain, on the part-1 `fit` grid max(33(d+1), 1025) with the 4.2 certified factor. The CSV reports the sampled medians; the certified bounds are in `schemes_draws.csv`.
- **`h_ensemble` design:** h by the 4.4 rule (octave log-uniform, `SeedSequence(2026121404, spawn_key=(list_index, bits, draw))`). Draws 0–39 are exactly the 4.4 draws, so `sym_corrected` and `sym_sigma_delta` use the paired 40-draw ensemble. **`dither` uses 60 realizations**, draw r = 0..59, each with its own h (same rule, so draws 0–39 share h with the 4.4 ensemble) and its own dither noise.
- **`binary_grid` design:** h = 2π/2^b. The two symmetric schemes are deterministic here (one "exact" row). `dither` has 60 noise realizations at this fixed h. This separates the noise from the h variation.
- **Seeds (all recorded):** h seed per draw (`h_seed`) and dither seed per realization (`dither_seed`) are in `results/stage4_revised/schemes_draws.csv`, with h as repr and float hex. Dither seed = `SeedSequence(master, spawn_key=(list_index, bits, draw, design)).generate_state(1, uint64)[0]` (design 1 = h_ensemble, 2 = binary_grid); noise = `default_rng(seed).uniform(−1/2, 1/2, L)`. Counts: 30,240 dither realizations with 30,240 distinct seeds; 15,120 distinct (list, bits, h-seed) triples; 0 octave violations.
- **Paired reference:** `nearest` is recomputed on every design/draw (also for draws 40–59 and the binary grid) and checked: on the binary grid it equals the Stage 3 words and rounded phases bit for bit, and the 61,992 recomputed metric values equal `ensemble_draws.csv` (part 2) with relative difference 0.0 where both exist.
- **Compute:** 252 (list, bits) chunks, 263 evaluations each, 66,276 rows, 12 worker processes, 2,016 s, started detached through WMI, resumable (finished chunks are skipped), chunks written atomically.

## Files
| File | Content |
|---|---|
| `experiments/stage4_revised/new_schemes.py` | The three schemes, dither seeds, error statistics |
| `experiments/stage4_revised/run_new_schemes.py` | Resumable runner and aggregator (`--aggregate-only`; env `SCHEMES_SCRATCH` redirects output for smoke tests) |
| `tests/stage4_revised/test_new_schemes.py` | 11 tests |
| `experiments/stage4_revised/ensembles_new_schemes.csv` | 1,512 rows: list × bits × scheme × design. Per metric (6): median, p10, p90, min, max; median of the paired nearest value; paired ratio vs nearest (median, p10, p90); paired ratio vs the non-symmetric parent scheme (median; symmetric schemes only). Plus palindromic-draw count, median mismatch fraction and the error maxima |
| `results/stage4_revised/schemes_draws.csv` | 66,276 raw rows with seeds, h, all metrics, certified bounds, palindrome flag |
| `results/stage4_revised/schemes_summary.json`, `schemes_run.log`, `schemes_chunks/` | Counts, seed rule, source hashes, log, checkpoints |

Command: `.venv/Scripts/python.exe experiments/stage4_revised/run_new_schemes.py --workers 12` (about 34 min).

## Checks
- **Tests:** `tests/stage4_revised/test_new_schemes.py`, 11 passed; the full repository suite (`python -m pytest tests`) gave 129 passed, 15 subtests passed, in the shared working tree.
  - Both symmetric schemes keep the palindrome on all 42 lists × 6 bit depths, on the exact grid and on random h (and the stored phases are exactly symmetric). Dither does not: it breaks the palindrome on at least 20 of the larger lists (a negative control).
  - The per-phase, total and running-sum bounds above hold for both symmetric schemes; dither's per-phase bound, determinism, zero mean and 30k distinct seeds are tested.
  - Exact binary grids reproduce Stage 3 words **for nearest only**; the new schemes are not Stage 3 schemes and differ from the Stage 3 nearest words on most configurations (tested).
- **Run:** palindrome kept in 10,080/10,080 h-ensemble and 252/252 binary-grid rows for each symmetric scheme (nearest 15,372/15,372). Dither: 268/15,120 and 346/15,120 (only on lists with d ≤ 41, mostly d = 10 and 11, by chance; none at d ≥ 80).

## First numbers (sampled; interpretation is for the checkpoint)
Median over lists and bit depths of the paired median ratio vs nearest on the same h (>1 means worse than nearest):

| Scheme (h_ensemble) | M1 global | M1 application | M2 global | M3 global | Configurations with M1 ratio < 1 |
|---|---|---|---|---|---|
| sym_corrected | 1.19 (1.00–1.56) | 1.19 | 1.23 | 1.21 | 0 of 252 |
| sym_sigma_delta | 1.56 (1.00–1.84) | 1.56 | 1.54 | 1.57 | 0 of 252 |
| dither | 1.12 (0.64–1.31) | 1.12 | 0.99 | 0.99 | 9% |

- **Symmetric sum correction** is, on global maxima, no better than the original last-word correction: the paired ratio to Stage 3's corrected scheme is 0.999 (range 0.97–1.00). It costs the same and gives the palindrome. Interior words are the nearest words by construction, so only the first and last words differ.
- **Symmetric sigma-delta** keeps the palindrome but is about 1.56× nearest and about 1.13× the non-symmetric sigma-delta (paired, range 0.94–1.62). The ratio vs nearest is flat in bits (1.49–1.60). On the application domain of the sign lists it is 1.52×. It does not reproduce the first-pass endpoint advantage of sigma-delta on these global/application maxima.
- **Dither** is about 1.12× nearest in M1 (0.99× in M2 and M3) when each realization has its own h and noise. On the fixed binary grid the ratio is 1.08 (M1) with 25% of the configurations below 1. The 10–90% band is narrower than the h ensemble's (p90/p10 of M1 median 1.40 vs 1.89). The dither running sum is not bounded and the palindrome is lost (median mismatch fraction 0.33).
- **Example, cos d = 500, pyqsp, M1 median [10–90%], h ensemble:**

  | Bits | nearest-paired ratio: dither | sym_corrected | sym_sigma_delta | M1 median: dither | sym_corrected | sym_sigma_delta |
  |---|---|---|---|---|---|---|
  | 12 | 1.14 | 1.15 | 1.74 | 0.0276 [0.0203, 0.0342] | 0.0266 [0.0200, 0.0454] | 0.0427 [0.0281, 0.0524] |
  | 16 | 1.14 | 1.35 | 1.78 | 1.65e-3 [1.25e-3, 2.11e-3] | 1.88e-3 [1.33e-3, 2.70e-3] | 2.47e-3 [1.94e-3, 3.38e-3] |
  | 32 | 1.10 | 1.23 | 1.73 | 2.58e-8 [1.83e-8, 3.26e-8] | 2.88e-8 [1.93e-8, 3.87e-8] | 4.06e-8 [2.85e-8, 5.27e-8] |

## Caveats
- **None of the three beats nearest rounding on these maxima.** This is global and application-domain M1–M3 on a sampled grid, not a statement about any other error measure or about hardware.
- **Parameter choices are ours.** An even split of the sum correction (total error up to h, not h/2) and mirrored half-list sigma-delta with the centre carried in the half list are our readings of "split between first and last words" and "rounds the half list and mirrors it". Putting an odd correction unit in the centre word would give total ≤ h/2 but is not what he described; it was not tried. Other dither widths (triangular, subtractive) were not tried.
- **Dither realizations differ in h and noise** in the h-ensemble design, so its band mixes both; the binary-grid design isolates the noise. Dither's non-symmetric result should not be read against the palindrome-preserving ones as a like-for-like trade.
- **Whether Prof. Hen wants dither paired with the 40 h draws, or 60 draws at a fixed h, is not known.** We ran both. The 40-vs-60 question for all schemes is still open (see `README.md`).
- **Sampled maxima plus the 4.2 certificate** (exact arithmetic on the stored phases); binary64 evaluation error and the 4.8 ball enclosures are separate layers, and nothing here is a certified enclosure. Each quantile is an empirical quantile of 40 or 60 draws; a binary-grid row of a deterministic scheme has no band.
- The wrap-around question for non-binary h (small negative phases map to 2π − |φ|) also applies here, and dither can send a near-zero phase to word −1. Unresolved; it is the same open question as in part 2.
- No Stage 5 fit was run. Nothing was committed.
