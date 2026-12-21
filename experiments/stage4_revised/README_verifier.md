# Stage 2 verifier made environment-tolerant (revised Stage 4 item 4.1), 2026-12-15

Nothing here is committed or pushed. None of it has been reviewed by Prof. Hen.

## What changed

Only `experiments/stage2/verify_library.py` was edited. The first-pass file is kept beside it as `experiments/stage2/verify_library.py.bak-2026-12-15` (byte-identical to the previous version; SHA256 c091f29f...64b3; the new file is 6ecb36c6...5233). Two bookkeeping consequences, both necessary:

- `results/stage5/stage1_4_hashes.json` pins every Stage 1-4 file for a Stage 5 test (`tests/stage5/test_bit_sweep.py::test_stage1_to_4_unchanged`). I updated the verifier's hash and added the `.bak` entry, recorded the old hash under a new `amendments` key, and kept a copy of the original file as `results/stage5/stage1_4_hashes.json.bak-2026-12-15`. This does not run or change any Stage 5 fit.
- Nothing else in `results/stage2`, `results/stage3`, `results/stage4`, `experiments/stage4` or `data` was touched.

### Two kinds of check, kept apart

| Kind | Checks | Tolerance |
|---|---|---|
| **Strict: exact in every environment** | SHA256 of every case archive, per-case artifact (response CSV, audit CSV, solver log) and MATLAB artifact; stored phase counts; configured-case count and `failures`; the application mask (`np.array_equal`); Stage 2 completion bookkeeping | none (bit-for-bit is the actual claim: these are file contents, not floating-point evaluations) |
| **Recomputed: equal up to rounding** | the saved response curves (`readout`, `amplitude_real`, `polynomial`, `target`) recomputed from the stored phases; the saved baseline metrics (`approximation`, `synthesis`, `baseline_application`, each as max_abs and rmse) | explicit, below |

### Tolerances (constants at the top of the verifier)

- **Response values:** `|saved - recomputed| <= max(1e-15, 4 * eps * n_phases)` with `eps = 2.22e-16`. This is 9.8e-15 for 11 phases and 4.45e-13 for 500. A product of n unitary 2x2 factors, each evaluated to O(eps), has a worst-case forward error O(n * eps); the factor 4 is a documented choice, not a derived constant. The floor 1e-15 is the first-pass atol, so the tolerant limit is never below the original one.
- **Metrics:** `|saved - recomputed| <= 1e-12 * |saved| + 2 * (response tolerance)`. The `1e-12` relative part is unchanged from the first pass; the absolute part was `1e-30` and is the new allowance. It is justified because a metric is a max or rms of at most two differenced response arrays, and both are 1-Lipschitz in the sup norm.
- **NaN** in a recomputed value is rejected (the first pass's `assert_allclose` accepted NaN against NaN).
- `--strict` restores the first-pass constants exactly (atol 1e-15, metric rtol 1e-12, metric atol 1e-30) for a same-environment bit-for-bit confirmation. Run both modes in the pinned environment.
- The output now also reports the worst deviation seen for each recomputed quantity as an absolute value and as a fraction of its tolerance, and the environment versions beside the manifest's versions, so a margin cannot hide behind `passed: true`.
- `verify_matlab` is now importable when the verifier is used as a module (the script directory is put on `sys.path`). It runs only when `stage2_complete` is true, which it is not at present.

### What the tolerance costs (stated, not hidden)

- A saved metric that is wrong by less than its rounding tolerance is **not** detected in tolerant mode. Example: for `cosine_d0010` the synthesis residual is 6.7e-16 and its tolerance is about 2e-14, so a 0.1% edit to that number passes the tolerant mode and fails `--strict`. Metrics well above the tolerance (e.g. the approximation errors, 1e-8 scale) are still checked to 1e-12 relative. The synthesis residuals (worst 5.0e-14) are therefore certified in tolerant mode only to the 1e-14 to 1e-13 scale; use `--strict` in the pinned environment for more.
- Detection of a changed phase list is by the hash check; the response reconstruction is a second line. Measured by `verifier_detection_floor.py` (`verifier_transcripts/detection_floor.csv`): adding a single change to the middle phase of any of the 21 lists, the reconstruction alone flags a change of **1e-12 rad or more in every case**, and 1e-13 rad in the 12 lists with at most 82 phases.

## Environments and results

| | pinned `.venv` | fresh venv (unpinned install) | extra: numpy 2.1.3 / scipy 1.14.1 venv |
|---|---|---|---|
| Path | `qsp-finite-precision\.venv` | `HAAV-Starter\Machine\HAAV\Temp\qsp-fresh-venv` | `...\Temp\qsp-fresh-venv-numpy21` |
| Python | 3.11.9 | 3.11.9 | 3.11.9 |
| numpy | 2.4.6 | 2.4.6 | 2.1.3 |
| scipy | 1.17.1 | 1.17.1 | 1.14.1 |
| pyqsp / qsppack | 0.2.0 / 0.4.0 | 0.2.0 / 0.4.0 | 0.2.0 / 0.4.0 |
| matplotlib | 3.11.2 | 3.11.2 | 3.11.2 |
| mpmath | 1.3.0 | 1.4.1 | 1.4.1 |
| pytest | 9.2.0 | 9.2.0 | 9.2.0 |
| python-flint | 0.9.0 | not installed | not installed |
| Verifier, tolerant | PASS (21 cases, 3,421 phases) | PASS | PASS |
| Verifier, `--strict` | PASS | PASS | PASS |
| Worst recomputed deviation | 0.0 | 0.0 | 0.0 |
| Full pytest (104 tests + 15 subtests) | **104 passed** | **104 passed** | 103 passed, **1 failed** (below) |

Transcripts and full `pip freeze` lists: `verifier_transcripts/` (`verify_<env>_<mode>.json`, `pytest_<env>.txt`, `<env>_pip_freeze.txt`, `fresh_install_unpinned.txt`).

How the fresh venv was built: `python -m venv`, then `pip install numpy scipy pyqsp qsppack matplotlib mpmath pytest` **with no version pins** (the extras in `pyproject.toml` pin `pyqsp==0.2.0`, `qsppack==0.4.0`, `matplotlib==3.11.2`, `mpmath==1.3.0`; those exact versions are still installable, but the point was to test an environment that is not pinned), then `pip install --no-deps -e .`. The latest releases resolved to the same pyqsp, qsppack, matplotlib, numpy and scipy as the pinned set, and differ in mpmath (1.4.1) and in transitive packages (cvxpy 1.9.4, scs 3.3.2, highspy 1.16.1, ...). So the fresh venv is a different install, but not very different numerically. The third venv was added to get an environment with different numpy and scipy releases; it is also not a different operating system or CPU.

### What these runs do and do not show

- Every recomputed value was **bit-for-bit identical** in all three environments on this computer (worst deviation 0.0 in strict and tolerant runs). So the tolerance has never been exercised by a real environment change. It is exercised only by the injected-noise tests below.
- Cross-platform behavior (Linux or macOS libm, other BLAS builds, other CPUs) was **not** tested. The tolerances are chosen for last-digit differences of that kind, but whether they suffice there is untested.
- Line endings: the strict hash checks rely on `.gitattributes` (`eol=lf` for the hashed text artifacts); that was already in place and unchanged.

### The one failure, in the extra numpy 2.1.3 / scipy 1.14.1 venv

`tests/stage5/test_analysis.py::Regeneration::test_tables_regenerate_identically` compares regenerated Stage 5 tables to the saved ones **byte for byte**. In that environment `q1_fits.csv` differs in the 16th significant digit of a fitted value (`...8615788` against `...8615796`). It is a deliberately bit-exact Stage 5 test that depends on the pinned scipy/numpy fitting. I did not change it or the Stage 5 outputs (Stage 5 is on hold) and I did not run any Stage 5 fits except through that existing test. It passes in both required environments (pinned and fresh). If a tolerance version is wanted, it belongs with the Stage 5 work.

## New tests (`tests/stage4_revised/test_verifier.py`, 13 tests)

Real library passes strict and tolerant; tolerant limits never fall below the first-pass limits; injected relative noise of +-2 ulp-scale on the recomputed values passes tolerant and fails strict; noise of 1e-12 (far above the tolerance) is rejected; a changed phase (1e-9 and 1e-11 rad) is rejected; one-phase detection floor recorded; tampering with a case archive, an artifact CSV, the summary (removed case, nonempty `failures`) is rejected; an edited saved metric is rejected even when the archive hash is recomputed; the mask is strict; NaN is rejected; and the documented blind spot (metric below rounding noise) is demonstrated rather than assumed absent. They run on a private copy of the files in a temp directory when they corrupt anything.

## Commands

```
.venv\Scripts\python.exe experiments\stage2\verify_library.py            # tolerant (default)
.venv\Scripts\python.exe experiments\stage2\verify_library.py --strict   # first-pass constants
.venv\Scripts\python.exe -m pytest -q
.venv\Scripts\python.exe experiments\stage4_revised\verifier_detection_floor.py
```
