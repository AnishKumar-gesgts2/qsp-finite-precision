# Stage 4: realized phase-storage error

Stage 4 is measured and internally reviewed. Whole-objective acceptance remains
with the workflow final review; supervisor review and the original MATLAB
cross-check remain pending. Stage 5 is open.

## Reproduce the joined deliverables without rerunning measurements

From the repository root in the existing `.venv`:

```powershell
.venv/Scripts/python.exe experiments/stage4/assemble.py
.venv/Scripts/python.exe -m unittest discover -s tests/stage4 -v
.venv/Scripts/python.exe experiments/stage4/assemble.py --check
```

These commands were executed for this assembly. The first regenerates only the
joined CSV and three diagnostic PNGs using saved artifacts. The last checks
exact field joins, coverage, subset keys, preserved source hashes, all
Stage 4 tests and every manifest hash. pytest is not installed or required.
No phase synthesis, quantization, metric-grid evaluation or mpmath run is
needed for this path. All numerical inputs and original Stage 3 files remain
unchanged. The tests perform small derivative/correlation validation calculations.

To refresh the verification receipt after an intentional deliverable change,
visually inspect each regenerated PNG, update `results/stage4/figure_inspection.json`
with its actual SHA256 and observation, then execute:

```powershell
.venv/Scripts/python.exe experiments/stage4/assemble.py --record-verification
.venv/Scripts/python.exe experiments/stage4/assemble.py --check
```

Those commands were also executed. `--record-verification` records the executed
test output and source hashes, then hashes every Stage 4 results, figure,
experiment and test artifact plus the four status documents and correlation
implementation. `manifest.json` excludes itself to avoid a circular hash.
`verification.json` is included. A stale inspection hash fails verification.

## Joined table and artifact keys

`results/stage4/measurements.csv` has 756 unique configuration rows. It preserves
all fields of `audited_measurements.csv`, including six separate global/application
maxima and grid size. Added fields record the configuration ID, domain/gap,
centered lag-one and lag-two correlation, `r_sum_1_10`, `error_sum_ratio`,
constant flag, mean/sum of locally lifted phase
errors, and baseline/quantized SHA256. These phase errors come from the quantizer's
saved local lift; direct wrapped rounded-minus-original subtraction is unsuitable.
For undefined constant correlations, summary fields say `undefined_constant`.
The detailed NPZ retains the documented sentinel.

`r_sum_1_10` sums centered biased correlations at lags 1 through min(10,n-1),
where n is the phase count. It says `undefined_constant` for constant sequences.
The removed `positive_lag_correlation_sum` summed all nonzero lags and was
uninformative: centered values c sum to zero, so
0 = (sum c)^2 = sum c^2 + 2 sum over L>=1 of sum_j c_j*c_(j+L).
Dividing by centered energy gives sum over L>=1 of r_L = -1/2 for every
nonconstant sequence (up to floating-point error). A short-lag sum avoids this
forced all-lag identity, although n<=11 still includes every positive lag.

`error_sum_ratio` is abs(sum delta_phi)/sqrt(sum delta_phi^2), using the
uncentered saved locally lifted phase errors. It is sqrt(n) for nonzero equal
errors of one sign; its characteristic scale is order one for independent
zero-mean errors, not a universal expectation of exactly one. It lies between
zero and sqrt(n). Zero uncentered energy is assigned 0 explicitly (no error),
avoiding NaN; a nonzero constant sequence still has ratio sqrt(n) despite its
undefined centered correlations. Computation scales by max absolute error
before squaring to avoid energy underflow/overflow; nonfinite inputs fail.
This ratio describes cancellation, not QSP output amplification or a scaling law.

`lag_summary_validation.json` records the one-time migration comparison: all
756 rows retain every other CSV string exactly and all three PNG hashes are
unchanged. The new columns have 691 and 708 distinct stored values respectively.
Ten Stage 4 tests pass, including the all-lag identity, short-lag truncation,
coherence/zero-energy policy and checks against every saved phase-error sequence.
Lesson 15 does not mention the removed column; its content is unchanged and its
source-hash receipt was refreshed for the regenerated CSV.

`sensitivity_status` and `precision_status` say `selected` or `not_selected`.
Unselected detail/count fields say `not_selected`, never zero or passed.
Sensitivity keys identify all six original/rounded derivative/TV/readout-TV arrays;
precision keys select all point/metric rows with that ID in
`high_precision_checks.csv`. Selection does not itself mean a test passed;
validation outcomes remain in the detailed artifacts. Sensitivity input order is
-1, -0.5, 0, 0.5, 1, documented per ID in the metadata JSON.

## Diagnostic figures and limited interpretation

![Lag-one correlations](../../figures/stage4/lag_one.png)

Lag-one correlations for sigma-delta are predominantly negative in this saved
library. Nearest and corrected medians are near zero. This describes rounding
sequences and does not establish a global-error advantage.

![Three separate metrics](../../figures/stage4/three_metrics.png)

At 16 bits on pyqsp cosine, the three metrics give different scheme comparisons.
The unitary metric need not track readout error. Target time varies with degree;
these connected measurements are descriptive, with no scaling fit.

![Sensitivity profile](../../figures/stage4/sensitivity_profile.png)

The low-degree original complex sensitivity at x=0.5 shows phase-index variation;
the title reports its noncyclic complex TV. The imaginary component is this
solver's readout derivative. This local derivative is not a finite-error bound.
All three figures were opened and visually checked; the inspection receipt binds
the observations to image hashes.

## Metrics and autocorrelation methods

`results/stage4/metrics_audit.json` records every configuration, its baseline and
quantized-file hashes, grid/domain checks, input/code hashes, independent checks,
and any repairs. `audited_measurements.csv` is a Stage 4 copy of the verified
Stage 3 table; Stage 3 is preserved. The original measurement table and all 756
quantized artifacts are checked, with quantization reproduced exactly.

The grid contains at least 10*d+1 Chebyshev-Lobatto points including both
endpoints. Sign includes its stored gap boundaries and uses abs(x)>=gap;
cosine/sine use the entire interval. Each rounded result is compared to its own
unrounded solver baseline, separating phase-storage error from approximation
and solver error. The full-unitary metric uses the operator 2-norm; the other
metrics are absolute complex upper-left-entry error and absolute selected
real/imaginary readout error.

Independent full-matrix evaluation checks all grid points for 24 seeded random
rows plus highest-degree cases in both solvers, both extreme bit depths and all
schemes (36 distinct rows). Tolerance is absolute 2e-12 plus relative 2e-9.
Every row's CSV maxima is also checked against its saved curves. Independent
recomputation is sampled, not a full rerun of all 756 responses. Discrepant rows
are recomputed into the Stage 4 table and recorded without changing Stage 3.
Structural/hash failures stop the audit instead of concealing changed inputs.

`autocorrelations.npz` has one array keyed by configuration ID for each stored
phase-error sequence. Lags are 0 through phase_count-1. Subtract the arithmetic
mean, take the sum of products at each lag, and divide by the lag-zero centered
energy. There is no overlap-count correction (the biased convention). Lag zero
is one. Exactly constant or zero-energy sequences have undefined normalized
correlation; use the documented [1,0,...,0] sentinel and flag them explicitly.
Mean, sum and centered energy are retained in the JSON, since centering removes
the mean. Tests check hand examples, offset/scale invariance, constants, invalid
input, every saved correlation and all recorded input/code hashes.

These are sampled binary64 measurements, not continuous-domain bounds.
Sensitivity profiles, mpmath spot checks and table assembly are now recorded below.
No Stage 5 fits are performed. MATLAB and supervisor review remain open.

## Sensitivity and high-precision methods

The numerical producer is `experiments/stage4/sensitivity_precision.py`.
The saved numerical outputs are reused by the assembly commands above; they are not recomputed during assembly.
The prior sensitivity/precision task installed mpmath 1.3.0 in the repository .venv.

For degree zero, P is exp(i*phi[0]), so its derivative is i*P.
For the full product, differentiate one phase matrix at a time. The left
prefix stops before that phase matrix; the right suffix begins after it.
The derivative is the upper-left entry of L[j] diag(i,-i) D[j] R[j].
These products calculate every complex derivative without finite differences.
The readout derivative is its real or imaginary part, matching the solver.

Total variation is the sum of absolute consecutive derivative differences,
over j=0 through d-1, at fixed x. There is no cyclic last-to-first term and
no phase-index normalization. Readout TV applies the same rule after selecting
the readout part. Both original and rounded phase profiles are saved.
NPZ keys combine configuration ID, original/rounded, and g/tv/readout_tv.
The shared x values documented in metadata order the first dimension; phase index orders the second.

Selection is documented per configuration in sensitivity_precision_metadata.json.
Each stored family contributes its lowest, middle and highest available degree,
both solvers and every scheme at 32 bits. Inputs are -1, -0.5, 0, 0.5, 1.
Finite differences are validation only: central step 1e-5, first/middle/last
phase, every selected input and both original/rounded phases. Tolerance is
2e-8 absolute plus 2e-7 relative. Independent hand checks cover d=0..3:
at endpoints P=x^d exp(i sum(phi)); at zero, odd d gives P=0, and even d
gives P=i^d exp(i sum((-1)^j phi[j])). These formulas give each derivative
directly. The hand-check absolute tolerance is 2e-14.

Precision spot checks cover every degree 499/500 configuration at 28 and
32 bits, both solvers and all schemes. Points are matched stored grid values:
both endpoints, the nearest point to 0.5 and the saved maximizer of each
of the three metrics (duplicate points are removed). References use 40 and
70 decimal digits. Every stored binary64 phase and signal value is converted
exactly using its integer ratio. Rounded phases are read from Stage 3 files;
they are never requantized in mpmath. The spectral metric is computed from the
largest eigenvalue of the full difference matrix's Gram matrix.

CSV contains pointwise metrics, absolute/relative binary64 discrepancies and
precision stability. Stability tolerance is 1e-35 absolute; binary64 absolute
tolerance is 2e-12. A reference below 1e-12 is flagged near_double_floor for
inspection; this flag is a conservative scale marker, not proof of a floor.
For zero reference error relative discrepancy is undefined (blank).
Use absolute discrepancies when the reference is nearly zero.

This measures phase-storage perturbations against the same stored solver
baseline. It does not measure target approximation error or recover phase
values lost before binary64 storage. High precision checks are spot checks,
not full grids. MATLAB execution and supervisor review remain unresolved.
No Stage 5 fits or extensions are included.

Executed result: 54 sensitivity configurations and 36 precision configurations,
552 point/metric comparisons. Largest finite-difference discrepancy was
1.78e-10. Largest binary64 absolute discrepancy was 4.66e-15 and largest
relative discrepancy was 3.54e-5. Smallest checked reference was 9.23e-11;
none crossed the conservative 1e-12 floor marker. Thus these checks support
adequate binary64 absolute accuracy on this subset, but do not establish an
evaluation floor. Maximum 40-versus-70-digit change was 5.08e-40.
Stage 4 tests passed, including full prior input-hash preservation,
saved TV checks, and all-phase interior finite differences for small degrees.
See sensitivity_precision_validation.json and its text log for checks.

## Numerical producer commands (prior measured stages; not rerun for assembly)

```powershell
.venv/Scripts/python.exe experiments/stage4/audit_metrics.py
.venv/Scripts/python.exe experiments/stage4/sensitivity_precision.py
```

These are the original standalone producers, executable in the repository
validation environment (including mpmath 1.3.0). They write numerical artifacts
and are unnecessary for the preserving assembly above. Their prior executed
checks are retained in the metrics and sensitivity/precision validation files.
A deliberate numerical regeneration requires rechecking all dependent hashes
and receipts; this task did not rerun these producers.
