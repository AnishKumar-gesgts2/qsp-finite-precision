# Sensitivity and precision checks

Run `.venv/Scripts/python.exe experiments/stage4/sensitivity_precision.py` from
the repository root. Install the validation optional dependencies first.
mpmath 1.3.0 was installed in the repository .venv for this task.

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
The shared x array orders the first dimension; phase index orders the second.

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
Seven Stage 4 tests passed, including full prior input-hash preservation,
saved TV checks, and all-phase interior finite differences for small degrees.
See sensitivity_precision_validation.json and its text log for checks.
