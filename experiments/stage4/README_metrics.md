# Stage 4 metrics audit and correlations

From the repository root run:

```powershell
.venv/Scripts/python.exe experiments/stage4/audit_metrics.py
.venv/Scripts/python.exe -m unittest discover -s tests/stage4 -v
```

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
Sensitivity profiles, mpmath spot checks and table assembly are separate tasks.
No Stage 5 fits are performed. MATLAB and supervisor review remain open.
