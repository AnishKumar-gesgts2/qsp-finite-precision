# Roadmap

The original project description is retained locally. Before each stage and completion claim, consult its corresponding section when available; use [[Assignment Alignment]] to track required outputs, extensions, and the review checkpoint.

Learning preparation: follow [[learning/Learning Path|Learning Path]] and record understanding in [[learning/Learning Progress|Learning Progress]]. Lessons 01–06 provide the mathematical foundations, 07–09 prepare Stages 1–2, and 10–13 prepare the quantization and analysis stages. Reading a lesson does not mark an implementation milestone complete.

- [ ] Read the starred background sources in the project description.
- [x] Stage 1: implement and validate the forward evaluator for the pinned Python packages.
  - [x] Part A: implement the vectorized evaluator and basic checks. See the [Stage 1 README](../src/qsp_finite_precision/stage1/README.md) for the implementation diagram and usage.
  - [x] Part B: reproduce solver examples and complete mathematical/convention validation for pyqsp 0.2.0 and Python QSPPACK 0.4.0.
    - [x] Run reproducible mathematical identity checks through degree 500; 104 recorded checks pass.
    - [x] Reproduce three built-in pyqsp examples and a linear diagnostic on 1,025 inputs; check all 16 Python QSPPACK full/reduced and real/imaginary combinations. Save per-example reference graphs, phase plots, and maximum/RMSE error tables in the Stage 1B README.
- [x] Document solver conventions in [[Conventions]], including the source-inspected MATLAB mapping and execution boundary.
- [x] Stage 2 Python deliverables: generate, inspect, document, and archive the two core phase families. Original MATLAB execution is separately recorded as unable to complete, so full technical completion is not claimed.
  - [x] Generate and independently reload 21 Python baseline cases across degrees about 10–500; save full phases, target parameters, coefficients, versions, convergence, and separate residuals.
  - [x] Publish per-case original/reconstructed response graphs, phase-index plots, error tables, library index, and a measurable project README summary.
  - [x] Add [representative phase-index comparisons and fixed edge zooms](Stage%202%20-%20Phase%20Structure.md) for low, middle, and high degree in each family. These describe unrounded phase structure, not rounding correlations.
  - [x] Validate every case against its package response and supplementary Python QSPPACK output.
  - [x] Regenerate both stages from a separate clone/new pinned environment and compare all 21 rebuilt phase lists and curves; see the [checkpoint guide](Stage%202%20-%20Checkpoint%20Guide.md).
  - [x] Package the pinned original QSPPACK source and all inputs for local MATLAB or MATLAB Online; preparation is not execution evidence.
- [ ] Original MATLAB QSPPACK numerical cross-check: **unable to complete in MATLAB Online** before code execution. The user authorized deferral on 2026-10-24; [attempt record](../results/stage2/matlab_execution_status.json). Python QSPPACK does not silently replace it.
- [ ] Review the Stage 2 checkpoint with the project supervisor.
- [x] Stage 3: implement and run the three core quantization schemes experimentally under user authorization; [methods and results](../experiments/stage3/README.md). Supervisor checkpoint remains pending.
- [x] Stage 4 measurement implementation: 756 audited configurations, correlations, 54 sensitivity and 36 high-precision configurations; [joined table and checks](../experiments/stage4/README.md). Measured and internally reviewed.
- [ ] Stage 4 final workflow acceptance; supervisor review and original MATLAB cross-check remain pending.
- [ ] Stage 5: analyze scaling, correlations, noise shaping, and required bits.
  - [x] Analysis implemented 2026-12-08: five questions answered with two regenerable figures each, fits with uncertainties, supplementary integer bit sweep and sensitivity/reference computations; [methods and answers](../experiments/stage5/README.md). 23 Stage 5 tests pass (after the second revision).
  - [x] Internal review of the Stage 5 analysis: two reviews returned REVISE (2026-12-08); both sets of fixes applied the same day; the re-review and the final acceptance review passed the same day (workflow 61c7b10a).
  - [ ] Written report (the student's) and supervisor review (pending).
- [ ] Produce regenerable figures and the research report.

Track progress by completed milestones. Extensions follow the reproducible core.
