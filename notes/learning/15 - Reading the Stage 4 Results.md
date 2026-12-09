# 15 - Reading the Stage 4 Results

Prerequisite: [[14 - Measuring the Realized Error]]. Return to [[Learning Path]].

## Start with the question

Think of saving a familiar circuit with fewer digits in its angles. How much does its output move? These results compare each rounded phase list with its **own stored solver baseline**. They isolate phase-storage perturbations. They do not measure target approximation or solver residuals. The baseline itself is stored with finite precision; higher-precision evaluation cannot recover earlier lost digits.

This walkthrough reuses saved measurements. Its companion [extraction script](examples/lesson15_results.py) reads the results files and generates this note and a [source-hash receipt](examples/lesson15_sources.json). It does not rerun QSP experiments. Numeric table entries below are copied from saved CSV strings or extracted from saved NPZ arrays; derived precision summaries are maxima over the selected saved rows. Configuration IDs identify the exact source rows.

## Read the three columns separately

At a fixed input, the full-unitary error is the operator norm of the matrix difference. The complex-entry error is the modulus of the upper-left-entry difference. The readout error keeps only the baseline's selected real or imaginary component. The readout is not a probability.

With $\Delta U=U_{\widehat\Phi}-U_\Phi$ and $\Delta P=[\Delta U]_{00}$,

$$
e_U(x)=\|\Delta U(x)\|_2,\qquad e_P(x)=|\Delta P(x)|,\qquad e_r(x)=|\operatorname{Im}\Delta P(x)|.
$$

The imaginary component is appropriate for the particular rows below, as recorded by their `readout` fields. The pointwise ordering also holds for maxima over the same grid. Each maximum can occur at a different input.

## Case: `cosine_d0010_pyqsp_32_nearest`

Read [measurements.csv](../../results/stage4/measurements.csv), row `configuration_id=cosine_d0010_pyqsp_32_nearest`. This is cosine, degree **10**, **32 bits**, `pyqsp`, `nearest`, with `imag` readout. The saved grid has **1025** points.

| Sampled maximum | Global | Application domain |
| --- | --- | --- |
| Full unitary | 3.4594427801652986e-09 | 3.4594427801652986e-09 |
| Complex entry | 3.4594427801652986e-09 | 3.4594427801652986e-09 |
| Readout | 3.1120683807728255e-09 | 3.1120683807728255e-09 |

The stored application domain is `[-1,1]`; gap field: `not_applicable`. Global and application maxima happen to agree in this row. For cosine the domains coincide; for sign this equality does not mean the excluded gap is irrelevant in other configurations.

### Read the phase-error sequence

The centered normalized autocorrelation has lag-one value **0.009663491815987831** and lag-two value **-0.3754542538810612**. These are in `measurements.csv` and [autocorrelations.npz](../../results/stage4/autocorrelations.npz), key `cosine_d0010_pyqsp_32_nearest`. The constant-sequence flag is `False`. The locally lifted phase-error mean is **3.144948530141986e-10** radians and sum is **3.4594433831561845e-09** radians.

Centering removes the mean: the correlations alone cannot tell us the accumulated phase offset. A positive lag-one value describes neighboring centered errors tending to align in this finite sequence; it is not evidence of a universal random model or a degree law. The saved convention divides every lag's centered product sum by the same centered energy, without an overlap-count correction.

### Read a sensitivity profile

Use [sensitivity_profiles.npz](../../results/stage4/sensitivity_profiles.npz), keys `cosine_d0010_pyqsp_32_nearest_original_g` and `cosine_d0010_pyqsp_32_nearest_rounded_g`. The input order is `[-1.0, -0.5, 0.0, 0.5, 1.0]`, from the matching `selection` entry in [sensitivity_precision_metadata.json](../../results/stage4/sensitivity_precision_metadata.json). At the saved input **0.5**, the original first/middle/last complex derivatives are:

| Phase position | Original derivative | Rounded derivative |
| --- | --- | --- |

| first | `(-0.12575533754460028-0.5291871518751816j)` | `(-0.12575533575584041-0.5291871523445231j)` |

| middle | `(-0.34655650916935443+0.8706749244829071j)` | `(-0.3465565109386769+0.8706749240207924j)` |

| last | `(-0.12575533754460033-0.5291871518751816j)` | `(-0.12575533575584036-0.5291871523445232j)` |


These are entries of the entire saved profile, not its only computed phases. Prefix/suffix products differentiate each phase factor while retaining all the others. The derivative predicts the local complex response per radian; its imaginary part predicts this row's readout response.

At this input, original complex TV is **9.749122938181785** and rounded complex TV is **9.749122936806392**. Original readout TV is **8.881687756687306**; rounded readout TV is **8.881687759445635**. Their exact keys use the same configuration prefix and suffixes `_original_tv`, `_rounded_tv`, `_original_readout_tv`, `_rounded_readout_tv`.

TV sums absolute adjacent changes along phase index, without wrapping the last phase back to the first. It describes how differently neighboring phase errors are weighted. It is neither the actual finite perturbation nor a global error bound. The linearized response is $\Delta P(x)\approx\sum_j g_j(x)\delta\phi_j$; alignment and cancellation matter as well as TV.

### Precision outcome

The row says `precision_status=not_selected`. There is no saved mpmath result for this case; do not call it passed. Its binary64 values remain sampled measurements without a case-specific high-precision cross-check.

## Case: `cosine_d0500_pyqsp_32_nearest`

Read [measurements.csv](../../results/stage4/measurements.csv), row `configuration_id=cosine_d0500_pyqsp_32_nearest`. This is cosine, degree **500**, **32 bits**, `pyqsp`, `nearest`, with `imag` readout. The saved grid has **5001** points.

| Sampled maximum | Global | Application domain |
| --- | --- | --- |
| Full unitary | 3.96676228055589e-08 | 3.96676228055589e-08 |
| Complex entry | 3.7627224428216456e-08 | 3.7627224428216456e-08 |
| Readout | 3.731714209864734e-08 | 3.731714209864734e-08 |

The stored application domain is `[-1,1]`; gap field: `not_applicable`. Global and application maxima happen to agree in this row. For cosine the domains coincide; for sign this equality does not mean the excluded gap is irrelevant in other configurations.

### Read the phase-error sequence

The centered normalized autocorrelation has lag-one value **0.04559393911580652** and lag-two value **0.10281690256089715**. These are in `measurements.csv` and [autocorrelations.npz](../../results/stage4/autocorrelations.npz), key `cosine_d0500_pyqsp_32_nearest`. The constant-sequence flag is `False`. The locally lifted phase-error mean is **-1.893044714751022e-11** radians and sum is **-9.48415402090262e-09** radians.

Centering removes the mean: the correlations alone cannot tell us the accumulated phase offset. A positive lag-one value describes neighboring centered errors tending to align in this finite sequence; it is not evidence of a universal random model or a degree law. The saved convention divides every lag's centered product sum by the same centered energy, without an overlap-count correction.

### Read a sensitivity profile

Use [sensitivity_profiles.npz](../../results/stage4/sensitivity_profiles.npz), keys `cosine_d0500_pyqsp_32_nearest_original_g` and `cosine_d0500_pyqsp_32_nearest_rounded_g`. The input order is `[-1.0, -0.5, 0.0, 0.5, 1.0]`, from the matching `selection` entry in [sensitivity_precision_metadata.json](../../results/stage4/sensitivity_precision_metadata.json). At the saved input **0.5**, the original first/middle/last complex derivatives are:

| Phase position | Original derivative | Rounded derivative |
| --- | --- | --- |

| first | `(0.10878789942388556-0.5224042515578445j)` | `(0.10878790476415129-0.5224042542054415j)` |

| middle | `(0.37630936860818226+0.8606055238902377j)` | `(0.3763093678007563+0.8606055215500013j)` |

| last | `(0.10878789942388546-0.5224042515578458j)` | `(0.10878790476415073-0.5224042542054398j)` |


These are entries of the entire saved profile, not its only computed phases. Prefix/suffix products differentiate each phase factor while retaining all the others. The derivative predicts the local complex response per radian; its imaginary part predicts this row's readout response.

At this input, original complex TV is **488.62229182948056** and rounded complex TV is **488.6222913163139**. Original readout TV is **454.5536428773253**; rounded readout TV is **454.55364273760574**. Their exact keys use the same configuration prefix and suffixes `_original_tv`, `_rounded_tv`, `_original_readout_tv`, `_rounded_readout_tv`.

TV sums absolute adjacent changes along phase index, without wrapping the last phase back to the first. It describes how differently neighboring phase errors are weighted. It is neither the actual finite perturbation nor a global error bound. The linearized response is $\Delta P(x)\approx\sum_j g_j(x)\delta\phi_j$; alignment and cancellation matter as well as TV.

### Precision outcome

Read [high_precision_checks.csv](../../results/stage4/high_precision_checks.csv), rows `id=cosine_d0500_pyqsp_32_nearest`. There are **12** saved point/metric comparisons, at **[40, 70]** decimal digits. All selected rows have `stability_pass=True` and `within_absolute_tolerance=True`. The largest absolute binary64 discrepancy is **2.7896849685609685e-15**; the largest cross-precision change is **1.4256311493731737e-40**.

One matched input, copied exactly from those rows:

| Input | Metric | Binary64 | Higher-precision reference (`mp70`) | Absolute discrepancy |
| --- | --- | --- | --- | --- |

| 1.0 | unitary | 9.484220746603328e-09 | 0.000000009484222003008576799792828596579889504202800111888700523515414195515519 | 1.2564052492470838e-15 |

| 1.0 | matrix_element | 9.484220746603326e-09 | 0.000000009484222003008576799792828596579889504202800111888700523515414195515519 | 1.256405250901445e-15 |

| 1.0 | readout | 8.45691783268876e-09 | 0.000000008456917650217613567136002345258417878358062682619682769359492105319727 | 1.8247114595048712e-16 |


The reference evaluates the same stored binary64 phases and matched signal inputs, converted exactly by integer ratios. This checks evaluation error separately from phase-storage error. These pointwise values need not equal the grid maxima above. Agreement supports absolute numerical accuracy at the checked points; it does not validate every input or prove a numerical floor.

## Case: `sign_d0499_pyqsp_32_nearest`

Read [measurements.csv](../../results/stage4/measurements.csv), row `configuration_id=sign_d0499_pyqsp_32_nearest`. This is sign, degree **499**, **32 bits**, `pyqsp`, `nearest`, with `imag` readout. The saved grid has **4993** points.

| Sampled maximum | Global | Application domain |
| --- | --- | --- |
| Full unitary | 3.3563461863402255e-08 | 3.3563461863402255e-08 |
| Complex entry | 3.3418228380812634e-08 | 3.3418228380812634e-08 |
| Readout | 1.438554508848e-08 | 1.438554508848e-08 |

The stored application domain is `[-1,-gap] union [gap,1]`; gap field: `0.02404809619238477`. Global and application maxima happen to agree in this row. For cosine the domains coincide; for sign this equality does not mean the excluded gap is irrelevant in other configurations.

### Read the phase-error sequence

The centered normalized autocorrelation has lag-one value **0.08135704652819875** and lag-two value **0.06960552159934605**. These are in `measurements.csv` and [autocorrelations.npz](../../results/stage4/autocorrelations.npz), key `sign_d0499_pyqsp_32_nearest`. The constant-sequence flag is `False`. The locally lifted phase-error mean is **-5.6014622507375205e-11** radians and sum is **-2.8007311253687602e-08** radians.

Centering removes the mean: the correlations alone cannot tell us the accumulated phase offset. A positive lag-one value describes neighboring centered errors tending to align in this finite sequence; it is not evidence of a universal random model or a degree law. The saved convention divides every lag's centered product sum by the same centered energy, without an overlap-count correction.

### Read a sensitivity profile

Use [sensitivity_profiles.npz](../../results/stage4/sensitivity_profiles.npz), keys `sign_d0499_pyqsp_32_nearest_original_g` and `sign_d0499_pyqsp_32_nearest_rounded_g`. The input order is `[-1.0, -0.5, 0.0, 0.5, 1.0]`, from the matching `selection` entry in [sensitivity_precision_metadata.json](../../results/stage4/sensitivity_precision_metadata.json). At the saved input **0.5**, the original first/middle/last complex derivatives are:

| Phase position | Original derivative | Rounded derivative |
| --- | --- | --- |

| first | `(-0.8999883344185197+0.2137627538516594j)` | `(-0.8999883295646092+0.21376276329412405j)` |

| middle | `(-0.4841664561577264+0.07193206419310981j)` | `(-0.48416645548194887+0.07193206882340429j)` |

| last | `(-0.8999883344185209+0.21376275385165902j)` | `(-0.8999883295646061+0.21376276329412383j)` |


These are entries of the entire saved profile, not its only computed phases. Prefix/suffix products differentiate each phase factor while retaining all the others. The derivative predicts the local complex response per radian; its imaginary part predicts this row's readout response.

At this input, original complex TV is **581.1238273524514** and rounded complex TV is **581.1238281632396**. Original readout TV is **218.3624297251648**; rounded readout TV is **218.36243328306077**. Their exact keys use the same configuration prefix and suffixes `_original_tv`, `_rounded_tv`, `_original_readout_tv`, `_rounded_readout_tv`.

TV sums absolute adjacent changes along phase index, without wrapping the last phase back to the first. It describes how differently neighboring phase errors are weighted. It is neither the actual finite perturbation nor a global error bound. The linearized response is $\Delta P(x)\approx\sum_j g_j(x)\delta\phi_j$; alignment and cancellation matter as well as TV.

### Precision outcome

Read [high_precision_checks.csv](../../results/stage4/high_precision_checks.csv), rows `id=sign_d0499_pyqsp_32_nearest`. There are **18** saved point/metric comparisons, at **[40, 70]** decimal digits. All selected rows have `stability_pass=True` and `within_absolute_tolerance=True`. The largest absolute binary64 discrepancy is **2.8756834444522256e-15**; the largest cross-precision change is **4.96067574322948e-40**.

One matched input, copied exactly from those rows:

| Input | Metric | Binary64 | Higher-precision reference (`mp70`) | Absolute discrepancy |
| --- | --- | --- | --- | --- |

| -1.0 | unitary | 2.8007366737731586e-08 | 0.00000002800736720960465795290894725154572181488106927416408695719816933744117 | 4.718730723755355e-16 |

| -1.0 | matrix_element | 2.8007366737731586e-08 | 0.00000002800736720960465795290894725154572181488106927416408695719816933744117 | 4.718730723755355e-16 |

| -1.0 | readout | 1.220881706842647e-08 | 0.00000001220881994410991408418424285261438215898405180946647983983412281309271 | 2.8756834444522256e-15 |


The reference evaluates the same stored binary64 phases and matched signal inputs, converted exactly by integer ratios. This checks evaluation error separately from phase-storage error. These pointwise values need not equal the grid maxima above. Agreement supports absolute numerical accuracy at the checked points; it does not validate every input or prove a numerical floor.

## What these patterns suggest

The small cosine example shows how to read a profile without treating a derivative as a measured error. Its first and last sensitivities nearly agree in the displayed entries, while its middle entry differs: phase location matters inside the interval.

For the high-degree sign example, the readout maximum is substantially below the complex-entry and unitary maxima. A selected coordinate can conceal motion in the other complex coordinate or elsewhere in the matrix. For the high-degree cosine example, the three maxima are closer. Neither pattern justifies substituting readout error for unitary error.

The high-degree cases have larger observed errors than the small cosine case at the same stored bit depth and scheme. This is a comparison of particular cases, not a scaling result: target parameters, phases and family also matter. No Stage 5 scaling fits, thresholds, asymptotic exponents or universal scheme rankings follow from this walkthrough.

The extraction checks the saved lag-one join, recomputes displayed original TV from saved derivatives, and verifies the selected precision flags. It does not replace the full Stage 4 validation. For methods, subset selection, existing validation and limitations, see [the Stage 4 README](../../experiments/stage4/README.md), [metrics audit](../../results/stage4/metrics_audit.json), [precision validation](../../results/stage4/sensitivity_precision_validation.json), and [verification receipt](../../results/stage4/verification.json). Original MATLAB execution and supervisor review remain open; whole-workflow acceptance belongs to the final review.

## Questions for Prof. Hen

- Which metric should drive the eventual precision recommendation for each application, while still reporting all three?
- Does the selected sensitivity subset capture the mechanisms you want examined before Stage 5?
- What controls on target parameters should precede interpreting degree dependence?
- How should the remaining MATLAB cross-check and supervisor checkpoint be completed and documented?

## Self-check before discussion

- Why does comparing a rounded circuit directly to the target mix different errors?
- In the sign row, why can the readout error be smaller without certifying the whole matrix?
- Why must phase-error mean and sum accompany centered autocorrelation?
- What does a large TV say, and what additional information is needed to predict the actual change?
- Which case has no mpmath check, and what exactly do the other cases' passing flags establish?
- Why are these examples insufficient to claim a degree-scaling exponent?

> [!answer]- Check after trying
> The own-baseline comparison isolates storage perturbations. A projection can discard complex or matrix motion. Centering erases the mean. TV measures local variation in phase sensitivities, but the signed phase errors, endpoint term and nonlinear remainder still matter. The small cosine case was not selected for precision checking; the selected high-degree cases support evaluation accuracy only at their checked stored inputs. Scaling requires the separate controlled Stage 5 analysis. Reading this note does not establish mastery or supervisor approval.
