from pathlib import Path
import csv,json,hashlib
import numpy as np

ROOT=Path(__file__).resolve().parents[3]
P=ROOT/'results/stage4'
IDS=['cosine_d0010_pyqsp_32_nearest','cosine_d0500_pyqsp_32_nearest','sign_d0499_pyqsp_32_nearest']

def build():
    rows={r['configuration_id']:r for r in csv.DictReader((P/'measurements.csv').open())}
    hp=list(csv.DictReader((P/'high_precision_checks.csv').open()))
    meta=json.loads((P/'sensitivity_precision_metadata.json').read_text())
    corr=np.load(P/'autocorrelations.npz'); profiles=np.load(P/'sensitivity_profiles.npz')
    text=['''# 15 - Reading the Stage 4 Results

Prerequisite: [[14 - Measuring the Realized Error]]. Return to [[Learning Path]].

## Start with the question

Think of saving a familiar circuit with fewer digits in its angles. How much does its output move? These results compare each rounded phase list with its **own stored solver baseline**. They isolate phase-storage perturbations. They do not measure target approximation or solver residuals. The baseline itself is stored with finite precision; higher-precision evaluation cannot recover earlier lost digits.

This walkthrough reuses saved measurements. Its companion [extraction script](examples/lesson15_results.py) reads the results files and generates this note and a [source-hash receipt](examples/lesson15_sources.json). It does not rerun QSP experiments. Numeric table entries below are copied from saved CSV strings or extracted from saved NPZ arrays; derived precision summaries are maxima over the selected saved rows. Configuration IDs identify the exact source rows.

## Read the three columns separately

At a fixed input, the full-unitary error is the operator norm of the matrix difference. The complex-entry error is the modulus of the upper-left-entry difference. The readout error keeps only the baseline's selected real or imaginary component. The readout is not a probability.

With $\\Delta U=U_{\\widehat\\Phi}-U_\\Phi$ and $\\Delta P=[\\Delta U]_{00}$,

$$
e_U(x)=\\|\\Delta U(x)\\|_2,\\qquad e_P(x)=|\\Delta P(x)|,\\qquad e_r(x)=|\\operatorname{Im}\\Delta P(x)|.
$$

The imaginary component is appropriate for the particular rows below, as recorded by their `readout` fields. The pointwise ordering also holds for maxima over the same grid. Each maximum can occur at a different input.
''']
    for cid in IDS:
        r=rows[cid]; selection=next(s for s in meta['selection'] if s['id']==cid and s['purpose']=='sensitivity')
        xs=selection['x']; ix=xs.index(0.5)
        g=profiles[cid+'_original_g'][ix]; gr=profiles[cid+'_rounded_g'][ix]
        tv=profiles[cid+'_original_tv'][ix]; tvr=profiles[cid+'_rounded_tv'][ix]
        assert np.isclose(tv,np.abs(np.diff(g)).sum(),rtol=1e-13,atol=1e-13)
        assert float(r['r_1'])==float(corr[cid][1])
        text.append(f'''## Case: `{cid}`

Read [measurements.csv](../../results/stage4/measurements.csv), row `configuration_id={cid}`. This is {r['family']}, degree **{r['degree']}**, **{r['bits']} bits**, `{r['solver']}`, `{r['scheme']}`, with `{r['readout']}` readout. The saved grid has **{r['points']}** points.

| Sampled maximum | Global | Application domain |
| --- | --- | --- |
| Full unitary | {r['unitary_max']} | {r['unitary_application_max']} |
| Complex entry | {r['matrix_element_max']} | {r['matrix_element_application_max']} |
| Readout | {r['readout_max']} | {r['readout_application_max']} |

The stored application domain is `{r['application_domain']}`; gap field: `{r['application_gap']}`. Global and application maxima happen to agree in this row. For cosine the domains coincide; for sign this equality does not mean the excluded gap is irrelevant in other configurations.

### Read the phase-error sequence

The centered normalized autocorrelation has lag-one value **{r['r_1']}** and lag-two value **{r['r_2']}**. These are in `measurements.csv` and [autocorrelations.npz](../../results/stage4/autocorrelations.npz), key `{cid}`. The constant-sequence flag is `{r['constant_flag']}`. The locally lifted phase-error mean is **{r['delta_phi_mean']}** radians and sum is **{r['delta_phi_sum']}** radians.

Centering removes the mean: the correlations alone cannot tell us the accumulated phase offset. A positive lag-one value describes neighboring centered errors tending to align in this finite sequence; it is not evidence of a universal random model or a degree law. The saved convention divides every lag's centered product sum by the same centered energy, without an overlap-count correction.

### Read a sensitivity profile

Use [sensitivity_profiles.npz](../../results/stage4/sensitivity_profiles.npz), keys `{cid}_original_g` and `{cid}_rounded_g`. The input order is `{xs}`, from the matching `selection` entry in [sensitivity_precision_metadata.json](../../results/stage4/sensitivity_precision_metadata.json). At the saved input **{xs[ix]}**, the original first/middle/last complex derivatives are:

| Phase position | Original derivative | Rounded derivative |
| --- | --- | --- |
''')
        for label,j in [('first',0),('middle',len(g)//2),('last',len(g)-1)]:
            text.append(f'| {label} | `{complex(g[j])!r}` | `{complex(gr[j])!r}` |\n')
        text.append(f'''
These are entries of the entire saved profile, not its only computed phases. Prefix/suffix products differentiate each phase factor while retaining all the others. The derivative predicts the local complex response per radian; its imaginary part predicts this row's readout response.

At this input, original complex TV is **{float(tv)!r}** and rounded complex TV is **{float(tvr)!r}**. Original readout TV is **{float(profiles[cid+'_original_readout_tv'][ix])!r}**; rounded readout TV is **{float(profiles[cid+'_rounded_readout_tv'][ix])!r}**. Their exact keys use the same configuration prefix and suffixes `_original_tv`, `_rounded_tv`, `_original_readout_tv`, `_rounded_readout_tv`.

TV sums absolute adjacent changes along phase index, without wrapping the last phase back to the first. It describes how differently neighboring phase errors are weighted. It is neither the actual finite perturbation nor a global error bound. The linearized response is $\\Delta P(x)\\approx\\sum_j g_j(x)\\delta\\phi_j$; alignment and cancellation matter as well as TV.
''')
        checks=[h for h in hp if h['id']==cid]
        if not checks:
            assert r['precision_status']=='not_selected'
            text.append('''### Precision outcome

The row says `precision_status=not_selected`. There is no saved mpmath result for this case; do not call it passed. Its binary64 values remain sampled measurements without a case-specific high-precision cross-check.
''')
        else:
            assert all(h['stability_pass']=='True' and h['within_absolute_tolerance']=='True' for h in checks)
            text.append(f'''### Precision outcome

Read [high_precision_checks.csv](../../results/stage4/high_precision_checks.csv), rows `id={cid}`. There are **{len(checks)}** saved point/metric comparisons, at **{meta['precision_digits']}** decimal digits. All selected rows have `stability_pass=True` and `within_absolute_tolerance=True`. The largest absolute binary64 discrepancy is **{max(float(h['absolute_discrepancy']) for h in checks)!r}**; the largest cross-precision change is **{max(float(h['precision_stability_absolute']) for h in checks)!r}**.

One matched input, copied exactly from those rows:

| Input | Metric | Binary64 | Higher-precision reference (`mp70`) | Absolute discrepancy |
| --- | --- | --- | --- | --- |
''')
            x=checks[0]['x']
            for h in checks:
                if h['x']==x: text.append(f"| {h['x']} | {h['metric']} | {h['double']} | {h['mp70']} | {h['absolute_discrepancy']} |\n")
            text.append('''
The reference evaluates the same stored binary64 phases and matched signal inputs, converted exactly by integer ratios. This checks evaluation error separately from phase-storage error. These pointwise values need not equal the grid maxima above. Agreement supports absolute numerical accuracy at the checked points; it does not validate every input or prove a numerical floor.
''')
    text.append('''## What these patterns suggest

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
''')
    return '\n'.join(text)

if __name__=='__main__':
    import sys
    note=ROOT/'notes/learning/15 - Reading the Stage 4 Results.md'
    receipt=Path(__file__).with_name('lesson15_sources.json')
    sources=['measurements.csv','autocorrelations.npz','sensitivity_profiles.npz','sensitivity_precision_metadata.json','high_precision_checks.csv']
    content=build()
    hashes={str((P/s).relative_to(ROOT)):hashlib.sha256((P/s).read_bytes()).hexdigest() for s in sources}
    record={'configuration_ids':IDS,'source_sha256':hashes,'note_sha256':hashlib.sha256(content.encode()).hexdigest()}
    if '--check' in sys.argv:
        assert note.read_text(encoding='utf-8')==content
        assert json.loads(receipt.read_text())==record
        print('PASS: note reproduces exactly; saved source hashes, lag-one joins, original TV and selected precision flags checked.')
    else:
        note.write_text(content,encoding='utf-8')
        receipt.write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
        print('Wrote Lesson 15 and source-hash receipt from saved artifacts.')
