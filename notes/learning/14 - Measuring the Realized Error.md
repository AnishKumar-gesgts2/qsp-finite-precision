# 14 — Measuring the Realized Error

Prerequisites: [[04 - Norms and Measuring Error]], [[11 - Error Bounds and Correlations]], [[12 - Sigma Delta and Sensitivity]], [[13 - Designing and Interpreting Experiments]]. Return to [[Learning Path]].

## Change one thing

Imagine storing the same circuit's angles with fewer digits. Run both versions at the same input. Their difference answers: what did changing the stored angles do? Comparing the rounded circuit directly with the desired target would mix that effect with the original approximation and solver errors.

Write the stored baseline as $\Phi$, its quantized version as $\widehat\Phi$, and the unwrapped phase errors as $\delta\phi_j=\widehat\phi_j-\phi_j$. “Unrounded” means the saved baseline, not infinitely accurate phases. More arithmetic precision cannot recover information absent from that file. Keep target approximation, solver residual, phase-storage error, and numerical evaluation error distinct.

These are teaching examples, not new Stage 4 measurements. The existing 756 configurations and baseline hashes must be preserved; trustworthy saved measurements should be checked and reused. MATLAB execution and supervisor review remain separate open limitations. This lesson grants no approval and performs no Stage 4 experiment or Stage 5 fit.

## One change, three views

Start with $U=I$ and $\widehat U=D(0.1)$. The whole-matrix and complex upper-left errors are both approximately $0.09995834$. The real-part error is only $0.004995835$. The complex number mostly moves vertically along the unit circle, so its real coordinate changes less.

For the actual convention in [[../Conventions]],

$$
U_\Phi(x)=D(\phi_0)W(x)\cdots W(x)D(\phi_d),\qquad P_\Phi(x)=[U_\Phi(x)]_{00}.
$$

There are $d+1$ phases, in radians. Define $\Delta U=U_{\widehat\Phi}-U_\Phi$, $\Delta P=\widehat P-P$, and let $r$ be the real or imaginary component specified by the baseline metadata. At each input the three metrics are

$$
e_U(x)=\Vert\Delta U(x)\Vert_2,\qquad
e_P(x)=|\Delta P(x)|,\qquad
e_r(x)=|\widehat r(x)-r(x)|.
$$

The first is the operator norm (largest singular value), not the Frobenius norm. The second retains both complex coordinates. The third keeps only the target component; it is not a probability. Always $e_r\le e_P\le e_U$ at the same input.

Why can endpoints conceal error? At $x=\pm1$, put $S=\sum_j\phi_j$ and $E=\sum_j\delta\phi_j$. Up to the common sign $(-1)^d$ at the negative endpoint, $P=e^{iS}$ and $\widehat P=e^{i(S+E)}$. Thus

$$
e_U=e_P=2|\sin(E/2)|,\qquad
\Delta\mathrm{Re}(P)=-E\sin S+O(E^2),\qquad
\Delta\mathrm{Im}(P)=E\cos S+O(E^2).
$$

For a real readout at $S=0$, the linear term vanishes: $e_r=1-\cos E$, while the unitary error is first order in $|E|$. For an imaginary readout the analogous stationary point has $\cos S=0$. This is conditional on the baseline phase sum and selected component, not a universal endpoint cancellation. Near those endpoints the linear readout sensitivity can remain small by continuity even when unitary error is much larger relative to it.

## A grid measures what it visits

Use an endpoint-inclusive Chebyshev grid with $N\ge10d+1$:

$$
x_k=\cos\left(\frac{k\pi}{N-1}\right),\qquad k=0,\ldots,N-1.
$$

For the degree-two toy below this means at least 21 points. The number of samples grows with polynomial degree, and cosine spacing puts more points near the endpoints. This is the assignment's sampling requirement, not a theorem certifying a maximum. A peak can occur between samples. Record **sampled maxima**, their inputs, endpoint values, and any refinement checks.

Compute all three maxima globally on $[-1,1]$ and separately on each case's documented application domain. A domain-restricted maximum ignores inputs the application does not use; it cannot replace the global measurement. Retain enough in-domain points, include domain boundaries explicitly, and document the grid construction. Do not silently assign an inversion domain to a cosine or sign case. Use the core library's actual metadata.

## Do the phase errors repeat?

Take the four toy errors $(1,2,1,2)$ in arbitrary common units. Their mean is $1.5$ and sum is $6$. Subtract the mean to get $a=(-0.5,0.5,-0.5,0.5)$. Neighboring centered errors have opposite signs.

For a real error sequence of length $n=d+1$, use the same convention as Lesson 13:

$$
\bar\delta=\frac1n\sum_{j=0}^{n-1}\delta\phi_j,\qquad
\rho(k)=\frac{\sum_{j=0}^{n-k-1}(\delta\phi_j-\bar\delta)(\delta\phi_{j+k}-\bar\delta)}{\sum_{j=0}^{n-1}(\delta\phi_j-\bar\delta)^2}.
$$

For the toy, the denominator is $1$. The lag numerators for $k=0,1,2,3$ are $1,-0.75,0.5,-0.25$, so these are also the normalized autocorrelations. We use a fixed denominator, without dividing by the decreasing number of pairs. Other normalizations give different numbers; record the definition.

Adding $3$ to every error gives $(4,5,4,5)$: exactly the same centered autocorrelation, but mean $4.5$ and sum $18$. That is why the mean, total, and raw partial sums must be kept separately. A constant sequence has zero centered variance; report its centered autocorrelation as undefined, not zero. Compute this diagnostic for every configuration's full phase-error sequence using consistent unwrapped representatives. Correlation alone does not prove a degree-scaling law.

## Sensitivity: turn one knob

A sensitivity is the local response to changing one phase while holding the others fixed:

$$
g_j(x)=\frac{\partial P_\Phi(x)}{\partial\phi_j},\qquad
\Delta P(x)=\sum_{j=0}^d g_j(x)\delta\phi_j+O(\Vert\delta\Phi\Vert^2).
$$

To calculate it, split the written product at that phase: $U=L_jD(\phi_j)R_j$. With $Z=\mathrm{diag}(1,-1)$,

$$
g_j(x)=\left[L_j\big(iZD(\phi_j)\big)R_j\right]_{00}.
$$

Save products from the left and right once, then replace each phase factor by its derivative. This uses a number of small matrix multiplications proportional to the phase-list length at each input, instead of rebuilding a whole circuit for each derivative. Real/imaginary readout derivatives are the corresponding components of $g_j$.

For a hand example, take $d=2$, $\Phi=(0,0,0)$, and $x=1/2$. Then $U=W^2$ and

$$
W=\begin{pmatrix}1/2&i\sqrt3/2\cr i\sqrt3/2&1/2\end{pmatrix},\qquad
W^2=\begin{pmatrix}-1/2&i\sqrt3/2\cr i\sqrt3/2&-1/2\end{pmatrix}.
$$

The three prefix/suffix pairs are $(I,W^2)$, $(W,W)$, and $(W^2,I)$. Therefore

$$
g_0=[iZW^2]_{00}=-i/2,\qquad
g_1=[WiZW]_{00}=i,\qquad
g_2=[W^2iZ]_{00}=-i/2.
$$

For the middle term, its upper-left entry is $i(x^2+(1-x^2))=i$. Thus equal phase perturbations need not have equal interior effects. Here all real-readout derivatives vanish, while the complex derivatives do not. The script checks these derivatives against central finite differences with step $10^{-6}$ and discrepancy below $10^{-9}$. These are diagnostics on this toy, not validation of a high-degree library.

## Total variation asks how the knobs differ

Define complex sensitivity total variation along phase index by

$$
\mathrm{TV}(g)=\sum_{j=0}^{d-1}|g_{j+1}-g_j|.
$$

For $(1,1.1,1.2)$ it is $0.1+0.1=0.2$; for $(1,4,1)$ it is $3+3=6$. The degree-two profile above has total variation $1.5+1.5=3$. Magnitudes are complex moduli, not signed differences that could cancel.

Recall $E_j=\sum_{\ell=0}^j\delta\phi_\ell$ and $E_{-1}=0$. Summation by parts gives

$$
\sum_{j=0}^d g_j\delta\phi_j
=g_dE_d+\sum_{j=0}^{d-1}(g_j-g_{j+1})E_j.
$$

If first-order sigma-delta keeps every $|E_j|\le h/2$ under Lesson 12's assumptions, then

$$
\left|\sum_{j=0}^d g_j\delta\phi_j\right|
\le\frac h2\big(|g_d|+\mathrm{TV}(g)\big).
$$

Small variation can help explain interior gains because neighboring weighted errors can cancel. The boundary term remains. This bounds the **linearized amplitude response**, not the full finite change. Measure actual differences and linearization residuals on a documented representative subset before drawing conclusions. A total-variation profile alone does not establish that sigma-delta wins globally; Stage 5 comparisons are later work.

## Why check with more digits?

Subtracting nearly equal computed outputs can expose evaluation error. As a deliberately extreme toy, binary64 evaluates $|\cos(10^{-20})-1|$ as zero here, while 50-digit mpmath gives approximately $5\times10^{-41}$. This illustrates cancellation; it is not a measured accuracy floor for QSP.

Stage 4 calls for actual mpmath checks at **30 or more decimal digits** on representative high-degree cases, including tiny high-bit differences. Evaluate rounded and baseline products independently at matching inputs; preserve the same stored values rather than accidentally choosing different phase representatives or signal points. Record conversion rules and precision, and compare all three metrics using a trustworthy high-precision norm calculation. Increasing precision again can test stability. Agreement is evidence for the checked cases, not universal validation; disagreement remains visible and must be resolved or reported.

## What this prepares us to produce

The eventual Stage 4 output is one complete results CSV, covering all configurations, with links to every sequence's correlation diagnostics, the documented sensitivity/total-variation subset, high-precision checks, reproducible code, and executed validation evidence. Keep existing baseline hashes and valid saved measurements. No new target families, quantizers, or Stage 5 scaling fits belong in this task.

## Try before opening the answers

1. Why compare a rounded circuit with its own baseline instead of the target function?
2. Can a very small real-readout error certify a similarly small unitary error?
3. What does adding a constant to all phase errors change in the centered autocorrelation?
4. What are the toy degree-two sensitivity profile and its total variation?
5. Does a sampled maximum certify the continuous maximum? What does a high-precision spot check certify?

> [!answer]- Check after trying
> 1. To isolate the effect of phase storage from approximation and solver error.
> 2. No. A selected coordinate can be stationary even when the complex amplitude moves to first order.
> 3. Nothing, but it changes the mean and total, which affect endpoint accumulation.
> 4. $(-i/2,i,-i/2)$, with total variation $3$.
> 5. No. A spot check supplies evidence about evaluation accuracy at the particular stored phases and inputs checked.

## Reproduce the teaching numbers

Run `python notes/learning/examples/lesson14_examples.py` from the repository with NumPy and mpmath installed. The [example script](examples/lesson14_examples.py) asserts the displayed numerical examples and prints the values. It reads no experiment data and writes no results. On 2026-11-30 it passed using the system Python (mpmath 1.3.0); the repository virtual environment lacked mpmath and its initial run stopped at import. That environment limitation remains open; no dependencies were changed. This run does not fulfill the high-degree Stage 4 checks.

Source: local `references/QSP_project.docx`, “Stage 4: measure the realized error”; definitions follow [[../Conventions]] and Lessons 04, 11–13. Learning delivery is not evidence of mastery or supervisor approval.
