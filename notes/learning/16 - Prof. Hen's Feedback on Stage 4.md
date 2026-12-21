# 16 - Prof. Hen's Feedback on Stage 4

Prerequisites: [[12 - Sigma Delta and Sensitivity]], [[15 - Reading the Stage 4 Results]]. Return to [[Learning Path]].

**Source:** Prof. Hen's email of Dec 13, 2026 (main thread "Student interested in quantum algorithms") and his revised description (`references/QSP_project_revised_2026-12.pdf`, private, never commit). The paper sections he cites (Eq. 24, Sections F.1 and F.2, Theorem I.4(ii), Table 9) are in his manuscript. This lesson only uses what his email says about them. Read those sections yourself when you get to them.

The small numbers below are worked by hand for illustration. They aren't project results.

## The big picture in four sentences

1. Your Stage 4 conclusion ("errors grow close to the independent-error rate") agrees with his paper. But each data point is **one sample**, so it needs **error bars**.
2. Symmetric phase lists create one **hidden correlation**, between mirror pairs. It roughly **doubles the variance**, and your full-list lag correlations can't see it.
3. Sigma-delta winning at $x=\pm1$ is a **theorem**, not a discovery. The interior explanation ("oscillating sensitivities") is a **hypothesis**, so don't state it as the reason.
4. You haven't found a breaking case because your setup is **benign by construction**: the grid contains the phases' resting values. Shifting the grid (his $\pi/4$ test) is the lead to chase.

---

## 1. Why one rounding is one sample, and how to get error bars

Rounding a fixed phase list on a fixed grid is **deterministic**. Run it again and you get exactly the same errors. So a whole Stage 4 row is a single draw from "what rounding could have done". You can't tell a real trend from luck.

His fix (Section F.1, task 4.4): keep the list, but **change the grid step a little** many times. Each new step $h$ moves the grid lines, so every phase lands differently relative to its nearest grid point.

**Worked example.** One phase, $\phi=0.30$. Round it on three nearby steps:

| step $h$ | $\phi/h$ | nearest multiple | rounded $\widehat\phi$ | error $\delta\phi=\widehat\phi-\phi$ |
| --- | --- | --- | --- | --- |
| 0.10 | 3.000 | 3 | 0.30 | 0 |
| 0.11 | 2.727 | 3 | 0.33 | +0.03 |
| 0.13 | 2.308 | 2 | 0.26 | −0.04 |

Same phase, three different errors. Do this for every phase and 40 values of $h$. The plan draws $h$ log-uniformly between $2\pi/2^{b+1}$ and $2\pi/2^b$, which is one octave, so the "number of bits" stays about $b$. That gives 40 values of the max error. Report the **median** and the **10–90% band**. That band is your error bar.

> **Takeaway:** a fixed grid gives a fixed answer. To see the spread, perturb the grid, not the phases.

---

## 2. The mirror correlation and why it doubles the variance

Your solver lists are **palindromic**: $\phi_j=\phi_{d-j}$. Nearest rounding is a function of the phase alone, so equal phases get equal errors:

$$
\delta\phi_j=\delta\phi_{d-j}.
$$

That's a perfect correlation (exactly 1) between each mirror pair.

**Why it matters.** At the endpoint $x=1$ the readout error is driven by the sum $S=\sum_j\delta\phi_j$ (see section 3). Suppose each error has variance $\sigma^2$. For nearest rounding with step $h$, $\sigma^2\approx h^2/12$.

- If all $d+1$ errors were independent: $\mathrm{Var}(S)=(d+1)\sigma^2$.
- With mirror pairs (take $d$ even): $S=2\sum_{j\lt d/2}\delta\phi_j+\delta\phi_{d/2}$. The $d/2$ independent pair-errors are each counted **twice**, and doubling a term multiplies its variance by 4:

$$
\mathrm{Var}(S)=4\cdot\tfrac d2\,\sigma^2+\sigma^2=(2d+1)\sigma^2 .
$$

**Worked example, $d=4$** (5 phases $a,b,c,b,a$):
- independent: $5\sigma^2$
- mirrored: $S=2\delta a+2\delta b+\delta c$, so $\mathrm{Var}=4\sigma^2+4\sigma^2+\sigma^2=9\sigma^2$
- ratio $9/5=1.8$

As $d$ grows the ratio $(2d+1)/(d+1)$ goes 1.8, 1.91 ($d=10$), 1.99 ($d=100$), toward **2**. The typical error (standard deviation) is about $\sqrt2\approx1.41$ times bigger than the independent model predicts. The revised plan says the paper reports a ratio of 1.8–2.2, which is consistent.

**Why your lag correlations missed it.** A lag-$k$ correlation compares $\delta\phi_j$ with $\delta\phi_{j+k}$ for **all** $j$. The mirror partner of $j$ sits at lag $d-2j$, a different lag for every $j$. So each lag picks up only one mirror pair, averaged in with $\sim d$ unrelated pairs, and the effect is diluted to almost nothing.

His fix (4.5):
- measure the mirror correlation $r_j$ vs $r_{d-j}$ directly (it should come out exactly 1 for nearest rounding, a free sanity check);
- compute lag correlations on **half** the list ($j\le d/2$), where the mirror copies can't sneak in.

> **Takeaway:** symmetry hides a correlation at a different lag for every index, so you have to look for it on purpose.

---

## 3. Sigma-delta: what's guaranteed vs what's a guess

### The endpoint is a theorem (Theorem I.4(ii) in his paper)

At $x=\pm1$, $W(\pm1)=\pm I$, so all the $W$'s drop out (up to a sign). Since every $D(\phi)=e^{i\phi Z}$ is diagonal, they combine:

$$
U(\pm1)=\pm\,e^{i(\sum_j\phi_j)Z}.
$$

The output depends **only on the sum of the phases**, so the error depends only on $S=\sum_j\delta\phi_j$.

Sigma-delta carries each rounding error forward into the next phase, so the **running sum** of errors never exceeds $h/2$. The total endpoint error is at most $h/2$ for **any** $d$. It's built in, not observed.

**Worked example.** Four phases of $0.12$, step $h=0.1$ (true sum $0.48$).

*Nearest:* each rounds to $0.1$, error $-0.02$ each, total **$-0.08$**. That grows with $d$.

*Sigma-delta* ($u_j=\phi_j+e_{j-1}$, round $u_j$, carry $e_j=u_j-\widehat\phi_j$):

| $j$ | $u_j$ | $\widehat\phi_j$ | carry $e_j$ |
| --- | --- | --- | --- |
| 0 | 0.12 | 0.1 | +0.02 |
| 1 | 0.14 | 0.1 | +0.04 |
| 2 | 0.16 | 0.2 | −0.04 |
| 3 | 0.08 | 0.1 | −0.02 |

Rounded sum $0.5$, so the total error is **$+0.02$**, which is $\le h/2=0.05$. (It equals $-e_3$, matching the Tutor Guide's $E_k=-e_k$.) Make the list as long as you like and it stays $\le 0.05$.

So "sigma-delta helps at $\pm1$" is what the method was designed to do, and it doesn't tell him anything new.

### The interior is a hypothesis

Away from $\pm1$, the error is roughly $\sum_j g_j(x)\,\delta\phi_j$, where the weights $g_j(x)$ change along the list. Your story was that the weights **oscillate**, so sigma-delta's carefully controlled running sum doesn't line up with them and the advantage disappears.

That's a reasonable idea. His point is that a **bound built on exactly that idea** turned out to be loose by a factor of 10 to 1000 (Table 9). If the mechanism really explained the behavior, a bound based on it should be much closer. So the data are *consistent* with the story, but they don't *establish* it.

> **How to phrase it now:** "Sigma-delta reduces the endpoint error, as guaranteed by Theorem I.4(ii). In the interior it gave little improvement in our tests; oscillating sensitivity profiles are one possible explanation, not yet established."

---

## 4. Why nothing broke, and the $\pi/4$ lead

Coherent (worst-case, $\propto d$) growth needs **many errors with the same sign**. When does rounding do that? When many phases sit in the **same grid cell**, and that cell's grid point is **off to one side** of where they cluster. Then they all get pushed the same way.

Your lists: most phases sit near $0$, and the two end phases sit near $\pi/4$. A binary grid over a full turn contains $0$ and $\pi/4$ **exactly**. So the cluster sits right on a grid point, the small errors scatter in both directions, and they cancel. In his words, the setup is benign by construction.

**Worked example (toy).** Grid step $h=0.1$, so grid points are $0, 0.1, \dots$

*Unshifted:* phases $0.004,\,-0.003,\,0.002$ all round to $0$. Errors $-0.004,\,+0.003,\,-0.002$, sum $-0.003$: mixed signs, they cancel.

*Shift by $c=0.04$ before rounding:* $0.044,\,0.037,\,0.042$ all round to $0$ again, but now the errors are $-0.044,\,-0.037,\,-0.042$, sum $-0.123$. That's **all the same sign**, about 40× larger. Shifting back afterwards by exactly $c$ doesn't change the error.

**His real test, by the numbers.** With $\pi/4=0.785398\ldots$ and 3-decimal rounding:
- every phase near $0$, after shifting, sits near $0.785398$ and rounds to $0.785$;
- each picks up roughly the **same offset error** $0.785-0.785398\approx-0.000398$;
- over about 500 phases ($d=499$) that's about $500\times0.0004\approx0.2$ rad of coherent push, if all phases were tiny. That's illustration only: real phases aren't all near 0, so the actual effect is smaller and is what he measured.

He measured max error rising from **0.07 to 0.27 of the worst-case bound**.

At **4 decimals**, $\pi/4$ rounds to $0.7854$, an offset of only $+0.0000018$, about 200× smaller. That's exactly why he says "at 4 decimals and finer the effect disappears."

**Connection to your Dec 12 stress test.** Your truncation and adversarial rounding hit the coherent line for the same reason: truncation *forces* every error to share a sign. His point is that you can get a similar effect from a perfectly ordinary nearest-rounding scheme, just by using a grid or convention that doesn't contain the phases' resting values. That's more realistic, and that's task 4.10.

> **Takeaway:** coherent error = shared offset. Look for representations where the grid misses where the phases cluster.

---

## Your real numbers (overnight run, 2026-12-14)

The toy examples above were worked by hand. These numbers come from the actual revised Stage 4 run, and the details are in `experiments/stage4_revised/README.md`. Prof. Hen hasn't reviewed them yet.

**Error bars (section 1).** For the degree-500 cosine list (pyqsp, nearest rounding), M1 is the max unitary error over 40 grid-step draws:

| bits | median | 10–90% band |
| --- | --- | --- |
| 12 | 0.0245 | [0.0169, 0.0289] |
| 16 | 1.42e-3 | [1.13e-3, 1.92e-3] |
| 32 | 2.41e-8 | [1.70e-8, 3.06e-8] |

Typically the band spans about a factor of 1.9 (p90/p10). Your old single binary grid lands outside its band in 82 of 252 configurations, where chance would give about 50. So one sample really wasn't enough.

**Mirror correlation (section 2).**
- Under nearest rounding, mirror pairs correlate at exactly 1.0 in every draw. That's the free sanity check.
- The variance ratio $g^\dagger\Sigma g$ / diagonal-only has a median of **2.05**, and 1.81–2.26 at 20–32 bits. The paper reports 1.8–2.2, and your $(2d+1)/(d+1)\to2$ argument predicts it. Counting only the mirror pairs gives exactly 2.00.
- Exception: the sign list at 12 bits goes far higher (3.0 at the error's argmax, 21.5 at the worst grid point). More than half of its phases ($55.6\%$) are smaller than $h/2$, so they all round toward the same word. Removing them brings the ratio back to about 1.6 (1.64 at the argmax, 1.58 at the worst grid point).

**$\pi/4$ test (section 4).** Sign list, $d=499$, 3 decimals, max error as a fraction of the worst case:

| | unshifted | $\pi/4$ offset |
| --- | --- | --- |
| Hen | 0.07 | 0.27 |
| you (pyqsp / QSPPACK) | 0.074 / 0.071 | **0.270 / 0.273** |

At 4 decimals the offset gives 0.079–0.085, so it's gone, just as section 4 predicts. Where does the extra error sit? Almost all of it is at $x=1$, where only the phase sum matters (section 3!). The total error there is $\sum\delta\approx-65h$, which is exactly the "shared offset" picture.

> **Takeaway:** all three of his claims reproduced on your data. The $\pi/4$ effect looks like an endpoint/phase-sum effect, so a sum-controlling scheme might remove it. That's a prediction to test, not a result.

## New numbers (Dec 15)

The rest of Stage 4 has now run (items 4.6 to 4.10, the certified check and the one-command regeneration). Prof. Hen hasn't reviewed any of it, so treat these as numbers to show him, not conclusions. Details and limits are in `experiments/stage4_revised/README.md`.

**Do the three new schemes beat plain rounding? No.** Each row is the median of (max error of the scheme) / (max error of nearest rounding) on the same grid step $h$. Above 1 means worse than nearest.

| scheme | median ratio | what it keeps |
| --- | --- | --- |
| split sum correction (same fix added to both ends) | 1.19 | palindrome, always |
| symmetric sigma-delta (first half, then mirrored) | 1.56 | palindrome, always |
| random dither | 1.12 | palindrome almost never, only on tiny lists |

So keeping the list symmetric is cheap for the sum correction (it costs the same as Stage 3's one-sided fix) and more expensive for sigma-delta. None of the three wins on the global maximum.

**Why doesn't sigma-delta's smaller running sum help?** The running sum of errors stays near $0.5h$ for sigma-delta against about $6h$ for nearest. You might expect a smaller error, but on the six lists we studied in detail the actual error is about 9% *larger* than nearest (over all 42 lists the 4.4 ensembles give 1.35×). The first-order formula (error ≈ sum of sensitivity × phase error) matches the real error to about 1%, so the formula is fine, but the data don't tell us *why* the interior isn't better. Don't repeat the "oscillating sensitivities" story as the reason. Also, the total variation of the sensitivity only reaches its ceiling $2d$ for the cosine lists, and that happens for any even-degree list, so it isn't a discovery.

**How far can the true maximum be from what we sampled? About 5%.** For all 12 lists with $d\ge 320$ we computed a rigorous upper bound with ball arithmetic. It sits 4.98–4.99% above the sampled maximum, so the real maximum can't hide more than that between grid points. This only covers the unitary error and the three older schemes.

**Does the exponent move from 0.6 toward 1? Sometimes.** The exponent is the slope of $\log(\text{error})$ against $\log d$ at a fixed grid step.

| list type | exponent |
| --- | --- |
| cosine, sine (every grid and offset we tried) | about 0.6, no move |
| library sign lists, coarse grids | about 0.86 (up to 0.96), then back to 0.63 on fine grids |
| padded lists, very low amplitude lists | about 1 |

The likely reason for the sign lists is the same coherent-error idea as the $\pi/4$ test above. A third to two thirds of their phases are tiny (closer to zero than $h/2$), so they all round the same way and push in one direction. That is a lead: we haven't tested it by changing those phases.

**Fixed degree (4.9).** Changing $\tau$ or the sign gap at fixed $d$ moved the error by up to 3×, but almost all of that came from lists with many near-zero phases. For the others it was 1.1–1.3×, about the noise level. This is not a degree-scaling result.

**Questions that now go to Prof. Hen** (full list in the README): is the manuscript the paper he sent; should the 40 draws cover every scheme; is fixed-point storage realistic on his hardware; how to treat the word wrap-around for a non-binary $h$; was his 0.27 at $x=1$; are our readings of the three new schemes what he meant; what are his Wz, reflection and GQSP definitions and which non-symmetric lists does he want; and does an exponent of 0.86–0.96 at coarse steps count as "toward 1".

Self-check: (a) Why is the symmetric sum correction nearly free but symmetric sigma-delta not? (b) Why can the exponent for sign lists depend on the grid step?

<details><summary>Answers</summary>

(a) Adding the fix to both ends changes only the two end words, so every interior phase is rounded exactly as nearest rounding does. Sigma-delta changes the rounding of every phase to keep the running sum small, and the data show it costs 56% more error (the cause isn't identified). (b) Our lead: at coarse steps many sign phases fall inside $\pm h/2$ of zero and share one error, which makes the sum coherent (exponent near 1). At fine steps few phases are that small, so the errors act more randomly again (exponent near 0.6).

</details>

## Quick self-check (answers below)
1. Why can't you get error bars by re-running the same rounding?
2. For $d=6$, what's the mirror variance ratio?
3. Why is the sigma-delta endpoint result not news?
4. Why does the $\pi/4$ effect vanish at 4 decimals?

<details><summary>Answers</summary>

1. It's deterministic. You have to change the grid step to get new samples.
2. $(2\cdot6+1)/(6+1)=13/7\approx1.86$.
3. At $\pm1$ the error depends only on the phase sum, and sigma-delta keeps the running sum within $h/2$ by design (Thm I.4(ii)).
4. $\pi/4$ rounds to $0.7854$ with offset $\sim2\times10^{-6}$, too small to build a coherent push.

</details>

## What this changes in your work
See `notes/Stage 4 Revised Plan.md`. In short:
- redo Stage 4 with grid-step ensembles, the 10(d+1) grid and the mirror/half-list correlations;
- add three symmetric schemes;
- reproduce his $\pi/4$ test, then sweep offset representations (4.10);
- checkpoint with him before any Stage 5 fits.
