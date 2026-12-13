# Scored-run receiver exclusion and recorded reset

13 December 2026 · TestingGRUT

The scored runs support excluding the fixed model with a complete two-dimensional real state space at each outer receiver. The comparison allows correlated sources. An enlarged real model can match the ideal complex probabilities by supplying a shared phase reference. The preparation experiment below tests that alternative when the full launch system has a calibrated interaction bound and reset. It also assigns a finite tolerance to coherent coupling with the reset records.

## Scored-run marginal

Chen et al. report a score of $8.09\pm0.01$ and show the 192 scored conditional probabilities as colored cells in Fig. 3(a). The audit extracted the color ranks from the pinned arXiv PDF. For each cell of rank $r$, put its probability in $[t_r,t_{r+1}]$ with a common ordered sequence of palette boundaries. Normalize separately for each of the 12 settings. The two colors in the ideal panel anchor intervals containing $(1\pm1/\sqrt2)/16$. This leaves the other palette boundaries free. The empirical Bob probabilities can vary across settings in the reconstruction. The fixed receiver model predicts a common Bob marginal, which also equals its expected averaged marginal. [Chen et al., PRL 128, 040403 (2022), Fig. 3](https://arxiv.org/pdf/2103.08123v3)

The independent replay uses the saved ranks and computes new rational dual certificates. Each rounding residual is bounded over the exact variable interval $[0,1]$. The measured score enters after the Bob probability calculation. Bounds in the table are rounded upward.

| Bob outcome | Upper bound on the averaged probability | Upper bound with wider ideal anchors |
|---|---:|---:|
| 00 | 0.275832 | 0.277070 |
| 01 | 0.265732 | 0.267156 |
| 10 | 0.318566 | 0.320271 |
| 11 | 0.285307 | 0.285464 |

Maximizing $\sum_b p_b^2$ over the bounded simplex puts the traceless receiver ceiling below $7.260609$ even with the wider anchors. With identity measurement effects included, the full bound is $2+4\sqrt2$, or **7.656855** rounded up. The reconstruction uses the individual caps together. The palette results and the reported score come from the same experiment. Raw counts are needed to assign a joint statistical confidence to the exclusion. [Receiver inequality](https://github.com/ryangrvr/TestingGRUT/blob/5dc54ac938273189b3d851e29224e0496930c7e9/research/reality_framework/grut_quantum_composition_20261213/REPORT.md#1-a-two-dimensional-real-receiver-bound)

## Chronological preparation bounds

Consider a path of $L$ links during the preparation window $T$. Each two-cell term has operator norm at most $J$ in inverse time. The launch variables include every active register that can contribute an extra phase reference. Delete one interior link between two launch regions and let $m_A,m_C$ count the links back to each endpoint, including the omitted link in each count. A chronological Duhamel comparison gives the trace-distance error of deleting the link as at most
$$
\delta_{\rm cut}\le \frac12\left[\frac{(2JT)^{m_A}}{m_A!}+\frac{(2JT)^{m_C}}{m_C!}\right].
$$
Each recursive step keeps already included terms evolving unitarily. It deletes the next inward link, leaving an operator that commutes with the previous boundary term. The remaining ordered integral has one insertion per required link. This is why the bound uses an ordered path rather than all walks with repeated link insertions. For the centered 17-link cut, $m_A=m_C=9$ and $\delta_{\rm cut}\le4/2835$ at $JT\le1$.

For a recorded rank-one check on every complete cell of one half, the collective pass image on that half is one-dimensional. The conditioned pass seed is a product across the cut. Let $f$ bound the total failed-preparation probability, and choose measurement settings after the checks. Count every branch in the score. With $B_{\mathrm Q}=6\sqrt2$ and a conservative separable-source bound $B_{\mathrm R}=7.67$, the score ceiling when flags are preserved is
$$
S_0=(1-f)\min\{B_{\mathrm Q},B_{\mathrm R}+2B_{\mathrm Q}\delta_{\rm cut}\}
       + f B_{\mathrm Q}.
$$
An initial trace-distance allowance $\epsilon_0$ instead adds to $\delta_{\rm cut}$ inside the suspect real-state distance when the seed remains unprojected. For a recorded check of every complete cell on the whole path, the pass seed factors across sites. The audit's two-copy comparison cancels all terms whose endpoint regions have yet to connect and gives $\delta_{\rm product}\le(3/4)(4JT)^L/L!$. [Renou et al.](https://doi.org/10.1038/s41586-021-04160-4) · [Weilenmann, Gisin and Sekatski](https://doi.org/10.1103/3fv7-p8cs)

| Preparation at $JT\le1$ | Real score ceiling, rounded up |
|---|---:|
| 17 links with $\epsilon_0\le0.01$ | 7.863650 |
| 17 links with a complete check on one half and $f\le0.01$ | 7.701858 |
| 13 links with a complete check on every cell and $f\le0.01$ | 7.813951 |

## Finite coupling to the reset records

Let $P$ project onto the collective pass flag and $Q=I-P$. Separate the real reversible generator $K$ into its block-diagonal part $K_d=PKP+QKQ$ and its block-off-diagonal part $K_o=PKQ+QKP$. The block-diagonal comparison must meet the preparation and contact conditions above, including the complete cut in the pass branch. Count all flag-mixing interactions between the write and readout in the dimensionless exposure
$$
\theta=\int \|K_o(t)\|\,dt .
$$
Use fixed scoring effects that preserve the flag sectors at readout. A shared control that bypasses the launch interaction bound must be included in the comparison apparatus.

In the interaction picture of $K_d$, the generator remains block-off-diagonal and its norm is unchanged. Write $\rho_d=P\rho P+Q\rho Q$ and $\rho_o=P\rho Q+Q\rho P$. The equations are $\dot\rho_d=[K_o,\rho_o]$ and $\dot\rho_o=[K_o,\rho_d]$ using the interaction-picture generator. Positivity and unit trace give $\|\rho_d\|_1=1$. With $\kappa=\|\rho_o(0)\|_1$, the trace norm of the second equation implies $\|\rho_o(t)\|_1\le\kappa+2\int_0^t\|K_o(u)\|\,du$. Inserting it into the first gives
$$
\|\rho_d(T)-\rho_d(0)\|_1\le 2\kappa\theta+2\theta^2.
$$
The trace norm of the initial cross block obeys $\kappa=2\|P\rho Q\|_1\le2\sqrt{f(1-f)}$ by decomposing a density operator into normalized pure states and applying Cauchy–Schwarz to their pass and fail weights. An independently isolated copy of the preparation outcome gives $\kappa=0$ in the remaining active description after tracing that copy. Since the scoring operator has norm at most $B_{\mathrm Q}$ and preserves the flag blocks, the full score satisfies
$$
\boxed{\mathcal B_{\mathrm{real}}\le
 \min\{B_{\mathrm Q},\, S_0+B_{\mathrm Q}(2\kappa\theta+2\theta^2)\}.}
$$

For the 17-link half reset with $f\le0.01$, use **8.06** as a prospective lower score target based on the published score scale. The target leaves room for integrated flag mixing up to $\theta<0.0765800$ even if the branches remain coherent. At $\theta=0.075$ the real ceiling is **8.050600**. If the active state is dephased between the two flag sectors, the threshold is $\theta<0.1452712$. At $\theta=0.14$ the real ceiling is **8.034481**. These thresholds compare a planned score lower bound with the model upper bound. The experiment that implemented the historical Bell test supplies a performance benchmark.

Complete checks can be placed on a contiguous interval from one launch. Moving the cut changes the two chronological lengths. At $JT\le1$ and $f\le0.01$, a seven-cell interval of the 18-cell path suffices if the flag sectors are preserved. With coherent branches and exposure $\theta=0.05$, an eight-cell interval gives a ceiling of **7.945141**. The nine-cell half gives more margin. Each check still covers the entire active real state space of its cell.

The real rotation controls verify the small-$\theta$ powers. For a pure pass/fail superposition with failure weight $f$, a rotation of angle $\theta$ and block scores $-1,+1$ changes the score by $2(1-2f)\sin^2\theta+4\sqrt{f(1-f)}\sin\theta\cos\theta$. This reaches the linear coefficient in the bound. At $f=0$ it reaches the quadratic coefficient. A test of the final flag frequencies alone leaves the integrated mixing strength undetermined.

## Status and replay

The two-real-level conclusion applies to the fixed complete receivers under the plotted-probability calibration. Complex composition remains the working quantum law for the declared regime. A shared reference with extra local state space remains admissible in the wider class. A launch experiment can test that rival by independently certifying the active register coverage, interaction exposure and flag mixing. Metric derivation, gravitational dynamics and program-wide B/C retain their standing. [Shared-reference control and original replay](https://github.com/ryangrvr/TestingGRUT/blob/5dc54ac938273189b3d851e29224e0496930c7e9/research/reality_framework/grut_quantum_composition_20261213/REPORT.md)

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B verify.py --output replayed.json` with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The replay starts from the archived vector-color ranks, recomputes their bounds, derives the preparation ceilings and checks real flag mixing in two-state and six-state controls. The original composition replay also reproduced its archive byte for byte. [Replay](verify.py) · [Figure data](figure_ranks.json) · [Results](results.json)

