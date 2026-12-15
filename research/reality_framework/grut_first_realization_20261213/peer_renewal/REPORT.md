# Peer-calibrated renewal

TestingGRUT · Local pair comparison after the cumulative-clock audit

Calibrating one record against another preserves the angular role of two independent rejection probes. The calibration alone permits both records to lock. Along two unreplaced, distinct rays the two-probe replacement hazard falls as $n^{-8}$, since the relative boost itself grows. A clock whose budget is set by the pair's relative state remedies that failure. In the adaptive comparison independent probes preserve distinct limiting frames, while copied flags drive the two records toward a common frame. [Cumulative renewal](../cumulative_renewal/REPORT.md) · [Frozen comparison](https://github.com/ryangrvr/TestingGRUT/blob/11cbd875168ef83c6ebd89ad99d9d49d06baf77b/research/reality_framework/grut_first_realization_20261213/peer_renewal/PROTOCOL.md)

## 1. What the current-record repair changes

When the proposal and receiver both use the current record's own frame, the one-probe rejection chance is $1/2$ for every direction. The proposal already has the target direction law, and $m$ independent rejections then control only the holding probability $(1-2^{-m})^T$. The copied arm can be thinned by a factor of one half per tick, matching the two-probe renewal kernel exactly at the same clock count. An exact copy-clock match to 32 two-probe ticks is also possible with a random budget of 13 or 14 ticks. The probability of choosing 13 is $0.64581254$. The directional dimension argument needs nonzero relative response and so supplies no dimension selection in this rest-calibrated version.

For whitening by one Kraus congruence of a full-rank carrier $\rho$, success with output $I/2$ implies $G\rho G^\dagger=pI/2$ and $G^\dagger G=(p/2)\rho^{-1}$. Contractivity gives $p\le2\lambda_{\min}(\rho)=1-\beta$. The filter used in the cumulative report attains it. Simultaneous pair preparation with discard on either failure uses $2/(1-\beta)^2$ raw carriers on average. Independent retries with a buffer for a ready carrier use $2/(1-\beta)$. At $\beta=0.9$ those are 200 and 20 raw carriers per completed pair. The respective large-boost costs are of order $\gamma^4$ and $\gamma^2$. This accounting fixes the protocol and the relevant per-carrier filter. It places no such bound on a different source that directly prepares the desired response. [Hermitian response and Lorentz operations](https://doi.org/10.1088/0305-4470/36/20/101)

## 2. The relative proposal law

Let record $i$ have positive response $X_i=\tau_n U_i$ at stage $n$. The covariant cost of its next addition is $U_i\cdot K_i=\ell$ with $K_i$ null and future. Hence $\tau_{n+1}^2=\tau_n^2+2\ell\tau_n$ in all arms. For the qualifier stage of endpoint $i$, hold the last completed record of the other endpoint $j$ fixed as the proposal and probe calibration. Put $\Gamma=U_i\cdot U_j$, $D=\operatorname{arcosh}\Gamma$ and $\beta=\tanh D$. The one-probe rejection on a null ray $L$ is
$$
s_i(L)=\frac{U_i\cdot L}{2\Gamma\,U_j\cdot L}=\frac{1-\beta z}{2},
$$
where $z$ is the cosine along $U_i$'s velocity in the peer frame. This uses only the pair's response data and a common convention for transporting the ray. A seed frame can be used to compute coordinates without supplying the proposals.

Uniform peer-frame proposals and the hazard $s_i^m$ give stationary weight $(1-\beta z)^{-m}$. For nonzero $\beta$ the earlier $m=d-1$ condition again tests whether the angular distribution is isotropic in the record's own frame. For this binary response model in three response dimensions it is satisfied by the two-witness overwrite rule. The copied arm has hazard $a(\beta)s_i$ with
$$
a(\beta)=\frac{(1-\beta^2)\operatorname{atanh}\beta}{2\beta},
$$
continued as $1/2$ at $\beta=0$. This matches the two-probe stationary replacement rate $R_2=(1-\beta^2)/4$ at a fixed pair state. The throttle leaves the angular law unchanged. The match is local to a pair state, so total realized clock use can differ after the histories separate.

## 3. Reciprocal locking and the clock threshold

Start both records at rest with $\tau_0=\ell=1$. Suppose their first rays have angle $\alpha>0$ and neither is ever replaced. Put $a_n=(\tau_n^2-1)/2$. The records are then $X_{i,n}=(1+a_n,a_n\mathbf n_i)$, and
$$
\Gamma_n=1+\frac{a_n^2(1-\cos\alpha)}{\tau_n^2},\qquad
s_{i,n}=\frac1{2\Gamma_n[1+a_n(1-\cos\alpha)]}.
$$
Because $\tau_n\sim n$, $\Gamma_n$ grows as $n^2$ and $s_{i,n}$ falls as $n^{-4}$. The two-probe hazard falls as $n^{-8}$. A fixed paired clock gives positive probability of *both* rays surviving forever. The mean-rate budget $T_n=\lceil8\Gamma_n^2\rceil$ also gives positive probability since $T_n q_{i,n}=O(n^{-4})$. The accelerated clock spends more probes in a sequence that can still remain locked.

For opposite first rays the hazard on each side is $(1+\tau_n^4)^{-2}$. Summing the first 16,384 pair log-survival terms and bounding the rest gives joint survival probabilities of $0.5053661973$ for 32 fixed ticks and $0.5413298454$ for this mean-rate rule, rounded. The latter starts at 23 ticks. These probabilities concern the two specified opposite rays. The replay independently samples the first rays and includes later-onset locking.

The critical schedule for destroying a particular permanently retained ray is weaker than the budget for uniform per-stage mixing. In the seed calibration with two probes the critical power is $T_n\asymp n^3$ along a locked ray. A constant target for one-stage error costs order $n^4$ on that ray. A copied seed flag still has a positive fixed-clock survival product because its hazard decays as $n^{-2}$. On the paired opposite-ray trajectory the critical power for two probes is $n^7$, corresponding to $\Gamma^{7/2}$ there. Uniform mixing with the worst relative direction costs order $\Gamma^4$. These thresholds come from the sum of $T_n q_n$ and from the single-stage holding probability, respectively.

## 4. A clock that keeps the peer-frame direction test

At a fixed relative state the two-probe minimum hazard is $q_{\min}=(1-\beta)^2/4$. Allocate
$$
T_n=\left\lceil\frac{\log\epsilon_n}{\log(1-q_{\min})}\right\rceil,\qquad
\epsilon_n=\frac{0.1}{(n+1)(n+2)}.
$$
This rule uses the relative state and the completed-stage count. The proposal and probes still use the peer's frame. A replacement kernel has a common uniform proposal component of at least $q_{\min}$ at each tick. Coupling on that component bounds the distance from stationarity by $(1-q_{\min})^{T_n}\le\epsilon_n$. The throttled copied arm also satisfies the bound since $a(\beta)\ge(1-\beta)/2$. Conditional independence of the two qualifier streams gives a joint one-stage error at most $2\epsilon_n$. Using the larger of two arms' budgets preserves these bounds and permits a clock-matched comparison. [Uniform minorization and coupling](https://www.probability.ca/eigen.pdf#page=21)

For the independent-probe arm, couple its next direction at each endpoint to a fresh draw in that endpoint's own rest frame. The conditional mismatch probabilities are summable. Almost surely only finitely many mismatches occur. To make the convergence inference precise, for each deterministic stage start an ideal pair from the records at that stage and drive it by the subsequent coupled rest-frame innovations. The preceding ideal convergence theorem applies to each of these countably many comparison walks. Almost surely the actual walk eventually coincides with one of their tails. Both frames therefore converge to finite limits. Those limits are distinct almost surely. For an ideal walk started at any timelike frame, rotational invariance permits an atom of its limit only at that initial frame. Conditioning on its next step makes that potential atom an atomless random location. The ideal limit law is therefore atomless. Independence within each ideal pair and the countable-tail argument give the claim for the adaptive pair.

There is an expected resource bound for either adaptive arm. If $\eta_n=\log(\tau_{n+1}/\tau_n)$ is the rapidity of one increment, the relative factor ratio $\Gamma_{n+1}/\Gamma_n$ lies between $e^{-2\eta_n}$ and $e^{2\eta_n}$ by the hyperbolic triangle inequality. The stationary two-probe mean drift of this ratio is of order $\eta_n^2$. The copied law has an additional inward term given below, so its upward mean drift has the same bound. The finite-clock perturbation adds order $\epsilon_n\eta_n$. Taylor expanding the fourth power on the bounded ratio interval gives
$$
\mathbb E[\Gamma_{n+1}^4\mid\mathcal F_n]
 \le \Gamma_n^4[1+C(\eta_n^2+\epsilon_n\eta_n)]
$$
for a fixed constant $C$ in the registered model. The sum of the bracket increments is finite, giving a uniform bound on $\mathbb E\Gamma_n^4$. Since $q_{\min}^{-1}=4(1+\beta)^2\Gamma^4\le16\Gamma^4$, the expected per-stage tick budget is $O(\log n)$. The common-budget variant is bounded by the sum of the two separate budget bounds. The constants can be large. The replay includes actual clock costs and retains the rare high-cost stages.

## 5. Copied flags synchronize the pair

In the record's own rest frame, let $u$ be the direction cosine *away* from the peer, along the axis of its velocity in the peer calibration. For copied flags, changing variables from $z$ gives density proportional to $(1+\beta u)^{-1}$ relative to the rest sphere. Its mean is
$$
\mathbb E u=\frac1{\operatorname{atanh}\beta}-\frac1{\beta}.
$$
At relative $\beta=0.8$ this is $-0.33976077$, against zero for the independent probes. The same mean-rate throttle is used. The difference is a directional bias at fixed pair state.

Set $c=\coth D-1/D$ for $D>0$, with $c=0$ at $D=0$. In Minkowski notation the mean spatial direction projected into the other record's direction is $c\,e_i$ where $e_i=(U_j-\Gamma U_i)/\sinh D$. Let $C_n=\cosh\eta_n$ and $H_n=\sinh\eta_n$. Both records use angular directions that are independent conditional on the current pair. Using $e_i\cdot U_j=-\sinh D$ and $e_i\cdot e_j=\Gamma$ gives
$$
\mathbb E[\Gamma_{n+1}\mid\mathcal F_n]
 =\Gamma_n+\Gamma_n H_n^2(1+c^2)-2C_nH_n c\sinh D
$$
for the stationary copied kernel. At $D=0$ the inward term vanishes and the formula follows by continuity. The finite-clock conditional drift differs by at most order $\epsilon_n\eta_n\Gamma_n$.

The series for the hyperbolic functions gives $\cosh D+2\ge3\sinh D/D$, hence $c\sinh D\ge\frac23(\Gamma-1)$. For $V_n=\Gamma_n-1$, the conditional expectation bound has summable positive terms proportional to $H_n^2+\epsilon_n\eta_n$ and a decrease of at least $(4/3)C_nH_nV_n$. Rescale by the product of the positive factors and add the tail of the summable additive terms. The resulting nonnegative supermartingale converges and the accumulated conditional decrease is finite. Since the sum of $H_n$ diverges, $V_n$ tends almost surely to zero. Using the original drift in the same argument also gives $\sum_n H_n c\sinh D<\infty$ almost surely. The expected excess relative factor is $O(1/n)$ from the linear recursion with drift coefficient asymptotic to at least $4/(3n)$ and additive terms of order $n^{-2}$.

The limit is a common *finite* frame. Write $Y=U_A+U_B$. The stationary conditional mean for $Y$ multiplies it by $C_n-H_n c(\Gamma-1)/\sinh D$. In any fixed comparison coordinates the positive time component $Y^0$ grows in conditional expectation by a factor at most $C_n+O(\epsilon_n H_n)$, whose product is finite. Its normalized nonnegative supermartingale converges, so $Y^0$ is bounded almost surely. Drift of the spatial components is summable using $\sum H_n c\sinh D<\infty$. After stopping at any fixed bound on $Y^0$, their martingale increments have summable conditional second moments of order $H_n^2$. It follows that all components of $Y$ converge. Bounded frames with $D\to0$ then converge to the same future unit vector. The stationary and the adaptive copied laws have this property. Covariance of the *paired* copied rule is compatible with the inward drift because it depends on the peer's record.

## 6. Replay

The primary controls use 4,096 independent pairs through stage 128 and the two adaptive arms use a prespecified subset of 256 pairs through stage 64. The first directions are shared across comparisons. All paths use the same null increment cost. The paired rapidity is a relative response observable. It does not measure spatial separation of two objects.

| Comparison | Stage | Median relative rapidity | Relative $\beta>0.95$ | Mean ticks per endpoint at scored stage |
|---|---:|---:|---:|---:|
| Direct stationary two-probe | 128 | 1.2173 | 14.16% | Direct draw |
| Direct stationary copy | 128 | 0.1751 | 0.00% | Direct draw |
| Peer, fixed 32 ticks | 128 | 7.4533 | 79.32% | 32 |
| Peer, mean-rate clock | 128 | 7.5671 | 85.45% | 82,432,978 |
| Adaptive two-probe | 64 | 1.2188 | 13.28% | 10,775.41 |
| Adaptive copied flags | 64 | 0.2422 | 0.00% | 75.45 |

At stage 128, 15.33% of fixed-clock pairs and 22.78% of mean-rate pairs have retained both first labels through the entire run. The much larger relative boost tail also includes later locking and long holds. These are finite frequencies. The opposite-ray product is the analytic infinite-stage result. Geometric waiting skips batches of uninformative ticks computationally. The table counts them in the physical budget.

The separately registered 128-comparison follow-up matches the realized clock budgets and allocates two carriers per endpoint per tick in each arm. At stage 64 the median relative rapidity is **1.25361** with independent probes and **0.22788** with copied flags. Each arm uses a mean cumulative **1,807,929** allocated carriers per pair after the first marks, with 8,780.49 shared ticks per endpoint at the final scored stage. The matched budget is a property of this control. Separately adaptive histories use different resources as their relative states develop. The follow-up preserved every primary replay value.

## Status

Peer calibration by itself has a positive-probability locking failure. Relative-state clock control preserves the angular test and gives finite limiting frames within this model. Copied flags and independent probes make distinct predictions for relative frame development under the specified matched controls. This supplies a response-sector test for a prepared pair of potential link endpoints. It uses an existing physical way to compare their completed records. Creating that access, the transport maps and the pair itself by the native grown-graph law remains open. B/C remains program-wide.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B peer.py --output replayed.json` from this directory with Python 3.12 and NumPy 2.3.5. The replay imports the archived cone geometry from the parent directory. The prespecified run and the common-budget follow-up are documented separately in the protocol history. [Protocol](PROTOCOL.md) · [Replay](peer.py) · [Recorded results](results.json)

