# Peer drift, finite link access and internal eras

A peer qualifier with $m$ independent rejection probes has exactly one zero-drag exponent on a response sphere of dimension $d-1$. The pair converges to one finite frame below that exponent and to two distinct finite frames at it. Above it the ideal pair's relative rapidity grows as $2[m-(d-1)]\log n/m$. A separate exact deadline calculation gives a finite carrier bank a sharp limit on the relative rapidity it can certify. We applied that limit on the archived grown links, including a controlled reserve that was present before the receivers could use it.

The retained response state, null increment cost, available carriers, peer link transport and guarded overwrite rule are physical inputs to this section. The selected limits and finite reachability consequences follow in that class. [Frozen protocol and source](https://github.com/ryangrvr/TestingGRUT/tree/0388c317ab877240fed9c8df9c5870b4d99a9f24/research/reality_framework/grut_first_realization_20261213/link_access) · [Previous peer experiments](../peer_renewal/REPORT.md)

## 1. The critical exponent controls the pair dynamics

For $d\ge2$, take the signature $+,-,\ldots,-$. Let $\Gamma=U_A\cdot U_B=\cosh D$ and $\beta=\tanh D$. Stationary occupancy weights candidates from the peer's isotropic sphere by $(1-\beta z')^{-m}$. In the endpoint's own frame define $z$ along the direction away from its peer. Substituting $z'=(z+\beta)/(1+\beta z)$ and the angular Jacobian gives
$$
 d\pi_b=\frac{(1+\beta z)^b}{Z_b(\beta)}\,d\mu,\qquad b=m-(d-1).
$$
Here $d\mu$ is the endpoint's normalized uniform sphere law. For two levels the probes use the existing three-dimensional Bloch response. Other spatial dimensions in the theorem refer to the stated spherical kernel. Extending the carrier implementation to other dimensions would require a separate construction.

Write $a_b(\beta)=\mathbb E_{\pi_b}z$. Pairing $z$ with $-z$ proves that $a_b$ has the sign of $b$ for $\beta>0$. The limits needed below are
$$
 a_b(\beta)=\frac{b}{d}\beta+O(\beta^3),\qquad
 \lim_{\beta\uparrow1}a_b(\beta)=\frac{b}{b+d-1}\quad (b>0).
$$
The first follows from $\int z^2d\mu=1/d$. For the second, $y=(1+z)/2$ at $\beta=1$ has beta density with parameters $b+(d-1)/2,(d-1)/2$. Differentiation also gives $a_b'(\beta)=b\,\mathrm{Cov}_{\pi_b}(z,z/(1+\beta z))$, with covariance positive because both arguments are strictly increasing.

At stage $n$ the two records make independent draws conditional on the current pair. Both advance a geodesic distance $\eta_n=\log(\tau_{n+1}/\tau_n)$ with $\tau_{n+1}^2=\tau_n^2+2\ell\tau_n$. Thus $\tau_n\sim\ell n$, $\sum_n\eta_n=\infty$, and $\sum_n\eta_n^2<\infty$. Put $C_n=\cosh\eta_n$, $H_n=\sinh\eta_n$ and $e_i=(U_j-\Gamma U_i)/\sinh D$. The mean spatial tangent is $-a_b e_i$. Since $e_i\cdot U_j=-\sinh D$ and $e_A\cdot e_B=\Gamma$, the exact conditional update is
$$
 \mathbb E(\Gamma_{n+1}\mid\mathcal F_n)
 = (C_n^2+H_n^2 a_b^2)\Gamma_n+2C_nH_n a_b\sinh D_n.
$$
The formulas extend to coincident frames by continuity.

**Attraction.** For $b<0$, $a_b(\tanh D)\coth(D/2)$ has a strictly negative limit $2b/d$ near zero and stays bounded above by a negative constant away from zero. Thus $(-a_b)\sinh D\ge c(\Gamma-1)$ for some $c>0$. For $V=\Gamma-1$ the conditional drift has multiplicative and additive summable terms $2H_n^2 V$ and $2H_n^2$, and a decrease $2C_nH_n(-a_b)\sinh D$. Dividing by the product of the multiplicative factors and adding the tail of the additive terms gives a nonnegative supermartingale. Hence $V_n$ converges and the accumulated decrease is finite almost surely. Since $\sum H_n=\infty$, $V_n\to0$. For the pair sum $Y=U_A+U_B$, the conditional multiplier is $C_n+H_n a_b\tanh(D/2)$. Its time component divided by $\prod_{k<n}C_k$ is a positive supermartingale, so the two frames are bounded in fixed comparison coordinates. The absolute drift in $Y$ is summable since $\tanh(D/2)=\sinh D/(\Gamma+1)$. Stopping at any fixed bound on $Y^0$ gives square-summable martingale increment variances of order $H_n^2$. Thus $Y$ converges and both frames converge to the same finite unit vector.

**Critical and repulsive cases.** At $b=0$, the conditional tangent mean is zero at each endpoint. The time component of each $U_i$ divided by $\prod_{k<n} C_k$ is a positive martingale and converges. The spatial components converge by the same stopped square-summability argument. The following argument proves strict separation at the limit and also rules out accidental synchronization for $b>0$.

For simultaneous constant-speed endpoint geodesics, distance is convex in the common parameter. Its initial derivative at $D>0$ is $z_A+z_B$, giving $D_{n+1}\ge D_n+\eta_n(z_{A,n}+z_{B,n})$. At $D=0$ the same lower bound follows by projecting the relative tangent along an arbitrary common axis with opposite outward orientations. For $b\ge0$ the tilt is increasing in $z$. Conditional inverse-CDF coupling realizes $z_{i,n}\ge Z_{i,n}$ with fresh independent uniform-sphere cosines $Z_{i,n}$. The symmetric martingale $M_n=\sum_{k<n}\eta_k(Z_{A,k}+Z_{B,k})$ converges almost surely and $D_n-M_n$ is nondecreasing. The tails $M_\infty-M_n$ are positive infinitely often. Indeed the event that they are eventually all nonpositive is an independent tail event. Symmetry gives the same probability for eventually nonnegative, and the two events have zero-probability intersection since every tail has a continuous summand of nonzero variance. The zero–one law gives probability zero for each. Therefore the limit of $D_n$ is strictly positive, allowing $+\infty$. [Convexity of distance between geodesics](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/bridsonhaefligerx.pdf#page=199)

For $b>0$ a finite positive limit would make $\sum_n2\eta_n a_b(\tanh D_n)$ diverge. The centered contribution from $\eta_n(z_{A,n}+z_{B,n})$ has summable conditional variance, and the convexity lower bound then rules out such a limit. Eventually $D_n\ge1$. The exact dot-product update gives
$$
 D_{n+1}-D_n=\eta_n(z_{A,n}+z_{B,n})+O(\eta_n^2)
$$
uniformly there. In fact $\Gamma_{n+1}=\Gamma_n+\eta_n\sinh D_n(z_{A,n}+z_{B,n})+O(\eta_n^2\Gamma_n)$, with the quadratic tangent dot product bounded by $\Gamma_n+1$. The first two derivatives of $\operatorname{arcosh}$ on this interval give the uniform remainder after using $|D_{n+1}-D_n|\le2\eta_n$. The centered terms and remainders converge on summation, so $D_n/\log n\to 2b/m$. For integer $b>0$ the angular mean is Lipschitz at $\beta=1$. Since $1-\tanh D_n=O(e^{-2D_n})$, even $D_n-(2b/m)\log(\tau_n/\tau_0)$ converges to a finite random constant. The corresponding Lorentz factor grows as a positive random multiple of $n^{2b/m}$.

A conditional finite-clock approximation with summable joint stage errors inherits these limits. Couple each stage with the ideal stationary innovation. Only finitely many mismatches occur almost surely. Comparison with ideal walks restarted at each deterministic possible tail start gives the limits on the actual tail. For $b>0$, a worst-case certified clock at error proportional to $n^{-p}$, $p>1$, needs order $\Gamma^{2m}\log n$ ticks at that stage. On the repulsive trajectory this is order $n^{4b}\log n$. The two scalings describe an ideal or summably accurate branch with the requisite sources. A bank that runs out changes that branch.

In $d=3$ the branches are copied flags ($m=1$), two independent probes ($m=2$), and repulsion ($m\ge3$). The small-rapidity drag approximation at $m=1$ gives a leading $6/n$ for mean squared rapidity in its linearization. Its square root describes a root mean square within that approximation. The finite-stage median is a separate statistic. The earlier fully finite matched experiment reported medians $1.25361$ and $0.22788$ and allocated $1{,}807{,}929$ carrier slots per pair on average. [Matched finite experiment](../peer_renewal/REPORT.md#6-replay)

The registered stationary replay used 2,048 pairs in each arm. Its late repulsive slopes agree with the values $2/3$ and $1$. In the copying arm, the final scaled sample mean of squared rapidity is 5.69. A decreasing median is consistent with the proven synchronization.

| Witnesses | Median rapidity at stage 64 | Median at stage 4,096 | Mean rapidity slope, stages 1,024–4,096 |
|---:|---:|---:|---:|
| 1 | 0.23684 | 0.03284 | -0.02405 |
| 2 | 1.22863 | 1.23636 | 0.00033 |
| 3 | 3.32878 | 6.11492 | 0.66680 |
| 4 | 4.52687 | 8.71057 | 1.00018 |

The original opposite-ray mean-rate retention is $0.5413298454$. With $T_n=\lceil 2/R_n\rceil$ it is $\exp[\sum_n2T_n\log(1-q_n)]$. In particular $q_n/R_n=\tau_n^{-4}$ and $\sum_{n\ge1}\tau_n^{-4}\simeq0.14884191$. Keeping only the linear term and dropping the integer ceiling gives $\exp[-4\sum_n \tau_n^{-4}]\simeq0.55136$. The two endpoint factors and the ceiling matter at early stages. The 16,384-term log sum has tail magnitude below $2\times10^{-12}$, using $\tau_{n+1}-\tau_n\ge\sqrt3-1$ for $\tau_0=\ell=1$.

## 2. A finite bank has a sharp certification boundary

In a fixed pair state, let $q_\ast=(1-\beta)^2/4$ be the smallest two-probe replacement hazard. An endpoint has the kernel $P(u,dv)=(1-q(u))\delta_u(dv)+q(u)\mu(dv)$. Pair the chain with a stationary chain using a common uniform redraw of probability $q_\ast$ at every tick. Its $B$-tick TV distance is at most $p_B=(1-q_\ast)^B$. For the initially aligned candidate, the exact probability of still holding that candidate is $p_B$. The stationary law is atomless, so the singleton test attains the bound. With two independent endpoints, the coupling fails with probability at most $1-(1-p_B)^2$, and the union of the two inherited-label events attains it if both start aligned. This yields the equality
$$
 \sup_{u_A,u_B}\|P_A^B(u_A,\cdot)\otimes P_B^B(u_B,\cdot)-\pi_A\otimes\pi_B\|_{\rm TV}
 =1-\big[1-(1-q_\ast)^B\big]^2 .
$$
The state is frozen throughout a deadline window. The equality uses continuous candidate labels. Finite angular resolution and uncertain frame calibration need separate error budgets. [Standard uniform minorization coupling](https://probability.ca/jeff/ftpdir/eigenold.pdf#page=20)

For joint tolerance $\delta$ put $u_\delta=1-\sqrt{1-\delta}$. For an installed bank of $B$ ticks per endpoint, the worst-case admitted relation satisfies
$$
 1-\beta\;\ge\;2\sqrt{1-u_\delta^{1/B}},\qquad
 B_{\rm req}=\left\lceil\frac{\log u_\delta}{\log(1-q_\ast)}\right\rceil .
$$
At large boosts $B_{\rm req}\sim16\Gamma^4\log(1/u_\delta)$. At $\delta=.01$, banks of 512, 2,048 and 8,192 admit maximum rapidities 1.09066, 1.46367 and 1.82321. This is the optimal uniform full-window threshold for the declared carried-label rule. It is also a lower bound on any deadline-$B$ rule which always releases a label selected by the same qualifier by that deadline. On two aligned inputs, the probability that both have refreshed by $B$ is $[1-(1-q_\ast)^B]^2$. If the rule may abstain and promises conditional TV error $\delta$ on success, the success probability is at most that both-refresh probability divided by $1-\delta$. This bound allows earlier release or selective rejection of a trial. An alternative writer or proposal mechanism has its own resource accounting.

## 3. Linking the qualifier to grown material

The replay attaches the clock and a prepaid finite carrier bank to the actual links of the pinned grown-geometry program. Tick counts refer to completed qualifier cycles. A receiver can implement the deadline as a local counter or a queue of prepared carrier pairs. The two endpoints freeze their records during that comparison and release after both deadlines. The source trials use disjoint edge batches as a declared ordering of these attempts. Relative boost, candidate transport and availability of the bank are local inputs. The replay supplies the existing link maps. The live admission rule uses the transported response data and bank balances. It charges every qualifier tick even though the sampler skips geometric holding runs in computation.

At frozen rapidity 1.3 across a prepared plane, 512 ticks certify zero cross-interface links, and 2,048 ticks suffice. Within each side rapidity is zero and the smaller bank suffices. A separate matched preparation has equal frames across the whole material. It remains connected at 512 ticks.

All three replayed growth summaries match the archived cases. The largest support has 767,318 physical links. Every interface endpoint had a completed local receipt available in the receipt control. Accepting that receipt opened the reserve already installed at its edge.

| Grown records | Physical interface links | Admitted with the reserve sealed | Admitted with receipts | Certified components before → after |
|---:|---:|---:|---:|---:|
| 4,096 | 256 | 0 | 256 | 2 → 1 |
| 32,768 | 997 | 0 | 997 | 2 → 1 |
| 262,144 | 3,928 | 0 | 3,928 | 2 → 1 |

The replay requires 19 ticks per endpoint for a certified local receipt and 1,106 per endpoint for a crossing receipt at tolerance .01. Both windows advance the completion clock by one if used. The latter consumes over 58 times as many qualifier cycles. On the largest support, making all local receipts would allocate 58,017,640 carrier slots. Using all the newly enabled crossing windows would allocate another 17,377,472. These are counted requirements in the frozen reachability comparison.

The live replay updates both endpoint responses. Stock is debited at every admitted attempt and there is no refill. The following values are from visit 16 on the 32,768-record support. Attempt success counts the actual comparisons scheduled during that visit. The component is calculated at the end of the visit with frozen frames and the remaining capacity. All edges were supplied the same bank within each fixed-bank comparison.

| Installed ticks per endpoint per edge | Qualifier | Attempt success | Median relative rapidity | Largest currently certified component | Carrier slots spent cumulatively |
|---:|---|---:|---:|---:|---:|
| 512 | Two independent probes | 0.09% | 1.16563 | 4 of 32,768 | 104,212,140 |
| 512 | Copied flag | 0.71% | 0.73153 | 3 of 32,768 | 148,843,868 |
| 8,192 | Two independent probes | 39.99% | 1.22995 | 26,524 of 32,768 | 2,031,610,444 |
| 8,192 | Copied flag | 97.43% | 0.40070 | 32,766 of 32,768 | 759,855,616 |

With the large bank the two-probe case finished 37,409 of 93,553 attempted comparisons on visit 16. Relative boosts made 12,396 attempts exceed even the initial per-edge bank, and 43,748 more exceeded the balance. With copying, only one attempt exceeded the initial bank. The 4,096-record replay gives the same qualitative ordering across both banks. This is a difference in access and distinctness under the specified dynamics and supplied stock.

The active reachability graph gives the set of routes made available by this certification and bank rule. $\Gamma$ is a relative response, with calibration assumed. A causal interpretation would require an independently derived metric and propagation law. The cutoff applies to comparisons under these finite banks.

The copied arm has the same stationary mean rate as the two-probe arm at each fixed pair state. Its minimum hazard is larger than or equal to $q_\ast$, so both arms use the same conservative certificate. Both have the same installed bank in each paired run. Debits differ once the histories differ. Physical implementation costs for preparing polarized carriers, estimating $\Gamma$, timing pulses and storing the closed outcome data still enter beyond the allocated carrier slots. The replay uses the actual finite kernels, with a per-window error certificate. A joint network accuracy guarantee would require a shared error budget across attempts. It takes the response fields, transport and gates as supplied.

There is an exact limit on what graph integration can establish. At $b=0$, an exactly equilibrated accepted query has independent uniform directions in the two endpoints' own frames conditional on the current state. Thus the angular kernel for a prescribed successful local update is independent of which peer supplied it. The graph can act through **who can update, when and with what correlated records**, or through controlled finite-clock corrections. Graph-mediated drift and metric dynamics would require further microscopic coupling. Native production of the stocks, transport and tensor response remains open.

## 4. Order, stock and the next accessible operation

A complete record of a closed process can carry several clocks. A qualifier bank's tick count changes even when its retained candidate does not. Its local commitment count increases only once a completed result becomes available to another operation. The elapsed qualifier count between commitments is physically meaningful when stored in a reachable counter, spent-carrier balance or other degree of freedom. Projecting to the commitment log alone loses it. Formally, for any recorded transition kernel $P$, insert independent geometrically many holds before each application of $P$. The embedded sequence at completed applications of $P$ has exactly the original law, while the mean number of counted opportunities per completed application can be made arbitrarily large. An actual permanent lock is different. On that branch the next retained transition never occurs. An ordinal comparison supplies no calibration in seconds. [Earlier internal-clock conditions](../../../../books/GRUT_WORKING_THEORY.md#physical-clocks-and-histories)

The receipt control installs the same total physical slots from the beginning. A reserve can be latent during one set of admissible records and enabled in the next. Each interface endpoint needs a certified completed receipt from an already readable edge before the pair can spend its sealed tranche. At the earlier stage the unused reserve makes no difference to the ordinary small-bank readout. A future allowed receipt can distinguish its presence. This is the operational meaning of latent capacity in this model. The transition uses the same guard throughout. It illustrates how an organization can acquire a new operation without adding material at the transition.

| Record state | Stock and permitted action | Internal readout |
|---|---|---|
| Formed support and sealed reserve | Local links can complete a qualifier within the accessible bank | Local qualifier cycles and allocation balance |
| Local completions presented at both ends | The retained receipts open the crossing bank | Completed local comparisons that have supplied a receipt |
| Enabled interface used | An interface comparison advances both endpoints' completion records | Crossing qualifier cycles and new receipts |

Receipts also give an order visible from inside the arrangement. When a comparison commits, its receipt references the version of each endpoint it consumed. These dependencies orient the partial order. Disjoint steps with separate banks and independent preparations commute, so a global list of which such step happened first is dispensable for that readout. For the reserve test, local receipts precede permission to spend on the interface. Count this as ordinal order of admitted operations. Distinguish it from a law for duration, its thermodynamic orientation, or a unique order of all events.

A developmental account can track each transition with the held stock, readable gates, write and recovery operations, and whichever internal clocks overlap the transition. A comparison of two clocks requires an event accessible to both. The receipt and bank models supply examples of these bridges after prepared distinctions already exist. Cosmological era timing, the origin of the first alternatives and the relation between record access and experience are separate open physical claims. Standard relational-clock constructions also condition on a clock inside a stationary whole. GRUT applies this accounting across formation, preparation and access and tests individual bridges against matched controls. [Internal clocks in a stationary state](https://arxiv.org/abs/1610.04773)

**Foundational B/C.** The progress is a conditional selection theorem and a closed-resource access test on formed geometry. The microscopic selection of the witness rule, first distinctions, their composition, and emergence of a universal metric and gravity remain open. These tests sharpen GRUT's account of which physical relations can become usable.

## Reproduce

From this directory with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 run
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B link_access.py --output replayed.json
cmp results.json replayed.json
```
The replay reads the existing formed-geometry and peer implementations. The prior peer replay also reproduced byte for byte. The growth summaries agree with the pinned formed-geometry archive at all three sizes. [Code](link_access.py) · [Results](results.json)
