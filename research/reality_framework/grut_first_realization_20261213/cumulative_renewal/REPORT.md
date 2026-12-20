# Finite-clock cumulative renewal

14 December 2026 · TestingGRUT · Cumulative control after the record-realization audit

A finite qualifier clock changes the cumulative law. When a candidate is carried across updates in a fixed seed calibration, there is positive probability that it is never replaced. On those histories the accumulated record becomes arbitrarily close to a null direction in the seed calibration. The ideal covariant walk instead converges to a finite rest frame. A proposal source determined by the current retained record gives a covariant finite-clock alternative and restores finite-frame convergence. [First realization](https://github.com/ryangrvr/TestingGRUT/blob/1611c6526baae24c9bd7a21f000162e885f60d56/research/reality_framework/grut_first_realization_20261213/REPORT.md) · [Two-probe construction](https://github.com/ryangrvr/TestingGRUT/blob/8595b64cc0964031345864bdfddd0f7cd35fe5a3/research/reality_framework/grut_first_realization_20261213/record_realization/REPORT.md)

The premise behind the conditional dimension relation is corroboration of **overwrite of the active candidate**. Two independently prepared carriers must both return the rejection flag before a replacement. Two readers can agree on a public label in the copied-flag arm as well. Hence public readability alone leaves the number of independent rejections free. In the binary response and renewal family, two independent rejections together with covariant angular sampling give three response directions through $m=d-1$. Overwriting the active candidate can preserve the old label in the full physical history.

## 1. Aligning proposals and probes

Let $U=X/\sqrt{\det X}$ be the unit future vector of the retained record. Write $V$ for the unit future vector of the receiver calibration. In the coordinates of $V$, label a null ray by $L=(1,\mathbf n)$ with $V\cdot L=1$. The negative response of one probe and the independent pair's replacement probability are
$$
s_V(L)=\frac{U\cdot L}{2U\cdot V},\qquad q_V(L)=s_V(L)^2.
$$
For proposals uniform in the same calibration $V$, the stationary take-up gives angular weight $\mu_V/q_V$, where $\mu_V$ is the spherical measure in that calibration. This equals the uniform measure in $U$ after normalization and the change of ray coordinates. This stationary result works for any choice of the *common* calibration.

If probes remain calibrated in $V$ and the proposal source is isotropic in another frame $W$, the ratio instead uses $\mu_W/q_V$. For a collinear example take both $U$ and $W$ to move at $\beta=1/2$ relative to $V$. The result in the seed coordinates is proportional to $(1-z/2)^{-4}$. Its forward probability is $189/208=0.9086538462$, while a matched calibration gives $3/4$. Recalibrating the probe and proposal together recovers the stationary result.

The finite-time law still depends on the physical calibration. With the stored direction pointing forward and $U$ moving at $1/2$, the one-tick forward probability is $0.96875$ for a seed-calibrated clock and $0.93750$ for a clock calibrated in $U$. The stationary law gives $0.75$ for both. The transition in calibration $V$ is $(1-q_V(L))\delta_L+q_V(L)\mu_V$. Conditional on a replacement, the direction is drawn from $\mu_V$. A change in clock rate, even a rate depending on the active direction, cannot make two different conditional proposal measures coincide. A specified apparatus frame can be carried covariantly as part of the inputs $(X,V)$. A spontaneous rule based on $X$ alone needs a way to select its proposal frame.

## 2. A finite budget can lock a carried candidate forever

All arms use the same additive step $X_{j+1}=X_j+K_j$, with $K_j^2=0$ and $X_j\cdot K_j=\ell r_j$, where $r_j=\sqrt{\det X_j}$. Therefore $r_{j+1}^2=r_j^2+2\ell r_j$ in every arm. The candidate label remains on the register unless the two probes both reject it during the allotted qualifier ticks. The main fixed-frame test carries that register into the next stage.

Suppose a ray $L=(1,\mathbf n)$ is carried from stage $j_\star$ and has yet to be replaced. The scalar $A=X_{j_\star}\cdot L>0$ stays constant along this straight sequence because $L^2=0$. Each new null contribution is $\ell r_j L/A$. In the seed frame put $t_j=X_j^0$. Then
$$
t_j=t_{j_\star}+\frac{r_j^2-r_{j_\star}^2}{2A},
\qquad q_j=\left(\frac{A}{2t_j}\right)^2
          =\frac{A^4}{(r_j^2+2At_{j_\star}-r_{j_\star}^2)^2}.
$$
The radii grow asymptotically as $r_j\sim\ell j$. With $T_j$ consecutive ticks allotted to stage $j$, the probability that this candidate is never replaced is
$$
\prod_{j\ge j_\star}(1-q_j)^{T_j}.
$$
For sufficiently large $j$, $-\log(1-q_j)$ is comparable to $q_j$, and $q_j$ decays as $j^{-4}$. The product is positive exactly when $\sum_j T_j q_j<\infty$. Every fixed finite budget gives positive probability of permanent locking. For a schedule growing as $T_j\asymp j^p$, survival forever of this particular retained ray has positive probability for $p<3$, and probability zero for $p\ge3$. The rate threshold concerns escaping the atom of the original retained direction. Uniform approximation of the whole conditional law is a stronger requirement. At the maximal reachable rapidity the minimum hazard is of order $j^{-4}$, so controlling its worst-case relaxation on each stage requires a budget of order $j^4$ for a fixed tolerance.

For $r_0=\ell=1$, take the first realized direction and start from $X_1=(2,\mathbf n)$. Then $A=1$ and $q_j=(1+r_j^2)^{-2}$. The replay calculates 16,384 factors of the product and bounds the remaining negative log by a summable tail using $r_j\ge1+(\sqrt3-1)j$. It gives the following probabilities of keeping the *first* candidate forever. Later-onset locking is possible as well.

| Seed-calibrated ticks per stage | Probability of keeping the first candidate forever |
|---:|---:|
| 8 | 0.468188765 |
| 32 | 0.04804896 |
| 128 | $5.33011\times10^{-6}$ |

On a locked path $t_j$ grows as $r_j^2/(2A)$, so $t_j/r_j$ diverges and the seed-frame $\beta$ tends to one. If two independently realized first directions at relative angle $\alpha$ both stay locked, their relative Lorentz factor is $1+\sinh^2[\log(r_j/r_0)](1-\cos\alpha)$. For distinct directions their relative rapidity diverges. The infinite-stage statements apply to the declared renewal model with fresh supplies at every stage. The finite runs below test drift directly.

The mean Lorentz factor has noncommuting limits. For every finite $T$, let $p_T>0$ be the probability of preserving the first ray forever. The expectation at stage $n$ is at least $p_T(r_n/r_0+r_0/r_n)/2$, which diverges. At any fixed finite $n$, increasing $T$ instead recovers the ideal distribution uniformly on that reachable part of the walk, where each of its stage-wise minimum hazards is positive and $\gamma_n$ is bounded. The ideal mean converges as $n$ increases. Thus the two orders of limits give an infinite and a finite mean, respectively.

The ideal walk's normalized frame has the bounded-martingale construction of the first-realization report. It converges almost surely to a timelike unit vector. Thus large $\beta$ is possible on the ideal reachable envelope, and approach to $\beta=1$ is a separate failure mode of carried finite renewal. A finite seed clock is not guaranteed to run into the worst-case envelope on an ideal history.

## 3. Selecting the proposal frame from the retained record

Suppose the spontaneous proposal source is Lorentz covariant and its calibration depends only on the retained record $X$. In the rest frame of $X$, every spatial rotation preserves $X$. A covariant unit timelike calibration must be fixed by all of those rotations. The only candidate is the time direction. This selects $V(X)=X/r$ in any coordinate system. This inference uses the independence of the source calibration from the pending ray. A calibration given access to that ray could also select a direction-dependent boost.

Use the same $V(X)$ for both the isotropic proposal source and the two witness probes. The normalized response in that calibration is $I/2$. Each rejection has probability $1/2$, so the replacement probability is the constant $1/4$. With the same carried candidate and a clock counting $T$ completed two-probe trials, the exact finite-step law is now
$$
\mathcal P_X^{(T)}(L,\cdot)
=\lambda\delta_L+(1-\lambda)\mu_U,\qquad
\lambda=(3/4)^T .
$$
Here $\mu_U$ is the isotropic direction law in $U$. Comparing the same physical records and clock trials in two coordinates transforms both terms consistently. The full finite law is covariant under this calibration premise. Its distance from the ideal conditional law is exactly $\lambda$ for continuous directions and a fixed initial candidate. At 32 ticks this is about $0.00010045$ at every stage. Coupling fresh directions yields a path total-variation bound of $1-(1-\lambda)^{n-1}$ through stage $n$ with the first step shared. If the stage is committed at the first corroborated replacement, its direction law is exactly $\mu_U$ and the mean wait is four ticks. The random duration and variable number of carriers then become physical parts of the protocol.

The same rest-frame proposal already has the predicted angular law before the witness tests. In that calibration $m$ independent probes give an orientation-independent refresh probability $2^{-m}$. A copied flag with a factor-of-one-half throttle matches the two-probe finite kernel at every tick. The overwrite agreement here affects holding times. The angular role of $m$ returns in [peer-calibrated renewal](../peer_renewal/REPORT.md) where proposals use the other record's frame.

For the fixed positive number of trials, the no-refresh probability stays at $\lambda<1$ independently of $\beta$. The candidate's runs between replacements have geometric lengths. A run starting at stage $j$ with length $L$ constitutes one rest-frame boost of rapidity $\log(r_{j+L}/r_j)$ in its fresh isotropic direction, since every increment in the run is on the same null ray. Conditioned on the run lengths, the sum of the squared rapidities is finite almost surely. Indeed, $r_{j+L}-r_j\le\ell L$, the run starts at $j\ge k$ for run index $k$ and the geometric length has finite second moment. Apply the ideal conditional martingale and second-moment argument at run ends. The resulting rest frame converges to a finite limit. Inside each sufficiently late run, its distance from the start of the run is bounded by the run's rapidity, which tends to zero. This extends convergence to all stages. It also shows why a finite covariant memory can alter the distribution of final frames without the absorbing near-null mode of the seed clock.

This candidate specifies which frame supplies the proposals by an explicit physical premise about the information available to that source. The use of $V=X/r$ and isotropic proposals in that calibration has to be implemented by an actual source. The previous two-probe renewal proof supplied steady occupancy for a specified apparatus. It did not independently derive the apparatus or its supply of fresh records.

A prepared quantum implementation can obtain each intrinsic carrier from the seed-calibrated state $\rho$ with the filter $G=\sqrt{\lambda_{\min}(\rho)}\,\rho^{-1/2}$. It is a contraction and $G\rho G^\dagger=\lambda_{\min}(\rho)I$. Its success probability is $1-\beta$. Buffering two successful, separately prepared carriers gives the pair for one completed intrinsic tick. If this filter supplies the carriers, a random-stop intrinsic replacement requires four completed ticks and $8/(1-\beta)$ raw carriers on average. At $\beta=0.9$ that is 80 raw carriers per replacement. The uniform finite-step bound is in completed comparison ticks. Raw preparation cost can still grow in a highly boosted calibration. The replay verifies the filter on a complex probe basis. Buffering the two successful carriers independently gives this linear inverse-pass cost. A preparation that discards both carriers whenever either one fails instead passes with probability $(1-\beta)^2$ per simultaneous pair trial.

## 4. Cumulative replay and matched controls

The seven protocols share the same first realized directions across arms and the same radius and local cost laws. Each protocol has 8,192 independent histories through 256 stages. The seed-fresh control prepares a fresh unbiased working label at the start of every stage, leaving the earlier physical record intact. This isolates retention of the *candidate* from the accumulated $X$. The intrinsic clocks either retain the carried candidate or sample a fresh direction according to the exact finite kernel. The ideal arm samples a fresh current-frame direction at every stage.

| Protocol at stage 256 | Ticks per stage | Mean seed-frame $\gamma$ | Fraction with $\beta>0.95$ | Median relative rapidity of independent pairs | Current-frame direction dipole |
|---|---:|---:|---:|---:|---:|
| Ideal | Direct draw | 1.4796 | 0.21% | 1.2379 | +0.0107 |
| Seed clock, carry | 8 | 82.9605 | 84.53% | 8.7151 | +0.8486 |
| Seed clock, carry | 32 | 27.4837 | 36.62% | 4.1807 | +0.3500 |
| Seed clock, carry | 128 | 4.5992 | 7.29% | 1.3065 | +0.0480 |
| Seed clock, fresh candidate | 8 | 1.0944 | 0.00% | 0.5803 | −0.0589 |
| Intrinsic clock, carry | 8 | 1.5779 | 0.94% | 1.3498 | −0.0011 |
| Intrinsic clock, carry | 32 | 1.4744 | 0.22% | 1.2362 | −0.0011 |

Here $\gamma=U\cdot U_0$, and relative rapidity is $\operatorname{arcosh}(U_A\cdot U_B)$. The dipole is the mean cosine of the selected ray in its current rest calibration, measured along the inherited seed-frame velocity axis. Ideal isotropy gives zero. Finite Monte Carlo error explains small nonzero ideal scores. For the 128-tick seed clock at stage 256, the lab-frame forward probability residual was $-0.00393\pm0.00397$ (standard error) relative to its conditional ideal value. The current-frame dipole was $0.04805\pm0.00674$. This control can pass a hemisphere comparison at the precision of the run while accumulating a large rapidly moving tail.

The seed-fresh control shows a bias of opposite sign. At small $\beta$, its lab direction density relative to the seed sphere after $T$ ticks is $1+2[1-(3/4)^T]\beta z+O(\beta^2)$. To see the coefficient, linearize the one-tick density update $(1-q)p+\int qp\,d\mu$ with $q=(1-\beta z)^2/4$ and $p=1+a_j\beta z+O(\beta^2)$. Then $a_{j+1}=(3/4)a_j+1/2$. After aberration to the current frame, the dipole is $-\frac23(3/4)^T\beta+O(\beta^3)$. The negative sign is a controlled bias toward the seed frame. The finite replay measures pair drift and does not claim eventual synchronization of this control.

An independent recurrence checks the intrinsic-clock walks. If $G_n$ is the mean seed-frame Lorentz factor after $n$ increments and the last fresh direction begins at step $j$, its contribution is multiplied by $\cosh\log(r_n/r_j)$. The weights are $\lambda^{n-1}$ at $j=0$ and $(1-\lambda)\lambda^{n-1-j}$ for $1\le j<n$. The replay uses the same run weights for the known second-moment transform of an isotropic boost. A separate calculation transforms a full 64-stage intrinsic path into a second receiver calibration. Null steps, response costs and hold events agree through the transform.

A direct prospective control is a prepared response with $\beta=0.9$ and a pending forward ray. The probability of observing no replacement flag in 128 ticks is **0.72585815** with a seed-calibrated source and **$(3/4)^{128}\simeq1.0182\times10^{-16}$** in the intrinsic calibration. Read the actual flags to distinguish no replacement from a new proposal coinciding with the old label at finite resolution. This comparison holds the retained response, initial ray, clock count and two-witness overwrite rule fixed. It changes how the proposal source and two probe carriers are calibrated. It is a comparison of finite device implementations, not a measured result about the universe.

## Status and replay

The two-witness rule now has a stated physical role in the dimension condition. Finite cumulative growth identifies a failure of the fixed seed and carried candidate combination and a current-record calibration that avoids the failure under its declared inputs. Both descriptions are built on binary responses, directed null additions and calibrated probes. A correspondence with edge addition and record transport in the grown graph remains open. The result supplies a dynamical test for the response sector. The fundamental program remains B/C.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B cumulative.py --output replayed.json` with Python 3.12.16 and NumPy 2.3.5 from this directory. The program imports the existing realization geometry from the adjacent parent directory. It verifies the response-radius identity, the no-replacement product and its tail bound, the paired drift metrics, the transformed intrinsic path and the renewal-moment recurrence. [Replay](cumulative.py) · [Recorded output](results.json)

