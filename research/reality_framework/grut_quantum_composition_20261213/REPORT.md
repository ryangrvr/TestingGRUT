# Quantum composition under finite local preparation

13 December 2026 · TestingGRUT

The working quantum law for the finite preparation regime is complex Hilbert-space composition with local reversible interactions. A real tensor-product theory has two physical routes to the same statistics. It can import a shared phase reference, or it can produce one before the sources launch. The smallest real alternative, with one complete two-dimensional real quantum system at each outer receiver, faces a separate bound even if its sources share arbitrary entanglement.

The calculation attaches a timing and preparation test to GRUT's distinction-first account. A common reference is a physical distinction when a later joint interaction can read it. The closed-world premise allows this distinction in an initial state. The finite preparation law limits how quickly it can arise from records that begin separate. The separation and time refer to a calibrated graph of interactions during preparation. They are inputs to the test.

## 1. A two-dimensional real receiver bound

Use the entanglement-swapping protocol of Renou et al. with outer settings $A_i$ for $i=1,2,3$ and two Charlie settings $C_{ij,+},C_{ij,-}$ for each pair $i<j$. Bob has a fixed four-outcome measurement, with signs $s(b)=((-1)^{b_2},(-1)^{b_1},-(-1)^{b_1+b_2})$. The score $\mathcal B$ is the sum over pairs and outcomes of
$$
p_b\,\big\langle s_i A_i\otimes(C_{ij,+}+C_{ij,-})+
                     s_j A_j\otimes(C_{ij,+}-C_{ij,-})\big\rangle_{\rho_b}.
$$
The expectation is conditional on $b$. Both real and complex theories obey $|\mathcal B|\le 6\sqrt{2}$ by the three separate CHSH bounds. Complex theory attains $6\sqrt{2}$ using two supplied local Bell preparations. For real Hilbert spaces of unrestricted dimension the published bound for a real-separable unconditional outer marginal is about $7.66$. We use the deliberately weaker value $B_R=7.67$ in calculations that use this literature bound. The two-dimensional result below is independent of it. [Renou et al., Nature 600, 625–629 (2021)](https://doi.org/10.1038/s41586-021-04160-4) · [Weilenmann, Gisin and Sekatski, PRL 135, 180201 (2025), Eq. 2 and Table I](https://doi.org/10.1103/3fv7-p8cs)

**Proposition.** For fixed local binary effects acting on complete real two-dimensional outer Hilbert spaces and arbitrary real conditional states $\rho_b$, the following bound holds at measured Bob probabilities $p_b$.
$$
\mathcal B \le
\max\left(2+4\sqrt{2},\sqrt{192\sum_b p_b^2}\right).
$$
The conditional states may share any correlations across Alice and Charlie. Bob may use any local dimension and any fixed instrument.

For the proof, optimize one binary observable at a time over real symmetric contractions. At an extreme point its eigenvalues are $\pm1$. If one of Alice's extremes is $\pm I$, two CHSH scores are bounded by 2. If a Charlie extreme is $\pm I$, the affected CHSH score is bounded by 2. These cases give the first displayed bound. Otherwise all effects are represented by unit directions in the two-dimensional $Z,X$ plane. Write $a_i$ and $c_{ij,\pm}$ for these directions and $T_b$ for the $2$ by $2$ correlation matrix of the two real axes in $\rho_b$. For unit vectors $u,v$, both local Pauli combinations have norm one, so
$$
|u^T T_b v|\le1,\qquad \|T_b\|_F^2\le 2.
$$
Set $N_i=\sum_b p_b\,s_i(b)T_b^T$ and $v_i=N_i a_i$. The three sign functions and the constant function are orthogonal on the four outcomes. Parseval, including the constant component in the upper bound, gives
$$
\sum_i\|v_i\|^2\le \sum_i\|N_i\|_F^2
                 \le 4\sum_b p_b^2\|T_b\|_F^2
                 \le 8\sum_b p_b^2.
$$
Maximizing over Charlie's unit directions gives a sum of $\|v_i+v_j\|+\|v_i-v_j\|$ over the three pairs. Cauchy–Schwarz bounds it by $2\sqrt{6\sum_i\|v_i\|^2}$, yielding the result. Linearity in each effect extends the bound to contractions that are mixtures of extremes. The same conditional $\rho_b$ is used for each setting. A classical label that changes the effects could act as an additional local system, so the complete receiver condition matters. For example a shared label equal to $b$ can switch the sign choices in an otherwise real two-dimensional strategy with three axes $60^\circ$ apart. That enlarged strategy reaches $3(1+\sqrt3)$ with uniform $b$.

**Empirical comparison.** At uniform $p_b$ the bound is $7.65685425$. It is at most $8.0000$ whenever each $p_b\le 1/3$, since $\sum_b p_b^2\le1/3$. Chen et al. report $\mathcal B=8.09\pm0.01$. Their conditional-state calibration in Fig. 2(f) places all four Bob outcomes near $1/4$, comfortably inside the $1/3$ limit. The rejection applies to the fixed-detector two-real-dimensional model with that Bob marginal. The calibration plot is from the conditional-state run. Applying the bound directly to the scored run needs its Bob marginal or the same fixed-instrument calibration across runs. The bound allows fully correlated source states. This is an empirical check of receiver capacity in a declared model class. [Chen et al., PRL 128, 040403 (2022), Figs. 2 and 3](https://arxiv.org/pdf/2103.08123)

## 2. An exact formation depth for the real alternative

Take a path of $L$ nearest-neighbor links connecting two preparation cells. A circuit layer consists of disjoint two-cell gates and any cell-local operations. The seed is a mixture of states that factorize over cells. It may have a shared classical past. Local ancillary systems are allowed inside each cell. At launch, the only carries into the measurement network are the two cells' outputs and fresh local measurement resources, with Bob permitted the joint measurement on his two inputs. Any pre-shared device quantum states used by either arm must be included in the preparation model. The interaction graph and time bound describe the launch preparation and impose no limit on how long the emitted signals take to reach Bob.

For any depth $D\ge1$, the backward cones of the endpoints can meet only if $L\le2D-1$. After $D-1$ layers of pullback the minimum gap is $L-2(D-1)$. If $L\ge2D$, that gap is at least two edges. The last inverse matching cannot give both cones a common ancestor unless one gate meets both supports or the supports already overlap. Distinct matched gates share no sites. Thus for $D<\lceil(L+1)/2\rceil$ the cones are disjoint. Conditional on each initial product component the source state factors across the cones, so the real unconditional outer marginal is separable. The score is bounded by $B_R$.

The converse uses two levels per path cell for the reference. From the middle edge prepare the real Bell pair $(|00\rangle-|11\rangle)/\sqrt2$, then move the two halves outward using real rotations in the $|10\rangle,|01\rangle$ plane. A fresh zero register at the receiving site makes each $\pi/2$ rotation an exact coherent transfer on the used subspace. The two transfers in each layer have disjoint support. The first layer reaching the endpoints is exactly
$$
D_{\min}=\left\lceil\frac{L+1}{2}\right\rceil.
$$
Once present, the phase reference lets the real strategy attain the complex prediction. In a pulse model with generator norm $J$ per used bond, the initial angle is $\pi/4$ and each transfer has angle $\pi/2$. This gives an explicit continuous-time upper construction with $JT=\pi/4+(D_{\min}-1)\pi/2$. The endpoint Bell preparations themselves take fixed local gates in either model and can be run inside the source cells. The complex arm has no distance-dependent preparation depth in this comparison.

The depth proof also applies on a fixed graph if $L$ is the shortest-path distance using all allowed links. The transfers can follow any shortest path in a gate model with bond selection. For rewiring during a run, the backward cones must use the actual time-ordered contacts.

At the two outer stations use $Z\otimes I$, $X\otimes I$ and $Y\otimes Y_{\rm r}$ as the three Pauli directions on a signal and its phase rebit. The operators are real. The central Bell measurement is already real. On the two reference registers that reach the stations, let
$$
q=\operatorname{tr}(\rho_{\rm r}\,Y_{\rm r}\otimes Y_{\rm r}).
$$
Use two real signal Bell pairs and Charlie's sum and difference axes divided by $\sqrt2$, as in the complex comparator. The $ZX$ score is $2\sqrt2$ and each of the other pair scores is $\sqrt2(1+q)$, so
$$
\mathcal B_{\mathbf R}=2\sqrt2(2+q).
$$
For the aligned real Bell reference $q=1$. In the joint $Y_{\rm r}$ sign sectors, the two equal signs implement the complex apparatus or its conjugate and give the same probabilities. The reference coherences between those sectors drop out of the Born effects. The replay compares all 288 probabilities for all 18 settings and finds maximum difference $2.78\times10^{-17}$. The path search independently checks the minimum depths for $L=1$ through 11. The explicit simulation is a tight construction for the depth threshold. Its $q=0$ score is the score of one particular real strategy, while $B_R$ bounds all admissible real strategies below the threshold.

## 3. Bounded continuous interactions and an imperfect seed

For $L\ge3$, cut a middle bond between vertices that lie strictly inside the path. Let $\ell_-=\lfloor(L-1)/2\rfloor$ and $\ell_+=L-1-\ell_-$ be the uncut lengths on the two sides. The launch environments have real local tensor factors. In units with the generator in inverse time, let the full reversible evolution be generated by a sum of one-cell and neighboring two-cell skew terms. The operator norm of every full two-cell term is at most $J$ throughout the window $T$. The one-cell terms can be removed in a local interaction picture. The comparison allows time-dependent terms. The generator bound includes all degrees of freedom in the proposed real competitor. If the physical graph includes extra connections, they must be included in the cut estimate.

Write $D(\rho,\sigma)=\|\rho-\sigma\|_1/2$, and let $\epsilon_0$ bound the initial distance to the real-separable set across the two halves. Cut evolution is a product of the two half evolutions and therefore leaves the reduced launch state within $\epsilon_0$ of real separability by contractivity. For the drift due to the omitted bond, define $W_\ell$ as the $\ell$-site path adjacency matrix with a unit diagonal. A dimension-independent bound is
$$
\delta_{\rm cut}(L,JT)
=\frac12\sum_{\nu\in\{-,+\}}
 \sum_{n=1}^{\infty}(W_{\ell_\nu}^{\,n-1})_{1,\ell_\nu}
 \frac{(2JT)^{n+1}}{(n+1)!}.
$$

To derive it, compare the full and cut Heisenberg evolutions on an arbitrary norm-one Hermitian contraction $O$ supported on the union of the two source cells. Duhamel bounds the norm difference by the time integral of the commutator of the omitted generator with the cut-evolved $O$. The usual Lieb–Robinson commutator recursion sums ordered sequences of overlapping bonds. The first bond meets a launch cell and the last meets an endpoint of the omitted bond. In cut evolution such a walk stays in one half. The number of length-$n$ walks in that half is $(W_\ell^{n-1})_{1\ell}$. A commutator contributes a factor of 2 for each integration step and the cut bond norm contributes $J$. Dividing by two for trace-distance duality and integrating gives the series displayed above. The use of an arbitrary joint $O$ is what yields a trace-distance bound for the two complete cells. Complexifying the real skew generator for this norm argument leaves the reversible dynamics and norm unchanged. [Nachtergaele, Ogata and Sims, Propagation of Correlations in Quantum Lattice Systems (2006), Eqs. 2.6–2.12](https://arxiv.org/abs/math-ph/0603064)

The Bell operator for the full measurements has norm at most $6\sqrt2$, including Bob's outcome. Consequently
$$
\boxed{
\mathcal B_{\mathbf R}\le
\min\!\left\{6\sqrt2,\ B_R+12\sqrt2\,\big[\epsilon_0+\delta_{\rm cut}(L,JT)\big]\right\}.
}
$$
The bound can be inverted to lower-bound the shared initial correlation required by a measured score. This result connects the algebraic real-source restriction to a bounded preparation history. The replay uses an exact rational series with an upper remainder bounded by a positive geometric tail. The walk entry is at most $3^{n-1}$, which suffices for the remainder.

On a formed graph with several bonds crossing the cut, Duhamel sums one contribution for each crossed bond. The same commutator recursion uses walks on the overlapping uncut bonds inside each half. In particular, for maximum vertex degree $\Delta$ and common bound $J$, the first bond has at most $2\Delta$ choices and each later bond at most $2\Delta-1$. If every omitted bond is at least graph distance $d\ge1$ from the two source cells, this gives the more conservative bound
$$
\delta_{\rm cut}\le \frac{|\mathrm{cut}|\Delta}{(2\Delta-1)^2}
\sum_{m\ge d+1}\frac{[2(2\Delta-1)JT]^m}{m!}.
$$

| Links $L$ | $JT$ | Bound on cut drift | Real score cap at $\epsilon_0=0$ |
|---:|---:|---:|---:|
| 9 | 0.5 | 0.01780684 | 7.972192 |
| 17 | 1 | 0.00939572 | 7.829451 |
| 21 | 1 | 0.00035226 | 7.675978 |
| 33 | 2 | 0.00360532 | 7.731185 |

A prospective benchmark uses $L=17$, $JT\le1$ and an independently certified $\epsilon_0\le0.01$. The resulting cap is $7.999157$ with conservative rounding. The reported score scale makes a lower confidence bound above $8.06$ a concrete target. Those path and seed calibrations belong to the proposed experiment. The historical chip run is an external benchmark for achievable score precision.

One way of calibrating the condition in a finite physical model is to independently check a rank-one reset on the complete degrees of either half. If known local rank-one reset projectors $P_j$ in one half have measured failure probabilities $f_j$, their product succeeds with probability at least $1-\sum_j f_j$. Its projected state is a product across the cut. Purifying before projection proves $\epsilon_0\le\sqrt{\sum_j f_j}$. For the $\epsilon_0\le0.01$ benchmark this asks for $\sum_j f_j\le10^{-4}$ under that calibration. A reset measurement restricted to visible signal levels leaves the preparation of additional phase registers open.

## 4. A surviving real world and its held-out prediction

The state $\rho_{\rm r}(q)=(I+qY\otimes Y)/4$ is real and positive for $|q|\le1$. Every product of real local effects has the same expectation as at $q=0$, including independent exhaustive real single-register measurements. Its real distance to separability is exactly $|q|/2$. The product of maximally mixed states attains that distance. For the lower bound, $Y\otimes Y$ has norm one and expectation zero in every real-separable state. Nonzero $q$ is therefore an example of a physically consequential joint distinction that is invisible in separate diagnostics.

An open real reference chain with energy observable $H_{\rm ref}=-J_{\rm r}\sum_iY_iY_{i+1}$ can supply the reference in its two-dimensional ground sector. Each term of this energy observable is a real symmetric two-cell matrix. In the ground-sector mixture, the relative alignment of any two cells is one. The state is an allowed shared initial condition of a local model. This explicit rival explains why observable independence and locality alone leave the composition question open. Results on real simulation with shared phase structure give the same caveat for arbitrary finite sequential protocols. [Hoffreumon and Woods, arXiv:2603.19208 (2026 preprint)](https://arxiv.org/abs/2603.19208) · [Weilenmann, Gisin and Sekatski, sections V–VI](https://arxiv.org/abs/2502.20102)

In the specified Gibbs state of the open chain at inverse temperature $\beta$, the $Y$-basis bond signs are independent with mean $\tanh(\beta J_{\rm r})$. Hence $q(L)=\tanh(\beta J_{\rm r})^L$. If the conventional signals have independently calibrated depolarizing visibilities $v_A,v_C$, all three score components acquire the common factor $v_Av_C$. The observable $q(L)=\mathcal B/\mathcal B_{ZX}-2$ cancels it in this model. A matched complex arm gives $q=1$ at all separations under these controls. The finite-temperature real medium gives the held-out law
$$
q(2L)=q(L)^2.
$$
With ideal signal controls, an illustrative baseline score of $8.09$ would give $7.749960$ at $2L$ and $7.205805$ at $4L$ in this particular reference medium. Those numbers use the published score only as a scale example. The held-out arm for an actual test uses the measured component ratio and independently matched signal channels. The calculation tests the specified medium. The perfectly aligned real ground-sector reference remains an exact match.

## Status and reproduction

Keep the complex working law in the finite launch regime. The two-dimensional real alternative makes an empirically inadequate prediction under the published fixed-detector and Bob-calibration conditions. For a real alternative that includes additional registers, the formation bound and the dilution of alignment give two distinguishable, quantitatively defined regimes. For the former, test the pre-launch seed and interaction budget. For the latter, test the same two source and detector arms at a changed separation while keeping the calibrated signal process fixed. A successful discriminator of that kind meets the S2 condition for reopening a foundational test. The universally shared initial reference remains an admissible counterexample, and the derivations of the microscopic metric, gravity and general law selection retain their prior status.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B replay.py --output replayed.json` using Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The replay checks the real and complex Born distributions, exhaustive causal reach, trace-distance control for overlapping continuous generators, the exact reference transfer expression, and the receiver inequality. The archived replay was reproduced byte for byte. A separate 80-digit matrix exponential calculation checked the four tabulated continuous bounds. [Replay](replay.py) · [Numerical results](results.json)

