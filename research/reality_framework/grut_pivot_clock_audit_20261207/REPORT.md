# Clock closure in the GRUT-RAI capacity-conserving graph law

7 December 2026 · TestingGRUT PR #35 · Foundational verdict B/C

The archived degree-two graph-switch law fails two independent clock tests even with a calibrated ring supplied. Its native particle clock gives different coefficients for different smooth probes in the same ring. A local rest-energy term, invisible in uniform evolution, can recover the unit coefficient at leading nonrelativistic order. The active graph sector also produces a nonzero bracket between smooth clocks in disjoint regions, where every multiplicative deformation of a local spatial shift gives zero. The latter result survives the rest-energy control. In the fixed-kinetic continuum scaling, suppressing it by uniformly reducing switch rates freezes the bounded normalized bond records tested as metric sources. Restricting individual switches by occupied-path distances removes the sampled distant bracket and retains local rewiring.

The exact finite calculation uses the native GRUT-RAI graph plus particle law at uniform lapse. The assignment of local lapses is a proposed clock dictionary, and the ring geometry is supplied for calibration. The results apply to that dictionary, the tested records and the specified limit. Other microscopic laws, state sectors and physical clock constructions remain open.

## The calibrated comparison

Let $G$ be a graph accessible from the labelled $n$-cycle by degree-preserving exchanges of two disjoint edges. The same elementary switch takes distinct vertices $(a,b),(c,d)$ to $(a,c),(b,d)$ or $(a,d),(b,c)$, when the proposed edges are absent. The Hilbert space has graph and single-particle labels. In units $\hbar=1$, the archived Hamiltonian is a graph-switch Laplacian of rate $\gamma$ plus a particle Laplacian $J L_G$ in each graph. Both rates equal one in the eight-site archived control. The replay independently builds all 3,507 reachable graph configurations and all 28,056 graph–particle states. With the pinned source supplied, the uniform-lapse operator matches it entry for entry. [GRUT-RAI conserved capacity implementation at e07acb8](https://github.com/ryangrvr/GRUT-RAI/blob/e07acb805f8b953eca0ac3ceb3f28d4f99e22113/program/relational_capacity_20261130/relational_capacity.py)

Allow the clock smearing $N$ to weight a bond Laplacian by $(N_i+N_j)/2$ and a switch Laplacian by the mean at its four endpoints. These weights already account for the Laplacian diagonals. Within the class of linear, spectator-independent weights symmetric under endpoint relabeling and reversal, the arithmetic means follow from a unit constant lapse. The unordered switch transition treats the four endpoints equally. This defines $H[N]=R_N\otimes I+T_N$ with $T_N$ block diagonal in $G$. Arbitrary local changes of physical clock are an additional hypothesis. Weighting the native energy terms gives prospective generators whose suitability can be checked before building those clocks.

Take $C(N,M)=[H[N],H[M]]/i$ and $w_j=N\partial_jM-M\partial_jN$. An independently calibrated ruler and spatial shift give $D[q^{ij}w_j]$. In the circle tests the ruler is the record of successive sites of the prepared cycle with its assigned circumference, and the shift is calibrated by translation of the particle amplitude in that chart. Neither is inferred from $C$. After choosing fixed time and length units, assess both parts of the target,

$$
C(N,M)=D[\beta\,q^{ij}w_j]+\epsilon(N,M).
$$

A coefficient inferred from a nonzero shift must transfer to other probes of the same background. An error on a test with $w=0$ is independent of every such coefficient. This audit uses matrix elements between explicit prepared states and measured particle outputs. It includes one receiver who only needs to resolve a broad matter-arrival interval. It does not implement the other constraint brackets or the Jacobi tests needed to certify anomaly-free covariance. A positive constant $\beta$ can change with lapse normalization. A sign change can indicate a change of signature in a complete effective theory with a reconstructed positive spatial tensor and consistent evolution. Neither a probe-dependent ratio nor a residual with a vanishing reference shift determines signature by itself. [Hypersurface-deformation algebroids and changes of variables](https://arxiv.org/abs/1610.08355) · [Covariance and the role of the full constraints](https://arxiv.org/abs/2410.18807)

## Same graph, different bracket coefficients

Projection onto the prepared graph does not make the calculation one of static evolution. The two clock operations still act on the whole space, including intermediate graphs. Yet within the original graph block the full commutator is exactly the particle commutator. $[R_N,R_M]$ has zero diagonal because both graph matrices are symmetric. The mixed terms have zero original-graph block since $T_N,T_M$ are graph diagonal and each diagonal entry of $R_N,R_M$ is a scalar in the particle labels. Thus

$$
P_G[H[N],H[M]]P_G=[T_N(G),T_M(G)] .
$$

On the ring with angular circumference $2\pi$ and spacing $h=2\pi/n$, use $N=1$, $M=e^{iqx}$ with $q=1$. Real and imaginary parts give two physical smearing tests. The particle has $E(k)=4J\sin^2(kh/2)$. Summing the weighted bond Laplacians gives

$$
\langle k+q|T_M|k\rangle
=4J\cos(qh/2)\sin(kh/2)\sin((k+q)h/2).
$$

The independently calibrated shift on amplitudes is $D[v]=-\{v,P\}/2$ with $P|k\rangle=k|k\rangle$. Its sign matches the classical generator that acts on a scalar by $v\partial_x$. It gives $-i q(2k+q)/2$ between the two chosen Fourier modes. Their ratio in the clock commutator is

$$
\beta_{k,q}
=\frac{[E(k+q)-E(k)]\langle k+q|T_M|k\rangle}{q(2k+q)/2}.
$$

With unit microscopic rates, $\beta_{k,q}$ tends to zero when the wavelength spans more sites. With independently fixed low-momentum continuum kinetic coefficient $Jh^2=1$, it tends to $2k(k+q)$. The calibration $k=2$ and held-out test $k=4$ give 12 and 40 in that limit. Even a spatially varying multiplier fixed for the comparison contributes the same spatial mean to both these matrix elements, since both transfers have the same momentum difference $q$. Rescaling the clocks to set the first ratio to unity leaves the other at $10/3$. The best shared factor, scoring absolute deviation divided by each test's own reading, still misses by at least $7/13$. This is the momentum dependence of the particle's $k^2$ law.

For comparison, apply the same smearing to a healthy canonical scalar wave with centered spatial derivative. Pairing $\pi$ with the discrete gradient gives a bracket ratio $[\sin((k+q)h)-\sin(kh)]/(qh)$. Both readings converge to unity with the supplied ring and the usual scalar wave law. The wave is a calibration control. It changes the microscopic matter dynamics.

| Readout | Mode $2\to3$, at $n=512$ | Mode $4\to5$, at $n=512$ | Limit |
|---|---:|---:|---|
| Native particle, fixed microscopic rate | $2.7208614\times 10^{-7}$ | $9.0647582\times 10^{-7}$ | $0$ and $0$ |
| Particle, fixed continuum kinetic rate | 11.996838 | 39.968385 | $12$ and $40$ |
| Canonical scalar wave control | 0.999523 | 0.998469 | $1$ and $1$ |

Uniform transport does not calibrate local rest energy. Replace $T_N$ by $T_N+m\,\mathrm{diag}(N_x)$ for the particle. At $N=1$ the extra term is a constant on the whole one-particle sector, so every uniform-time transition probability is identical at the same $J$. For nonuniform $N$ this is an extra physical lapse coupling. With the usual nonrelativistic normalization $Jh^2=1/(2m)$, the continuum ratio becomes $1+k(k+q)/(2m^2)$. For $m=32$ the two $n=512$ readings are near one, with the remaining terms of order $(k/m)^2$ from the truncated matter law. This explains why nonrelativistic dispersion by itself cannot exclude a leading clock algebra. A microscopic account must fix which energy couples to the clocks. Neither an arbitrary shift of the global phase nor the particle's dispersion calibrates that local coupling.

There is also a control without a conditional ring record. Project the graph onto the equal-amplitude graph-Laplacian ground state before comparing matter. The reachable host ensemble is invariant under every vertex permutation. An adjacent exchange of two vertices on the cycle can be achieved with one switch of the two outer bonds, and compositions of these exchanges generate every labelled ring. Permutations preserve the switch relation. The degree constraint therefore gives mean bond occupancy $2/(n-1)$ for every pair. The exact compressed particle operator is $[2Jn/(n-1)](I-|u\rangle\langle u|)$ for the uniform particle vector $u$. It has a flat degenerate nonuniform band in fixed vertex records. This statement is about the compression, not the full excitation spectrum. A geometry conditioned on accessed graph records is a different experiment.

## Distant clock updates give a residual at zero expected shift

In the eight-site replay use $N$ at site 1 only and $M$ on sites 4 and 5. A particle starts at site 0 on the prepared ring. The target graph has replaced $(0,1),(4,5)$ by $(0,4),(1,5)$ and the particle is at 4. For the standard order loop of four unitary operations with duration $\delta$, the exact target bracket is $-1/8$ before the factor $1/i$. The target probability is $\delta^4/64+o(\delta^4)$. The replay gets $P/\delta^4=0.0156249873250$ at $\delta=0.0005$, approaching $1/64$. This is an actual finite-Hamiltonian loop comparison with declared controls. Opposite-order phases would require a coherent comparison to read their sign. The nonzero probability suffices for the null-shift test.

The effect persists in the leading commutator for spatially smooth, disjoint lapses. On the same ring write $s=x/(2\pi)$. Smoothly support $N$ in a neighborhood of $s\in(1/8,1/4)$ and set it to $s$ there and at its right neighbors. Support $M$ in a separate region and set it to one on $s\in[5/8,3/4)$ and at their right neighbors. The declared profiles are continuously twice differentiable. Their supports never overlap, so $w=0$. Let the particle be a smooth unit-normalized packet $\psi_x$ in the first interval. For every source $x$ in its support and receiver $y$ in the other interval, select the switch that removes $(x,u),(y,v)$ and inserts $(x,y),(u,v)$, with $u=x+1,v=y+1$ in site indices. For $n$ divisible by 32 these are legal distinct final graphs.

The graph-only commutator cannot move the particle. The matter-only commutator cannot change graphs. Subtracting the two mixed paths gives the amplitude

$$
\langle G',y|[H[N],H[M]]|G,\psi\rangle
=\frac{\gamma J}{8}(N_xM_v-N_uM_y)\psi_x
=-\frac{\gamma J}{8n}\psi_x .
$$

The graph change separates the selected outcomes into orthogonal branches. No cancellation is possible by ignoring the final graph. Measuring only whether the particle arrived in the whole second interval retains their summed probability. With $n/8$ receiver sites, the norm of these components is

$$
\epsilon_{\mathrm{far}}
\ge \frac{\gamma J}{8\sqrt{8n}} .
$$

The rest-energy addition is independent of graph, so it commutes with the switch terms. Its commutator with other particle terms preserves the graph and cannot change the selected amplitudes. The exact live replay confirms the same target bracket with the added local term at the original hopping rate. Using $Jh^2=1/(2m)$ multiplies the later scaling bound by a constant at fixed $m$. Here the bound concerns the infinitesimal generator comparison, with the pulse duration limit taken first. It applies to the stated accessible initial preparation and receiver. A simultaneous many-site limit of finite-duration operational clocks or a low-energy projection with a different preparation needs its own uniform error analysis.

## Suppressing the error while retaining graph response

At fixed circumference and $Jh^2=1$, the same lower bound grows as $\gamma_n n^{3/2}/[8\sqrt 8(2\pi)^2]$. Vanishing requires $\gamma_n n^{3/2}\to0$ for the uniform switch rate. This constraint is independent of $\beta$.

Now consider a bounded normalized diagonal link record $F(G)=n^{-1}\sum_{e\in G} f(e)$ with $0\le f(e)\le1$. Such records include normalized fractions of bonds resolved in declared ruler regions. One switch changes $F$ by at most $2/n$. Each graph has $n$ bonds with at most $n(n-1)$ directed outgoing switches. The full particle term commutes with $F$. A row-sum bound on the graph commutator therefore gives

$$
\left|\frac{d}{dt}\langle F\rangle\right|
\le \|[H,F]\|\le 2\gamma_n(n-1) .
$$

This bound holds for every joint graph–matter state. Two preparations with the same initial graph record and different matter loads can differ in this graph observable at time $t$ by at most $4\gamma_n(n-1)|t|$. Taking $\gamma_n n^{3/2}\to0$ thus also removes finite-time backreaction in this bounded diagonal geometry record. The microscopic graph affects the particle through its bond terms. The reverse graph response on these records vanishes in the scaled limit that suppresses the distant clock error. This statement does not bound singularly rescaled observables or coherences of a different metric dictionary.

| Uniform exchange choice | Distant error lower bound | Bound on the normalized graph-record change rate |
|---|---:|---:|
| $\gamma_n=1$ | grows as $n^{3/2}$ | $2(n-1)$ |
| $\gamma_n=1/n$ | grows as $\sqrt n$ | approaches $2$ |
| $\gamma_n=n^{-3/2}$ | approaches a nonzero constant | goes to zero as $n^{-1/2}$ |
| $\gamma_n=n^{-2}$ | decreases as $n^{-1/2}$ | goes to zero as $n^{-1}$ |

As a separate control, use the graph's own occupied-path distances to permit a switch only when all endpoints are within distance three of one another in both the old and new graph. The symmetric rule retains eight switches from the prepared eight-cycle. The site-four residual is zero in the same null-shift comparison. The graph-conditioned particle coefficient is unchanged at $0.942809041582$ for the finite $1\to2$ transition, and the projected-band obstruction still applies. The control removes one direct nonlocal path in the audit. It leaves the coarse-grained matter and gauge derivations open. The degree-two host alone also has at most $1+2r$ sites in an intrinsic graph ball of radius $r$.

## Scope of the continuum clock result

The conditional derivation in the preceding packet recovers a minimal Lorentzian Einstein generator. It assumes one dynamical spatial tensor, canonical local fields, the two-derivative quadratic class and healthy propagating clocks. The archived scalar–Gauss–Bonnet action introduces scalar and curvature interactions outside that class. Covariance of its declared effective action is compatible with the spacetime gauge algebra within its regime. The bimetric theory instead has two tensors and a common coordinate gauge group, together with constraints specific to that model. Its archived stability failures remain. Passing a clock-algebra comparison cannot choose either added field sector or repair its dynamical failures. [Clock derivation at fc0d745](https://github.com/ryangrvr/TestingGRUT/blob/fc0d74500bf36d2ea2e882880daa4bc6e7dde5f0/research/reality_framework/grut_internal_clock_closure_20261207/REPORT.md) · [Bimetric first-class and additional constraints](https://arxiv.org/abs/1802.07267)

For the matched expanding continuum comparison, the original modified pulse is strictly subluminal to the metric cone in the tested regime. Its proper arrival is $2.035204279146$ against $2$ for the metric ray. The emission time was $1$. The elapsed-time difference is $0.035204279146$ or 3.520428% of the metric transit time. A ratio of coordinate time labels that retains the emission offset is not a physical speed comparison. The local longitudinal squared speed at emission is $7/10$ and later tends to unity.

An additional control makes the scope of the metric ceiling explicit. Reverse the coefficient of the matched higher kinetic operator from $\eta=8$ to $\eta=-8$, keeping the exact background, full stress and constraint algebra. At $t\ge1$ both time and spatial kinetic coefficients remain positive in the stated test. This gives squared speeds $4/3$ across and $3/2$ along the winding at emission. The ray arrives at $1.959533677631$ on the same history. The subluminal and superluminal controls share the gauge algebra on their common Cauchy domain. This is a local effective characteristic test, with no assumed ultraviolet completion. In the quadratic branch the shared tensor fixes the metric speed. In the wider matter class a common causal ceiling requires an additional dynamical or empirical restriction. The speed shift in this control is due to the matter kinetic law while deformation $\beta$ of the slicing algebra is one.

## Verdict and replay

| Gate | Outcome |
|---|---|
| Native uniform-lapse matrix matches the pinned GRUT-RAI capacity-two switch law | Pass, entry-by-entry at eight sites |
| One coefficient transfers between independent long-wave probes of the prepared graph for the native clock | Fail, ratio $10/3$ in the fixed-kinetic continuum limit |
| Standard local rest-energy assignment fixes the leading nonrelativistic matter coefficient | Pass at leading order with the supplied mass and lapse coupling. The distant bracket is unchanged. |
| Vanishing residual between disjoint smooth clocks with active switches | Fail at native rate and at $\gamma_n=1/n$ in that limit |
| Uniform-rate repair also retains stress-driven bounded diagonal graph response | Fail, the clock-error condition forces every declared rate bound for these records to zero |
| Intrinsic range restriction addresses the tested distant response | Pass on the finite null-shift test, with the particle scaling failure intact |
| Autonomous emergence of a shared spatial tensor and stress geometry | Open outside the audited dictionary and model. **B/C retained.** |

The archived law fails even with the spatial chart supplied, so adopting it unchanged cannot establish the proposed microscopic bridge on this record class. The results distinguish two requirements for any replacement. The law must suppress the distant part of the clock bracket while retaining active geometric response, and it must yield a common calibrated first-order shift across independent long-wave probes. Matching either separately will not establish the other.

Run with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0 from the repository root.

```sh
python research/reality_framework/grut_pivot_clock_audit_20261207/pivot_clock_audit.py \
  --output research/reality_framework/grut_pivot_clock_audit_20261207/results.json
python -m unittest discover -s research/reality_framework/grut_pivot_clock_audit_20261207 -v
```

The optional argument `--rai-source` accepts the pinned `relational_capacity.py` and verifies its Git blob followed by the matrix comparison. [Exact finite control and scaling values](results.json) · [Executable audit](pivot_clock_audit.py) · [Regression checks](test_pivot_clock_audit.py)
