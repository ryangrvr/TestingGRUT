# Continuous coframe, cubic retention and parallel seam selection

19 December 2026. This audit follows the [live CP-12 shear and survival results](../live_graph_survival/REPORT.md). It tests a supplied continuous coframe on a cubic chart, sharpens the survival bound in the unmodified native swap law, and uses a common gain for finite-time growth and all-time off-critical suppression. Each statement below gives the domain in which it was obtained.

| Test | Outcome | Premises |
|---|---|---|
| Continuous coframe | Two transverse-traceless modes at every nonzero lattice momentum, energy-weighted residue $0.294117647$ per polarization and reciprocal linearized stress coupling in a loaded replay | Independent continuous pairs, local rotation reduction, supplied linear clock constraints and common metric coupling |
| Cubic retention | Exact-adjacency time grows as $\sqrt N$. Bulk-retention bounds extend to $\sqrt N\log N$. The $64^3$ box has a 99% bound for retaining at least 99% of its original plaquettes at time 6,831.50 | One prepared adjacency, fixed native rewiring rate, arbitrary coupled matter and electric state |
| Parallel seam growth | 15 grid points support fast 3D percolation with an all-time subcritical bound in 2D and 4D at 99% simultaneous sampling confidence | Independent seam histories on supplied nearest-neighbor charts, finite-clock coupling bound and continued local resources |

## 1. An independent coframe carries the tensor

### Canonical variables and the two-derivative law

Let $E^a_i$ be an invertible coframe of fixed orientation at a cubic cell, with canonical conjugate $\Pi_a^i$. The metric is $q=E^T E$. On the internal rotation constraint, $\Pi E^T$ is symmetric and there is a symmetric $p$ with $\Pi=2 E p$. The canonical one-form there is exactly $\Pi:dE=p:dq$. Pointwise rotations of the internal frame leave the metric invariant. Two hundred independent triads and variations give a maximum canonical and rotation-constraint defect of $3.6\times10^{-15}$. This reduces nine coframe pairs to six metric pairs before imposing any clock constraints.

The vacuum replay expands around $E=1$ and uses $h=q-1$. Store $h_{ij}$ and $p^{ij}$ on the staggered spatial slots with offsets $(\hat i+\hat j)/2$. Half-step differences move between the complementary grids. In a dephased Fourier basis their commuting symbols are $i\widehat k_i=2i\sin(k_i/2)$, with unit lattice spacing. In particular the stencil has no additional zero at the zone edge. The diagonal slots are integer sites with their coordinate labels shifted. The torsion combination fixed by local antisymmetric-frame redundancy in the [earlier calculation](../reversible_ruler/REPORT.md#2-what-contributes-an-independent-spin-2-mode) gives the integrated quadratic potential $Ic_T^2 h:G^{(1)}(h)$, with each derivative replaced by its staggered counterpart. At nonzero wave number, $G^{(1)}$ is the linear spatial Einstein tensor and acts on TT tensors by multiplication by $\widehat k^2/2$.

The time and spatial constraints are supplied explicitly. For a nonzero $\widehat k$ their linear parts are
$$
 C=\widehat k^2\operatorname{tr}h-\widehat k_i\widehat k_j h_{ij},\qquad
 C_i=p_{ij}\widehat k_j .
$$
Use the DeWitt kinetic form
$$
 H_p=\frac{1}{2I}\left(p:p-\frac12(\operatorname{tr}p)^2\right).
$$
The four constraints are first class and preserved by the quadratic Hamiltonian. Omitting the trace correction leaves a residual proportional to $\widehat k^2\operatorname{tr}p$ in the scalar constraint's evolution. Rotation redundancy by itself addresses the antisymmetric coframe, and these four further constraints are essential to the two-polarization count. On the physical TT plane the kinetic term is positive with local inertia $I$. The supplied gravity normalization in this replay is $I=1.7$ and the stiffness is set to $c_T=1$ in the chosen time units. Homogeneous vacuum shape has zero restoring term. On a torus the exactly uniform shape moduli have their own global constraints and are distinct from the nonzero-momentum TT counting.

The reduced Hamiltonian gives
$$
 \omega^2=c_T^2\widehat k^2,\qquad
 \int_0^\infty\omega\,S_{hh}(k,\omega)\,d\omega=\frac1{2I}.
$$
The second equality is the energy-weighted spectral sum for a unit-normalized TT coordinate. Equivalently it is one half the coordinate's double commutator with the Hamiltonian in units with $\hbar=1$. The following are spectral calculations in the full vacuum quadratic stencil on each box.

| Side | Nonzero momenta scored | TT polarizations at each | Lowest frequency | Lowest $\omega^2/(c_T^2k^2)$ | Energy-weighted sum |
|---:|---:|---:|---:|---:|---:|
| 4 | 63 | 2 | 1.414214 | 0.810569 | 0.294118 |
| 8 | 511 | 2 | 0.765367 | 0.949641 | 0.294118 |
| 16 | 4,095 | 2 | 0.390181 | 0.987215 | 0.294118 |

The exact lattice-dispersion relative discrepancy is below $1.1\times10^{-15}$, and the first-class bracket and preservation checks are below $7\times10^{-15}$. This realizes a finite-weight coframe branch on the given support. The independent canonical pair and its time constraints are physical additions relative to binary-occupation CP-12.

### Tested reciprocity for matter and flux

The matter arm starts from the pinned two-leg incidence $D_U$ on an existing gauge support. $U$ transports each endpoint difference into a common cell frame. In a common through-flux phase chart its flat one-particle block is
$$
 H_1=\begin{pmatrix}2M&J D_U^\dagger\\J D_U&0\end{pmatrix}.
$$
The pinned calculation uses the actual signed incidence on the $4^3$ torus. The squared incidence norm on each probe agrees with $\widehat k^2$. The geometric extension replaces the incidence by $q^{-1/2}D_U$ in the directed-port frame. Its off-diagonal entries mix link differences at a common corner. These are additional gauge-covariant geometric hopping couplings, reducing to the native incidence at $q=1$. A purely axial rescaling of the native legs gives zero linear response to cross shear. For constant $q$, the upper eigenenergy responds as $M+\sqrt{M^2+J^2 d^\dagger q^{-1}d}$ with forward-port symbol $d_i=e^{ik_i}-1$.

In the Gaussian gauge arm the densitized electric and magnetic fluxes use the same Hodge tensor $q/\sqrt{\det q}$,
$$
 H_\gamma=\tfrac12\sum_x\big[\alpha E^T(q/\sqrt{\det q})E+
                             \beta B^T(q/\sqrt{\det q})B\big].
$$
The sampled normalizations are $\alpha=1.25$ and $\beta=0.8$, so the flat photon speed matches the chosen $c_T$. In a homogeneous metric its two physical frequencies obey $\omega_\gamma^2=\alpha\beta\,\widehat k_i q^{ij}\widehat k_j$. This tests the Gaussian flux theory, with compact nonperturbative dynamics outside this replay.

At fixed canonical matter amplitudes and fluxes the reciprocal force in both sectors is the variation against the same $\delta q_{ij}$. With the stress convention $T^{ij}=-2\,\delta H/\delta q_{ij}$ at flat volume, the sourced TT equation adds $T_{\rm TT}/2$ to $\dot p_{\rm TT}$. I computed the stress coefficients independently from the flat matter band and the Gaussian field amplitudes, then varied the actual energy and spectral matrices. Nonzero plus and cross probes on all three box sizes agree with the independent variations to absolute error below $6.8\times10^{-10}$. An equally rotation-invariant control in which the matter metric responds 1.25 times as strongly has the same unstrained dispersion and a different linear stress residue. It demonstrates the need for the common coupling premise.

The live reciprocity check evolves one nonzero TT mode with the matter band and Gaussian flux oscillators in the same Hamiltonian. The Peierls phase of the matter calibration is held fixed to isolate geometric coupling. The TT field, the matter states at the chosen transverse momentum and all active longitudinal Fourier channels, and the transverse Gaussian electric and magnetic amplitudes exchange energy through $q$. The table gives the initial force on the canonical mode from each material sector, measured separately.

| TT polarization | Matter force | Gauge force | Virtual-work error | Maximum energy drift |
|---|---:|---:|---:|---:|
| Plus | 0.002649383 | −0.000204884 | $7.45\times10^{-13}$ | $2.26\times10^{-11}$ |
| Cross | 0.004835538 | 0.001265721 | $3.19\times10^{-13}$ | $2.26\times10^{-11}$ |

The short-time displacements give the stress-predicted accelerations within about $10^{-5}$ relative. The combined energy check is for this constrained TT model. A full matter-sourced constraint algebra and a native derivation of the common metric, the gravitational normalization and the corner couplings remain separate questions.

There is a useful qualification on uniform shifts when loads are present. Put $q=\exp(s S_\times)$ for volume-preserving cross shear on a torus, and hold a magnetic winding flux of density 0.37 fixed. For an $x$-directed flux, the gauge shape energy contains $\beta B_x^2\cosh(s/\sqrt2)/2$ per unit volume, giving positive curvature 0.02738 at zero shear. The same $z$-directed flux gives zero. The uniform vacuum mode is unpinned. A fixed material load can have a static response to a change of global shape. The held-torus curvature does not establish the propagating spectrum on a self-consistent gravitational background. [Coframe, virtual work and energy replay](continuous_coframe_results.json)

## 2. Separate exact adjacency from cubic bulk retention

Prepare one adjacency and allow all the CP-12 matter, flux and rewiring terms to evolve. For $N=L^3$, $Q=3N$, $S=\binom N2$ and fixed $\gamma=0.1$, the native off-diagonal norm out of that adjacency is at most $\eta=\gamma\sqrt{Q(S-Q)}/S$. Prior work gave $\Pr(R\ge1)\le\sin^2(\eta t)$ up to $\eta t=\pi/2$ and $\mathbb E R\le\sinh^2(\eta t)$, where $R$ counts missing original links. Each missed original link can spoil at most four of the $3N$ original squares. Thus the expected missing-square fraction is at most $4\sinh^2(\eta t)/(3N)$.

There is a stronger tail estimate. Write $F(s,t)=\mathbb E e^{sR}$ for $s>0$. The exact radial block norm is bounded by $(r+1)\eta$ between layers $r,r+1$. Bounding the off-diagonal contribution to $\partial_t F$ and applying the arithmetic-geometric mean inequality gives
$$
 \partial_t F\le 2\eta\sinh(s/2)\,[F+2\partial_s F].
$$
Along its comparison characteristics $d s/d t=-4\eta\sinh(s/2)$, so $u=\tanh(s/4)$ decays as $e^{-2\eta t}$. Taking initial $u=\tfrac12$ and $F(s,0)=1$, integration gives the all-state estimate
$$
 \Pr(R\ge r)\le
 3\exp\!\left[-4(r+\tfrac12)\operatorname{atanh}\!\big(\tfrac12 e^{-2\eta t}\big)\right].
$$
One can take the minimum with the mean bound. At a prescribed macroscopic defect fraction the upper tail is exponentially small in the radial distance times $e^{-2\eta t}$. These bounds depend on coherent unitary propagation and the native normalization over $S$ possible links.

| Side | Exact adjacency at least 99% through | Mean intact plaquette density at least 99% through | At most 1% chance of losing at least 1% of plaquettes through |
|---:|---:|---:|---:|
| 8 | 9.30 | 132.32 | 22.69 |
| 16 | 26.19 | 631.02 | 314.08 |
| 32 | 74.03 | 2,547.07 | 1,647.89 |
| 64 | 209.38 | 9,375.14 | 6,831.50 |

Times are in native model units. Each bound concerns a snapshot at any time up to the stated time. It makes no assumption of continuous monitoring or a hard energetic barrier. The exact-adjacency bound grows as $\sqrt N$. The local bulk-density bounds grow as $\sqrt N\log N$. A product control of independent local switches at a fixed per-site rate has exact retention $\cos^{2N}(\gamma t)$ and an exact-adjacency 99% time of order $N^{-1/2}$. That control shows why a physical extensive defect count cannot be inferred by multiplying $\gamma$ by the global number of records in the native coherent model.

### Block nucleation and an independent neutral replay

A 64-vertex hypercube block with one missing port edge has 235 squares. Any 64 vertices of the cubic torus can contain at most 192 original squares. One newly present block edge can account for at most five such squares, so a complete block requires at least nine new edges, uniformly over its placement. The expected density of vertices covered by vertex-disjoint completed blocks is bounded by $64\mathbb E R/(9N)$. For an early bound on the chance that even a single block occurs, remove the within-layer Hamiltonians in an interaction picture. The vector of layer amplitudes is dominated by the positive nearest-layer generator with couplings $(r+1)\eta$. Starting in layer zero the positive solution has amplitudes $\sec(\eta t)\tan^r(\eta t)$. For $|\tan(\eta t)|<1$ its squared tail bounds the exact radial probability. At the $64^3$ exact-graph 99% time, the probability bound for reaching the nine changes needed for one complete block is $1.12\times10^{-18}$. The bound for 1% probability of the matched extended wedge-exclusive chain is now 9,846.73 model time units. Partial blocks and other small defects can occur earlier.

For a separate exactly soluble check, freeze matter hopping at zero with no flux. The symmetry reduction of the native interchange Hamiltonian gives a one-dimensional Johnson layer matrix with diagonal $\gamma(-Sr+2r^2)/S$ after a constant subtraction, and the known neighboring-layer couplings. Its single-graph return has the exact Johnson multiplicity weights. The top eigenspace alone has weight $1-Q/(S-Q+1)$ and gives an all-times neutral return lower bound $[1-2Q/(S-Q+1)]^2$. I computed the return independently from these weights and from radial evolution. At side 64 and time 209.38, the neutral control gives return 0.99993163 and mean missing-square fraction $3.48\times10^{-10}$. The replay reports the radial boundary and eigenvector residuals. The arbitrary-matter guarantees use the analytic inequalities above. [Finite-box table and neutral control](bulk_retention_results.json)

## 3. A common high-gain operating point for local receipts

For an independent seam let $A_d(S,T)$ be the sum of $r_n\chi_n^2/T_n$ over completed stages $n\ge S$ within the billed local frontier time $T$. The exact pass probability under the stationary direction kernel is
$$
 p_d(S,g,T)=\mathbb E\big[1-e^{-gA_d(S,T)}\big].
$$
The acceptance rule is uniform across charts. A finite-clock trajectory with the same initial condition can be coupled to the stationary direction trajectory with total discrepancy probability at most 0.01 under the original summable clock tolerance. Any cumulative phase-map estimate is expanded by that amount for the finite-clock claim.

The scan uses 4,096 independent histories per dimension through stage 131,072, with full paired-tick billing. It covers maturity depths 1,000 to 100,000 and gains 384 to 24,576. A common exponential draw per history scores the finite-window probabilities at each grid cell. Exact binomial intervals with a Bonferroni correction cover both directions of all reported intervals and the separate 2D tail estimate at 99% simultaneous sampling confidence. This is a sampled phase diagram with analytic remaining-time bounds. The finite-time probabilities are subject to that statistical qualification.

### All-time bounds for the off-critical charts

In four dimensions the own-frame angular weight is the semicircle density divided by $1+\beta u$. Its normalization relative to the semicircle is $2/(1+1/\Gamma)$, so the mean axial step obeys the exact relation $b\sinh D=-(\Gamma-1)/2$. Put $V=\Gamma-1$ and let $\tau$ be the proper stage cost. The resulting recurrence is bounded by
$$
 \mathbb E[V']\le
 \left(1-\frac{\tau-\tfrac14}{\tau'^2}\right)\mathbb E V+\frac{1}{\tau'^2}.
$$
Write $U_n=\tau_n\mathbb E V_n$ and $\delta_N=\tau_{N+1}-\tau_N$. From $1-\delta_n=\delta_n^2/(2\tau_n)$ the recurrence of $U_n$ has multiplicative factor at most $1+3/(4\tau_n\tau_{n+1})$. The product after stage $N$ is bounded by $\exp[3/(4\delta_N\tau_N)]$. The additive sum to stage $n$ is bounded by $\log(\tau_n/\tau_N)/\delta_N$. Integrating against $r_n/\tau_n$, with $\chi^2\le V/2$, gives the implemented price tail
$$
 B_{4,N}\le \frac{\log(4/3)}{2 h_N\tau_N}\,
 e^{r_N+3/(4\delta_N\tau_N)}(U_N+1/\delta_N).
$$
Here $h_N=\log[(N+2)(N+3)/0.01]$. This yields an ideal post-maturity price of order $S^{-1}$ at large $S$. The finite-clock error term in the inward recursion is order $\Gamma r_n\varepsilon_n$, which preserves the $O(\log n/n)$ late mean excess.

In two dimensions $b=\beta/2$. For $W=1-\Gamma^{-4}$ the conditional drift is at least $4r_n\Gamma^{-4}\beta^2-Cr_n^2$, using $\Gamma'/\Gamma\in[e^{-2r_n},e^{2r_n}]$ and the Taylor remainder bound from the previous audit. For $n\ge N$ one may use $C=10e^{12r_N}[(e^{2r_N}-1)/r_N]^2$ and $\sum_{n\ge N}r_n^2\le\tau_N^{-2}+1/(\delta_N\tau_N)$. Together with $\chi^2/T_n\le\Gamma^{-4}\beta^2/(3h_N)$ this bounds the remaining 2D price by
$$
 B_{2,N}\le(\mathbb E\Gamma_N^{-4}+C\sum_{n\ge N}r_n^2)/(12h_N).
$$
A Bernoulli score using probability $\Gamma_N^{-4}$ independently estimates the one needed endpoint moment. It has zero hits among the sampled paths and the simultaneous upper bound is 0.002934. At the final stage, the remaining ideal price bounds are $9.580\times10^{-6}$ and $5.273\times10^{-7}$ in 2D and 4D. The finite-clock lifetime upper bound is the truncated binomial upper bound plus $g B_{d,N}$ and the coupling allowance.

### Branching and finite spatial growth at the same gain

The count of self-avoiding paths bounds the probability of reaching distance $R$ by
$[2d/(2d-1)]\,[(2d-1)p_{\rm ever}]^R$ when the latter factor is below one. This is a sufficient subcritical test on the lattice. A branching factor exceeding one alone supplies no supercritical lattice certificate. For the fast 3D bonds I used the rigorous condition $p_{\rm fast}>1/2$, sufficient by the embedded square lattice threshold. Such bonds have a supercritical infinite cluster in three dimensions. The chemical distance and positive-density shape bounds give $t^3$ growth for the front using those bonds. All critical seams eventually activate by the serial result, so the origin can reach the fast cluster at finite random cost. The lower bound on positive seam duration gives the matching $O(t^3)$ upper bound. [Square bond threshold](https://www.statslab.cam.ac.uk/~grg1000/papers/kesten-ptrf-final.pdf) · [Chemical shape result](https://www.numdam.org/articles/10.1051/ps%3A2004009/)

Fifteen tested gain-depth cells pass both criteria at the simultaneous confidence level. The chosen common setting uses **gain 12,288 and maturity 8,192 local stages**.

| Chart | Scored probability at the common setting | Bound including finite-clock uncertainty |
|---|---|---:|
| 2D | Eventual seam pass | $\le 0.130651$ |
| 3D | Seam pass within $10^9$ paired ticks | $\ge 0.675180$ |
| 4D | Eventual seam pass | $\le 0.108514$ |

The two off-critical values are below $1/3$ and $1/7$. On the conservative fast graph sampled at the 3D lower bound, with every open edge billed a full $10^9$ paired ticks, the median volume at 24 crossing times is 17,734 records across 16 independent grids. The log-volume slope on crossing times 8 through 24 is 3.029. This is a finite fast-edge control at the same operating point as the statistical all-time bounds. It rounds each usable delay upward to its fast-window ceiling.

At the same gain the 4D lifetime pass bound drops from 0.175897 at maturity 4,096 to 0.108514 at 8,192 and 0.063610 at 16,384. For boundary distance eight the resulting path-count upper bound is 0.126661 at 8,192 and 0.001766 at 16,384. Independent bond explorations at the empirical truncated rates reached that distance 65 times out of 4,096 at maturity 4,096 and zero times at the two deeper gates. These explorations are finite controls. The exponential guarantee concerns the boundary distance for each certified gate. The maturity scan changes its base. [Full probability grid and boundary tests](seam_phase_results.json)

![Gain and maturity phase diagram](seam_phase.svg)

The coframe calculation and the graph retention bound can coexist on an existing cubic support. The receipt result supplies a common operating regime on independently available charts. Canonical coframes, common metric dependence of the microscopic stress, and those candidate charts are still supplied structures. The calculations test their compatibility and distinguish which claims require a derivation from the native CP-12 dynamics.

## Reproduction

Use Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and a C++17 compiler. The native source is [model.py at 7be83fc](https://github.com/ryangrvr/TestingGRUT/blob/7be83fc1f3d6a5799f11a587d3df5abc023dda4f/research/constructive_physics/attempt12/model.py) with blob c41b5d28485a2b962ccfa2c989ba3fccceb4918e. The plot uses standard Matplotlib. From this directory:

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B continuous_coframe.py --cp12-model /path/to/model.py --output continuous_coframe_results.json
python3 -B bulk_retention.py --output bulk_retention_results.json
sample_dir=$(mktemp -d)
g++ -O3 -std=c++17 seam_samples.cpp -o "$sample_dir/seams"
for d in 2 3 4
do
  "$sample_dir/seams" "$d" 4096 131072 > "$sample_dir/d$d.txt"
done
python3 -B seam_phase.py --samples "$sample_dir" --output seam_phase_results.json --plot seam_phase.svg
~~~
