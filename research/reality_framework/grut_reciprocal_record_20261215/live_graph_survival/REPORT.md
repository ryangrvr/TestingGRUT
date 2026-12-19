# Live CP-12 graph stability, shear weight and local receipts

19 December 2026. This calculation extends the [native graph, rotor and peer-growth audit](../native_geometry/REPORT.md) using the [pinned CP-12 law](https://github.com/ryangrvr/TestingGRUT/blob/7be83fc1f3d6a5799f11a587d3df5abc023dda4f/research/constructive_physics/attempt12/model.py). The finite spectral calculation keeps the hopping, integer flux and graph terms live. The analytic bounds hold without an electric cutoff. The balanced exchanges and receipt rule are distinct controls with explicit premises.

| Test | Result | Scope |
|---|---|---|
| Coupled shear | The gap softens from 0.1 to as low as 0.055993 in the sampled systems. The energy-weighted occupation response vanishes at fixed rewiring rate as the graph grows. | Small full spectra and an all-size sum rule for calibrated occupation observables |
| Graph survival | A prepared cubic graph stays put on a time window growing with system size, even with all matter and flux moves live. | A coherent kinetic bound at fixed parameters and fixed link density |
| Wedge exclusion | A connected wedge-exclusive chain undercuts the cubic state by at least $2.11003\times10^{-5}$ per vertex at the stated weak electric coupling. | Exact energy comparison by variational bounds, with a certified finite interval |
| Local receipts | Low-rate parallel fronts give algebraic volume in three dimensions. A separate faster replay shows why a maturity condition matters. | Supplied candidate charts, independent local budgets and continued carrier supply |

## 1. Live shear softens, and its oscillator strength has a vanishing bound

Let $N$ be the vertex count, $Q$ the formed link count, $S=\binom N2$, and $\gamma$ the native rewiring parameter. Let $X_f=\sum_e f_e n_e$ be a Hermitian graph-shape probe. $n_e$ is one on a formed link. For a physical local Fourier probe use $\sum_e |f_e|^2\le1$ in the geometry calibration, including two separate real probes for a complex mode. Matter hopping, electric energy and the vacancy penalty on the graph diagonal all commute with $X_f$. This holds even in a coupled ground state.

In a fixed matter and flux fiber, $F$ labels are forced present, $L=S-F$ are eligible and $q=Q-F$ eligible labels are occupied. Write $B_a=\sum_e a_e b_e$, where $b_e$ lowers one eligible occupation in the auxiliary subset algebra. Only products preserving $q$ act in the physical fiber. The exact double commutator is

$$
[X_f,[H,X_f]]
=\frac{\gamma}{S}\left(B_{f^2}^\dagger B_{\mathbf 1}
+B_{\mathbf 1}^\dagger B_{f^2}-2B_f^\dagger B_f\right).
$$

Indeed, each off-diagonal swap of labels $e,e'$ is multiplied by $(f_e-f_{e'})^2$. $\|B_{f^2}\|\le\sum_e f_e^2$. The subset matrix $B_{\mathbf1}$ from $q$ to $q-1$ has row sum $L-q+1$ and column sum $q$, so its norm is $\sqrt{q(L-q+1)}$. The negative term can be discarded for an upper bound. These facts give one bound simultaneously in every fiber. For any normalized ground state of the fully coupled Hamiltonian,

$$
0\le 2\sum_a (E_a-E_0)|\langle a|X_f|0\rangle|^2
=\langle[X_f,[H,X_f]]\rangle
\le\frac{2\gamma}{S}\sqrt{Q(S-Q+1)} .
$$

The argument is also a bound on the corresponding spectral integral if the spectrum is continuous. It requires the stated sparse scaling $Q=O(N)$ and fixed $\gamma$. The upper bound is $O(N^{-1/2})$ and independent of matter or electric coefficients. With a finite bound on the energy-weighted norm of a separately calibrated stress, Cauchy–Schwarz also makes its mixed energy-weighted response with $X_f$ vanish. A finite-residue metric pole in this occupation channel is therefore excluded even if a coupled eigenfrequency itself tends to zero. A divergent recalibration of the occupation readout or a metric observable containing independent matter, flux or phase variables changes the hypotheses.

The sum-rule estimate also applies in order of magnitude to a bounded local nonlinear graph observable. If changing one label changes a normalized extensive probe by at most $g_e$, then a swap changes it by at most $g_e+g_{e'}$. The absolute commutator entries are dominated by the positive swap matrix with weight $2(g_e^2+g_{e'}^2)$. The same factorization applies if $\sum_e g_e^2$ is bounded. The [standard energy-weighted sum-rule relation](https://qm.qft.org/amo/oscillator-strengths/) is used here with the explicit native swap matrix.

### Finite exact coupled spectra

I used all graph adjacency masks with four active links for four or five labeled vertices and the full native matter and electric basis at the declared cutoffs. For the four-vertex sample, widening the leg cutoff from 2 to 4 changes the $J=1,\epsilon=0.25$ lowest measured gap by $1.23\times10^{-10}$. Each row below gives the first detected response in both independently normalized quadrupole-weighted occupations. At these sizes the weights are a charted shear diagnostic.

| Vertices | $J$ | $\epsilon$ | Finest tested cutoff | First responding gap at $\gamma=0.1$ |
|---:|---:|---:|---:|---:|
| 4 | 0.35 | 0.25 | 4 | 0.09486765 |
| 4 | 1.00 | 0.25 | 4 | 0.07051900 |
| 4 | 1.00 | 0.02 | 4 | 0.05599294 |
| 5 | 0.35 | 0.25 | 1 | 0.09463458 |

The sampled lowest-energy ranges extend above $0.05$ and the scored response below $0.05$ is zero in all six runs. The exact sum rule independently scores the whole spectrum. Neither the finite systems nor their fitted gaps establish the exact smallest frequency on a larger formed graph. The all-size constraint is on the calibrated residue. The axial combinations $n_x-n_y$ and $n_x+n_y-2n_z$ alone are two traceless diagonal strains. For a wave along $z$, the cross TT polarization is the $xy$ shear and requires an independent readout.

### What balanced rewiring changes

A single square exchange of two $x$ bonds for two $y$ bonds preserves the degree of its four vertices and changes the directional quadrupole. Pairing opposite face exchanges cancels the uniform change. For faces in adjacent $z$ layers the Fourier matrix element acquires $1-e^{ik}$, so the local occupation oscillator weight starts at $k^2$. The four-layer pattern $(1,-1,-1,1)$ cancels the first moment as well and its weight starts at $k^4$. The measured weight ratios on halving the smallest wave number are 3.99759 and 15.95186. For a local bounded density of such exchanges the double commutator gives the same power suppression for normalized occupation modes.

Conserving $X_0$ fixes the uniform kinetic response of that occupation. A static energy proportional to $X_0^2$ still commutes with $X_0$. For the quadratic canonical mode $H_k=(a_k P_k^2+b_k X_k^2)/2$, the frequency is $\sqrt{a_k b_k}$ and the coordinate's energy-weighted residue is $a_k$. Taking $a_k\propto k^2$ from local occupation conservation and $b_k\propto k^2$ from a two-derivative static stiffness gives $\omega\propto k^2$. With constant $b_k$ the frequency is linear and the residue still vanishes. A separate coframe coordinate with a conserved conjugate momentum permits $a_k=1,\ b_k\propto k^2$, a linear mode and finite metric residue. That last control identifies which field would have to carry the metric. It supplies the conjugate phase and stiffness as premises. Compact rank-two lattice liquids can also support gapless tensor-like modes with quadratic dispersion. [Soft graviton example](https://doi.org/10.1103/PhysRevB.74.224433) · [Coupled spectra](coupled_graph_results.json) · [Balanced and canonical controls](conserved_shear_results.json)

## 2. A kinetic lifetime for a formed cubic graph

Let $P_G$ project onto a prepared adjacency $G$ and all its admissible matter states. For each basis vector in $P_G$, a native swap has amplitude $\gamma/S$ and no more than $Q(S-Q)$ different destinations. Distinct input matter and electric labels remain distinct under a swap. Two different one-swap choices from the same graph lead to different graphs. Consequently

$$
\|(1-P_G)H P_G\|\le\eta,\qquad
\eta=\frac{\gamma}{S}\sqrt{Q(S-Q)} .
$$

This operator bound includes all hopping and flux dynamics, since none changes the adjacency in one step. With an initial normalized state in $P_G$, split the evolution into the two graph subspaces. The probability derivative is bounded by $2\eta\sqrt{p(1-p)}$. Integration gives $\Pr(G\ {\rm changed})\le\sin^2(\eta t)$ until $\eta t=\pi/2$, with the trivial bound one thereafter. Duhamel's formula gives a state-vector error at most $\eta |t|$ from evolution with the projected generator $P_GHP_G$.

For a macroscopic competitor, let $R$ count initial edges missing from the current graph. The block connecting distances $r$ and $r+1$ has norm bounded by

$$
\frac{\gamma}{S}(r+1)\sqrt{(Q-r)(S-Q-r)}\le (r+1)\eta.
$$

Before a swap there are at most $(Q-r)(S-Q-r)$ choices to raise the distance, and in reverse there are at most $(r+1)^2$. The row and column norm bound continues to hold after the electric vacancy gate. With $p_r$ the probability of layer $r$, the contributions to $\frac{d}{dt}\langle R\rangle$ are bounded by $2\eta\sum_r(r+1)\sqrt{p_r p_{r+1}}$. Cauchy–Schwarz and integration give

$$
\langle R(t)\rangle\le\sinh^2(\eta t),\qquad
\Pr(R(t)\ge R_*)\le\frac{\sinh^2(\eta t)}{R_*}.
$$

For $Q=3N$, exact graph retention is controlled on a window of order $\sqrt N$ at fixed error and fixed $\gamma$. Moving an extensive distance takes at least order $\sqrt N\log N$ at fixed probability according to this bound. This protects either a cubic or a noncubic preparation during that interval and puts an equal constraint on rapid assembly by the same swaps. A hypothetical finite-speed wave at the lowest cubic wave number takes order $L/c$ per period. At fixed $c>0$ and $N=L^3$, its exact-graph escape bound tends to zero as $1/L$. This result does not determine $c$ for the live material. The same factor $\gamma\sqrt{Q/S}$ that controls kinetic escape also controls the shear oscillator weight.

### Distances to the two competitors

The cubic $L\ge6$ torus has $3N$ simple squares. A degree-six chain of the earlier $K_{6,6}$ blocks has $50N/3$, and any one edge belongs to at most 25 squares. Comparing cycles confined to the intersection of two edge sets gives $R_*\ge41N/75$ against every relabeling of that chain. The wedge-exclusive hypercube chain below has $235N/64$ simple squares and at most five through one edge. This gives $R_*\ge43N/320$ against that chain. At $N=262{,}144$ and $\gamma=0.1$, the exact-graph 1% exit time is bounded below by 209.38 model units. The 1% time of occupying the wedge-exclusive chain class is bounded below by 7,579.32 units. A cubic side of 48 permits both competitor block sizes at equal vertex count. There the respective 1% bounds for the dense and wedge-exclusive classes are 5,289.26 and 4,338.43 units. These are probability bounds on a prepared adjacency and do not assert an energy barrier or an infinite lifetime.

The empty swap control has an additional all-times statement. At $J=0$ in the neutral zero-flux state, the diagonal of each fixed-number Johnson eigenspace projector is its dimension divided by $\binom S Q$. For $Q<S/2$ the top eigenspace has weight $1-Q/(S-Q+1)$ in a single prepared graph. The reverse triangle inequality bounds its escape probability by $4Q/(S-Q+1)$ for all times. The full coupled Hamiltonian need not retain that eigenspace.

### Graph-silent evolution retains the vacancy energy

The held generator is the actual projected Hamiltonian. It includes the native diagonal
$\gamma(1-Q/S)\sum_{e\in G}{\bf 1}_{e\ {\rm removable}}$. Deleting rewiring in the source code removes this term and changes gauge energetics even if topology never moves. In the filled-bond sector the through-flux energy up to a constant becomes
$\epsilon E^2-\gamma(1-Q/S){\bf 1}_{E\ne0}$. At $J=0$ and $\epsilon<\gamma(1-Q/S)$, even-degree graphs admit unit Eulerian circulations with lower local energy than the zero-flux preparation in this sector. The induced rotor of the rewire-disabled calculation still has its stated held-support meaning.

I checked the block norms against the live four-vertex matrix. At time 16 the graph has left the prepared square with probability 0.16420 from the blank circulation and 0.009254 from unit circulation at $J=1,\epsilon=0.25,\gamma=0.1$. In the zero-circulation case, the actual projected generator and the rewire-disabled generator have 0.32850 infidelity at that time. The state and distance inequalities pass at every archived time. [Block norms, trajectories and large-size bounds](coupled_graph_results.json)

## 3. Wedge exclusivity and odd-cycle frustration leave a lower-energy chain

For a wedge $(u,v,w)$ let $m_{uvw}$ count common neighbors of $u,w$ other than $v$. Each gives one simple square through the wedge. The proposed overload penalty is proportional to
$W(G)=\sum_{v}\sum_{\{u,w\}\subset N(v)}\binom{m_{uvw}}2$.
The earlier connected ring of degree-six $K_{6,6}$ blocks is already bipartite. Its overload is $125$ shared-wedge pairs per vertex. A positive coefficient shifts this dense chain upward and one can compute the exact linear shift for that graph. At fixed stationary phases and $M=1,J=0.5$, the dense-chain versus cubic band crosses at about $1.47149\times10^{-7}$ per shared-wedge pair in the 216-record matched comparison.

There is a second competitor with **zero** overload. Link 64-vertex six-dimensional hypercube graphs in a ring by replacing one specified edge of each block with an edge to the next block. It has degree six, equal numbers of vertices and links to the $8^3$ comparison, and one connected component. It is bipartite. Every wedge in the unmodified hypercube is in exactly one square. Removing a port edge removes five internal squares. The interblock edges add no square. Thus both the new chain and the cubic graph have $W(G)=0$.

Assign the hypercube edge in direction $a$ the sign $(-1)^{\sum_{b<a}x_b}$. All retained squares have $\pi$ flux. Before joining blocks, the phased adjacency obeys $A^2=6I$ by cancellation of orthogonal paths. In the joined graph the one-edge change per block gives squared singular values $6\pm2\sqrt5|\sin(k/2)|$ on two block Bloch branches and $6$ on the rest. The resulting fourth and sixth moments per vertex are 36.625 and 227.25. The cubic fourth moment is at least 42 for any phase because the diagonal and six straight two-step entries of $A^2$ contribute fixed squares. Timelike or spectral assumptions about gravity play no role in this comparison.

### Certified interval at positive electric coupling

Use the full gapped-band trace expansion of the previous audit. With $a=\sqrt{M^2+6J^2}$ and $x=J^2/a^2$, the best cubic fourth moment gives the leading lower bound on its disadvantage relative to the hypercube chain. Bound the subsequent positive chain trace tail by
$c_6 ax^6\langle A^6\rangle/[1-x^2(6+2\sqrt5)]$.
The cubic tail can be discarded in this lower bound. The chain Slater-band section is multiplied by independent compact short-chord packets $\cos^m(\delta\Phi/2)$ with even $m$. The shortest winding loop has length at least four times the block count. The native angle derivatives and the diagonal rewire cost are bounded as in the previous positive-coupling certificate. The only change to the scalar electrical cost is the actual sum of short-chord lengths, 11.59375 per vertex in the replay. The finite scan minimizes the certified expense over even packet powers near the unique continuous optimum.

At $(M,J,\epsilon,\gamma)=(1,0.5,10^{-11},10^{-7})$, the chain is lower than every cubic-supported state by at least **$2.11003\times10^{-5}$ per vertex**. This conclusion is independent of the strength of any nonnegative $W(G)$ penalty. The bound remains positive below $\epsilon=4.78049\times10^{-10}$ for this held set of the other parameters. Beyond that value the bound ceases to certify the order. The finite scan therefore provides a certified region in the phase diagram. A crossing of the exact ground energies at larger electric coupling remains unresolved.

### Pauli corners and background phase

In the native fourth-order conflict formula, a pair of legs sharing a site or a bond contributes a function of its two charged energy denominators. It reads the occupancies and signed leg voltages. In a neutral unit-magnitude Eulerian circulation at degree six, each vertex has exactly three plus and three minus leg fields, and each bond has one of each. Every vertex therefore gives the same multiset of denominators and conflict pairs on these two graphs. The exact coefficients at order $J^2$ and $J^4$ agree across all five tested electric couplings from $0.0001$ to $2$ to the recorded precision. The formula controls this class of equal-magnitude preparations and this perturbative order. Structure-sensitive longer loops can contribute separately.

Multiplying native leg hops by a fixed phase $a_\ell$ gives conjugation by $\exp(i\sum_\ell a_\ell E_\ell)$, since a hop shifts the relevant integer and a rewire keeps all integers fixed. Bare prescribed hop phases at finite electric coupling therefore cannot tune the unconstrained CP-12 spectrum. The independent 3,975-state replay measures a maximum spectral change of $1.19\times10^{-14}$. A magnetic preparation or an explicit Wilson energy can condition an angle, as in the static band comparison, and has different physical content from that phase substitution.

### A stronger local geometry control

At degree six, demanding exactly four compatible wedges incident on each edge end, together with wedge exclusivity, makes the remaining incompatible partners a perfect matching. This gives three opposite pairs without assigning names to the axes. The comparison uses the penalty $\sum_{v,u\in N(v)}(4-c_{vu})^2$, where $c_{vu}$ counts the partners with exactly one square. Its value is zero on the cubic support and 3,072 on the hypercube chain. It reverses the two measured static band energies above a price of $6.10265\times10^{-6}$ per unit in this comparison.

To obtain a genuine cubic local geometry from that count, require compatible triples to bound cubes and glue them consistently. In a connected complete unit cubical complex whose vertex links are filled octahedra with the usual cubical incidence, the metric is locally Euclidean. The simply connected complete cover is the standard Euclidean cubical tiling. These conditions articulate the needed square saturation and cube completion as separate structural inputs. They give no independent coframe kinetic term by themselves. [Topology, phase, corner and variational scans](wedge_phase_map_results.json)

## 4. Parallel receipt fronts and the danger of fresh restarts

Put an independent two-peer comparison on each potential neighboring seam of a supplied cubic candidate chart. Activate its clock when one endpoint has been reached. On the first accepted comparison the second endpoint receives a receipt and can start the clocks on its own frontier. Interior clocks stop when both ends have receipts. The instantaneous acceptance probability at age $n$ is the previous full-clock rule

$$
1-\exp[-s\,r_n\chi^2/T_n],\qquad
\chi^2=(\Gamma-1)/(\Gamma+1),\qquad
T_n=\left\lceil\frac{h_n}{-\log(1-q_{\min})}\right\rceil .
$$

Here $h_n=\log[(n+2)(n+3)/0.01]$, $r_n$ is the intrinsic single-stage increment, and one seam spends $T_n$ physical paired ticks to complete that stage. Neighboring clocks can receive bounded service through a local division of ports. Finite coordination changes times by a bounded factor. A seam duration is its cumulative tick cost to its first success. The process is first-passage growth with independent edge delays under these premises. At most $O(t^{d+1})$ paired ticks are billed in the reached spacetime region by time $t$ for bounded local service, since each edge delay is at least one and there are $O(t^d)$ reached sites.

### An asymptotic selection and volume theorem

At $d=3$ a seam's delay is finite almost surely for any positive $s$, by the previous serial activation theorem with summable mixing errors. For sufficiently large finite $T$ the probability that a seam finishes within $T$ is greater than the independent bond-percolation threshold. On the infinite component of those fast seams, the chemical-distance bound and shape theorem give at least a constant times $t^3$ reached sites by time $t$. The origin can reach that component by a finite path almost surely, since all edge delays are finite in the critical chart. The minimum seam duration gives the upper bound $O(t^3)$. Thus algebraic bulk growth coexists with very slow single-seam activation. The argument does not give a useful numerical value of $T$ at the conservative gain below. [Chemical distance](https://www.stat.berkeley.edu/~aldous/206-SNET/Papers/antal_pisztora.pdf) · [Shape theorem](https://www.numdam.org/item/10.1051/ps:2004009/)

Fresh restarts also give every off-critical seed access to its transient early activation window. To exclude branching into a bulk in those dimensions, one needs a per-seam probability bound. Let $B_d=\sum_n r_n\mathbb E(\chi_n^2/T_n)$ for the ideal law. The older inward and outward drift identities bound $B_d$ uniformly in the horizon. Here are explicit constants for the small-gain control.

For $d<3$, the mean outward cosine is at least $\beta/2$. Apply the bounded potential $1-\Gamma^{-4}$ using $\Gamma_{n+1}/\Gamma_n\in[e^{-2r_n},e^{2r_n}]$. For $n\ge32$ the expected increase is at least $4r_n\Gamma^{-4}\beta^2-Cr_n^2$ with
$C=10e^{12r_*}[(e^{2r_*}-1)/r_*]^2$ and $r_*=[1+32(\sqrt3-1)]^{-1}$. The summable square-step tail gives the reported $B_d<0.224$. For $4\le d\le6$, put $a=d-3$. The own-frame mean satisfies
$-b\ge c_d\beta$ with $c_d=a/(3d\,3^a)$. For $\beta\le1/2$ this follows by integrating the angular density by parts and bounding its ratio to the isotropic density. Above $1/2$, monotonicity gives the same lower bound. With $V=\Gamma-1$, divide its drift estimate by the product $\prod(1+2\sinh^2 r_n)$. This product is at most $\exp[2/(\sqrt3-1)]$, because $\sinh r_n=1/\tau_{n+1}$. The sum of $r_n\mathbb E V_n$ is bounded by $(\exp[2/(\sqrt3-1)]-1)/(2c_d)$, and $\chi^2/T\le V\log(4/3)/(2h_0)$. These bounds are implemented directly.

The total variation probability of any discrepancy in the pair histories under a maximal coupling is at most
$2\sum_n 0.01/[(n+2)(n+3)]=0.01$.
Thus $p_d=\Pr(\text{seam ever activates})\le s B_d+0.01$. With the same $s=0.001$ in every chart, the bound $(2d-1)p_d<1$ holds for $d=1,2,4,5,6$. A union bound on independent self-avoiding paths then proves these reached components are almost surely finite. An independently repeated finite local trial is crucial to this theorem. Shared records and correlated resource failures would need a different bound.

### Finite frontier replay and a maturity gate

For a larger common gain of 12,288, I generated 2,048 independent seam histories per candidate dimension through age 16,384. Directions use the ideal stationary law and the local clock costs remain fully charged. The replay samples the empirical local delay laws on 16 charts per arm and uses the actual first passage times at the frontier. Delays beyond the measured horizon remain unresolved. The maturity comparison opens acceptance only after the seam has completed 4,096 of its own stages. This waiting threshold is an additional local interaction. It never reads global size or a dimension label.

| Candidate dimension | Chart size | Restart median at $10^9$ paired ticks | Mature receipt median at $10^9$ ticks | Mature runs reaching the boundary |
|---:|---:|---:|---:|---:|
| 2 | $41^2$ | 1,681 | 1 | 0 / 16 |
| 3 | $19^3$ | 6,859 | 6,842 | 16 / 16 |
| 4 | $11^4$ | 14,641 | 3 | 1 / 16 |

At age truncation the matured seam completion fractions were zero, 0.66260 and 0.10449 for $d=2,3,4$. The 3D median reached 5,231.5 at $10^8$ ticks. High-gain restarts can fill all three finite charts despite the single-pair asymptotic distinction. Increasing the gain without maturity can also destroy asymptotic selection. A fresh seam almost surely reaches some finite age with positive contrast, so its probability of ever activating tends to one as the gain tends to infinity. Maturity restores a strong finite-time separation, with the recorded rare boundary reach in four dimensions. The small-gain theorem proves the asymptotic result in its own regime. The finite test and theorem both assume admissible charts, independent seam comparisons and accessible stock. [Frontier data and probability checks](local_receipts_results.json)

The native CP-12 swap normalization already provides a dynamical lifetime for a prepared geometry and suppresses the occupation oscillator strength in the same limit. Wedge exclusion and global quadrupole conservation leave different independent obstructions. The extra conditions identified here distinguish a geometry that can keep growing, a graph that survives long enough to probe, and a metric coordinate with finite stress coupling. A single native derivation of those conditions remains an open claim.

## Reproduction

Use Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Supply the pinned CP-12 model with Git blob c41b5d28485a2b962ccfa2c989ba3fccceb4918e.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B coupled_graph.py --cp12-model /path/to/model.py --output coupled_graph_results.json
python3 -B conserved_shear.py --output conserved_shear_results.json
python3 -B wedge_phase_map.py --cp12-model /path/to/model.py --output wedge_phase_map_results.json
python3 -B local_receipts.py --output local_receipts_results.json
~~~
