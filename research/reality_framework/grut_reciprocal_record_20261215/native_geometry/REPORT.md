# Native CP-12 gauge response, graph dynamics and dimensional selection

19 December 2026. This audit uses the [pinned CP-12 Hamiltonian](https://github.com/ryangrvr/TestingGRUT/blob/7be83fc1f3d6a5799f11a587d3df5abc023dda4f/research/constructive_physics/attempt12/model.py), the [native loop expansion](../../grut_first_realization_20261213/cp12_induction/REPORT.md), the [peer renewal law](../../grut_first_realization_20261213/peer_renewal/REPORT.md) and the [continuum tensor test](../reversible_ruler/REPORT.md). The numerical tests and the analytic bounds use the native hopping, integer electric records and vacancy-gated rewiring. The peer-growth law is a separate proposed interaction with its premises stated below.

| Question | Result | Domain |
|---|---|---|
| Induced gauge dynamics | The exact matter band produces the compact magnetic term. The full integer-flux square reproduces its induced rotor gap. | Held supports, finite square spectra and cubic Gaussian response |
| Ground-state geometry | A degree-six connected chain certifiably beats every purely cubic graph state at fixed positive couplings. | Native CP-12 with the stated weak electric coupling |
| Canonical tensor response | Native link occupations and swap currents give two calibrated shear responses with an exact gap. | Fixed matter and electric fibers |
| Dimension | A local activation rate charged for distinctness and calibration sustains infinitely many activations only at $d=3$. | Reciprocal two-probe walks with admissible candidate charts and continued supplies |

## 1. Native matter generates the compact magnetic term

Each formed edge has a bond orbital and two oriented hopping legs. Let $N$ be the vertex count, $Q$ the formed edge count, $M>0$ the matter mass, $J$ the hopping amplitude, $\epsilon$ the electric coefficient and $\gamma$ the rewiring rate. The inaccessible edges retain their occupied bond orbitals. On a held graph, the $Q$ active fermions fill the bond band. Fourier transforming the integer leg records gives a $U(1)$ angle for each leg and preserves the Gauss constraints as gauge covariance of the state. The one-particle matrix in endpoint and bond orbitals is

$$
H_1=\begin{pmatrix} 2M I & J B \\ J B^\dagger & 0\end{pmatrix}.
$$

The signed two-leg incidence $B$ gives $BB^\dagger=D-A_\theta$, where $D$ is the degree matrix and $A_\theta$ the phased graph adjacency. Diagonalize with the singular values of $B$. A singular eigenvalue $\lambda$ of $BB^\dagger$ produces the pair $M\pm\sqrt{M^2+J^2\lambda}$. The other occupied levels are bond zero modes. In the graphs considered here $Q\ge N$. Filling the entire lower band gives a unique Slater state even at a zero singular value. The gap to moving one particle into the upper band is at least $2M$ at every angle. The exact fixed-angle energy with the common edge cost removed is

$$
E_m(\theta)=\operatorname{Tr}\big[M-\sqrt{M^2+J^2(D-A_\theta)}\big].
$$

I built the independent fixed-particle Fock matrices with the native two-leg signs and fermionic hopping operation on squares and hexagons. The largest ground-energy discrepancy over the six cases was $2.1\times10^{-14}$.

On a $z$-regular graph write $\mathcal T=\sqrt{M^2+zJ^2}$ and $x=J^2/\mathcal T^2$. The angle-dependent terms are $+\mathcal T\sum_{p\ge1} c_p x^p\operatorname{Tr} A_\theta^p$, where $c_p=\binom{2p}{p}/[4^p(2p-1)]>0$. A length-four square contributes eight oriented rooted walks to the cosine, hence

$$
K=8c_4\mathcal T x^4=\frac{5J^8}{16(M^2+zJ^2)^{7/2}}.
$$

The sign favors $\pi$ flux per elementary square. This is compatible with the cubic graph, and relative to this background the leading potential is $K\sum_{\square}(1-\cos\delta\Phi_\square)$. The sign agrees with the native square calculation. The energy expansion uses the whole matter band, so the longer loop terms and their competition follow from the same hopping Hamiltonian.

### Integer dynamics and the long-wavelength held graph

The quantum square check uses all the native integer Gauss states at leg cutoffs 5, 9 and 13, with rewiring disabled to hold the square. The compact one-angle rotor is obtained by eliminating the gapped matter band from that same square. Its kinetic term is $4\epsilon n^2$ with $n\in\mathbb Z$. The single cosine scale is computed independently from the exact matter band, and the rotor comparison retains its entire periodic potential. At the finest cutoff there are 1,797 native states. Over six parameter points, the greatest discrepancy in the Wilson-sine gap is $9.05\times10^{-7}$ relative to the projected gap at the recorded precision. The largest eigenvector residual in units of the induced cosine is $4.57\times10^{-7}$. The first mode carries 95.52% to 98.95% of the measured sine weight. The mean vertex occupation varies from 0.00698 to 0.05990 across the cases. This directly tests the quantum magnetic response on a native active graph.

At $M=1$ and $J=0.5$, the exact second variation of the matter energy on a held cubic torus gives equal transverse magnetic stiffnesses along a principal axis and a vanishing longitudinal gauge variation. For $L=8,10,12$, the recovered stiffness per squared lattice wave number is $5.29041$, $5.28699$ and $5.28208$ in units of $10^{-5}$. The corresponding Gaussian integer-rotor expansion has two frequencies $\omega\simeq\sqrt{2\epsilon K_{\rm eff}}\,|\widehat k|$. The projected electric operator gives the Gaussian winding energy $\epsilon W^2/L$ and the static pair asymptote $-\epsilon/(2\pi R)$ after the self-energy is subtracted. The periodic Gaussian Poisson check gives a coefficient 1.00631 times that asymptote in the largest box. The Gaussian test approximates the compact angles by their small fluctuations and treats external charges as unscreened.

There is also a volume-uniform **static** bound at small $J/M$. Expand every contractible closed walk of length $p$ into at most $p^2/2$ oriented plaquettes by commuting its axial steps. The bound
$1-\cos\sum_i a_i\le s\sum_i(1-\cos a_i)$ for $s$ terms follows by telescoping phases and using Cauchy–Schwarz. Summing the translated walks gives
$|V_{\ge6}(\theta)-V_{\ge6}(\theta_\pi)|\le R\sum_\square(1-\cos\delta\Phi_\square)$, with

$$
R\le\frac{\mathcal T}{4}\sum_{p\ge6,\ p\ {\rm even}}c_p(zx)^p p^4.
$$

Winding walks on a torus add at most $2N\mathcal T\sum_{p\ge L}c_p(zx)^p$. At $J/M=0.015$, $R/K\le0.05009$. The principal angle differences around a cube sum to $2\pi q_c$ with $q_c$ an integer. Since $1-\cos a\ge 2a^2/\pi^2$ for $|a|\le\pi$ and each face touches at most two cubes, the static defect energy is at least $(2/3)(K-R)\sum_c q_c^2$ up to the stated winding remainder. This gives a native energetic cost for a magnetic charge, separate from the Gaussian photon spectrum.

At any **fixed** held finite graph, take $J/M\to0$ with $\epsilon/K$ fixed, subtract the angle-independent matter energy and divide the generator by $K$. The occupied Slater projector and its angle derivatives tend to those of the filled-bond reference. The scaled gap to a matter excitation diverges. The scaled periodic potential converges to the pure compact rotor with the induced square cosine. For low eigenvalues this follows by the variational principle. Slater-section trial functions give the upper bound. The electric quadratic form bounds the angle derivatives and the matter gap suppresses the orthogonal component, so finite-volume Sobolev compactness and lower semicontinuity give the lower bound in the surviving sector. The surviving Gauss law is exactly the integer through-flux condition. This is an ordered finite-graph limit. The step to a compact deconfined phase at fixed native electric and hopping coefficients requires volume-uniform control of dynamical matter and magnetic defects. The [pure compact gauge result](https://doi.org/10.1007/BF01213610) concerns a separate theory. [Band and flux replay](native_band_results.json) · [Full integer square](native_plaquette_results.json)

## 2. The same matter term favors a connected noncubic competitor

For every even coordination $z=2d\ge4$, build a ring of $K_{z,z}$ blocks. In each block, assign the biadjacency phases of the $z$-point Fourier matrix, so every entry has modulus one. Replace the internal $(0,0)$ edge by an edge from $u_0$ to $v_0$ in the next block. This connected graph has the same degree and $Q=zN/2$ as the cubic competitor. A ball contains a number of blocks proportional to its radius before wrapping. The Fourier phases are a possible compact-flux preparation of this graph.

The Bloch biadjacency is the Fourier matrix plus $(e^{ik}-1)$ in position $(0,0)$. Its squared singular values are $z$ on $z-2$ branches and $z\pm2\sqrt{z-1}|\sin(k/2)|$ on the other two. Consequently

$$
\frac1N{\rm Tr}\,A_{\rm chain}^4=z^2+\frac{4(z-1)}z,\qquad
\frac1N{\rm Tr}\,A_{\rm chain}^6=z^3+12(z-1).
$$

For the degree-six chain those numbers are $39.3333$ and $276$. For a hypercubic graph of side at least six and any compact gauge phases, the fourth moment is at least $z^2+z$. The diagonal element of $A^2$ is $z$, the $z$ straight two-step paths have distinct endpoints and fixed unit magnitude, and the remaining terms contribute absolute squares. The $\pi$-flux grid attains this lower bound by cancellation of the two corner routes. Thus the chain wins at order $J^8$ even against an arbitrary cubic flux preparation.

There is an exact band comparison at any $J>0$ with $M>0$ between the prepared chain and the $\pi$-flux grid in their respective thermodynamic limits. The eigenvalues of $A^2$ there have the form $z+\delta$ with symmetric $\delta$. In the grid, $\delta$ is a sum of $d$ independent $2\cos k_i$. In the chain the only nonzero branches are the two given above. Dividing the even moment of order $2p$ by $\binom{2p}{p}$ gives respectively $\sum_{\sum n_i=p}\binom{p}{n_1,\ldots,n_d}^2$ and $(2d-1)^p/d$. The first is bounded below by $d^{2p}/\binom{p+d-1}{d-1}$ by Cauchy–Schwarz. This exceeds the chain moment for $d\ge2,\ p\ge1$. The inequality follows directly at $p=1,2$ and propagates from $p\ge2$ since $d^2/(2d-1)$ is at least $(p+d)/(p+1)$. All even adjacency moments from fourth order onward therefore favor the chain in the exact positive-coefficient trace expansion. For $M=1,J=0.5,z=6$, direct diagonalization and the Bloch comparison put the chain lower by $1.81652\times10^{-5}$ per vertex against the stationary $\pi$ version of the cubic graph.

### Positive electric and rewire couplings

A separate variational certificate applies to the full Hamiltonian at fixed, strictly positive coefficients. At $z=6,M=1,J=0.5$, the fourth-moment advantage over the **best possible cubic flux** gives $1.64702\times10^{-5}$ per vertex. The chain's sixth moment and squared spectral bound $\Lambda=z+2\sqrt{z-1}$ imply that its entire subsequent positive trace tail is at most $c_6\mathcal T x^6(z^3+12(z-1))/(1-x^2\Lambda)$. The cubic tail is nonnegative. The resulting guaranteed static advantage is $6.47387\times10^{-6}$ per vertex before the finite electric and rewire costs.

Use the instantaneous Slater ground state as a section over the compact angle space. It has a smooth gauge-covariant phase convention obtained by positive overlap with the filled-bond state. Explicitly, with occupied one-particle projector $P$ and reference bond isometry $B_0$, the occupied frame is $P B_0(B_0^\dagger P B_0)^{-1/2}$. Its determinant transformation cancels the CP-12 background bond charge. On each block choose the two internal hubs from nonzero indices. Their two stars produce a spanning tree and each remaining internal chord has a four-edge fundamental cycle. In these invariant cycle coordinates put independent real wavefunctions proportional to $\cos^m(\delta\Phi/2)$ centered on the chain phases, with $m=150{,}000$. Leave the ring holonomy uniform. This trial state has a definite graph and obeys the native Gauss constraints.

The short-chord densities have $\mathbb E\cos\delta\Phi=m/(m+1)$ and derivative norm squared $m^2/[4(2m-1)]$. Each cycle contains eight leg angles. Distinct chord scores have zero mean and factorize in the integral. The electric derivative cost per vertex, before multiplying by $\epsilon/2$, is bounded by

$$
D_0=(z-2)\frac{m^2}{2m-1}+40z(J/M)^2.
$$

The second term covers the variation of the Slater frame. For one leg derivative, the single-particle gap and the rank-two derivative of $H_1$ give $\|P'\|_{\rm F}\le J/M$ and $\|P'\|_1\le2J/M$. The occupied-frame construction has $B_0^\dagger P B_0\ge I/2$. Differentiating its inverse square root then gives $\|V'\|_{\rm F}\le2\sqrt2 J/M$ and $\|V'\|_1\le4\sqrt2 J/M$. The determinant state derivative is bounded by the sum of the squared Frobenius norm and squared phase trace, at most $40(J/M)^2$ for each leg. The real packet derivative has zero cross term with the normalized Slater section.

The energy from spreading a short chord is bounded by the loop expansion. A length-$p$ loop has summed squared chord multiplicity at most $p^2$, and $1-\mathbb E\cos(j\delta\Phi)\le j^2/(m+1)$. This gives a spread price at most $\mathcal T\sum_{p\ge4} c_p(zx)^p p^2/(m+1)$ over even $p$. A loop that reads the ring holonomy has length at least four times the block count, so its remaining effect is bounded by the corresponding trace tail.

For a single fixed trial graph, the diagonal rewiring charge is at most $\gamma Q$, and the full rewiring operator is nonnegative. At $L=6$, with 216 records and 18 blocks, $\epsilon=10^{-11}$ and $\gamma=10^{-7}$, the certificate gives a chain advantage of **$3.21157\times10^{-6}$ per vertex**. The bound persists for cubic sides that are multiples of six because the winding remainder decreases. The lower bound on any state supported on cubic graphs uses the smallest instantaneous cubic matter energy and positivity of both electric and rewiring energies.

The certificate also works at the pinned rewiring rate $\gamma=0.1$ and $\epsilon=10^{-18}$. An Eulerian orientation of the even-degree chain lets a circulation of magnitude $250{,}000$ shift every through-flux while preserving Gauss. Choose its overall sign to make the electric cross term nonpositive. The shifted electric cost is bounded by $\epsilon(D_0+zC^2)/2$, where $C$ is the circulation magnitude. An edge is removable only if both shifted leg fluxes vanish. The second-moment bound gives a rewiring charge no larger than $\gamma D_0/(2C^2)$ per vertex. The flux shift leaves every compact phase expectation and the static band energy intact. This is a permissible high-flux trial in the untruncated integer law. The resulting certified advantage is **$4.58433\times10^{-6}$ per vertex**. [Explicit graph and finite-coupling bounds](native_band_results.json)

These comparisons rule out automatic cubic ground-state selection across the tested native regimes. They concern energy ordering. Formation rates, nonequilibrium persistence and the geometry of the true global ground state would require their own derivations.

## 3. Occupation and current supply a gapped canonical pair

Fix the matter bits and integer leg fluxes in CP-12. Any edge with a hole or nonzero electric record is forced to be present. Let $F$ be the number of forced edges, $S=\binom N2$ the number of possible edges, $L=S-F$ the eligible labels and $q=Q-F$ the eligible occupied count. When $0<q<L$ the rewiring term is the Laplacian of the swap graph of $q$-subsets of $L$ labels, with coefficient $\gamma/S$. Its eigenvalues and multiplicities are

$$
\lambda_r=\frac{\gamma}{S}r(L+1-r),\qquad
m_r=\binom Lr-\binom L{r-1},\quad
0\le r\le\min(q,L-q).
$$

This spectrum follows by nesting the spaces spanned by the occupancy indicators of all $r$-element subsets. The swap Laplacian on an indicator of a given $r$-subset is $r(L+1-r)$ times that indicator plus a linear combination of $(r-1)$-subset indicators. The dimensions of the successive independent quotients give $m_r$.

For centered weights $f_e$ on eligible labels, let $X_f=\sum_e f_e n_e$. Acting on the uniform fixed-count ground state gives a first-excited vector of frequency $\Delta_{\rm rw}=\gamma L/S$. The covariance is

$$
\langle X_f X_g\rangle
=\frac{q(L-q)}{L(L-1)}\sum_e f_e g_e,\qquad
\langle[X_f,\dot X_g]\rangle=2i\Delta_{\rm rw}\langle X_f X_g\rangle.
$$

The dot is the physical swap current. Centered orthogonal $f,g$ can carry two independent charted quadrupole patterns. Normalizing by this measured commutator produces two canonical pairs at the level of the linear response. The retarded poles have the same frequency for every such wave profile. In a thermodynamic sequence with $Q=O(N)$, the gap tends to $\gamma$ uniformly over the nontrivial frozen fibers. A fixed-norm shape probe of the uniform neutral fiber also has oscillator strength proportional to $Q/S$. The occupation spectrum is therefore a concrete native conjugate response with neither the gap nor the residue required of the gravitational tensor.

I extracted four fixed matter and flux fibers from the exact 24,525-state native matrix. Their gaps are 0.10, 0.09, 0.08 and 0.07 with spectral errors below $1.1\times10^{-15}$. Both quadrupole probes exhaust the same gap with the predicted canonical normalization. The full matter terms can mix the fibers. The conditional spectrum by itself gives no bound on a dressed collective pole in that interacting problem.

There is a useful locality comparison. For any occupation-independent graph of exchange rates, $H X_f|{\rm uniform}\rangle=X_{\Delta_{\rm swap}f}|{\rm uniform}\rangle$, where $\Delta_{\rm swap}$ is the one-label weighted graph Laplacian. A nearest-neighbor swap instead gives $\omega=2J_{\rm swap}(1-\cos kh)$ in the one-dimensional reference. Halving the wave number at size 64 changes its frequency by a factor 3.99759. Localizing a bare swap still produces a quadratic frequency. The existing independent-coframe torsion construction needs both different kinematics and a calibratable stress residue. [Native commutators and local control](native_coframe_results.json)

## 4. A growth rule that selects continuing distinctions

Keep two independent probes and the reciprocal angular law. For a candidate response dimension $d$ and relative rapidity $D$, the own-frame direction cosine $u$ away from the peer has density proportional to $(1+\beta u)^{3-d}$ against the uniform sphere measure, where $\beta=\tanh D$. For $d=1$ the sphere is the two rays. Each completed pair stage has intrinsic increment rapidity $r_n=\log(\tau_{n+1}/\tau_n)\sim1/n$ with $\tau_{n+1}^2=\tau_n^2+2\ell\tau_n$.

Set $\Gamma=\cosh D$, $\chi^2=(\Gamma-1)/(\Gamma+1)$ and $q_{\min}=[(1-\beta)/2]^2$. The first score measures the squared contrast of the two response labels in their midpoint frame. The second is the reciprocal of the worst-direction one-replacement scale. Compare two activations, one charging this replacement scale and the other charging the full adaptive clock:

$$
p_n=1-e^{-s r_n\,\chi^2 q_{\min}},\qquad
p_n^{\rm clock}=1-e^{-s r_n\,\chi^2/T_n},\qquad
T_n=\left\lceil\frac{\log(1/\varepsilon_n)}{-\log(1-q_{\min})}\right\rceil .
$$

The rate $s$ controls the amount of activation per intrinsic increment and the mixing tolerances $\varepsilon_n$ are summable. The same rule is used by every competing chart. It can score a completed two-endpoint comparison as either a usable birth or a failed attempt. It gives zero score to identical records, and large boost reduces the score through its physical comparison cost. The activation rule and access to the paired response are additions to the developmental model.

Let $b(D)=\mathbb E[u]$. The exact conditional mean from independent endpoint directions is

$$
\mathbb E[\Gamma_{n+1}-\Gamma_n\mid\Gamma_n]
=\Gamma_n\sinh^2 r_n(1+b^2)
+2\cosh r_n\sinh r_n\,b\,\sinh D .
$$

Direction reweighting gives $b<0$ for $d>3$, $b=0$ for $d=3$ and $b>0$ for $d<3$ whenever $D>0$. The sign and monotonicity follow by differentiating the mean in $\beta$. The derivative is $(3-d)$ times the covariance of the increasing functions $u$ and $u/(1+\beta u)$. For fixed $d\ne3$, $|b|\ge c_d\tanh D$ for some $c_d>0$, by the nonzero linear term at zero and monotonicity away from zero.

- For $d>3$, apply the inward drift to $V=\Gamma-1$. It gives $\sum_n r_n\mathbb E V_n<\infty$ since $\sum_n r_n^2<\infty$ and $\beta\sinh D\ge V$. As $\chi^2\le V$, the cumulative activation probability is finite.
- For $d<3$, use the bounded function $1-\Gamma^{-4}$. The ratio $\Gamma_{n+1}/\Gamma_n$ lies within $e^{\pm2r_n}$. Its Taylor expansion gives a conditional increase bounded below by a positive constant times $r_n\Gamma^{-4}\beta^2$ minus $O(r_n^2)$. Summing gives a finite total expectation of $r_n\Gamma^{-4}\beta^2$. It dominates either activation probability up to a constant since $\chi^2\le\beta^2$ and $q_{\min}\le\Gamma^{-4}/4$. This argument needs no assumption of unconditional runaway from an initially coincident pair.
- At $d=3$, the ideal steps are independently isotropic in each endpoint frame. Components rescaled by $\prod\cosh r_n$ satisfy the martingale relation, and the square-summable rapidity steps give almost-sure finite frame limits. Isotropy about the first random updated frame and the continuous first sphere law make each limit atomless. The pair has a finite positive limiting relative rapidity almost surely. Thus $p_n$ is asymptotically a positive constant times $1/n$. With $\varepsilon_n\asymp n^{-2}$, $p^{\rm clock}_n$ is asymptotically a positive constant times $1/(n\log n)$.

Summable finite-clock mixing errors preserve these conclusions. For the drift proofs the extra term is at most $O(\varepsilon_n r_n)$ times the corresponding bounded or relative scale. For the critical pair use conditional coupling to independent isotropic steps. Almost surely there are only finitely many mismatches. Conditional Borel–Cantelli gives finitely many activations away from $d=3$ and infinitely many at $d=3$. The conditional counting martingale gives growth proportional to $\log n$ or $\log\log n$ at the critical dimension for the two prices. These are slow asymptotic rates. Actual growth also needs carrier delivery, reuse and continued traffic. The activation test does not itself create the proposed response charts or the couplings between them.

### Finite replay and controls

I used 1,024 independent pairs per dimension through stage 16,384. The directions are exact draws from the stationary ideal kernel. The clock budget and activation prices are scored analytically from each sampled relative state. No individual high-cost probe streams were simulated.

| Candidate $d$ | Median final $D$ | Mean new activations, stages 4,097–16,384 | Mean with full clock price |
|---:|---:|---:|---:|
| 1 | 18.3090 | 0 | 0 |
| 2 | 9.94051 | 0 | 0 |
| 3 | 1.24524 | 1.13086 | 0.05859 |
| 4 | 0.03227 | 0.08203 | 0.00293 |
| 5 | 0.01329 | 0.01074 | 0 |
| 6 | 0.01062 | 0.00684 | 0.00098 |

With the distinctness score removed, the low-boost synchronizers dominate the late comparison. For instance $d=5$ gives 127.71 late activations from inverse replacement price alone compared with 9.76 at $d=3$. With the price removed, the separating $d=2$ pair gives 519.08 against 167.03 for $d=3$. With the full clock price, $d=4$ still leads $d=3$ in cumulative expected activations through the scored horizon because early stages contribute substantially. The late rate and the asymptotic count distinguish ongoing growth from an early lead. [Replay and ablations](distinctness_growth_results.json)

The selection theorem acts on already admissible response charts under a specified activation interaction. Its rate is a candidate mechanism for developmental selection. The native ground-state comparison shows why a static energy argument for cubic assembly cannot substitute for that interaction. A self-contained realization would have to obtain the charts, the activation and the force response from the same physical record dynamics.

## Reproduction

Use the [pinned model.py](https://github.com/ryangrvr/TestingGRUT/blob/7be83fc1f3d6a5799f11a587d3df5abc023dda4f/research/constructive_physics/attempt12/model.py) with Git blob c41b5d28485a2b962ccfa2c989ba3fccceb4918e. Run from this directory with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B native_band.py --cp12-model /path/to/model.py --output native_band_results.json
python3 -B native_plaquette.py --cp12-model /path/to/model.py --output native_plaquette_results.json
python3 -B native_coframe.py --cp12-model /path/to/model.py --output native_coframe_results.json
python3 -B distinctness_growth.py --output distinctness_growth_results.json
~~~
