# Scientific controls for Research Edition 1.0

The four results below use the state preparations and comparisons specified before numerical evaluation. Run both replays with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Set BLAS and OpenMP to one thread. To compare in this environment, save standard output and compare it with the named JSON. On another environment use the tolerances in the frozen specification. Independent review is pending.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B relational_replay.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B physical_replay.py
~~~

[Specification](TEST_SPEC.md) · [Relational results](RELATIONAL_RESULTS.json) · [Physical results](PHYSICAL_RESULTS.json)

## Permutations, observable algebras and physical endpoint tags

Take the Hilbert space with orthogonal graph basis vectors and the permutation representation \(U_\pi|G\rangle=|\pi G\rangle\). Three models are distinct.

1. If permutations act as an ordinary physical symmetry, the Hamiltonian can commute with \(U_\pi\) on the whole labelled state space. Label-resolving effects can be part of its physical algebra.
2. If the allowed effects commute with \(U_\pi\), states are read through the invariant algebra. In the representation decomposition \(\mathcal H=\bigoplus_\lambda V_\lambda\otimes M_\lambda\), the invariant algebra is \(\bigoplus_\lambda I_{V_\lambda}\otimes\mathcal B(M_\lambda)\). Its statistics depend on the sector weights and the states on their multiplicity spaces. One can compute them by averaging the density operator over the group.
3. A strict gauge choice used in this control selects the invariant vectors as physical states and restricts the generator and effects to that subspace. The resulting orthonormal orbit basis consists of the uniform **coherent** sums of the labelled configurations in each orbit. Choosing this physical sector goes beyond the symmetry of the generator. Other physical constraints and reference systems could produce other state spaces.

For even \(N\) there are \(\Omega_N=(N-1)!!\) labelled perfect matchings. Their logarithmic count is \(N(\ln N-1)/2+\ln(2)/2+O(1/N)\). The pure orbit state \(|u\rangle\) and the equal incoherent mixture on the labelled basis have invariant-algebra contrast \(1-1/\Omega_N\). The invariant effect \(|u\rangle\langle u|\) attains the unconstrained trace distance. The two states therefore remain distinguishable with all invariant effects. The strict invariant-vector space at fixed perfect matching has dimension one. For all partial matchings its dimension is \(\lfloor N/2\rfloor+1\), one vector for each bond count.

Add distinct, ordered physical role tags which transform along with the vertices. At fixed perfect matching, with \(N\ge4\), there are two invariant orbit vectors. The tag holders are paired with each other or lie in different pairs. Pair occupancy relative to the two tags is an invariant relation and can carry a classical bit. The tags' existence and readable roles are supplied in this check. No absolute partner names are restored. With boundedly many tags the orbit counts still incur at most polynomial extra factors. Orbit dimension here counts all linear combinations of the declared basis states. Different ensembles on the space can have different entropies.

The tags permit an operational shortcut to be tested in the very same quotient. From an invariant perfect state with the tags in different dimers, place an excitation at the sender. Define the receiver effect by excitation at its tag. Use the screened capacity-one law of the prior control. Two dimer deletions followed by a weak free-to-free hop are the first successful terms. Each source graph contributes two deletion orders. Each target graph with four free vertices including both tags has two preimages. Thus the matrix element of \(H^3\) for the normalized source and target orbits is \(2\sqrt{2}/(N-1)^2\) in the declared units. Both earlier powers give zero. These coefficients agree with an explicit expansion in labelled states. The squared arrival amplitude begins at \(2t^6/[9(N-1)^4]\). Identifying simultaneous relabellings preserves a viable dynamical path between these physically defined endpoints.

The distinct particle, internal tag, and graph observable assumptions matter. This example does not select which permutation description nature realizes. It also leaves the physical cost and generation of tag registers open. [Reference frames and superselection](https://arxiv.org/abs/quant-ph/0610030)

## Formation at capacity two

For a simple graph of degree at most two every component is a path or a cycle. Write the orbit label as two sorted lists of component lengths. Allow cycles of length three and above. The generating series for the number of strict invariant orbit states is
\[
\prod_{j\ge1}(1-x^j)^{-1}\prod_{j\ge3}(1-x^j)^{-1}.
\]
The logarithmic count is \(O(\sqrt N)\). For example the coefficient is bounded by \(e^{sN}\prod_{j\ge1}(1-e^{-sj})^{-2}\). Expanding its logarithm as a sum over \(m\) and using \(1/(e^{sm}-1)\le1/(sm)\) gives an exponent at most \(sN+2\sum_{m\ge1}1/(sm^2)\). Taking \(s=N^{-1/2}\) proves the bound. This estimate concerns the graph sector, with finite tags or matter needing their own state accounting. Equal weighting of orbit states and equal weighting of labelled graph configurations also define different ensembles.

The stationary organizer adds and deletes one edge with amplitude \((N-1)^{-1/2}\) when the degree bound allows it. Between orbits, the normalized matrix element is the square root of the product of the forward and reverse allowed-toggle counts times this amplitude. From a pair of disjoint paths it counts endpoint connections and reverse splitting along the combined path. The other move closes an existing path and reverses it by deleting a cycle edge. The full labelled graph calculation through six vertices agrees with the orbit reduction. This factor from orbit sizes is necessary to retain the labelled Hamiltonian on its invariant sector.

The spectral norm of the matrix between consecutive edge grades is at most \(N/\sqrt{2}\), by bounding its row sums by the number of deletions \(N\), and its column sums by the number of possible insertions \(N(N-1)/2\), including the common amplitude. Summing the raising and lowering terms gives \(\|H_N\|\le\sqrt{2}N\). This energy bound does not itself prove convergence of the time evolution as \(N\) grows.

| Vertices | Probability of a component on at least half the vertices at \(t=1\) | At \(t=2\) | At \(t=4\) |
|---:|---:|---:|---:|
| 8 | 0.50795 | 0.96010 | 0.55682 |
| 16 | 0.08074 | 0.82897 | 0.33734 |
| 20 | 0.02844 | 0.79098 | 0.29132 |
| 24 | 0.00961 | 0.76185 | 0.26323 |
| 28 | 0.00315 | 0.73623 | 0.24485 |

At \(N=28,t=2\) the largest fraction is \(0.63203\) in mean with standard deviation \(0.19056\). The model can dynamically form long components. It misses the frozen probability target of 0.80 at both early samples for each of the largest three systems. The samples do not track the lifetime of any one component. The occupied-link graphs also have at most linear ball growth, by the supplied degree bound. The candidate can be rejected for the stated finite target while leaving open other laws and a later scaling test.

## Fixed-support readout and uniform memory protection

Let \(\Gamma_M\) be the bare normalized left end mode for the prepared open Ising chain, \(r=h/K\in(0,1)\), and \(P_\ell=\prod_{j\le\ell} X_j\). For \(M>\ell\), the exact decomposition into two normalized anticommuting strings is
\[
\Gamma_M=a\Gamma_\ell\otimes I+bP_\ell\otimes\Gamma_{M-\ell},
\quad
a=\frac{\mathcal N_M}{\mathcal N_\ell},
\quad b=\frac{\mathcal N_M r^\ell}{\mathcal N_{M-\ell}},
\quad a^2+b^2=1 .
\]
Let \(V\) be any Hermitian interaction supported on the first \(\ell\) blocks and a separate apparatus, with tensor identities implicit. On the two tail eigenspaces, its commutator has the two blocks
\[
a[V,\Gamma_\ell]\ \pm\ b[V,P_\ell].
\]
The full norm of \([V,\Gamma_M]\) is the maximum of their norms, bounded below by each individual weighted commutator norm. Direct matrices check this identity for the seeded arbitrary interactions and the mode-truncated reader. For fixed \(\ell\), \(b\) tends to \(r^\ell\).

To see how this bears on physical readout, take two chain preparations related by the full symmetry \(P_M\), with a common apparatus state and pointer-only effects. Put all added writer, reader or reserve terms inside \(V\) on its declared support. If a free apparatus Hamiltonian is present, it acts as identity on the chain. The bare Ising Hamiltonian commutes with \(P_M\). Comparing \(U_t\) with \(P_M U_t P_M\) by Duhamel's formula gives \(D_{\mathrm{ptr}}(t)\le t\|[V,P_\ell]\|/\hbar\). Restriction to the apparatus erases the final chain-only \(P_M\). Consequently
\[
\|[H_{\mathrm{mem}}+V,\Gamma_M]\|
\ \ge\
\max\!\left(0,\frac{b\hbar D_{\mathrm{ptr}}(t)}{t}
-2K\mathcal N_M r^M\right).
\]
A fixed-support interaction resolving the symmetry-related histories by a fixed time with nonzero contrast cannot retain the original exponential **uniform commutator certificate for the bare mode**. The inequality says nothing about a dressed mode, the actual error for particular input states, instruments with growing support, different history comparisons, or the use of a syndrome or independent backup. The tests implement readout here. They leave actual repair and recharge under the same Hamiltonian open. The historical restoration and physical renewal fixtures supply meaningful controls for that next integration.

## Mediated interaction and available records

The [28 November derivation](GRUT_Gravity_Coherence_and_Physical_Records.md) gives the two-path phase diffusion model, exact partial-transpose test and instantaneous classical-feedback realization on the nonentangling side. The new density-matrix computation reproduces the pair and collective examples to nine quoted decimal places. The sign of the collective eigenvalue requires the supplied coherent source pair and independent dephasing rates. In the Gaussian monitoring example, the independent readout error is a specified physical resource, and local correction uses its actual covariance.

For the controlled displacement comparison, choose \(\hbar=1\) and branches \(a,b\in\{0,1\}\). In a calibrated interaction picture, the generator is additive in the branch labels with linear observables \(L(df_A),L(df_B)\). Their commutator is \(i\Omega(df_A,df_B)I\). Both control paths close. Applying the Weyl multiplication rule along each path and discarding single-arm phases gives the mixed phase \(\Phi=\oint\Omega(f_A,df_B)\) up to the convention for orientation. The covariance norm \(\|f\|_\sigma=\mathrm{sd}_\sigma L(f)\) satisfies \(|\Omega(f,g)|\le2\|f\|_\sigma\|g\|_\sigma\) by the commutator variance inequality on the stated domains. Denote the lengths by \(B_A,B_B\). Pick opposite arc-length points of \(f_A\) and their affine midpoint \(m\). Each point of \(f_A\) is within \(B_A/4\) of \(m\) because its two arc distances to the endpoints sum to \(B_A/2\) on a half loop. Subtracting \(m\) changes no closed-path phase. Integration gives \(|\Phi|\le B_A B_B/2\). These lengths are integrated coupling uncertainties in units of \(\hbar\). Work and stored energy require separate measurements.

An oscillator rectangle attains the bound in the vacuum covariance. A smooth example has ratio \(|\Phi|/(B_A B_B/2)=\pi/4\). Four rotations of a prepared qubit bus give \(|\Phi|=\pi/3\), \(B_A=B_B=\pi/\sqrt6\), and the same-budget linear bound \(\pi^2/12\). The qubit returns to the same ray on every branch. The comparison distinguishes the specified generator classes by their calibrated intermediate resources. Its logic uses established Weyl dynamics and conditional phases. A claim of priority for the budget formulation requires a more focused literature review. The seeded numerical examples are in-house checks. [Geometric trapped-ion gates](https://doi.org/10.1103/PhysRevLett.82.1971)
