# Fermion exchange fixes a relative record phase

## The sign is an occupied permutation

The work excitation begins in a single localized state. The matter state is a single occupation vector. On either route, the ordered product of the four elementary orbital-exchange operators is the fermionic lift of its single-particle permutation. This follows directly from the anticommutation algebra: a mode transformation sends each creation operator to the corresponding transformed creation operator, and acts as the identity on vacuum. The result on a product of creation operators comes from reordering that product into the chosen Fock basis.

The reference route has identity permutation. The exchange route is the orbital permutation $(0\ 2)(1\ 3)$ with the parking modes fixed. Its action has sign determined by the **restriction to the occupied orbitals** when the occupation returns to itself. For an active pair at $(0,2)$,

$$
c_0^\dagger c_2^\dagger|\mathrm{vac}\rangle
\longmapsto c_2^\dagger c_0^\dagger|\mathrm{vac}\rangle
=-c_0^\dagger c_2^\dagger|\mathrm{vac}\rangle .
$$

The same argument applies to the occupied pair $(1,3)$. The full orbital permutation is even. Its restriction to either alternating occupied pair is odd. With both particles parked, the occupied restriction is the identity. The microscopic composition determines whether the two work records acquire relative phase $\pi$ or zero. Since the initial matter and work states each occupy a single configuration, the phase is generated during the traversal. Interferometry with a reference history is the established way to expose an exchange phase. [Roos et al., Physical Review Letters](https://doi.org/10.1103/PhysRevLett.119.160401)

The same sign arises from pure hops on the active $\{0,2\}$ path. The exchange route visits occupations $\{1,2\},\{1,3\},\{2,3\},\{0,2\}$. Its last $3\to0$ hop has a minus sign in the ordered basis. The corresponding reference path visits $\{1,2\},\{1,3\},\{1,2\},\{0,2\}$ with total sign plus. Every exchanged pair of modes has exactly one particle at the moment it is used. For the parked preparation each pair is vacant. Neither main history acts on a doubly occupied gate pair.

An individual hop sign can change under a different ordering of the orbitals. The relative sign compares the two complete amplitudes with the same final matter and a fixed detector. A simultaneous change of physical coordinates for all couplings and the detector preserves it. If independent phases are acquired during orbital motion or the work exchanges, the observable includes those phases along with the fermionic sign. The test uses real couplings in a fixed physical calibration and matched route energies.

## What the matched calibration can determine

With the detector coupling cut, the work graph is a tree. Let $W_x$ be the product of the physical gates along the unique path from the source to address $x$, and take $W_s=I$. The change of frame $\oplus_x W_x$ conjugates the passive full Hamiltonian to the scalar work tree tensored with the matter identity. Thus the **entire** source return operator is the same for active and parked matter at every energy. The individual record-mode populations also agree at all times. This result needs unitary local gates along the tree, and no added independent matter Hamiltonian in the propagation. It holds for the additional phase control described below.

For the symmetric path amplitude $a_4(t)$ at the terminal stage, its state with the two physical record modes is

$$
\frac{a_4(t)}{\sqrt2}
\big(|q_A\rangle\otimes|F_A\rangle+|q_B\rangle\otimes|F_B\rangle\big).
$$

Tracing matter gives an occupation of the balanced mode

$$
P_{r_+}(t)=\frac{|a_4(t)|^2}{2}\big(1+\operatorname{Re}\langle F_A|F_B\rangle\big).
$$

That is its trace distance from the no-work preparation for this receiver. The three overlap values $+1,-1,0$ give a bright record, a dark record, and half the total record population. In the orthogonal control the final matter occupations differ, so the unobserved matter retains which route occurred. The value zero in that overlap has a different origin from destructive interference between identical final matter states.

The relative phase also survives elimination of the intermediate addresses. Keep $s,q_A,q_B$ in the common returned matter configuration. The two arms are spectrally identical. Their induced couplings to the retained source are $b(z)$ and $\chi b(z)$ with the same scalar function of energy, and $\chi$ the occupied permutation sign. This follows by performing the tree conjugation before the Schur complement, then transforming the three retained addresses back to the fixed physical coordinates. The computed ratio is $+1$ for the parked pair and $-1$ for either active pair at all sampled complex energies. The source response alone cannot recover that relative sign.

## The physical receiver and the timing window

The always-active detector couples with equal positive strengths to the two terminal work modes. For overlap $-1$ these couplings cancel on the invariant space reached from the localized work source. They act only on the orthogonal branch combination. Dark receiver population is therefore exactly zero for the specified source at every time. Matched changes to corresponding rates and on-site energies preserve this invariant space. Opening the detector closes the physical loop that compares the two transports. It can change the source dynamics in the bright case. Source and intensity matching above refer to the passive calibration before that common coherent receiver is coupled.

For overlap $+1$ the source, four paired stages and detector reduce to the weighted six-site path with rates $J\sqrt{k(6-k)}$, $k=1,\ldots,5$. This is the symmetric subspace of five independent spin flips of strength $J$. In that representation the source is the all-down state and the detector the all-up state, so

$$
P_d(t)=\sin^{10}(Jt/\hbar),\qquad
t_*=\pi\hbar/(2J).
$$

There is unit collection at $t_*$ and a lower bound $\cos^{10}(\pi/20)=0.8834851837\ldots$ on the continuous interval $[0.9t_*,1.1t_*]$. No choice of input phase or observation time following the measurement is involved.

The same result gives the receiver effect on the whole initial matter sector. Let $M$ be the second-quantized orbital permutation $(0\ 2)(1\ 3)$, with $M^2=I$ and $M=M^\dagger$. In the tree frame the reference terminal couples to the detector with $I$ and the exchange terminal with $M$. Each matter eigenstate of $M$ evolves in its own bright or dark work sector. Consequently one stationary detector measures

$$
P_d(t\mid\rho_F)=\sin^{10}(Jt/\hbar)\operatorname{Tr}\!\left[\rho_F\frac{I+M}{2}\right]
$$

for an arbitrary initial matter state $\rho_F$ in the declared sector. At $t_*$ the induced binary effect is the even-eigenvalue projector of the physical exchange operator. It has rank seven in the fifteen-dimensional two-fermion sector. The replay reconstructs this entire effect from full propagators. The occupation comparison uses states prepared without any coherence between matter configurations.

If a perturbation to the full Hamiltonian has norm at most $\epsilon$, Duhamel gives a state-vector error at most $t\epsilon/\hbar$ for the same preparation. Projection yields $P_d^\mathrm{dark}(t_*)\le (t_*\epsilon/\hbar)^2$ and $P_d^\mathrm{bright}(t_*)\ge1-(t_*\epsilon/\hbar)^2$. The live matter-hopping comparison uses this certificate and propagates the extra terms in the full Fock space.

## The scope of the derived phase

Within a pair-supported interaction class, the derivation needs only the measured vacuum and one-particle blocks of each work-step matter operator. An even number-preserving operator supported on the two addressed fermion modes has blocks of dimensions $1,2,1$. Both main input histories are entirely in the first two blocks at each step, including at the inverse. Changing the two-occupied block therefore leaves the whole reached subspace and the detector prediction invariant. The cut and direct occupied-to-empty hop audits confirm this. As an alternative sufficient premise, the local action can be established as the number-conserving quadratic lift of a physical one-body mode exchange. Linear transformation of creation operators and its vacuum action then fix all occupation sectors.

Pair support is a substantive physical premise. Number conservation and the correct one-fermion calibration on their own permit additional phases. The strongest adverse control adds $e^{i\pi n_2(n_0+n_1)}$ to the first exchange-arm step. It commutes with the mode exchange at that step and acts identically in all zero- and one-particle sectors. It leaves every entry magnitude of the two-particle generator unchanged. With the detector cut its source Green function and both individual record population histories still match exactly. For the active input $(0,2)$ it adds a minus sign at that step, compensating the fermion exchange sign and restoring the bright output. For $(1,3)$ its phase is absent at that step because orbital 2 is vacant, and the detector remains dark.

The adverse arm respects fermionic statistics. It changes the total phase by an independently allowed dynamical interaction involving a spectator. To use this result as an architecture test, bound such terms by measuring the physical action of the local exchanges with nearby spectators present or by deriving the relevant pair support from a microscopic law. The estimates above then give a quantitative comparison for a fixed readout. The construction derives the record phase from placement and exchange statistics within that certified class. It supplies the square, work routes, real coupling calibration and receiver. It therefore establishes a conditional answer to the specific receiver ambiguity, with independent microscopic support and a distinction from ordinary many-body physics still needed for the broader foundational claim.
