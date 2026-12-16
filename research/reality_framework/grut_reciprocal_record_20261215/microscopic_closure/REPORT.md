# Magnetic pressure, native electric stiffness, and autonomous formation

The magnetic pressure failure has a constructive resolution and a measurable tradeoff. A single determinant gives the gauge, record and ruler fronts a common causal cone. It recovers the entire static Born–Infeld energy after recalibration. It changes the original ruler–photon comparison and the two live polarization spectra. A second construction preserves the original stationary optics for unloaded rulers and has its own finite-load limit.

The full CP-12 electric Hamiltonian retains a positive virtual loop coefficient at strong coupling. The exact angle distribution remains spread, and the signed current impulse is small. The winding test achieves unfiltered hot–cold agreement in a higher-capacity reference. A separate closed Hamiltonian now transfers distinction into a boundary on the grown support without a timed stop. [Protocol and follow-up comparisons](PROTOCOL.md)

## 1. Diagnose and repair the magnetic pressure limit

### The two stresses

Use $q=(r,\chi)$, $r=\log u$, and $K_q=\operatorname{diag}(1,e^{-2r})$. The reciprocal response matrix has unit determinant, trace tension $T=b^2\operatorname{tr}R/2$, and positive record kinetic coefficient $I$. In the split law, put $h=g+b^{-2}\sum dZ^2$ for the ruler fields. The saturated record induces $\widehat h=h+(I/T)K_q(dq,dq)$. The material density contains the scalar volume term $-T\sqrt{-\widehat h}$ and the Maxwell field on $h$.

At homogeneous pure magnetic flux and constant rulers, measure energy densities in $b^2$. The inclusive material Hamiltonian is $E$, the magnetic part is $U$, and the scalar-volume energy is $E-U\ge T$. The transverse ruler reads the pressure margin $T^2/(E-U)-U$. Even at zero record velocity the margin is $T-U$. A sufficiently displaced record at high flux makes $U$ exceed $T$. The problem can therefore remain after saturation of record velocity. The exact homogeneous first-failure inclusive energy is $a/\sqrt{a-1}$ for $a=(B/b)^2\ge2$. Its excess over the relaxed minimum $\sqrt{1+a}$ shrinks as $1/(2a^{3/2})$. Any derivative-only modification that preserves the same static pressure on all off-equilibrium constant records inherits the zero-velocity failure. The previous expanding unit-flux energy bound and its causal trajectory remain valid in their stated domain. [Previous pressure proof and data](../live_closure/REPORT.md#1-what-kinetic-saturation-fixes)

### A single determinant

Put the gauge two-form in the same material determinant with the weak-field normalization fixed:

$$
\mathcal L_{\rm mat}
=-T\sqrt{-\det(\widehat h+f)}
-\frac{\chi}{4}F_{\mu\nu}\widetilde F^{\mu\nu}\sqrt{-h}
+b^2\sqrt{-g},
\qquad f=\sqrt{u/T}\,F .
$$

The axion term is metric independent as a density. Keep the Einstein action of the existing effective theory. Define the covariant open metric and its inverse by

$$
G=\widehat h-f\widehat h^{-1}f,\qquad
S=\big[(\widehat h+f)^{-1}\big]_{\rm sym}=G^{-1}.
$$

The calibrated scalar coefficients can depend on undifferentiated $q$ without changing the principal calculation. Freeze all backgrounds at a point and choose normal amplitudes for the ruler and record graph. If $V$ is the matrix of their scaled gradients and $y$ the scaled vertical field perturbation, set $\xi=\widehat h^{-1}Vy$ and $|\eta|^2=|y|^2-\xi^T\widehat h\xi$. The squared norm is positive for a nonzero vertical amplitude when $\widehat h$ is Lorentzian. For a plane covector $k$, decompose the gauge amplitude into $a+\iota_\xi f$, with the transport term involving the same tangential projection. With $A=1+\varepsilon\,\xi\otimes k$, the varied symmetric metric is $A^T\widehat h A+\varepsilon^2|\eta|^2 k\otimes k$. Pulling out $A$ leaves the normal metric increment and the exterior variation $k\wedge a$.

The rank-two determinant lemma gives a direct principal formula. For $M=\widehat h+f$ and a plane gauge variation $k\wedge a$, write $M^{-1}=S+\mathcal A$ and put $s=k^TSa$, $t=k^T\mathcal A a$. Its determinant ratio is

$$
1-2\varepsilon t+\varepsilon^2[(k^TSk)(a^TSa)-s^2+t^2].
$$

The term $t^2$ cancels the squared linear term of the square root. The factor $\det A$ is linear and cancels the mixed quadratic terms from the tangential change. Together the principal second variation of the matter density is

$$
-T\sqrt{-\det M}\,
\left[(k^TSk)(|\eta|^2+a^TSa)-(k^TSa)^2\right].
$$

This gives the open metric for both physical gauge polarizations and the normal record and ruler modes. The remaining metric wave block in harmonic gauge uses $g$. For $\det M/\det\widehat h>0$ on the Lorentzian Born–Infeld branch, a frame with parallel electric and magnetic fields gives transverse squared speed $(1-e^2)/(1+m^2)$ in the $\widehat h$ frame, with $e^2<1$. Null backgrounds give the same causal inclusion by the null rank-one form of $G$. Both cones lie inside the reference cone because the induced increments of $\widehat h$ are positive squares. Time evolution on a common spacelike slicing has positive principal kinetic forms after gauge reduction. The direct plane-jet calculation at simultaneous background loads matches the independent principal expression to $2.21\times10^{-7}$ in 72 cases. [All-field Born–Infeld cone reference](https://doi.org/10.1103/PhysRevD.63.064006) · [Principal replay](magnetic_results.json)

In the homogeneous magnetic sector with no background ruler load, write $p_r$ for local canonical record momentum and use $b=I=1$. The energy is

$$
E=\sqrt{T^2+TuB^2+T p_r^2},\qquad
p_\perp=1-T^2/E,\qquad
c_\perp^2=(T/E)^2 .
$$

Thus positive finite energy leaves a positive transverse front even when the scalar momentum or magnetic loading is strong. With expansion the energy is nonincreasing when the transverse rates expand and the total volume expands. Then $c_\perp^2\ge E_{\rm initial}^{-2}$ since $T\ge1$. The old failing initial field and record give the split law's pressure crossing at $t\Omega=1.18204$. The determinant law with the same initial field and record has minimum sampled $c_\perp^2=0.0529168$ through time 9 and energy bound 0.0486455. The different constitutive energy changes its trajectory.

### Which calibration transfers

At constant $q$, the inclusive energy after the electric Legendre transform is

$$
E(R;D,B)=\sqrt{T^2 + T\operatorname{tr}(R W)+|D\times B|^2},
\qquad W=\begin{pmatrix}D^2&D\cdot B\\D\cdot B&B^2\end{pmatrix}.
$$

Let $\overline W=W/b^2$ have mean eigenvalue $a$ and half-splitting $w$. At given $t_R=\cosh s=\operatorname{tr}R/2$, align the larger eigenvalue of $R$ with the smaller one of $\overline W$. Minimizing over $s$ gives $\tanh(2s)=2w/(1+2a)$ and

$$
\frac{E_{\min}}{b^2}=\frac{1+\sqrt{(1+2a)^2-4w^2}}2.
$$

After subtracting $b^2$, this equals ordinary Born–Infeld energy with squared field scale $b_{\rm BI}^2=b^2/2$. This is an exact all-invariant rematch, including the mixed electric–magnetic term. The record equilibrium remains field-dependent. The original model had $b_{\rm BI}^2=b^2$. At fixed measured $b_{\rm BI}$ and $\Omega=b/\sqrt I$, the new vacuum photon coupling $\Omega/b$ is smaller by $\sqrt2$.

For propagation perpendicular to a pure background $B$, put $p=\sqrt{1+2(B/b)^2}$. The frozen ruler and high-frequency carrier use $c^2=1/p$, while elimination of the massive record at low frequency gives $c^2=1/p^2$. At the rematched unit field the values are $0.707107$ and $0.5$. At $k=\Omega$ the two live spectra are $(0.728940,1.366759)\Omega$ and $(0.728470,1.377896)\Omega$. The checked quadratic generator includes the record derivative coefficient from the determinant and the canonical electric–record mixing. The split model at the same measured field and gap gave the common poles $(0.780015,1.675050)\Omega$. A general Schur-complement reason for the ruler–photon difference is that a freely responding gapped record lowers the static photon stiffness when its mixing is nonzero. A ruler sharing the frozen open metric sees the unrelaxed stiffness. [Static, impulse and expanding results](magnetic_results.json)

The same static match also gives a vacuum scattering test. Call the two quartic invariants $(F_{\mu\nu}F^{\mu\nu})^2$ and $(F_{\mu\nu}\widetilde F^{\mu\nu})^2$. Each gets $g_\gamma^2/(32\Omega^2)$ from adiabatically eliminating its record at tree level. In the split model that is the entire coefficient $1/(32b_{\rm BI}^2)$. In the determinant the contact term and record exchange each contribute $1/(64b_{\rm BI}^2)$ to the same total. At matched static scale and mass, each two-photon pole residue and each partial decay width are therefore half that of the split theory. This comparison uses the shape of the vacuum scattering response and can be stated without a large applied magnetic field. At the earlier 10 GeV benchmark with a split width of 1.989 eV per record the determinant gives 0.995 eV at the same scale. The width here is the two-photon partial width. [Photon normalization](../live_closure/REPORT.md#4-what-the-photon-experiment-can-measure)

### A matched unloaded ruler

A separate modification targets the failing observable while retaining the split gauge and record law at zero ruler load. Define the dimensionless Maxwell stress endomorphism $M^\mu{}_\nu=uT_{\rm M}^\mu{}_\nu/b^2$ on $g$. In four dimensions $M^2=\sigma^2\,1$ with $\sigma^2=\operatorname{tr}M^2/4\ge0$. Choose its positive reciprocal response using $Q_0=(\sqrt{1+\sigma^2}\,1-M)g^{-1}$. For the record derivative load let $L=g^{-1}(I/b^2)K_q(dq,dq)$ and put

$$
Q_\sharp=e^{-L/2}Q_0 e^{-L^T/2}.
$$

Supply the quadratic ruler term $-\sqrt{-g}\,Q_\sharp(dZ,dZ)/2$. The stress part preserves the Maxwell eigenvalue difference and normalizes the two eigenvalues to have unit product. The load congruence composes at additive loads proportional to the same $L$. At the original stationary record, $\left(T/b^2\right)^2-\sigma^2=1$. Thus $Q_0$ is exactly the original stationary ruler tensor divided by $b^2$. At arbitrary live load, $Q_0$ is Lorentzian, and the Maxwell energy condition makes it negative on every reference timelike covector. Under the congruence the corresponding reference-raised vector follows $v'= -Lv/2$, so $d[g(v,v)]/ds=-g(v,Lv)\le0$. Consequently the new ruler cone stays causal at zero ruler background gradient. The newly prescribed ruler remains dynamical as a perturbation. Its small amplitude leaves the split carrier and record propagation unchanged at this exact background.

On the identical split magnetic trajectory the matched unloaded ruler has minimum sampled transverse squared speed 0.0353942. It inherits the stationary optical match and the original photon poles. Finite ruler loads add principal couplings to the matter. At $R=1$ and $F=0$ with a spatial ruler gradient $Z'/b=1.2$, the action gives record squared speed $1-(Z'/b)^2=-0.44$ along that gradient. This construction supplies a causal test-ruler limit. The unified determinant supplies a full coupled causal branch with a different calibrated optical comparison. A law satisfying both requirements remains to be selected.

## 2. The native loop survives strong electricity as a small virtual interaction

Use the same held three-path cube motif and the actual CP-12 fermionic and leg-electric Hamiltonian. The vectorized physical-basis construction independently matches the pinned small control, including its integer constraints, hopping signs and Wilson shifts. The largest regulated theta calculation has 1,079,251 states. Graph rewiring is held fixed. This calculation keeps the charged intermediate sectors and the full electric term. [Pinned CP-12 Hamiltonian](https://github.com/ryangrvr/TestingGRUT/blob/7be83fc1f3d6a5799f11a587d3df5abc023dda4f/research/constructive_physics/attempt12/model.py)

Let $P$ project onto the matter-neutral bond-filled sector and $Q=1-P$. For the exact full ground energy $E_0$, the effective neutral operator at that energy is

$$
H_{PP}-H_{PQ}(H_{QQ}-E_0)^{-1}H_{QP}.
$$

Read its off-diagonal elements from zero circulation to one unit around each oriented loop. The bare neutral operator is diagonal. All six dressed first-harmonic matrix elements are equal by the held motif symmetry to numerical precision. They remain positive as the electric coupling increases. Their energy-dependent nature matters. They score a virtual path in the polarized medium; at finite electric coupling they are not derivatives of the unconstrained many-body ground energy with respect to a prescribed classical angle.

| Native mass | Electric coefficient | Dressed first harmonic | TV distance of traced ground angle distribution from uniform |
|---:|---:|---:|---:|
| 1 | 0.10 | $9.46072\times10^{-4}$ | $1.32145\times10^{-3}$ |
| 1 | 0.25 | $3.87728\times10^{-4}$ | $4.92728\times10^{-4}$ |
| 1 | 1 | $2.16165\times10^{-5}$ | $5.23562\times10^{-5}$ |
| 1 | 2 | $1.67809\times10^{-6}$ | $7.54563\times10^{-6}$ |
| 4 | 0.25 | $1.05148\times10^{-8}$ | $1.89102\times10^{-8}$ |

The angle distribution is obtained by Fourier transformation in the two independent integer cycle currents and tracing out the fermion occupations. At the physical electric coefficient 0.25 the static chiral susceptibility is 0.30040, near the free-rotor value $8/(108\epsilon_E)=0.29630$ for this normalized angle reading. The physical ground state is nearly uniform in phase. At cutoff four the gauge-invariant forward and reverse loop impulses at electric coefficient 0.25 write opposite contrasts of magnitude 0.00311767 over the tested interval. Raising the electric coefficient to 1 still gives an odd response with peak magnitude about 0.002868. Its waveform can change sign within the interval. The exact exchange symmetry ensures opposite responses to reversed preparation; it gives no universal time-independent choice of sign. The cutoff-three and cutoff-four waveforms agree within the archived errors. The smaller cutoffs remain in the ledger because a kicked wave can have substantial population on their flux boundary.

An applied phase on the matter hop that shifts a dynamical leg is an exact electric-basis rephasing. The transformation is diagonal, $e^{i\alpha E_\ell}$. It commutes with the electric energy and supplies the hopping phase through the conjugated shift. The complete spectrum is therefore invariant under that change. A physical stiffness experiment requires a relative loop preparation or a separate phase reference whose response is scored. The signed Wilson readout and the virtual matrix element above meet that requirement in different ways. Neither selects a localized common hyperbolic record at the tested electric scale.

For comparison, the native held square gives the ratio of twice its dressed first harmonic to the electric coefficient of 0.04441 at mass 1 and electric coefficient 0.25. This is a local matrix element of the matter-generated magnetic energy. It calibrates how different this native regime can be from a supplied compact-flux reference with large magnetic stiffness. The fixed integer-Gauss large-volume phase still needs its own calculation. [Largest native replay](electric_L4.json) · [Ground phase and susceptibility](electric_readiness.json) · [Native square comparison](electric_square.json)

### Exact strong-electric asymptote

For a simple $s$-edge cycle the Wilson operation changes $2s$ native leg records by one unit each. Every shortest path makes these $2s$ elementary hops. Each downward hop into its target bond has to wait for its own bond to empty and for its source vertex to be filled from the next bond. These prerequisites give the alternating cyclic order of $2s$ times. At maximum time one of the $s$ downward hops is last. The remaining times form an alternating path of length $2s-1$. Thus the number of shortest paths is $s\,\mathcal E_{2s-1}$, where $\mathcal E_j$ is the Euler zigzag number. Any two permitted orders differ by swaps of disjoint bilinears. The matter permutation is one $s$-cycle and the leg incidences multiply to $(-1)^s$. The total hopping product has negative sign for each path, confirmed with the native fermionic signs for both loop orientations.

Every proper nonempty prefix is charged. A neutral prefix would have divergence-free circulation on a proper subset of the simple cycle, or would already have performed every hop. After $j$ hops the leading electric cost in that prefix is $j\epsilon_E/2$. In the projected resolvent the charged electric operator divided by $\epsilon_E$ is bounded below by $1/2$. The hopping and matter terms are bounded on the finite held support and the unshifted ground energy after removing the graph offset stays bounded as $\epsilon_E$ grows. Expanding the resolvent gives the leading coefficient even on the untruncated integer electric space. At cutoff at least one every shortest path also fits inside the regulator. Including the Schur sign and the even number of intermediate hops, the leading coefficient is positive:

$$
\mathcal K_s(\epsilon_E)=
\frac{s\mathcal E_{2s-1}2^{2s-1}}{(2s-1)!}
\frac{J^{2s}}{\epsilon_E^{2s-1}}+O(\epsilon_E^{-2s}).
$$

At unit hopping this gives $27.631746\,\epsilon_E^{-7}$ on the square and $108.911438\,\epsilon_E^{-11}$ on each six-edge loop. A separate Neumann evaluation of the charged resolvent at cutoff one gives scaled coefficients $27.504768$ and $108.161407$ at $\epsilon_E=4096$. The asymptotes hold at fixed mass and hopping. A positive virtual loop coupling therefore survives at arbitrarily large finite electric coefficient, with power-law suppression toward zero. [Signed paths and resolved strong limit](electric_strong_limit.json)

## 3. Winding, monopoles and the finite-size charge test

### Diagnose the original sixteen-state sampler

The first recovery changes the update process while keeping the periodic target exactly. A single spatial cut has an open auxiliary replica. At its base, a helical change of the cut links costs zero action. At the periodic target the same proposal has an exact Metropolis correction. Spatial permutations of the target are exact symmetries and present every plane orientation to the open cut. With this procedure the deliberately introduced spatial and spatial-temporal windings leave the $L=8$ target before measurement. A random start still gives incompatible unfiltered statistics. A second auxiliary ladder with a gauge-invariant Polyakov-line source increases the range of trials and also leaves an $L=8$ discrepancy.

The lifted-plaquette audit gives a sharper diagnosis than a hot/cold label. At $L=8$ the cold run places at least 98.63% of its Villain lift weight on monopole-free, zero-winding configurations. The random run places at least 40.70% on monopole-free, wound configurations. These lower estimates multiply the exact conditional probability of the principal image at every plaquette by its measured closure and winding. The conditional equilibrium bound on nonzero winding at this aspect ratio is $8.32\times10^{-7}$ when monopoles are absent. The hot-state occupation is therefore a failure of equilibrium sampling. The finite data do not infer confinement of the sixteen-state model from that mismatch. [Original-group sampler and lift audit](winding_results.json)

The bound follows directly from the monopole-free ensemble. In an integer winding sector, closed lifts differ by integer exact two-forms. Split any representative into its constant harmonic part and its exact orthogonal complement. The exact part sums a shifted Gaussian over the same lattice of integer curls in each sector. Its Fourier coefficients by Poisson summation are nonnegative, so the shifted sum is bounded above by the unshifted sum in sector zero. The remaining ratio is bounded by the harmonic Gaussian $\exp[-2\pi^2\beta V\sum_p m_p^2/A_p^2]$. Summing its nonzero terms bounds the conditional occupation for every group order. This argument uses zero twist and conditions on the absence of monopoles.

### Exact harmonic heat bath in a compatible finite group

Represent a Villain configuration by links $a_e\in\mathbb Z_N$ and lifted integers $f_p$ obeying $f\equiv da\pmod N$. Its Gaussian action uses angle $2\pi f_p/N$ plus the prescribed external twist. For a plane of area $A$ dividing $N$, adding $mN/A$ to every plaquette of the orientation is an exact admissible move. Its residues have zero total modulo $N$ on the two-torus. A periodic two-coordinate link shift realizes those residues. The change leaves the nonharmonic lifted curl and its monopole current fixed.

Conditioned on the nonharmonic degrees of freedom, the exact orbit weight is

$$
{\cal P}(m\,|\,\Phi)\ \propto\
\exp\left[-\frac{\beta V}{2A^2}(\Phi+2\pi m)^2\right],
$$

where $\Phi$ includes the external flux. The move requires no local path across the harmonic barrier. The single group $\mathbb Z_{1152}$ has sufficient arithmetic resolution for all the tested areas with $L=4,6,8$ and time extent $2L$. The largest temporal plane area is 128, so a one-unit uniform shift on that plane is unavailable to the original $\mathbb Z_{16}$ group. The higher group is a separate finite-capacity reference. At half a flux quantum the adjacent sectors have equal Gaussian weights when the monopole current vanishes. The pure harmonic algorithm gives frequent two-way transitions from the clean starts and struggles with the residual monopoles in the roughest random fields. [Harmonic-only results](harmonic_results.json)

The next kernel acts on the monopole current itself. A proposed integer sheet $s$ adds a closed dual current at its boundary. The compensated update is $\Delta f=Ns+d\ell$, where $\ell$ is the integer rounding of $-N(d^\dagger d)^+d^\dagger s$ in the divergence-free link subspace. The Metropolis energy includes the exact integer result of that rounding. A wrapped ribbon lets a pair of long dual currents move or annihilate together. Draw its ordered line addresses with weights $w_j=1+|c_j|^4$, where $c_j$ is the summed directed current. The reverse proposal with the same addresses and opposite sign gives acceptance $\min(1,e^{-\Delta S}w'_a w'_b W^2/(w_aw_b{W'}^2))$, where $W=\sum_j w_j$. This proves detailed balance on the labeled proposal before summing over proposals. Each harmonic and sheet move preserves the target action as its stationary distribution. The code checks integer plaquette consistency, the curl of the lifts and the current accounting, and uses the action difference of the actual proposed integer configuration. The elementary-sheet arm and the shorter ribbon replay retain the larger-start failures they encounter. [Projected elementary moves](projected_results.json) · [Shorter ribbon replay](ribbon_results.json)

### Unfiltered confirmation

The longer ribbon test scores four independent $L=8$ zero-twist starts after 12,000 discarded sweeps per start. These are a cold field, two random fields with separate seeds, and a field with two initial winding units. All 4,800 retained configurations enter the charge, twist and transverse tests. The winding sentinels also use every retained sample. At half a flux quantum the three $L=8$ arms give sector counts $(576,624)$, $(583,617)$ and $(585,615)$ with 594, 575 and 596 observed sector changes, respectively. Both directions occur in every arm. At zero external twist no outgoing winding changes are resolved in the scored windows. That observation is compatible with the relative suppression of those sectors. The half-flux comparison makes two-way passage a measured property of the sampler.

| Spatial length | Unfiltered twist stiffness | Periodic Green function charge coefficient | Lowest transverse frequency | Free lattice comparison |
|---:|---:|---:|---:|---:|
| 4 | $1.5999863\pm0.0000137$ | $0.63358\pm0.01354$ | $1.34895\pm0.03977$ | 1.31696 |
| 6 | $1.5999648\pm0.0000106$ | $0.62399\pm0.00601$ | $0.96486\pm0.01672$ | 0.96242 |
| 8 | $1.5999739\pm0.0000040$ | $0.62240\pm0.00252$ | $0.75011\pm0.00787$ | 0.74782 |

The errors are blocked estimates. The $L=6$ row comes from the shorter ribbon run. At $L=8$ the periodic Coulomb fit has RMS residual $7.81\times10^{-5}$ across the measured charge offsets, and the linear potential fit has residual $6.08\times10^{-3}$. The twist, charge response and transverse frequency support a Coulomb interpretation at these sizes in the fixed higher-capacity modular reference. The harmonic shortcut depends on the plane area dividing the group order. A general-volume extrapolation and the exact-integer native CP-12 phase require additional evidence. [Unfiltered longer replay](confirmed_winding_results.json)

## 4. Formation without a timed stop

A finite closed Hamiltonian gives a useful obstruction. If a completed subspace is invariant under the unitary evolution for all future times, its orthogonal complement is invariant too. A permanently absorbing completion cannot be entered from an outside state in that finite stationary model. For a fixed initial state the finite transition probability is analytic in time; an exact permanent plateau after a finite instant also gives the same plateau before that instant. The earlier route writes and uncomputes under a stationary Hamiltonian. Its chosen interrogation position selects a completed receipt, and does not make the completion an absorbing state.

An open spatial channel inside the model supplies a different mechanism. Give the root an interior pair and a source bit. Dress each hop leaving the root by the parity encoder, and each return by its inverse. Every other hop acts as before. One mobile carrier starts at the root. In the carrier-absent sector at the root, the source is blank and its value resides in the interior parity. The interior Hamiltonian after the hop flips both parts together and preserves that parity. The setup is local at the root. The return hop physically undoes the encoding.

In the one-carrier space the dressed Hamiltonian is unitarily equivalent to the adjacency walk and the interior Hamiltonian. Consequently the probability of a completed write at $t$ is

$$
P_{\rm complete}(t)=1-|\langle0|e^{-itA}|0\rangle|^2.
$$

There is no gate driven by an external clock on the outbound path. Blocking the carrier at the root gives zero completion. On the grown 262,144-record support, the minimum completed-write probability sampled throughout $4\le t\le7$ is **0.9997577155**. The exact finite-size root return agrees with the infinite cubic form to $3.11\times10^{-13}$ on that interval. A Chebyshev expansion uses the independently counted complete ball and controls the contribution of paths long enough to detect its boundary. A separate direct Hamiltonian calculation gives error below $3.8\times10^{-15}$ on the small complete system.

In the infinite $d$-dimensional cubic completion of the same carrier law, the return amplitude is $J_0(2t)^d$. At fixed $d$ the return probability decays as $O(t^{-d})$. It is integrable for $d\ge2$. Higher dimensions also pass the escape criterion. The finite graphs can return amplitude at late times; taking increasing bulk size before the long-time limit gives the asymptotically stable completion. This removes the need for a supplied sequence of timed pulses in the example and makes geometry a physical resource. The encoder, the root preparation and the graph law remain given. [Exact graph and escape results](escape_results.json)

### Link formation and writing under one Hamiltonian

Keep the native CP-12 terms at their pinned strengths and give one neutral witness access to links that are present. Before encoding, its hopping operator is $-J\sum_{ij}P_{ij}\otimes(\lvert i\rangle\langle j\rvert+\lvert j\rangle\langle i\rvert)$ with $P_{ij}$ the native occupied-link projector and $J$ equal to the native matter hopping scale. This term preserves the exact integer Gauss constraints. Conjugate by the parity encoder in the sector where the witness is away from the root. This leaves the entire CP-12 term invariant. It dresses only hops that depart from the root or return to it. The added interaction is a specified neutral witness law whose geometry evolves under CP-12.

In the initial neutral bond-filled graph the root has no incident edges. No witness hop can occur there before the native Hamiltonian changes the graph. The first amplitude for a completed parity write has two factors from the same stationary generator. CP-12 exchanges one unused edge for a root link and the witness traverses it. If there are $n$ vertices, $q$ initial edges and $M=\binom n2$ available edge slots, the $q(n-1)$ paths at this order have orthogonal final labels. Therefore

$$
P_{\rm write}(t)=\frac{q(n-1)J^2\Gamma^2}{4M^2}\,t^4+O(t^6).
$$

Here $\Gamma/M$ is the native neutral rewiring matrix element in magnitude. The factor $1/4$ comes from the second order amplitude, and evenness in time follows from the real Hamiltonian and preparation. No outgoing hop contributes at first order. With no possibility of root attachment the same law gives zero writes. This connects real link formation to autonomous parity writing in the closed coupled model. The rooting, internal encoder and neutral witness are prepared.

In the five-record square-free preparation the predicted coefficient is exactly $0.0004$. With 306,825 graph–carrier basis states the write probability at $t=12$ is 1.32144%, rising to 3.31828% at $t=24$. The largest difference between cutoffs three and four in the scored probability is $1.26\times10^{-6}$. At time 12 the root has a link with probability 2.52685% in the coupled model and 7.24683% under native dynamics with the carrier absent. Thus the witness changes the formation statistics. The joint probability for a write and a root link at that time is 1.32070%. An explicit parity-dressed calculation on four records agrees with the reduced completion formula to $7\times10^{-16}$. This tests autonomous triggering by a newly created native link. Its yield is still limited by formation on the small live graph. [Native graph and witness replay](native_formation_results.json)

## 5. What follows about a universal law

The fixed carrier Hamiltonian on an isolated root leaves the source where it started. Under the same local hopping and encoding rules, an available bulk can make the parity boundary a stable effective record. CP-12 has a related distinction. Its virtual loop coefficient appears on an available path and is physically small at strong electric loading. The existence and observability of an effective interaction depend on the organization in which it is measured. These are demonstrations of emergence under stipulated laws. They provide no historical measurement of a universe that preceded ours. The constructive proofs give minimum requirements under their declared access and conservation rules. For example, independently addressable bits require four preparations, and the resulting loop also admits zero relative phase.

Finite experiments that see different effective generators in different regimes cannot, by themselves, decide whether the microscopic law changed. For any finite list of reversible observed operations $U_j$, an explicit fixed enlarged Hamiltonian can use an internal stage register $\lvert j\rangle$ and transition term $\lvert j+1\rangle\langle j\rvert\otimes U_j+{\rm h.c.}$ Conjugating the plain stage-chain adjacency by the stage-controlled cumulative operation gives precisely that Hamiltonian. Conditional on occupied stage $j$, an input has undergone $U_{j-1}\cdots U_0$ whenever that stage has nonzero probability. The enlarged theory pays for the register, the generator, and the preparation. This existence construction gives no reason for nature to select those coefficients. Histories sharing the same accessible state and all subsequent accessible conditional responses also cannot be distinguished by future local measurements. A predecessor hypothesis therefore needs a present physical difference to be tested. The same criterion makes latent capacity precise. A part may have identical effects up to a given era and still be physical if some allowed continuation reveals a different response. A one-dimensional state space with autonomous unitary evolution gives only a global phase. A first distinction requires a theory with physical alternatives, a result about the adopted dynamics that leaves the origin of those alternatives open.

The most immediate such distinction in these calculations is a shared static law with different dynamics. At matched Born–Infeld scale and vacuum gap the split and unified models have different ruler speeds, impulse poles, and photon couplings. The predicted rate-equivalent photon coupling at the previous 10 GeV benchmark scales by $1/\sqrt2$ in the unified version if the heavy scale is matched and all other photon selection assumptions hold. A homogeneous test can in principle resolve the two descriptions. The earlier polarization coherence comparison also requires mass splittings near the physical decay width, even if the individual masses are unresolved in a detector. [Photon-resonance calibration](../live_closure/REPORT.md#4-what-the-photon-experiment-can-measure)

The existing calibrated action retains its declared pressure domain. The determinant provides an alternative effective theory on a larger regular causal branch with independently testable consequences. A universal microscopic law, the selection of spacetime dimension, a deconfined phase at fixed exact CP-12 integer capacity, and an endogenous massless spin-two sector remain open. Clock agreement constrains the propagation and generators of supplied modes. The current vacuum still requires an independent gravitational action to supply the tensor modes.

## Reproduce

Use Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and GCC 14.2 with C++17. Run from this directory. The raw output directories can be chosen freely. Use the pinned native module for the independent CP-12 comparison.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
git show 7be83fc1f3d6a5799f11a587d3df5abc023dda4f:research/constructive_physics/attempt12/model.py > cp12_pinned.py
python -B magnetic_completion.py --output magnetic_results.json
python -B escape_completion.py --output escape_results.json
python -B native_formation.py --native cp12_pinned.py --output native_formation_results.json
for cutoff in 1 2 3 4; do
  python -B strong_electric.py --native cp12_pinned.py --cutoff "$cutoff" --output "electric_L$cutoff.json"
done
python -B strong_electric.py --native cp12_pinned.py --cutoff 3 --readiness --output electric_readiness.json
python -B strong_electric.py --native cp12_pinned.py --cutoff 4 --square --output electric_square.json
python -B strong_limit.py --native cp12_pinned.py --output electric_strong_limit.json
python -B winding_analysis.py --replay --raw raw_z16 --output winding_results.json
python -B winding_analysis.py --replay --raw raw_harmonic --harmonic --output harmonic_results.json
python -B winding_analysis.py --replay --raw raw_projected --harmonic --projected --output projected_results.json
python -B winding_analysis.py --replay --raw raw_ribbon --harmonic --projected --ribbons --output ribbon_results.json
python -B winding_analysis.py --replay --raw raw_confirm --harmonic --projected --ribbons --confirm --output confirmed_winding_results.json
```

The winding summaries include raw-series SHA-256 digests along with the results where recorded. The sampler comparison changes how the ensemble is explored for a specified action. It supplies no physical winding-change rate in CP-12.
