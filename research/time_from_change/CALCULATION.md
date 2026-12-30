# From an event to a comparison

[Overview](README.md) · [Frozen protocols and replay](LAB_NOTES.md)

## What is being tested

Ryan's suggestion admits several strengths. A system may exist, change, record a change, use the record, or measure an interval. Each adds a physical requirement. Here the quantum dynamics is given. We ask which of these properties another subsystem could detect when nobody supplies a time reading to the detector. We still use an evolution parameter to prepare and solve the experiment.

Consider a pure preparation |a⟩ evolving under a finite time-independent H. Keep an identical reference in its original state and measure exchange parity of the two copies. For the projector onto antisymmetric states,

    P₋ = (I − SWAP)/2
    Pr(odd) = (1 − |⟨a|exp(−iHt/ℏ)|a⟩|²)/2
            = Varₐ(H) t²/(2ℏ²) + O(t⁴).

The first equality comes from ⟨a,b|SWAP|a,b⟩ = |⟨a|b⟩|². Expanding the amplitude gives the second. A stationary energy eigenstate gives no signal. If both copies undergo the same unitary, their overlap is unchanged even if each changes substantially relative to a third system. For different constant Hamiltonians and the same starting state, replace H by H₁−H₂ in the variance term. This follows by expanding the two normalized state vectors to first order perpendicular to |a⟩. No commutativity between H₁ and H₂ is needed for that coefficient.

Here are two meanings of "two factors" worth keeping separate.

- A comparison needs distinguishable physical roles. An evolving system and a reference suffice for this test. Retaining the result elsewhere requires a further interaction.
- The reading depends on a rate times an interval. Multiplying every Hamiltonian by a positive constant and dividing each interval by that constant leaves every probability unchanged. A choice of unit cannot be recovered from this data alone.

Changing the reference with the object can hide motion. A null comparison alone gives no verdict about whether time has passed.

## 1. What the six halves supply

We use the [first record](../reality_framework/grut_reciprocal_record_20261215/on_paper/RECORD_IN_ZERO.md) and the [turn in a record](../reality_framework/grut_reciprocal_record_20261215/on_paper/WHAT_A_LINK_IS.md). [clock.py](clock.py) starts from all 64 spin states. Each exchange is Sᵢ·Sⱼ = SWAPᵢⱼ/2 − I/4. Sum the five exchanges on 02, 12, 23, 34 and 35, with ℏ = 1. The total-spin-zero sector has dimension five. Label the total spins of pairs 01, 23 and 45 in that order. Pick a real basis with the active off-diagonal element positive.

    |blank⟩ = |000⟩       |0⟩ = |101⟩       |1⟩ = |111⟩
    H restricted to these three states = −3I/4 + (0 ⊕ JX),    J = √2.

The three-dimensional block is invariant. The blank is stationary. On the active pair X interchanges the two states, W is the middle triplet projector, Z = I−2W and Q = i[H,W]/J = −Y. Here X,Y,Z are Pauli matrices in the writing basis. For readout the active observables are extended by zero on the blank. Dropping the shared energy,

    |a(θ)⟩ = cos(θ/2)|0⟩ − i sin(θ/2)|1⟩,      θ = 2Jt
    ⟨W⟩ = sin²(θ/2),     ⟨Z⟩ = cos θ,     ⟨Q⟩ = sin θ.

The states at θ = π/2 and 3π/2 are conjugates up to a global phase. Every individual spin-pair exchange is a real symmetric matrix, so all fifteen give identical statistics. Total spin zero also makes each single-spin state maximally mixed. The states are orthogonal and Q distinguishes them exactly. Expanding the commutator of two exchanges sharing one spin gives a scalar triple product of three spins. Measuring that signed current requires sensitivity to handedness under time reversal. The model supplies the operator. A physical instrument for measuring it is a further requirement. The normalized commutator satisfies ‖[Z,Q]‖ = 2. A sharp reading of both on one copy is unavailable.

On the first half cycle a held reference gives the fraction of the first write as (2/π) arcsin √(2 Pr(odd)). This assumes that the reference stays fixed in the comparison frame. With separate ensembles, atan2(⟨Q⟩,⟨Z⟩) gives a phase modulo 2π. After π/J the density matrix returns. Inferring more cycles requires another record.

## 2. Losing the common timestamp

For equiprobable messages prepare a signal at θ = ±π/2 and an active reference at zero. Average over a common rotation about X. Equivalently, delete coherences between different eigenvalues of X⊗I + I⊗X. An explicit 19-phase average checks this projection.

    D = (Q⊗Z − Z⊗Q)/2
    ρ± = I₄/4 ± D/4,       ρ₊ − ρ₋ = D/2.

D commutes with the common evolution. Its eigenvalues are −1,0,0,1. Taking the positive eigenspace of the difference and guessing on its kernel maximizes equal-prior success, giving 1/2 + ‖ρ₊−ρ₋‖₁/4 = 3/4. The effects (I ± D)/2 implement this decision directly. Either partial trace of D vanishes. Interchanging the roles negates D. Independently randomizing one phase removes the mixed-energy coherence. Finally D is purely imaginary, so real symmetric effects have zero signed contrast. All four restricted cases give chance. See [checks.json](checks.json).

There is a more general caution. For any finite real symmetric Hamiltonian, real symmetric readout and conjugate preparations, the two readings at time t equal one another at opposite times. Their infinite-time averages agree because the spectral projectors of H are real and only equal energies survive the average. This leaves room for a transient directional signal or a reader with a signed reference. It rules out a permanent signed advantage for that class of real readers under uniform late averaging.

## 3. Giving the mark a later consequence

[relay.py](relay.py) adds two carriers at ordered sites i<j, an initially blank memory M at the center cut, and a local reference. Start at (0, floor(L/3)). Neither carrier can cross the other. Let h have allowed single-hop matrix elements −1 and diagonal vᵢ+vⱼ. The potential is common to both carriers. Let q count how many are on sites ≥ L/2 and Πₐ project onto q=a.

For a forward crossing G₁ exchanges the front clock with M. G₂ exchanges the rear clock with M. Within each q the internal assignments are related by

    V₀ = I,     V₁ = G₁,     V₂ = G₂ G₁.

For positions z,z′ multiply each hop h(z′,z) by V(q′) V(q)†. Reverse hops are the adjoints. This defines one Hermitian Hamiltonian. With matched rates the gates commute with the summed internal Hamiltonian. A position-dependent change of basis then removes the gates exactly. The trajectory can recross arbitrarily often. The present q tells which block holds the mark in this prepared experiment, including after returns. No count of passages is retained.

A partial exchange exp[iβ(I−SWAP)] transfers probability sin²β into M followed by sin⁴β into the trailing block. With D zero on a blank the two accuracies are 1/2 plus those probabilities divided by four. Exchanging M with an initially blank spare after each forward exchange sends the signal into the spare at q=1 and back to M at q=2. The trailing block stays blank. An X on the occupied M reverses the signed contrast. In the energy basis X is a phase flip. The Hamiltonians for controls differ only in their local operations, with their inverses on the reverse hops.

### Storage with a rate error

For a fractional error ε add Jε times X of the occupied M. In the joint control also shift the reference by the same amount conditional on M being active. This last coupling is imposed explicitly. In the transported basis let s,r = ±1 be the signal and reference X eigenvalues, with κ = 0 for memory only and 1 for joint. Remove the free common evolution, which leaves comparison probabilities unchanged.

    hₛᵣ = h + Jε(s + κr)Π₁
    uₛᵣ = Π₂ exp(−ithₛᵣ)|start⟩
    p = Σₛᵣ ‖uₛᵣ‖²/4,       C = ⟨u₊₋|u₋₊⟩.

Average the numerators and denominators over the same window before taking a ratio. For the signed reader of section 2 the fixed decision succeeds with probability 1/2 + Re⟨C⟩/(4⟨p⟩) given delivery. With a guess outside q=2 this becomes 1/2 + Re⟨C⟩/4. The spectral integral for a frequency difference Δ over [0,T] multiplies its coefficient by exp(iΔT/2) sin(ΔT/2)/(ΔT/2). In the infinite window keep only Δ = 0. Three numerical tolerances test stability. The calibrated detector can fail even if some information remains accessible by another measurement.

### A physical path as a readout

[ports.py](ports.py) adds a path bit initially zero. Immediately after the exchange an active outgoing clock encounters the reference. The local gate is

    R = P₊ ⊗ I_path + P₋ ⊗ X_path,      P± = (I ± SWAP)/2.

A blank passes unchanged. Reverse hopping undoes the comparison before undoing the exchange. The identical output paths are coherent. No irreversible detection is assumed. On the full-transfer subspace the comparison acts only at q=2, so the reduction above still applies after including R in V₂. For incoming phase d versus a reference at zero, the joint probability of both across and path 1 is

    b(d) = (‖u₊₋‖² + ‖u₋₊‖² − 2 Re[exp(id) C])/8.

At ε=0, b/p = (1−cos d)/4. The two signed quarter cycles tie. For the different binary question d=0 versus π, guess π on path 1. The same two success formulas above apply. With a joint shift, u₊₋ = u₋₊, so b(0)=0 and b(π) is exactly half the undetuned delivery probability. Equal-sign energy sectors can still alter total delivery. This explains why the conditional accuracy can drift beneath 75%.

**Why even a perfect correlation can mislead.** Take a real eigenvector of h and an antisymmetric Bell state of the active clock and reference with total X energy zero. Apply V(q) to the internal state at each position, including R at q=2. The result is a real eigenstate of the matched full Hamiltonian. Every probability current vanishes. Conditional on q=2 the path bit is always one. This different preparation mimics a completed record without a flow. [The explicit example](onset.json) tests the eigenstate residual, current and output. Interventions on the prepared relay establish a causal dependence that this isolated snapshot cannot certify.

## 4. A relation between two measured changes

Use four sites and aligned clocks, κ=0. Let x be the probability that at least one carrier is across. Use p and b as above. All are fractions estimated from equivalent preparations. Put r(x)=b/p on the launch branch. Only ratios of event counts enter this statistic. To stage these numerical tests we still solved for the time of a specified first x.

**Coherent motion C.** One hop gives x ∼ t². Two shortest routes of four hops take (0,1) to (2,3). Their equal amplitudes give 2t⁴/4! and p ∼ t⁸/144. On either route three of five slots for one more Hamiltonian insertion lie at q=1. The rate mismatch therefore contributes a relative amplitude of magnitude (3/5)Jεt times the X-flipped clock. Half its squared norm lies in the antisymmetric space. Hence

    b ∼ ε²t¹⁰/400,      b/x⁵ → ε²/400,      r(x) ∼ (9/25)ε²x.

**Memoryless jumps M.** Supply unit jump rates on allowed directed edges while the clocks evolve coherently between jumps. This alternative uses an open stochastic position law. Here x ∼ t and p ∼ 2t⁴/4!. Given a shortest route to leading order, four ordered jump times divide t into five uniformly distributed gaps. The fraction in the three storage gaps has second moment 3·4/(5·6) = 2/5. For time τ in storage the odd probability is sin²(Jετ)/2. Therefore

    b ∼ ε²t⁶/30,       r(x) ∼ (2/5)ε²x².

Eliminating duration makes r(2x)/r(x) approach 2 and 4 respectively. This distinguishes these two stipulated mechanisms. Other dynamics can share the same powers. Near zero the output is extremely rare. A flip probability f on the final path bit replaces r by f + (1−2f)r and drives the ratio to 1 for either model.

**Earlier measurement.** On separate trials terminate at the snapshot and ask whether q=1 and M and the reference have odd parity. Call that joint probability y. There is one leading hop. In C the coherent amplitude for a rate insertion after the hop uses the mean interval t/2. In M the mean squared interval following a single jump is t²/3. Thus

    C       y ∼ ε²x²/4
    M       y ∼ ε²x³/3.

The noisy joint probability is f Pr(q=1) + (1−2f)y. The final test uses measured x, supplied ε and the noisy fraction without subtraction. These high-count synthetic comparisons measure storage. They cannot verify later use in those same preparations.

## Related work and scope

- [Moreva et al.](https://doi.org/10.1103/PhysRevA.89.052122) provide an experimental example of time inferred through correlations. Our prepared relay already has an evolution law. We have no derivation of that law from a timeless constraint.
- [Martinelli and Soares-Pinto](https://arxiv.org/abs/1808.04209) discuss relational time and shared asymmetry. Our missing timestamp is represented by an average over a common rotation.
- [Barnett, Chefles and Jex](https://arxiv.org/abs/quant-ph/0202087) discuss quantum state comparison. The antisymmetric test is a standard comparison of two states.
- [Caha, Landau and Nagaj](https://arxiv.org/abs/1712.07395) discuss Hamiltonian clocks and quantum walks with gates on links. [Zanardi and Rasetti](https://arxiv.org/abs/quant-ph/9705045) discuss protection under shared noise. These precedents matter when evaluating novelty.

The case-specific calculations are the mapping to the six halves, controls on this particular transfer, and count relations under the specified motion. There is no inference here about the first instant of our universe, universal clock rates, cosmological expansion, or a mechanism for creating the initial state.
