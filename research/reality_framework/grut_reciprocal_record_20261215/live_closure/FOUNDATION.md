# From a distinction to a physical unit

15 December 2026

GRUT treats individuality as a property that can be earned by an arrangement. The ordering $2\longrightarrow3\longrightarrow1\longrightarrow4$ has an operational interpretation. Two alternatives supply a distinction. A receiver adds the states needed to make that distinction accessible from inside the world. A persistent unit is a collection whose joint distinction survives contact and can be recovered as one bit. Two independently addressable updates then admit a square of preparations. The proofs specify which physical premise is used at each transition. [Executable construction](relational_unit.py) · [Results](relational_results.json)

## 2 and 3. The first write

Let $s=0,1$ be two exactly distinguishable source labels. A receiving observable $w$ has a ready value 0 for either source preparation. A successful internal write leaves $s$ recoverable and gives different receiver readings for the two preparations. The source and receiver labels at preparation and readout are jointly accessible. This is the physical premise of an internal nondestructive comparison.

**Minimum-state theorem.** A reversible exact internal write with these requirements needs at least three accessible states. Two states would exhaust the supply with $(0,0)$ and $(1,0)$. A reversible operation that preserves the source label would act trivially on their labels. Neither state would supply a different receiver reading. The three states

$$
 \{(0,0),(1,0),(1,1)\}
$$

suffice. Keep $(0,0)$ fixed and exchange $(1,0)$ with $(1,1)$. The receiver's blank can also serve as the result for source 0. If the blank must be distinct from both finished results, the two finished records require two additional states. The resulting lower bound in that version is four.

The finite quantum argument uses two orthogonal source sectors. In total dimension two each is one-dimensional. An evolution preserving both sectors at readout leaves only two individual phases and preserves their ready receiver statistics. A third dimension lets one source sector acquire an orthogonal receiver state. In the basis above the autonomous Hamiltonian

$$
 H=J\bigl(\lvert1,1\rangle\langle1,0\rvert
          +\lvert1,0\rangle\langle1,1\rvert\bigr)
$$

implements the write at $Jt/\hbar=\pi/2$. Its reverse transition is part of the same dynamics. With the same units, a duration of $\pi$ restores the witness population. The comparison introduces a physical process whose completion can serve as an internal reading. The Hamiltonian and the equivalence of its repeated transitions are premises of this example. The construction supplies no primordial external clock.

This example has a distinction and a readable receiver. Their allowed preparations are still restricted. The receiver flip at source value 0 would need the missing state $(0,1)$. Consequently a request to change the receiver independently of the stored content cannot be implemented throughout the three-state experiment. This marks a precise difference between having a witness and having a separable, reusable interface for a physical unit.

## 1. A boundary that can be read and left intact

Take two interior bits $A,B$ and let their relation $s=A\oplus B$ be the stored content. Use the two normalized preparations

$$
\rho_0=\tfrac12(\lvert00\rangle\langle00\rvert+\lvert11\rangle\langle11\rvert),
\qquad
\rho_1=\tfrac12(\lvert01\rangle\langle01\rvert+\lvert10\rangle\langle10\rvert).
$$

Both single-port marginals are $1/2$ times the identity. The joint states have disjoint supports and their trace distance is one. The interior has a live parity-preserving interaction $H_{\rm in}=j X_A X_B$. Its evolving microscopic state and its logical content have different roles. The content is conserved by the shared interaction. This qualifies as one readable unit for the declared preparations and access ports.

Give the outside witness one bit $w$ and a physical position $c=0,1,2$ along a three-position route. Its first contact applies $U_0\colon w\mapsto w\oplus A$. Its second applies $U_1\colon w\mapsto w\oplus B$. A unit-amplitude clock link carries the corresponding conditional operation. An exact stationary Hamiltonian results by dressing the sum of the free route generator and interior generator by

$$
\mathcal U=\operatorname{diag}(1,U_0,U_1U_0),\qquad
H=\mathcal U\,[H_{\rm route}\otimes1+1\otimes(H_{\rm in}\otimes1_w)]\,\mathcal U^\dagger .
$$

At the middle position the dressed interior term is $j X_A X_B X_w$. At positions 0 and 2 the interior term is $jX_AX_B$. The contacts therefore include a local interaction while the witness is present. Omitting the second contact, or the first, gives a matched Hamiltonian with the same bare route and interior rates. These are specified physical mechanisms on a prepared finite support.

If each route link has frequency $g$, the route eigenfrequencies are $0,\pm\sqrt2\,g$. At $t_*=\pi/(\sqrt2\,g)$ its state starting at 0 is exactly at 2 up to a phase. At that position the combined contact has written $w\oplus s$ for either initial witness value. The interior still evolves by $H_{\rm in}$ in its conserved parity sector. At $2t_*$ the route is back at 0, the witness is back in its ready state, and the interior has only its own accumulated evolution. The joint identity proves exact recurrence for every use of this finite route.

The replay gives trace distance below $5.1\times10^{-15}$ for the two logical states when either contact alone is enabled. This includes the receiver and the route in the comparison. With both contacts, all four input pairs give the correct physical output with unit probability to numerical precision. A coherent state inside one parity sector follows its unperturbed internal trajectory through the read. The maximum full-state reset and interior-trajectory error through 64 cycles is $2.90\times10^{-13}$.

This is a form of reuse for a volatile witness. Retaining a permanent copy of each reading puts that information in another physical record. Such a copy persists when the witness reverses its path. An autonomous cyclic reader therefore fits in a finite state space without an archive of every use. A persistent record of its independent outcomes is a separate physical resource. The two-contact construction supplies a testable meaning of the boundary as an access relation. An observer limited to either single port obtains the same statistics from both contents. A comparison using both ports recovers the one-bit content without destroying it.

### Formation and release in one evolution

A separate stationary Hamiltonian starts before the parity has formed. Initially the source register $S$ holds $s$, the first interior register is blank, and the second is prepared in the pure equal superposition of its two basis values $b$. Four conditional flips implement the invertible map

$$
(S,A,B)\ \longmapsto\ (A,A\oplus S\oplus B,B).
$$

On either component this maps $(s,0,b)$ to $(0,s\oplus b,b)$. The original source becomes a blank available part. Its former content is now the parity of a pure Bell state of the two interior registers. Each individual interior register has a maximally mixed reduced state. A later two-contact comparison can reuse that blank to read the parity. Two reversed contacts return it blank with the parity still present. This realizes the proposed change of boundary by a physical write and release within one evolving closed system.

All eight operations are links of one nine-position route with couplings $g\sqrt{(j+1)(8-j)}/2$. The route is the spin-four rotation generator, dressed by the accumulated contact gates. The conserved source observable is $Z_S$ at preparation and becomes $Z_S Z_A Z_B$ just after formation. On that formation subspace the released source has $Z_S=1$, so the recovered bit resides in $Z_AZ_B$. The transported interior drive flips both parts together after the transfer. The exact probabilities to occupy the scored formation and read positions at their peak times are $0.2734375$ and $0.3114624$. Conditioned on each physically recorded position, the correct write or read is certain. The final position is occupied with unit probability and gives the retained interior parity and a released blank source. The transition rates, path and initial blank are physical inputs of the model.

## 4. The first square of independent updates

Two jointly readable binary labels $s,w$ and independent flips of each require all four joint sectors. To see this, start in $(0,0)$ and apply the first flip, the second flip, or both. The respective labels are $(1,0),(0,1),(1,1)$. These differ by measured labels and so cannot share a state. The requirement is stricter than the three-state write. If both flips are available as separate operations on both states of the other label, the four corners form the elementary square of update order.

An independent classical effect and a quantum transport phase are different tests of that square. Give the forward receiver flip at source value $s$ a phase $e^{i\theta_s}$, and give its inverse the conjugate phase. A flip of the source carries unit amplitude. The two orders from $(0,0)$ arrive at the identical endpoint with identical label probabilities. Their relative phase is $e^{i(\theta_1-\theta_0)}$. The product of the link amplitudes around the closed path gives the same phase, invariant under rephasing any corner. Fully commuting quantum flips give unit loop phase. A nontrivial loop phase detects an extra physical relation affecting amplitudes.

An internal route register can coherently compare the two orders. Its even output has probability $(1+\cos(\theta_1-\theta_0))/2$ and its phase-sensitive quadrature reads $\sin(\theta_1-\theta_0)$. At the tested phase of 0.73 radians the endpoint is certain for both histories, the even probability is 0.8725872, and the signed quadrature is 0.6668696. This explains exactly which information the receipt count discards and where a closed path can recover it. The [native phase calculation](REPORT.md#2-a-native-angular-lock-and-a-signed-write) uses a different physical Hamiltonian to generate a phase stiffness from formed paths.

This square is an operational configuration space. A triangle already supports circulation when it exists as a physical loop. Independent binary flips impose a four-cycle and a cubic graph has squares as its shortest faces. A tetrahedron requires four affinely independent vertices in an independently calibrated three-dimensional geometry. The count of corners alone supplies neither a spatial dimension nor a time metric. The earlier peer condition $m=d-1$ still has its own assumptions about the independent comparisons and the requirement of zero drift.

Taken together, the results establish a conditional developmental chain. A bare reversible binary state cannot supply the specified internal readout. A third state permits the comparison. A prepared relation across multiple constituents can then function as one conserved, repeatedly readable unit. Exactly independent update access produces four joint sectors and a phase experiment on their square. The energies, interfaces and symmetry of the example determine which continuations happen. The counting establishes the conditions and the obstructions for those continuations.
