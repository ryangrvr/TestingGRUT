# Differentiation and reversible protection in the declared model

## The edge normalization

Keep all labelled graphs of capacity at least one. For every \(k\), take the normalized uniform sum of the \(k\)-edge matchings. The graph term connects this vector to the \((k+1)\)-edge matching vector with matrix element
\[
|g_N|\sqrt{(k+1)\binom{N-2k}{2}} .
\]
For \(k=\lfloor N/4\rfloor\) this gives an \(\Omega(|g_N|N^{3/2})\) lower bound on the full graph norm. The row and column sums between consecutive edge-number sectors give the matching upper order \(O(|g_N|N^{3/2})\) at fixed capacity, since addition has at most \(N(N-1)/2\) options and deletion at most \(cN/2\). The graph Hamiltonian's full spectral width is twice its norm because edge-number parity changes the sign of the off-diagonal operator. The dilution \(g_N=(N-1)^{-1/2}\) is thus the natural extensive norm scaling for this uniform all-pair law. A fixed microscopic nonzero edge rate would need a different support or a justified restriction of the energy test to special states.

## Exact formation and release constraint on the saturated-component guard

Let \(P_C\) include the graph states containing a particular isolated \(c\)-regular component with \(m\) specified edges. The source services and probe hops preserve the graph. In the graph generator, only deletion of an edge of that component can leave \(P_C\). Deleting different component edges leads to orthogonal sectors, each distinguished by the one missing edge. Deletion of a specified edge is injective on graph configurations in the range of \(P_C\). Under the saturation guard the off-block norm is therefore
\[
\|(I-P_C) H P_C\| = \eta |g_N| \sqrt m .
\]
A Duhamel comparison with the block-diagonal generator bounds the probability of escape from the prepared component at time \(t\) by \(\min(1,\eta^2|g_N|^2mt^2)\). The reverse bound on entering that same specified component uses the adjoint block and holds from a state outside \(P_C\). These statements are about a specified component. An event defined as the union over many component choices has a different counting problem.

At \(\eta=0\) each such component sector is invariant and so is its orthogonal complement. A blank graph has no saturated component. It cannot form one through the guarded one-edge moves. The same reasoning applies to the one-bond preparation at capacities two and three. At capacity two this rules out creation of a cycle when all fully saturated deletions are suppressed by this particular symmetric guard. A finite opening amplitude restores both directions. A mature state with additional audit or reservoir changes would be a different sector and requires its own generator.

## Exact onset of escape on two definite cycles

Prepare two disjoint labelled saturated cycles with \(N=2L\), a single-edge probe already at site 0 in the first cycle, and the service at stage 3 with its latch set. Let \(B\) be the other cycle's vertices and \(P_B\) the exterior probe effect. All elementary exchange amplitudes here are nonnegative, so the first nonzero support can be counted directly in powers of \(H\). Recapture and re-emission at the source add steps and cannot contribute at the first exterior order.

| Hopping rule | First nonzero amplitude order \(k\) | \(\|P_BH^k|\psi_0\rangle\|^2\) |
|---|---:|---:|
| Unscreened | 1 | \(L/(N-1)^2\) |
| Spare-capacity screening | 3 | \(16L/(N-1)^4\) |
| Occupied contacts only | 4 | \(16L/(N-1)^3\) |

In the screened law each fixed exterior endpoint admits two choices of an incident edge to delete, as does the source. The two deletion orders add before a free-to-free hop. In the contact-only law the same two endpoint deletions must precede birth of a new link between the source and exterior endpoint. After birth the occupied-link hop can take place. These paths have length independent of the old occupied-graph distance. Divide the last column by \((k!)^2\) to get the leading probability coefficient. A fixed-order Taylor coefficient supplies neither a finite-time dominance claim nor a remainder estimate uniform in \(N\). The support is independently enumerated in followup.py.

## A local-source bound through the full dynamics

An extensive prepared cycle has a whole-cycle deletion bound proportional to \(t\sqrt{L/(N-1)}\). For a localized source there is a tighter comparison. Let \(A\) be a specifically identified arc of \(2r\) edges centered at site 0 in a prepared saturated cycle, with distinct endpoints and \(r\ge3\). Let \(P_A\) require all its edges present. The initial graph may be a coherent state in that subspace with arbitrary permitted activity outside the arc. Prepare the source and probe independently of the remaining graph. The two preparations compared have the same graph, with the probe held or absent.

The \(2r-1\) interior arc vertices are saturated for all graph states in \(P_A\). Use a first reference evolution obtained by cutting the graph matrix elements across \(P_A\). As for the component calculation, outgoing sectors that omit exactly one fixed edge of the arc are orthogonal. For the saturation guard the two end edges can have their full rate while the other \(2r-2\) edges have rate \(\eta g_N\). The norm between the blocks is at most
\[
b_A = |g_N|\sqrt{2+(2r-2)\eta^2}.
\]
The original law is \(\eta=1\). Each evolved branch differs in vector norm from its first reference by at most \(T b_A\).

On the one-probe space set \(X\) equal to the distance from the source in the fixed arc, truncated to \(r\) on the rest of the graph, and set \(X=0\) in the held source slot. The first-reference graph and service terms commute with \(X\). The screened weak hops connect only vertices of equal \(X=r\). One-link and two-link occupied hops change \(X\) by at most one and two. Each vertex has at most two one-link neighbors and at most two non-returning two-link walks, with both walks counted when they join the same site. Conjugating the generator by \(e^{\mu X}\) and bounding the absolute row sums of its Hermitian growth part gives
\[
\|e^{\mu X}\psi_{\rm ref}(t)\| \le \exp(a_\mu t),
\qquad
a_\mu=2|J_1|\sinh\mu+2|J_2|\sinh(2\mu).
\]

In a second reference for the active branch, cut the carrier hops between \(X<r\) and \(X=r\). The same exponential estimate holds under this cut. The cut term acts on the second-reference vector only from \(X\ge r-2\) and has norm at most \(2(|J_1|+|J_2|)\), using the row and column bounds for those same walks. Another Duhamel comparison thus bounds the additional state-vector error at \(T\) by
\[
2(|J_1|+|J_2|)T\exp[-\mu(r-2)+a_\mu T].
\]
Inside this second reference, all probe hoppings use the fixed arc and the root service depends on its fixed saturated site. The internal device and probe dynamics factor from graph dynamics, and the exterior carrier modes stay empty. On all graph records plus exterior probe modes, with the root device traced out, the two references consequently agree. Restricting trace distance and applying the triangle inequality gives the full-model bound
\[
D_T \le \min\!\left\{1,\;
 2Tb_A + 2(|J_1|+|J_2|)T\exp[-\mu(r-2)+a_\mu T]\right\}.
\]
The bound applies to fixed exterior tags disjoint from the chosen arc. The arc cut and carrier cut enter the proof. The left side refers to the dynamics with both terms included. The use of a definite arc is essential to compare coherent access to graph records. The prepared four-cycles in the numerical test are coherent superpositions of different labelled cycles within each region. Whole-graph access can detect dephasing of that superposition after a probe passes, even if graph toggling is disabled and the carrier never leaves.

If the prepared cycle length is proportional to \(N\), choose \(T=N^\alpha\) with \(0<\alpha<1/3\) and take \(r\) slightly larger than \(a_\mu T/\mu\) plus a sufficiently large multiple of \(\log N\). The second term tends to zero, and \(Tb_A=O(T^{3/2}/\sqrt N)\) tends to zero. This proves a conditional increasing locality window for a localized source with the inherited size-dependent rates. It does not imply survival of the whole extensive cycle, the probability of making an arc from the blank graph, or cubic dimension. Uniform conditioning on resources, growth, transport and readout remains necessary before making a claim about an emergent phase.

## Scale of the unbound probe channel

On a fixed empty graph the background term is the constant off-diagonal matrix with entries \(1/(N-1)\). A probe initially at one site has maximum probability \(4(N-1)/N^2\) of leaving it under that term. A normalized coherent excitation over \(a\) sites has matrix element \(\sqrt{ab}/(N-1)\) to the normalized coherent excitation over a disjoint \(b\)-site region. The latter can stay of order one when both regions grow with \(N\). An initially complete hopping support and a useful initial signal between bounded devices are different physical conditions. This control keeps the graph empty to isolate the normalization, and readout of an extensive sender and receiver needs its declared preparation and access resources.
