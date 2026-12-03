# Distributed readiness and reversible commitments

**3 December 2026.** R2 passes the exact distributed-certification test on fixed, bounded-degree encounter hosts. Birth of an occupied bond creates a physical parent–child obligation. A parent can certify only if its actual children certify, its own work is seated and its ports have been resolved through real interactions. From the growth seed, root actuation and an incompatible condition in its accountable component have disjoint support at all times. The occupied tree can vary while the host and the Hamiltonian stay fixed. No local register grows with the total stock, and elementary rates do not use graph-sector normalization.

The original separate-work law missed its fixed-time actuation target on every tested host of four or more vertices. A prospectively specified co-transition variant writes each acknowledgment by seating its physical work packet. With an explicit output carrier it satisfies the inherited delivery gate on the ideal long path, reaching **0.7041999200** at 2,048 sites and \(t=1.30N\). The finite branching hosts produce valid actuation and delivery, with their common-window actuation target still unmet. A separate mature preparation demonstrates one reversible service sequence that reuses its finite local work packet. An external fault that directly violates the interlock cannot return the full state to the original invariant sector under its unchanged Hamiltonian. External reproduction is pending. The overall foundational standing remains **B/C**.

[Original protocol](TEST_SPEC.md) · [Co-transition protocol](CO_TRANSITION_SPEC.md) · [Separate-work data](RESULTS.json) · [Co-transition data](CO_TRANSITION_RESULTS.json) · [R1 baseline](../grut_local_readiness_20261202/RESULTS_AND_PROOFS.md)

## 1. Microscopic registers and where the organization comes from

Fix a finite undirected encounter host \(G=(V,E)\) of degree at most four and place one attached, unseated seed at the root. Initially all other sites are unclaimed and all edge registers are unresolved. Every nonroot site carries one unit of bond stock, available or parked. The four site modes record those two stock states and the two attached states in which a local work packet is unseated or seated. The work packet is a prepared local resource present at attachment. Its matched bare energies and the equal assigned unit energy for unspent and bonded stock specify the ideal resonant fixture. The conserved stock number is
\[
S = \sum_{e\in E}{\bf1}_{\text{directed bond at }e}
    + \sum_{i\ne\mathrm{root}}{\bf1}_{\text{available or parked at }i}.
\]
Each attachment transfers one real unit into its newly oriented bond. Its reverse deposits that unit back at the child. The optional parked-to-available exchange also preserves \(S\). Every other operation leaves it alone. There is no need to implement a measurement of \(S\) or to represent its value at any one site. This instance needs no in-flight stock register.

Each site has a binary receipt, at its parent port once attached. Each potential edge has four states: unresolved, either orientation of an occupied stock-bearing bond, or a checked lateral contact. Each root additionally has an actuation bit. In the carrier arm each site has a two-state position for the one conserved output excitation, initially in a root source port. The audit arm adds a three-state test record to one designated site. These dimensions and the number of inspected incident ports stay bounded as \(N\) grows. The absence of a supplied occupied tree is a property of the initial state. Possible physical encounters, the root, per-site stocks, and the local terms remain supplied.

Let \(X_i\) flip receipt \(r_i\). The acknowledgment term of the separate-work model can be written as
\[
H_i^{\rm ack}=g_i F_i Q_i X_i .
\]
Here \(F_i\) projects onto seated local work, positive resolution of each incident port, and present receipts from each child identified by the current directed edge registers. \(Q_i\) projects onto a clear parent receipt, or onto a clear local actuation latch at the root. The enabling conditions are unchanged by changing \(r_i\). Include the Hermitian attachment, leaf removal, lateral checking, work and latch terms locally as specified. Equivalently use a sum of Hermitian two-pattern exchanges tensored with identity outside each support.

The positive check on a lateral edge requires both endpoints attached. It lets a cycle in the encounter host remain available without forcing an occupied ancestry cycle. Each directed link arises by attaching a previously unused site to the current tree. The inverse detaches an unseated, unacknowledged leaf only after its other incident obligations have been cleared. As an example, eight directed trees can reach actuation on the four-site diamond. The six-site ladder gives fifteen. Some of those trees contain a vertex of occupied degree three. The ancestry used for acknowledgment is created by the moves. The allowed encounters remain the independently supplied host \(G\).

This distinction is required when comparing with an all-pair growth law. If a single seeded root can attach to \(M\) equivalent unused sites in one move, the resulting occupied bond configurations are mutually orthogonal. With equal single-edge amplitude \(g\), the outgoing norm on the seed is \(\sqrt M\,|g|\). A requirement of uniformly bounded root interaction strength rules out taking both \(g\) fixed and \(M\) unbounded in this orthogonal channel comparison. The present construction uses bounded encounter degree. A larger theory needs to derive that restriction or a physically justified different way of distributing the amplitude.

## 2. Exact safety and causal access

For every fixed basis snapshot require that the occupied bonds form one rooted tree on the attached sites, checked contacts join attached endpoints, and every certified \(i\) satisfies seated work, resolved incident ports, and \(r_j=1\) at each actual child \(j\). Root actuation implies root certification. Let \(Q\) project onto the span of all basis snapshots passing these tests.

- **Attachment and its reverse** alter only unacknowledged endpoints. The child starts unused with unresolved ports. In the reverse direction its other ports have already become unresolved and it has no children. No certified vertex loses a resolved port or child evidence.
- **Lateral checking** acts only with both endpoint receipts absent. A checked edge proves a real encounter with an attached neighbor. Both inspections are required in the inverse move.
- **Work and certificate changes** respect the local implication between receipt and seated work. In the separate model work changes only while the receipt is absent. Withdrawal of a child's receipt can proceed only with its own parent's receipt clear. In the co-transition variant, work is seated in the same move that writes the receipt and unseated in its inverse.
- **Action and release** respect the root receipt. Withdraw the root receipt only when the latch is clear. In the carrier arm the source has to recover its actual carrier at the root to clear it.

This verifies \(H\operatorname{ran}Q\subseteq\operatorname{ran}Q\) using the elementary terms, without using \(Q\) as a constraint in the generator. It also gives a statement about the *present* physical condition. If the root is certified, recursion gives certification of every attached site. All incident ports of every attached site are then resolved, so no host edge connects the attached set to an unattached site. The attached set contains the root. It follows that all vertices in the root's connected host component are attached and seated and all its ports resolved. This last step is why a silent boundary cannot certify membership. A disconnected spectator is outside the statement, consistent with the exact matched isolated-stock control.

In the notation of the proposal, \(P_VP_RQ=0\). The action effect also has zero overlap with \(P_VQ\). The correct full-system projections commute here because they are diagonal in the specified occupations. The proof is exact for all finite sizes of this host class and for arbitrary local coefficients on the same supported transitions. The two-site oracle builds a full 512-dimensional tensor product from explicit local operators. Its ten-state reachable block agrees entry-for-entry with the local state enumerator, with zero unlisted outgoing elements and independent propagation residual \(8.93\times10^{-15}\). Exact support checks on the nine nominal hosts cover 12,178 reachable configurations summed across the separate-work fixtures.

For a finite degree bound, each term also has bounded support and uniformly bounded overlap with the others. If two initial states differ by an available/parked swap at distance \(L\), then for a root effect \(A\) their evolved expectation difference is bounded by
\[
\|[\tau_t(A),U_L]\|.
\]
This follows by writing one preparation as \(U_L\rho U_L^\dagger\), which changes no initial root statistics. Lieb–Robinson estimates on the **supplied host** turn that commutator into a finite-speed bound with constants independent of the volume for the controlled family. Since parked stock in the accountable component prohibits action at every time, the ready arm cannot achieve reliable local discrimination before the required signal has propagated. This supports the earlier trace-distance readiness constraint. It gives no derivation of a universal causal metric. See [Nachtergaele, Sims and Young](https://arxiv.org/abs/1810.02428). The logical release conditions are comparable to the accounting of return obligations in [Dijkstra and Scholten](https://www.cs.utexas.edu/~EWD/transcriptions/EWD06xx/EWD684.html), whose classical construction begins with a declared communication graph.

## 3. Formation, reachability and measured yield

From the blank seed any rooted spanning tree of the host can be grown by outward attachments. Check the other host edges, seat the work, collect the acknowledgments in postorder and act. Each host edge must first be resolved, every site must seat and acknowledge, and root actuation takes one move. The separate-work transition distance to action is exactly \(M+2N+1\). This support statement gives the first nonzero Taylor power of the amplitude because all allowed shortest-path terms have the same sign. Parallel logical acknowledgment depth after seating and full formation is the height plus the root step. It does not give the time to achieve a specified probability under this stationary quantum Hamiltonian.

For an end-rooted path the separate-work first amplitude has the form \((-it)^{3N}K_N/(3N)!\). To count \(K_N\), put the ordered growth and inward acknowledgment events on one list. The seating move of each site may occur anywhere between its birth and its acknowledgment. These intervals are nested. Enclosing \(3j\) inner events permits \(3j+1\) insertion places for the next local seating action. Thus \(K_N=\prod_{j=0}^{N-1}(3j+1)\). The smallest path has a seeded root and never needs a root birth move. The count is checked through eight sites. The large multiplicity of histories appears at a high order and does not give a yield estimate at the later observation times.

| Nominal host | Peak all-attached weight, separate work | Peak actuation weight, separate work | Co-transition and carrier delivery at \(t=1.30N\) |
|---|---:|---:|---:|
| Four-site path | 0.980004 | 0.100418 | 0.371345 |
| Eight-site path | 0.845599 | 0.000602 | 0.693116 |
| Four-site diamond | 0.990718 | 0.060423 | 0.362417 |
| Six-site ladder | 0.983888 | 0.004217 | 0.238000 |
| Seven-site binary host | 0.905847 | 0.009556 | 0.027275 |

Peaks are maxima within the registered sample grid and can occur at different times. No nominal host of size at least four reaches 0.10 actuation at all three early registered times \(0.75N,N,1.25N\), under either separate or coupled seating, with or without the carrier. In the co-transition and carrier test the diamond delivered with probability 0.236146 at \(1.30N\) under the specified fixed local rate perturbation. The carrier hop itself stays at unit rate. At later sampled times the coupled arm shows positive actuation weight in genuinely branching trees, reaching a grid maximum of 0.113950 on the diamond and 0.097582 on the ladder. These values measure finite probability rather than uniform branching-family performance.

The matched parked unit and leaf receipt cut have no actuation support. With the cut, attachment nevertheless reaches a grid maximum of 0.933175 on the four-site path. Releasing parked stock by a local reversible exchange gives an actuation maximum 0.005960, with zero premature certification. The two arms that remove a safety rule have peak sampled stale actuation of 0.097920 when child withdrawal ignores the parent and 0.162235 when work ignores the receipt. Both failures occur under their own stationary Hermitian law.

### Long-path delivery with one local co-transition

Co-seating and acknowledgment reduces the onset to \(M+N+1\). On an end-rooted path there are \(N-1\) successive attachments. The unresolved far port prevents the first acknowledgment until those attachments finish. Only the far end can begin the inward sweep. There are \(N\) successive co-transitions, with the next descent determined by a physical parent edge. While any suffix is acknowledged its leaf is seated and can neither be detached nor lose its receipt out of order. When the sweep reaches the root, one swap launches the preloaded output carrier. The committed graph is then held until the carrier returns to root and reverses the launch. While it is out, each allowed hop follows an occupied bond. The accessible space is the unweighted chain on \(0,\ldots,3N-1\), with launch at \(2N\). There is no other joint transition in the seeded sector. Exact matrices for the smaller paths agree entry-for-entry with that chain. All elementary amplitudes remain one. The large-size dynamics were computed with the independent sine eigenbasis.

| Path sites \(N\) | Delivery at \(1.25N\) | Delivery at \(1.30N\) | Delivery at \(1.35N\) |
|---:|---:|---:|---:|
| 128 | 0.647188 | 0.704006 | 0.739951 |
| 512 | 0.654725 | 0.703146 | 0.743064 |
| 2,048 | 0.654741 | 0.704200 | 0.743822 |

The receiver uses the occupied-tree position \(z\ge 2N+\lceil(N-1)/10\rceil\). With \(t=cN\) its large-size probability is
\[
\frac{2}{\pi}\left(\arccos u + u\sqrt{1-u^2}\right),\qquad u=2.1/(2c).
\]
As in the RC2 walk, reflection gives the half-line group-speed distribution with weight \(2\sin^2 k\) on full-line momentum. A weight estimate and Duhamel comparison bound the distance from the cut at \(3N-1\) by \(t\,\exp[-\mu(3N-1)+2t\sinh\mu]\) for any fixed \(\mu>0\), optimized or chosen small enough to decay uniformly in the declared window. The half-line group-speed distribution has a continuous limiting distribution, so convergence of its distribution functions is uniform in the threshold. Both comparisons therefore also give convergence uniformly in \(c\in[1.25,1.35]\) as \(N\) increases. The limiting minimum is 0.655264. This comparison uses the established continuous-time quantum-walk limit, as in [Gottlieb](https://arxiv.org/abs/quant-ph/0409042). The measured output is a locally launched actuation carrier. Recovery and delivery of two different classical histories remain the separate R1 and RC2 comparisons.

## 4. Release, renewal and external faults

Consider an already acted four-site path, with service audit zero at its far site. The path is prepared in the occupied and committed state. Under one stationary law the root actuation reverses, the receipts unwind down to the test site, and the same local work packet can move from seated to unseated and back. A reversible local audit distinguishes the restored state from the initial seated state. The readout is renewed root actuation together with audit two. At depth \(h\), clearance requires one actuation reversal and \(h+1\) ordered withdrawals. Two local moves operate the finite work packet. Re-certification requires \(h+1\) inward writes and one more actuation. The first connecting order is \(2h+6\), checked at \(h=3\). Terminal renewed weight reaches 0.09001172 at \(t=3N\) among the registered samples. Cutting only restoration gives zero joint support. No external clock switches the generator. The experiment supplies the mature start, an identified service site and a finite audit. It shows one reversible service cycle without a replacement work packet. It leaves sustained renewal and a high-yield joint protocol from the original blank start open.

For a stronger control, directly flip the same distant work state from seated to unseated in a fully certified, already acted configuration. Keep every record unchanged. The root has identical initial local data in both arms, and the damaged arm starts with stale actuation of probability one. The registered native Hamiltonian leaves the damaged sector disjoint from the healthy reachable sector. This was verified for every reached configuration of the damaged four-site block.

The underlying restriction applies beyond this example. For a finite Hermitian \(H\), invariance of \(\operatorname{ran}Q\) implies invariance of its orthogonal complement. Indeed \((I-Q)HQ=0\) implies its adjoint \(QH(I-Q)=0\), whence \([H,Q]=0\). An external preparation lying entirely in the complementary sector can never reenter the exact protected **full-state** sector under that \(H\). A repair of the subsystem could still return the relevant observables while retaining a fault record or reservoir change in a different sector. An explicit breach-sensitive design must specify those degrees of freedom and their causal paths. This theorem excludes treating an invariant lock as a mechanism that repairs an arbitrary violation of its own premises.

## Reproduction

The first comparison was frozen at 4416598d3ad14ae19c13b89d567e5718a985927e. The prescribed follow-up was frozen after that first evaluation at 8eab60b9f44d817ac9b61af32799a7e96df49329. The two JSON records reproduced byte-for-byte with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The resource bounds and data use dimensionless model units with \(\hbar=1\). External reproduction and claims about physical realization remain pending.

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B distributed.py --output /tmp/grut-r2-fresh.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B co_transition.py --output /tmp/grut-r2-coupled-fresh.json
cmp RESULTS.json /tmp/grut-r2-fresh.json
cmp CO_TRANSITION_RESULTS.json /tmp/grut-r2-coupled-fresh.json
~~~
