# Formation, physical sequencing, and historical repair under one stationary law

Research Edition 1.0 RC2 • 2 December 2026

This packet addresses two open interfaces in the frozen [Research Edition 1.0](https://github.com/ryangrvr/TestingGRUT/blob/759b0d604430ddd08b52ed9b1239e3a993740d59/books/GRUT_WORKING_THEORY.md). The first is the formation of usable roles on a growing relational graph together with a certified bound during transport. The second is restoring an initially unknown historical bit, spending physical resources, and making the restored bit accessible elsewhere. The supplied interaction rules select their graph grammars and encode the resource and fault model. They are constructive tests inside unitary quantum mechanics.

| Comparison | Outcome |
|---|---|
| Form an unmarked path in the vacuum model | Exact spin-ladder completion with probability one at the specified time. Broad mature-length window in the registered range. The primitive permits only a single triangular cap and tail. |
| Operate two probes while the graph continues to evolve | Both interior-band and joint-exterior gates pass on the mature preparation. A remote star addition fails the effective-locality objective even as each direct link weakens. |
| Let those same fast probes run from the empty graph | Registered formation test fails. |
| Restore one of two unknown histories twice | At \(t=\pi\), clean two-repair occupation 0.8918066568, with exactly conserved historical bit under the declared fault law and zero occupation of completed repair when work delivery is disabled. |
| Enable assembly, motion and repair at once | The registered three-way occupation gate passes up to 128 links for both rates and probes. Moving probe and repair can occur independently there. In the fixed-rate arm the pointer is a weak history witness after conditioning on the joint event. |
| Couple completion of repair to physical release | On a mature graph, a growing finite-horizon certificate follows at fixed transport and repair rates. From vacuum, all tested short-depth guards fail the declared joint formation/delivery gate. |
| Wait for a physical return from the occupied tip | One stationary law from the unbound state gives \(D=0.7028128624\) at \(R=2048,t=1.30R\). The matched cuts give exact zero. Fixed diagonal detuning and alternative growth couplings show sensitivity. |
| Allow uniform branching | The same coherent length law can yield logarithmic depth, rather than any necessary cubic growth. Exact rank-free closure is also possible with supplied, topology-dependent weights. |

## 1. Assembly, conditional roles and all-order influence

Take \(N=R+3\). The first graph move nucleates an undirected triangular cap with a single child on a distinguished corner. That corner is distinguished by degree three in the resulting graph. Every later append is at the unique tip. A labelled graph at grade \(m+1>1\) has one parent: remove its terminal edge and free its last vertex. A labelled graph at grade 1 has the neutral seed as parent. The law is permutation covariant, and the start has no labels assigned to endpoints. The cap-with-child nucleation is an elementary four-vertex move in this model. Its support is a supplied part of the physical law.

Let \(A_m\) be the forward operator with each daughter edge weighted by \(1/\sqrt{d_m}\), \(d_0=3\binom{N}{3}R\) and \(d_m=R-m\) for \(m\ge1\). Disjoint daughter sets make \(A_m\) isometric. If \(|\Phi_m\rangle\) is the uniform normalized physical superposition at grade \(m\), then \(A_m|\Phi_m\rangle=|\Phi_{m+1}\rangle\) and \(A_m^\dagger|\Phi_{m+1}\rangle=|\Phi_m\rangle\). With \(H=\sum_m a_m(A_m+A_m^\dagger)\) and \(a_m=\sqrt{(m+1)(R-m)}/R\), the restriction equals \(2S_x/R\) for spin \(S=R/2\). The length law from the neutral seed is \(\operatorname{Bin}(R,\sin^2(t/R))\). The target state is a graph superposition with a physically readable hub and tip in each configuration. The symmetry of the complete state is preserved.

In the mature-probe control a vacuum preparation forms the graph exactly at \(t_f=\pi R/2\). The experiment then injects a color qubit at the occupied hub. The graph degrees remain dynamical while a single carrier hops by one or two existing links of the selected species. The two species are independent matrix-element comparisons within the same supported tail, with strengths \((J_1,J_2)=(1,0)\) and \((0.60,0.16)\). Formation and propagation share the graph terms. The injection is an experimental preparation.

For the weighted propagation bound, let \(X\) be the graph-relative carrier index and \(S_j\) the partial shift of \(X\) by \(j\) along each phase of the occupied graph. Each \(\|S_j\|\le1\). The rest of \(H\), including growth and reverse growth, commutes with \(X\). The similarity transform \(e^{\mu X}He^{-\mu X}\) multiplies \(S_j,S_j^\dagger\) by \(e^{j\mu},e^{-j\mu}\). The Hermitian part of its multiplication by \(-i\) has norm at most \(2\sum_j|J_j|\sinh(j\mu)\). Differentiating the squared vector norm and integrating gives
\[
 \left\|P_{X\ge r}e^{-iHt}P_{X=0}\right\|
 \le
 \inf_{\mu>0}\exp\!\left[-\mu r+
 2t\sum_j |J_j|\sinh(j\mu)\right].
\]
Here and below time is in units with \(\hbar=1\). The first nonzero transition order is at least \(r\) for A and \(\lceil r/2\rceil\) for B. The exponential estimate is stronger than an order statement alone, since the constants are uniform in the tested family. This proof controls every virtual and real process within the full declared carrier Hamiltonian. It does not constrain an extra carrier or a graph readout that breaks the assumed independence of the transmitted input.

Specifically, the orthogonal inputs differ only in the conserved carrier color. On tracing the interior carrier, the exterior joint state has an identical vacuum-with-graph block for both inputs. Its remaining occupied blocks have orthogonal color support and each has weight \(p_{\rm ext}\); cross terms with the vacuum disappear because the interior factor has different particle number. The half trace norm is \(D=p_{\rm ext}\), even when the entire graph is measured coherently with the exterior. A coherent-state partial trace verifies this identity numerically. At \(R=512\) and \(T=64\), the two interior-band contrasts are 0.983166 and 0.834213; the certified exterior contrast caps at \(r=256\) are \(5.386\times10^{-101}\) and \(1.719\times10^{-80}\) when rounded up.

To protect the history of a fixed labelled prefix, cut only the graph-length edges from grade \(s\) to \(s-1\) with \(s=\lceil R/2\rceil\). The cut dynamics retain every prefix present in the initial state. From \(m=R\), the Duhamel state-vector comparison with the original dynamics is bounded by
\[
 t\,a_{s-1}\inf_{\mu>0}\exp[-\mu(R-s)+2At\sinh\mu],
 \qquad A=\max_m a_m\le (R+1)/(2R).
\]
The proof applies to arbitrary superpositions of the length-\(R\) input states, with an inert reference by tensoring the same generators by its identity. The suppressed change can pass through omitted grades and return. The comparison controls the full unitary difference, without positing repeated projective observations, and includes departures that affect the terminal state. A graph with the same prefix at the end is by itself a weaker diagnostic.

As a matched adverse law, add direct hub-to-occupied-site hops of strength \(1/\sqrt R\) per tail site. That weighted star has operator norm at most one throughout the dynamical graph sectors. The graph contribution has norm at most \((R+1)/R\), and the original nearest-neighbor carrier contribution has norm at most two. From a fully formed state the first-order vector into the exterior has norm \(t\sqrt{(R-r+1)/R}\). Subtract the rigorous remainder \(e^{t(4+1/R)}-1-t(4+1/R)\) from that leading amplitude. At \(t=1/32\) the resulting probability lower bound is about \(1.96\times10^{-4}\) at \(R=512\). The measured contrast is \(4.897\times10^{-4}\). This is an actual collective exterior receiver with contrast that does not vanish in this family. More generally, a norm lower bound independent of \(R\) on the first allowed remote term at a fixed order, together with a size-uniform bound on \(\|H\|\), gives a positive fixed-time propagation floor at some sufficiently small time. This finite-preparation argument does not assume norm boundedness of general extensive Hamiltonians.

## 2. Exact repair and the cost of a readable history

Use the three-bit repetition encoding of an unknown \(b\). An ideal forward fault step acts from a clean codeword and spends one of \(K\) fault packets, creating a one-error pattern. A repair uses the majority syndrome and one of \(K\) work packets to restore the pattern, transferring the fault energy and the work quantum to a filled cell that stores the site of the fault. Each reverse is included. The fault term is normalized by \(1/\sqrt3\), and the repair matrix element is one. If \(\delta=0,1\) is the presence of a fault and \(k\) counts spent cells then \(\xi=2k+\delta\) is the analysis grade and
\[
 F=K-k-\delta,\quad W=K-k,\quad F+W+\delta+2k=2K .
\]
The accounting refers to the conserved bare packet/defect ledger. The full stationary Hamiltonian separately conserves its own total energy. This finite shell supplies two units per completed repair with a distinct blank for each syndrome. It models neither an externally maintained temperature nor spontaneous free-energy generation. In the reference law a second forward fault cannot occur before the previous fault is cleared. The strong statement of conservation of the majority bit is conditional on that guard.

The equal-amplitude fault choice reduces the damage-repair dynamics to a unit-strength chain of \(2K+1\) nodes. Error-tape multiplicities match the full calculation and carry orthogonal site information. At \(K=2\) the terminal amplitude is
\[
 \frac{2-3\cos t+\cos(\sqrt3 t)}6 .
\]
At \(t=\pi\) its squared modulus is 0.891806656761. The work-disabled outcome for completion is exactly zero. The independent majority reading test adds \(Z_{\rm maj}\otimes X_{\rm ptr}/4\), commuting with the reference fault/repair law. It gives orthogonal pointer states at \(t=\pi\), while their removal produces complete dephasing of a reference-entangled logical qubit. Bell fidelity after logical decoding is \(1/2\); with reader disabled it is one. An allowed coherent inverse using the entire pointer restores the coherence. A readout claiming accessibility of an unknown logical state must specify whether coherent access to the reader is available.

Let the environment and instrument, including a possibly released pointer, start pure. Suppose two codewords are preserved and leave normalized conditional environment states \(|e_0\rangle,|e_1\rangle\). In this setting the optimum logical phase correction gives Bell fidelity \((1+|\langle e_0|e_1\rangle|)/2\) on discarding that environment. Its full pure-state trace contrast is \(\sqrt{1-|\langle e_0|e_1\rangle|^2}\). Thus
\[
 (2F_{e,\text{phase}}-1)^2+D_{\rm env}^2=1 .
\]
Data processing bounds the contrast for any part of the environment by \(D_{\rm env}\). This is a specialized nondemolition information-disturbance identity. It does not set a bound on arbitrary recovery using retained environment access.

Remove the single-active-fault condition by adding extra flips between damaged reports. At per-site strengths 0.025, 0.075 and 0.15 the logical errors at the same time are 0.0040063, 0.0352937 and 0.1314185. At 128 supplied packet pairs the clean terminal occupation of the original equal-rate chain, at its declared sample time, is 0.0046432. Completion at one measured grade and time is different from a permanent record of all past excursions. The finite unitary law allows recurrence and consumption of a finite store.

## 3. The need for a physical handoff

The vacuum-formation result does not transfer to the same system with the two fast carrier laws active from the blank preparation. At 512 links the mature probabilities are \(8.135\times10^{-8}\) and \(1.771\times10^{-4}\) at \(t_f\). Changing to weaker probe rates and explicitly embedding the logical register in the cap produces a positive finite conjunction. At 128 links the fixed-rate run gives joint formation, completion and probe-arrival probabilities 0.27597 and 0.22440. Its conditional pointer contrasts for those events are only 0.10339 and 0.16156. The separate probe color is an independent preparation in that conjunction.

Make the new release depend on physical completion instead. The carrier index \(q=0,\ldots,4\) is the stage of the two repairs, with the carrier at the hub. At \(q\ge5\) the work is spent and the carrier is at depth \(q-4\). Dress the \(4\leftrightarrow5\) link by a majority-controlled reversible flip on the carrier. If it comes back, the reverse uncomputes the color. The exterior blank event is identical for both histories. The occupied event contains orthogonal colors, so its probability is the delivered pointer contrast. If the whole pointer is discarded, decoded Bell fidelity is \(1-\Pr(q\ge5)/2\); in this implementation both histories produce identical pointers on the not-yet-released components.

In the mature, initially fully grown preparation, compare with the invariant rectangle \(m\ge s,\ q\le s+4\). There the length and carrier dynamics factorize. The full state difference is bounded by the sum of the two boundary terms
\[
 t\left[a_{s-1} B_m(R-s,t)+B_q(s+4,t)\right],
\]
where \(B_m\) uses the length weight and \(B_q\) the nearest-neighbor weight from §1. The second term at most also bounds the difference to an infinite lead, with the appropriate embedding. The half-line amplitude at index \(n\ge0\) from its first site is
\[
 (-i)^n\bigl[J_n(2t)+J_{n+2}(2t)\bigr]
 =(-i)^n(n+1)J_{n+1}(2t)/t .
\]
Thus the half-line nonrelease probability is at most \(55/t^2\), by \(|J_n(x)|\le1\) for integer \(n\) and real \(x\). With \(R\ge1024,\ 50\le t\le R/16\), taking the same fixed exponent \(\mu=1\) on both cuts gives exponents at most \(-R/3\). The full-law release bound is
\[
 D\ge 1-\frac{55}{t^2}-\frac{3R}{16}e^{-R/3}.
\]
Its lower envelope is 0.978 to three significant figures, while the labelled prefix is protected by the length comparison. The outgoing lead supplies physical space for the pulse and grows with \(R\); its two work spends do not grow. The same release law from the unbound state fails the preregistered joint gate at all three tested guard depths (one, two or four sites). The fixed-time proof uses the mature preparation.

## 4. A return signal ties the sequence together

The successful full start uses a different, predeclared allocation law. It normalizes each daughter set by \(1/\sqrt{d_m}\) so the reduced growth hop is one at every grade. A stationary transition at stock exhaustion puts a return carrier on the tip and fills a lock. The lock holds the last edge until that carrier returns to the tip, so reverses remain available. The return carrier traverses the occupied tail in both directions. It enables cap repair only on arrival at the hub. The finished repairs release a separate outgoing history signal along the occupied tail. The carried direction/stage, the lock and the fuel cells are real registers in this model. Stock exhaustion gates the tip transition; the model supplies that physical comparison.

Label the resulting physical sequence by the integer \(z\). Growth occupies \(0,\dots,R\); locking and tip-to-hub return \(R+1,\dots,2R+1\); carrier capture and two repairs \(2R+2,\dots,2R+6\); release and delivery \(2R+7,\dots,3R+6\). Reverses are the adjacent hops to smaller \(z\). The one-cap labelled graphs have disjoint daughter sets. During each fault step the normalized daughter amplitudes append a syndrome site, so this step is also an isometry in its reference subspace. Together these properties give a tridiagonal Hamiltonian with unit off-diagonal entries throughout the physical sequence. This construction follows the established idea of a Hamiltonian on recorded computation histories. Here the index is a coordinate on configurations of the organization and carriers. There is no independently driven clock. An explicit labelled replay to 21,061 configurations per true history verifies covariance and the invariant reduction (all residuals below \(7\times10^{-15}\)).

There is no external conditioning on whether repair finished. At range \(r=\lceil R/10\rceil\), colors are readable exactly on \(z\ge 2R+6+r\). Tracing inaccessible registers leaves an identical blank event for both histories and orthogonal color states on the delivered event. Consequently \(D\) equals the raw terminal tail probability. Deleting the tip-lock birth link or the last return hop disconnects this support exactly in the history Hamiltonian. The test proves dependence on the designed physical handoff, with its initial registers, instead of coincidence of several independent marginal probabilities.

| Tail length \(R\) | \(D\) at \(1.25R\) | \(D\) at \(1.30R\) | \(D\) at \(1.35R\) |
|---:|---:|---:|---:|
| 128 | 0.612925 | 0.673398 | 0.721973 |
| 512 | 0.646898 | 0.697620 | 0.737930 |
| 2048 | 0.652821 | 0.702813 | 0.742567 |
| Limit | 0.655264 | 0.704603 | 0.743914 |

The asymptotic result follows by reflection at index \(-1\). The normalized full-line initial vector \((|0\rangle-|-2\rangle)/\sqrt2\) is odd under reflection about that index, with half its mass on each side. The half-line probabilities are the distribution of the right position after reflecting the left half. In momentum \(k\), the odd vector's weight relative to \(dk/(2\pi)\) is \(2\sin^2 k\); the group velocity has magnitude \(2|\sin k|\). For a continuous-time homogeneous quantum walk the distribution of position divided by time tends weakly to the momentum measure pushed forward by group velocity. For this initial vector one can see it directly from characteristic functions: a position Fourier factor by \(\beta/t\) shifts the momentum; multiplying the time-evolution factors gives an exponent tending to \(i\beta\,d(2\cos k)/dk\) up to the choice of Fourier sign. Dominated convergence then applies. The reflection center shift is negligible on this scale. Thus for \(t=cR\) the threshold corresponds to \(u=2.1/(2c)\) in \(|\sin k|\). The integral of \(4v^2/(\pi\sqrt{1-v^2})\) from \(u\) to 1 gives
\[
 \lim_{R\to\infty} D(cR)=
 \frac{2}{\pi}\left[\arccos u+u\sqrt{1-u^2}\right].
\]
A Duhamel comparison with the physical end at \(3R+6\) costs at most \(t B(3R+6,t)\); the bound vanishes exponentially throughout this range of fixed \(c\). Finite-window tabulated scores hold at the three registered sample times. The analytically limiting function applies throughout the interval by the stated weak limit (and the continuous limiting distribution).

Limitations matter for a working theory. At \(R=2048,t=1.30R\) the 24 seeded trials with history-diagonal detuning uniform on \([-0.05,0.05]\) give mean 0.268084, and those with \([-0.15,0.15]\) give 0.00103869. This is a sensitivity test of a coherent sequence. It gives no claim about thermal noise or universal localization. The original spin-ladder growth weights with both tested lock amplitudes fall short of the uniform-ladder delivery in the declared diagnostic comparisons. The preserved small cell store, coordination gate and grammar are apparatus inputs. Scale-invariant microscopic couplings on every labelled tuple, independent dimensional recovery and unconstrained fault tolerance remain open.

### Which fixed changes can the sequence tolerate?

At \(R=4096,t=1.30R\), reducing all formation links, all outgoing links, or the four local fault-and-repair links from 1 to 0.85 separately gives raw contrast 0.622156, 0.680555, and 0.690629. The last perturbation slows four physical transitions while the first two change \(O(R)\) steps. These finite sensitivity tests retain the original sample times. For alternating link strengths \(1\pm0.05\), the scores are 0.521314 when the first link is weak and 0.636369 when it is strong. The two finite spectra are identical by spatial reflection of the history path, but the initial seed occupies opposite terminations under that reflection. Which local boundary the seed sees determines its overlap with the trapped mode.

The weak-left history path of \(2K+1\) sites has an exact boundary state at energy zero. If \(a<b\) are alternating bonds and \(\lambda=a/b\), the normalized eigenvector has \(\phi_{2j}=(-\lambda)^j\phi_0,\ \phi_{2j+1}=0\) for \(0\le j\le K\), with
\[
 w_0=|\phi_0|^2=\frac{1-\lambda^2}{1-\lambda^{2(K+1)}} .
\]
The even-site recurrence cancels the two amplitudes into each odd site, including the boundary. For an initial unbound state \(|0\rangle\), let \(w_B=\|P_B\phi\|^2\) be the boundary-mode weight at the declared delivery effect. Decompose the input parallel and orthogonal to the eigenvector. Conservation of the two component norms and the triangle inequality give
\[
 D(t)\le\bigl(\sqrt{1-w_0}+\sqrt{w_0w_B}\bigr)^2 .
\]
At \((a,b)=(0.85,1.15)\) the right side tends to \((17/23)^2=0.546314\) uniformly in time at growing delivery range. The 0.55 threshold is eventually unreachable, regardless of retiming. The exact eigenmode and its overlap implement the familiar alternating-chain edge-state mechanism on the declared history space. Neither the memory nor the kinematic incidence of the probe changed. The physical actuation of link parity and the odd-site termination are supplied here. The comparisons with detuning and fixed rate offsets remain separate.

An important implementation test follows. If an actuator at the tip has the same reduced input state on its allowed finite-radius support for a completed tail and for a longer system with the same occupied tip neighborhood and still-unused stock, any immediate local lock effect has the same expectation for both. Immediate exact stock-exhaustion detection requires a locally available, distinguishable record or a causal message from elsewhere. Thus replacing the supplied stock comparator with a physical transport rule is a separate constructive obligation. The same argument applies to a topology-dependent coupling affected by a change outside all registers accessible to its actuator.

## 5. Geometry depends on the organization the rule selects

In the branching comparison each site, including the rooted hub, has two ordered outbound ports. The next free port is uniform, given the branch. Rank-retaining graphs have each daughter retain its unique parent in the last arrival mark. The equivalent classical expectation of the open-port moment \(S_m(z)=\mathbb{E}\sum_{\rm free\ slots}z^{\rm depth}\) obeys
\[
 S_{m+1}(z)=\left[1+\frac{2z-1}{m+1}\right]S_m(z),\quad S_1(z)=2z.
\]
A filled port at depth \(h\) removes \(z^h\) and adds \(2z^{h+1}\). For any fixed graph the free-port sum is \(1+(2z-1)\sum_{\rm vertices}z^{\rm depth}\). Hence \(S_m(2)=\binom{m+3}{3}\), and the probability of height at least \(h\) is at most \((\binom{m+3}{3}-1)/(3\,2^h)\). The rooted binary capacity supplies a deterministic logarithmic lower bound on height. With probability tending to one the root reaches all \(m\) sites in \(O(\log m)\) steps. The resulting family violates a uniform cubic upper volume bound over the full root radius. This leaves open crossovers on smaller scales. Rank plus port ordering stores \(m!\) branching histories even after quotienting absolute labels, with logarithmic capacity \(\ln(m!)\). An unweighted no-rank graph does not inherit the isometry: the tested two-growth-step normalised Gram eigenvalues are \(2/3,2/3,4/3,4/3\).

A chronological register is sufficient for the exact growth reduction, and a different construction omits it. Let \(\pi_m,\pi_{m+1}\) be adjacent probability distributions on rooted ordered trees induced by uniform addition at free ports. Put \(J(D,P)=\pi_m(P)p(D|P)\) on each admissible append and define \(B(D,P)=J(D,P)/\sqrt{\pi_{m+1}(D)\pi_m(P)}\). Normalization of the two marginals gives \(B\sqrt{\pi_m}=\sqrt{\pi_{m+1}}\) and \(B^\dagger\sqrt{\pi_{m+1}}=\sqrt{\pi_m}\). For any \(f\),
\[
 \sum_D |(Bf)(D)|^2
 =\sum_D\pi_{m+1}(D)
 \left|\mathbb{E}[f(P)/\sqrt{\pi_m(P)}\mid D]\right|^2
 \le\sum_P|f(P)|^2
\]
by conditional Cauchy–Schwarz. Thus the layer map is a contraction with one shared unit singular direction. It need not be an isometry on every state of the layer. All admissible reverse leaf-removal operators are present. On this one-vector-per-grade subspace the spin-ladder reduction and the same random-tree distribution follow exactly.

Counting the compatible arrival orders gives \(\pi_m(T)=1/\prod_{v\in T}s_v(T)\), where \(s_v\) is the occupied descendant count including \(v\). The formula follows by recursively interleaving the two ordered subtrees' growth histories. Each growth history has probability \(1/m!\). As a result the forward amplitude depends on the ratio of subtree sizes along the new leaf's whole ancestry. It supplies topology-sensitive weights and the ordered ports. It makes no claim to elementary bounded-radius implementation. Without the history marks an \(m\)-vertex layer has Catalan-many shapes, \(\binom{2m}{m}/(m+1)\), with only \(O(m)\) configuration-count logarithm. For \(m=8\) the last layer has 1,430 shapes, and the full evolving space has 2,055. The declared full-unitary checks match the prescribed binomial stages and Born shape probabilities to below \(2\times10^{-15}\) through eight vertices. Merely reusing equal outgoing weights with all reverse leaves gives completion 0.213848 at the same last test where the balanced law gives one. The matched weight law preserves the logarithmic-depth result even after ranks are removed.

## Reproduction and scope

The baseline physical protocols were fixed before evaluation. Later comparisons are new frozen tests with their own names and dates. Use [TEST_SPEC.md](TEST_SPEC.md), [EXTENSION_SPEC.md](EXTENSION_SPEC.md), [COORDINATION_SPEC.md](COORDINATION_SPEC.md) and [RANK_FREE_SPEC.md](RANK_FREE_SPEC.md) and [RATE_SPEC.md](RATE_SPEC.md). The outputs retain adverse results and sample scopes. See [README.md](README.md) for dependencies, commands and provenance.

Established comparisons include [Christandl et al., perfect transfer in engineered networks](https://doi.org/10.1103/PhysRevLett.92.187902), [Nachtergaele and Sims, Lieb–Robinson estimates](https://doi.org/10.1007/s00220-006-1556-1), [Gottlieb, continuous-time quantum-walk limit](https://arxiv.org/abs/quant-ph/0409042), [Feynman, quantum mechanical computers](https://doi.org/10.1007/BF01886518), [Knill and Laflamme, quantum correction conditions](https://doi.org/10.1103/PhysRevA.55.900), [Paz and Zurek, continuous correction](https://doi.org/10.1098/rspa.1998.0165), [Devroye, random search-tree height](https://doi.org/10.1145/5925.5930), [Su, Schrieffer and Heeger, alternating-chain boundary physics](https://doi.org/10.1103/PhysRevLett.42.1698), and [Kretschmann et al., information disturbance](https://doi.org/10.1109/TIT.2008.917696). The report claims a particular assembly/coordination/repair construction and declared conditional estimates. These established techniques and broader principles retain their own provenance. No external reviewer has certified the new results.
