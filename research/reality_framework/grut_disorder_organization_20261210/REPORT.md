# GRUT — From unformed material to extended physical organization

10 December 2026 · Constructive comparison · Continuation of the internal-response checkpoint

**Result.** Local path completion and a finite physical history resource suffice to form and retain growing cubic neighborhoods from unordered, initially unconnected material records under a specified closed discrete-time unitary law. This is a family of finite constructions, not a derived spacetime theory. Both the saturated random-wiring and the subsequent stationary continuous-time attempts fail their complete registered gates. Neither failure is replaced by the positive result.

A highly entropic state of already occupied relationships is not the same preparation as undifferentiated material with vacant relational capacity and available work. Persistent organization requires explaining both the source of the order and where the information about different histories goes.

## 1. Four prospective comparisons

Each law and its numerical gates were specified before its respective run. The later laws are new comparisons motivated by the preceding failures, not altered acceptance rules.

| Stage | Question | Result |
|---|---|---|
| [Random saturated wiring](PROTOCOL.md) | Can lowering inconsistency energy in a finite bath form extended order? | FAIL: complete formation passes only at the smallest size; persistence fails at every size. |
| [Local path completion](DEVELOPMENT_PROTOCOL.md) | Can vacant records grow a connected organization with no prescribed vertex layout? | PASS: 32/32 runs across four sizes; analytic bulk-growth bound. |
| [Stationary quantum growth](HAMILTONIAN_PROTOCOL.md) | Can the same grammar operate coherently without an addressed instruction tape? | High formation transient; FAIL both registered persistence requirements at all three sizes. |
| [Transported physical records](RECORD_PROTOCOL.md) | Can a fixed reversible step law form and retain the organization without that tape? | PASS both finite formation/persistence gates; exact finite-resource existence and bulk-growth bound. |

Unlike a prepared cubic support calculation, the links used by the final transport probe did not exist initially. The seed, three prospective relationship types, local completion grammar, stock access, and internal resources are supplied. Neither three dimensions nor a universal matter law is selected.

## 2. Saturated disorder: equilibrium selection is not formation

### 2.1 Energy, reversibility and access

Three permutations $P_1,P_2,P_3$ act on $N$ material labels. Each label has exactly one incoming and outgoing link of each type. In units of one excitation,

$$
D(P)=\sum_{v=1}^N\sum_{a<b}[P_aP_b(v)\ne P_bP_a(v)],
\qquad D+E_{\mathrm{bath}}=3N.
$$

The initial permutations are mutually independent and uniform; $3N-D$ quanta are placed uniformly into distinct binary slots in a bank of $b$ slots per site. At an attempted graph collision choose a type $a$, a distinct support type $c$, an anchor $u$ and a direction. Swap the outgoing $a$-images of $u$ and $v=P_c^{\pm1}(u)$, keeping the support link. For each of the other two types $j$, only comparisons at $u,v,P_j^{-1}(u),P_j^{-1}(v)$ can change. Hence at most eight discrepancies change. Local distinct slots supply uphill energy $\Delta D$ or receive the released energy $-\Delta D$; inadequate occupations prevent the move. The other collision swaps two slot occupations across a present link. At fixed instruction each is an involution, including no-op transitions.

An old switched edge can be replaced by a path through the retained support and a new edge; inversion gives the converse. Thus connectivity is invariant. Independent uniform permutations initially have disconnection probability at most $\sum_{m=1}^{\lfloor N/2\rfloor}{N\choose m}^{-2}$ by counting invariant subsets. All 32 initial draws were connected at each size except one of the size-five draws; none were discarded.

On connected graphs the proposed switches are irreducible without the bath restriction. If the first permutation has several cycles, some other-color edge connects two cycles. Swapping their outgoing first-type images splices those cycles. Repeat until the first type is an $N$-cycle. Adjacent transpositions along this cycle generate every reordering of each other type. Set the second to a chosen $N$-cycle, use it to set the first to a fixed reference cycle, and then set the remaining types. This reference exists only in the reachability proof. Heat swaps connect all fixed-population bath assignments on connected graphs. With $b\ge8$ a graph change of at most eight discrepancy quanta can be enabled by concentrating the required quanta or holes at its anchor (the total energy and bank capacity suffice). Thus the joint connected chain is irreducible. The elementary involutions preserve joint counting measure, with no-op instructions giving aperiodicity for the tested sectors. Conditional microcanonical weight for graph $P$ is

$$
w(P)={Nb\choose3N-D(P)}.
$$

This gives an eventual measure, not the mixing time. An independent internal instruction tape and read counter are supplied. The address entropy per tick is $1+\frac12[\log_2(12N)+\log_2((b)_8)+\log_2(12Nb^2)]$, where $(b)_8$ is the ordered distinct-slot count; this includes an unused support-type draw in the heat arm. The JSON charges this information capacity over the entire history, rather than counting the numerical RNG's memory.

### 2.2 Frozen failure

Matched initial permutation draws, 32 histories per size and arm, 10,000 sweeps with $2N$ attempts per sweep. Defect fractions are divided by $3N$. The late occupation is measured at every attempted collision after sweep 1000.

| $N$ | Initial mean | Final mean, 8 slots | Final mean, 256 slots | Final zero-defect histories (8 / 256) | Late zero fraction, 256 | Uninterrupted late histories, 256 |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | .710417 | .147917 | .062500 | 12 / 27 | .825266 | 25/32 |
| 11 | .907197 | .267045 | .224432 | 0 / 6 | .121173 | 1/32 |
| 23 | .949728 | .302083 | .332428 | 0 / 0 | 0 | 0/32 |
| 47 | .981383 | .344637 | .439051 | 0 / 0 | 0 | 0/32 |
| 97 | .989798 | .783505 | .504725 | 0 / 0 | 0 | 0/32 |

Formation (24/32) passes solely at $N=5$. Late occupation (at least .90) fails everywhere, and the connected zero-defect radius-one geometry gate fails at all required sizes 23, 47 and 97. The larger bank is not uniformly faster. Exact enumeration of connected small-system discrepancy distributions gives:

| $N$ | Equilibrium zero probability, 8 slots | Equilibrium zero probability, 256 slots |
|---:|---:|---:|
| 3 | .820958159 | .999997625 |
| 4 | .634291907 | .999996055 |
| 5 | .232609096 | .999982315 |
| 6 | .168436478 | .999987346 |

On the three unfiltered trial-zero final networks of sizes 23, 47 and 97 (defects 19, 61 and 143), all single switches and all same-anchor two-switch sequences give zero net descending proposals, even with uphill intermediate switches allowed. This is a local-barrier diagnostic, not a proof that longer paths cannot escape.

### 2.3 Exact conditional geometry

At $D=0$ the permutations commute. Connectedness gives a transitive action of $\mathbb Z^3$. Choose a root $o$ for analysis and map $z$ to $P_1^{z_1}P_2^{z_2}P_3^{z_3}(o)$. The kernel is an index-$N$ subgroup $\Lambda$, common to all roots. Thus the colored graph is $\mathbb Z^3/\Lambda$. There are $(N-1)!$ labeled realizations per kernel (fix the root's label); Hermite normal form gives $\sum_{abc=N}bc^2$ kernels of index $N$.

At prime $p$ the kernels are precisely the $p^2+p+1$ projective linear kernels over $\mathbb F_p$. They are equally weighted in connected zero-defect equilibrium. Every nonzero displacement of taxicab length at most $2R<p$ is orthogonal to $p+1$ projective normals. A union bound over opposite pairs gives

$$
B_3(R)=\frac{4R^3+6R^2+8R+3}{3},\qquad
\Pr[\,|B_G(o,R)|=B_3(R)\mid D=0,\mathrm{connected}\,]
\ge1-\frac{B_3(2R)-1}{2}\frac{p+1}{p^2+p+1}.
$$

Absence of a relation through length $2R$ makes the ball's vertices distinct. A length-$2R+1$ relation could create a boundary chord, so this particular statement certifies **ball volume**, not every boundary edge. The volume statement holds at all roots by translation. At $R=\lfloor(p/100)^{1/3}\rfloor$ the lower bound tends to $1-4/75$ and ball volume is extensive.

| Prime $p$ | Certified radius | Cubic volume | Conditional probability lower bound |
|---:|---:|---:|---:|
| 101 | 1 | 7 | .881200 |
| 1,009 | 2 | 25 | .936571 |
| 10,007 | 4 | 129 | .958429 |
| 100,003 | 10 | 1,561 | .942402 |
| 1,000,003 | 21 | 13,287 | .948788 |
| 100,000,007 | 100 | 1,353,601 | .946264 |

Exact prime-sector radius-one volume probabilities are .650995, .818786 and .909646 at primes 23, 47 and 97; radius-two probabilities are 0, .233939 and .560429. Thus the ground sector has a growing cubic scale without a chosen labeled layout, but the dynamics has not been shown to reach it.

### 2.4 All-time resource obstruction

With the initial uniform graph triple, any joint graph/bath configuration has probability at most $(N!)^{-3}$ even with an arbitrary conditional bath preparation. Each reversible micro-instruction and mixture thereof preserves that maximum bound. The entire connected zero-defect target, including its heat records, then obeys at prime $N$

$$
p(D=0,\mathrm{connected})\le
\min\left(1,\frac{(N-1)!(N^2+N+1){Nb\choose3N}}{(N!)^3}\right).
$$

Combining $\log {Nb\choose3N}\le3N[1+\log(b/3)]$ with Stirling's formula, a nonvanishing target probability along primes requires

$$
b\ge(3e^{-5/3}+o(1))N^{2/3}.
$$

The necessary integer slot counts for half target probability are 1,221 at $N=100003$, 5,667 at $N=1000003$, and 122,077 at $N=100000007$. The bound is conditional on this uniform saturated preparation, energy, binary bank and independent instruction law. It does not prohibit order from a lower-entropy boundary state. The next experiment makes that change explicit.

## 3. Build consistent relationships instead of repairing contradictions

### 3.1 Local completion law

Begin with one randomly labeled active seed and $N-1$ unordered dormant material records. Each dormant record has three prospective incoming and outgoing relations, one releasable activation quantum, and an untouched internal payload. An active record has acquired boundary flags indicating absence of predecessors; the seed has all three flags.

To extend from an active record $v$ in type $i$ with an empty outlet:

* For each $j\ne i$ with a $j$-parent of $v$, require the $i$-successor $u_j=P_i(P_j^{-1}(v))$ of that parent to exist and have an empty $j$-outlet.
* Attach one unused $w$ as the $i$-child of $v$ and the $j$-child of every such $u_j$.
* Copy the acquired flags of $v$ to $w$ and clear flag $i$.

This uses present paths of length at most two. It requires one shared child rather than inconsistent duplicate relationships; all its existing parents are attached at once. No Cartesian positions or target final shape enter the rule. Access to dormant stock is still supplied.

**Induction.** Assign the seed coordinate zero only for the proof. If the current active network is the colored induced graph of a finite downset $S\subset\mathbb N^3$ (all coordinatewise predecessors of each present point are in $S$), an $i$-child of a point $n$ must be $z=n+e_i$. Vacancy means $z\notin S$. The required other immediate predecessors $z-e_j$ are precisely the two-step successors in the guard. Their presence, and the existing $i$-parent, make $S\cup\{z\}$ a downset. The new point cannot have an already present successor, since then it would already be in the downset. Thus all its new neighbor links are completed. The flags precisely encode coordinates equal to zero. Conversely every addable corner has an eligible address at each of its immediate parents. A maximal non-seed point can be removed by the inverse. There always exists a next legal corner, for example by extending the largest point on an axis. Consequently every history has connectedness, path consistency and distinct coordinates for distinct material records.

For existing $a,b\in S$, their coordinatewise meet also belongs to $S$. A route through that meet has length $\|a-b\|_1$, and none is shorter because each edge changes one coordinate by one. All previously established distances remain unchanged under growth. This preserves earlier relational distinctions but also means the grammar alone does not generate curvature or evolving gravitational distances.

### 3.2 Reversible finite controller and full resource account

Each gate uses an internal instruction $(v,i,w)$ and a fresh bit. An allowed addition deposits the dormant quantum in that bit; the inverse uses that bit to remove the same child if maximal. The instruction and work bit remain physical degrees of freedom. This is an involution on the admitted sector. With a fresh zero bit at every tick, successful growth is monotone over the finite tape horizon. The history is recoverable from the full physical state including the addresses and work bits, not necessarily the final graph alone.

For active size $k$ and $C$ eligible parent addresses, success probability under uniformly random addresses is $C(N-k)/(3N^2)$. The successful instruction is a uniform eligible parent address with a uniform unused label. Geometric waiting gives the exact counts of failed proposals preceding it. The simulator samples that embedded process, without adding a physical eligibility oracle. Since $C\ge1$, expected completion ticks are at most $3N^2 H_{N-1}$, where $H_j=\sum_{\ell=1}^j1/\ell$. The protocol's finite tape length $\lceil300N^2(1+\log N)\rceil$ bounds exhaustion probability by .01 using Markov's inequality. The charged information capacity is at least $\log_2(3N^2)+1$ bits per address and fresh work bit. Neither the tape nor the global addresses are derived physical resources.

### 3.3 Registered development results

All 32 histories complete within the tape horizon with capacity, energy, acquired-flag, coordinate-consistency, and frontier invariants satisfied.

| $N$ | Complete runs | Median maximal cubic radius (range) | Fraction with radius-one cubic ball (mean) | Fraction with radius-two cubic ball (mean) |
|---:|---:|---:|---:|---:|
| 64 | 8/8 | 1 (0–1) | .044922 | 0 |
| 512 | 8/8 | 2 (2–3) | .319092 | .050537 |
| 4,096 | 8/8 | 6 (5–6) | .597839 | .331360 |
| 32,768 | 8/8 | 13 (12–14) | .788231 | .615578 |

Here the cubic radius is measured by graph distance to the first missing-neighbor vertex, certifying the induced cubic ball. Median radius 13 contains 3,303 records. An independent transport check counts all closed walks on the resulting occupied physical adjacency $A$. For a unit-rate nearest-neighbor hopping Hamiltonian, these determine the return-amplitude Taylor coefficients. On an infinite cubic lattice the odd moments vanish and the even moments satisfy

$$
(A^{2m})_{vv}=\sum_{a+b+c=m}\frac{(2m)!}{(a!b!c!)^2}.
$$

Every run agrees exactly at its selected maximum-radius center through order twice that radius (orders 24–28 at the largest size). This probes newly formed transport support, not a relativistic matter sector or a common causal cone. At $N=32768$, median used instruction count is 24,478,216.5; the predeclared conservative capacity is 3,671,297,577,998 instructions, with at least $1.19629093908\times10^{14}$ bits of tape and work information capacity. Each run deposits $N-1$ activation quanta. The substantial physical resource requirement is not the cost of running the simulation.

### 3.4 Bulk-growth theorem

The embedded sequence equals the corner sequence of independent exponential waiting times after all immediate predecessors become active. The rate $r_z$ of a new corner $z$ is its number of immediate parents, between one and three. Multiple addresses for the same new corner are included. Let independent $X_z\sim\operatorname{Exp}(r_z)$ and write the auxiliary arrival times as

$$
\tau(z)=\max_{i:z_i>0}\tau(z-e_i)+X_z,\qquad\tau(0)=0.
$$

These exponential clocks give a probability representation of the sequence, not the physical duration of the instruction tape. The recursion is a maximum of path sums.

Let $m=\lfloor N^{1/3}\rfloor$, $t=m/30$, $R=\lfloor m/180\rfloor$ (take $m\ge2,R\ge1$). There are $3^m$ paths of length $m$. For each path, independence and rates at most three give $\mathbb E[e^{-27X_z}]\le1/10$. If any depth-$m$ point is active by $t$, a path sum along a path to it is at most $t$. The probability is bounded by $(0.3 e^{0.9})^m$ by exponential Markov and a union bound. Conversely rates at least one give $\mathbb E[e^{X_z/2}]\le2$. Since $t\ge6R$, the probability that any length-$R$ path takes more than $t$ is at most $(6e^{-3})^R$. On the complement, the entire simplex of depth $R$ has been born by $t$.

If the first adverse event does not occur, the active count by $t$ is at most $\binom{m+2}{3}<N$, so the finite-stock process coincides with the infinite one until this simplex has formed. All of it is retained during completion. Its center $(r,r,r)$ for $r=\lfloor R/4\rfloor$ contains a full induced radius-$r$ cubic ball. Including tape exhaustion, the joint probability of completed growth with that ball, held through the remaining tape horizon, is at least

$$
1-.01-(.3e^{.9})^m-(6e^{-3})^R.
$$

This proves surviving radius $\Omega(N^{1/3})$ and ball volume $\Omega(N)$ with asymptotically high probability. Constants are conservative and the bound can be vacuous at small $N$. A larger finite tape makes the fixed exhaustion error arbitrarily small. The same proof applies to rate one per distinct corner, used in the unitary construction below.

## 4. Remove the addressed instruction tape

### 4.1 One stationary Hamiltonian

The next construction puts each activation quantum in its own work register, accessible to the maximal-child inverse. Use one time-independent Hermitian graph generator $H$ with coefficient $1/\sqrt N$ per distinct add/remove configuration pair (several paths to the same transition count once). It commutes with the conserved activation-energy ledger. Units are $\hbar=1$ and the given microscopic coupling unit equals one. Dormant-partner access remains supplied; no spacetime locality for that access is inferred.

For a shape of $s$ active points and a fixed root label, there are $(N-1)!/(N-s)!$ labeled states. In normalized uniform shape states each old label assignment has $N-s$ transitions adding a given corner and each new assignment has one corresponding inverse. Therefore the compressed matrix element is $\sqrt{(N-s)/N}$. The reduction was checked in the explicit labeled space at $N=4$ (124 labeled states, 23 shapes); isometry and intertwining errors are both $2.22\times10^{-16}$.

### 4.2 Formation transient does not imply persistence

The predeclared grid has 161 equally spaced points on $[0,4\sqrt N]$. All values are unconditional probabilities.

| $N$ | Shape dimension | Full-stock sampled peak | Time of peak | Longest sampled interval above half | Late mean $p_{\mathrm{full}}$ | Both gates |
|---:|---:|---:|---:|---:|---:|---|
| 8 | 341 | .972524 | 2.757716 | .989949 | .195720 | FAIL |
| 12 | 3,461 | .963111 | 3.377499 | .952628 | .153445 | FAIL |
| 16 | 28,289 | .945981 | 3.900000 | .900000 | .129826 | FAIL |

The longest interval of probability at least .5 was required to be at least one microscopic unit; the late half-grid mean was required to be at least .5. Both fail at all three sizes, notwithstanding the high formation peak. These are sampled tests, not continuous-time uniform bounds. The law has no fresh instruction tape but does not stabilize what it forms.

## 5. Transport the creation record away from the reversal port

### 5.1 A fixed discrete-time unitary

Retain graph creation and its inverse, but transfer the dormant excitation to mode zero of a local cyclic record register with $L$ equal-energy modes. A maximal child can detach only while its excitation is in mode zero. Let $S$ shift every active record's excitation one place cyclically. The same fixed step is repeated:

$$
U=S\,e^{-i\delta H}.
$$

Here the graph generator includes the port-zero constraint. The seed is retained throughout. Both parts conserve the dormant-plus-active excitation ledger. Neither fresh random addresses nor intermediate measurement outcomes determine the dynamics. The supplied cyclic register, equal mode energies, and fixed ordering of the two internal operations are premises; conservation of the specified excitation count is not a proof of a time-independent local continuous-time generator for the step, or an account of a physical clock implementing it.

Before the first cyclic return, old active records have strictly positive age (mode number). They cannot be removed by the graph step. All histories involving additions, removals and alternative configurations of newborns within that step still add coherently. The shift takes each surviving newborn to age one and advances every old age. From the final labeled graph and ages one can uniquely recover the preceding step-boundary state: delete age-one records and decrement the others' ages. Repeating this reconstructs every prior boundary graph. Thus **distinct boundary histories have orthogonal records** in the final physical state. The histories are retained, not assumed known or measured along the way. This result holds only before wraparound.

For old shape $C$, let $H_C$ be the compressed generator restricted to shapes containing $C$, with the same couplings as in Sec. 4. The exact reduced transition probabilities are

$$
K(C,F)=|\langle F|e^{-i\delta H_C}|C\rangle|^2,\qquad F\supseteq C.
$$

They sum to one by unitarity, and the inclusion restriction makes the reduced evolution monotone. Because every distinct boundary history has distinguishable record ages and relabeling any fixed assignment of old vertices does not affect its extension probabilities, the shape-probability evolution is obtained by repeated application of $K$. This is a physical partial trace, not a collapse required by the law or postselected normalization. The explicit age-resolved coherent shape calculation at $N=4$ and three steps gives 262 final recorded states, maximum probability difference $4.34\times10^{-19}$ and norm error $6.66\times10^{-16}$ compared with the reduced rule. This supplements the independent labeled-generator reduction; it is not a numerical propagation of every labeled age state at larger sizes.

### 5.2 Registered quantum comparison

Use $\delta=1/4$, $L=1025$, and 1024 ticks. Test probability .90 or greater of full stock at tick 512 and every tick 512–1024, all before possible cyclic reversal.

| $N$ | Full stock at tick 512 | Minimum 512–1024 | Full stock at tick 1024 | Formation | Persistence |
|---:|---:|---:|---:|---|---|
| 8 | .999999557244010 | .999999557244010 | .999999999999019 | PASS | PASS |
| 12 | .999984478707055 | .999984478707055 | .999999999708352 | PASS | PASS |

The minimum is at the first tick by the extension property and agrees with the replay. The maximum evolution normalization error is $7.55\times10^{-15}$. Every completed branch keeps its graph throughout the rest of this finite window. The record transport can eventually bring the activation excitations back to their inverse ports; there is no perpetual retention claim. The small quantum sizes test retention, not a large cubic bulk. The next theorem is the separate analytic joint result.

### 5.3 Finite-resource bulk organization under the discrete unitary

In the restriction to extensions of any old labeled graph of size $k<N$, all old ages are away from zero. Let $|s\rangle$ denote its initial basis state. The graph generator has $H|s\rangle$ entirely in one-birth states and $\|H|s\rangle\|^2\ge(N-k)/N$, since at least one corner and all $N-k$ unused labels are available. A row of the labeled Hamiltonian has at most $3N^2+N$ add/remove neighbors of magnitude $1/\sqrt N$, hence $B=\|H\|\le4N^{3/2}$. These bounds are deliberately generous and independent of the old graph and its record ages.

Let $Q$ project onto strictly larger extensions. Taylor's integral remainder, using unitarity of intermediate propagators and $QH|s\rangle=H|s\rangle$, gives

$$
\|Qe^{-i\delta H}|s\rangle+i\delta H|s\rangle\|
\le\frac{\delta^2}{2}B\|H|s\rangle\|.
$$

For $\eta=\delta B\le1$, the probability of growth in this tick is at least $\delta^2(N-k)/(4N)$. Conditional on growth the normalized vector is within norm $\eta$ of the normalized first-order one-birth vector: the unnormalized error is at most $\eta/2$ of the first-order norm, and normalizing adds at most the same relative error. Consequently the distribution of the next labeled graph differs in total variation by at most $\eta$ from the uniform distribution of distinct single-birth transitions, including any multiple-birth outcomes in the actual distribution.

Empty ticks change only old record ages and leave the same transition probabilities before wrap. At most $N-1$ successful steps can occur; sequential coupling to the ideal one-birth sequence has error bounded by $(N-1)\eta$. In the ideal law each distinct corner has the same number of unused labels, so it uses rate one per corner in Sec. 3.4. The expected nonwrapping completion time is at most $4NH_{N-1}/\delta^2$: the reciprocal growth hazard at each active size bounds the waiting time, and jumps over sizes can only shorten this sum. The nonwrapping construction may be used for this probability bound because a finite register agrees with it exactly through any pre-wrap observation window.

For $0<\varepsilon<1/2$ choose, before the run,

$$
0<\delta\le\frac{\varepsilon}{4(N-1)N^{3/2}},\qquad
T=\left\lceil\frac{4N(1+\log N)}{\varepsilon\delta^2}\right\rceil,
\qquad L\ge2T+1.
$$

The growth-sequence discrepancy is at most $\varepsilon$. Markov bounds failure to finish by tick $T$ by $\varepsilon$. With the same $m,R,r$ as in Sec. 3.4, the joint Born probability of full-stock formation by $T$, a complete induced cubic ball of radius $r$, and persistence of that graph through tick $2T$ obeys

$$
\boxed{p_{\mathrm{joint}}\ge1-2\varepsilon-(0.3e^{0.9})^m-(6e^{-3})^R.}
$$

The event concerns one law and one run; it is not a product of probabilities from separate optimized experiments. At the readout the physical records support the earlier-boundary event. For fixed small $\varepsilon$ this proves growth of cubic radius $\Omega(N^{1/3})$ and volume $\Omega(N)$ in a closed discrete-unitary finite-resource family. At the displayed sufficient step choice $\delta=\Theta(\varepsilon N^{-5/2})$, the record modes per material record scale as $O(N^6(1+\log N)/\varepsilon^3)$, total available modes as $NL$, with $N-1$ non-seed activation quanta. The sufficient bound is very expensive and not claimed necessary or optimal. It does not establish fixed-rate continuum emergence or a finite spatial density for these memories.

## 6. Standing of the working theory

The construction separates three physical tasks: establishing path-consistent relationships, paying the activation resource, and changing the accessibility of the creation record to inhibit immediate reversal. A favorable equilibrium is not a formation mechanism; a high coherent formation peak is not persistent organization. By treating the history as a physical resource, the latter two requirements can coexist in a fixed reversible evolution.

The positive result is a conditional construction of extended geometry from vacant relational capacity, not initially assigned positions. The selected three-type relation grammar already builds in much of the geometry. The discrete unitary removes the addressed instruction tape but retains a prepared low-entropy seed, material stock and access to it, cooperative addition rule, ordering of record transport, and large storage. None of this claims organization from a generic maximally mixed universe. Nor does it connect the rigid graph metric to the dynamical spatial tensor, local-clock deformation closure, a shared relativistic causal cone, covariant stress response or an observationally distinctive gravity law. The earlier clock and reciprocal-response results retain their bounds and adverse controls.

**Foundational verdict: B/C retained.** There is a substantial constructive advance beyond prepared support, but not a new selected law of reality. A next foundation-level requirement is to justify the relation grammar and dynamical shared response independently, rather than adding storage indefinitely or assuming the spacetime that must be recovered.

Mathematical context: dynamical ordering of graphs has precedents such as [Quantum Graphity](https://arxiv.org/abs/0801.0861), and the auxiliary exponential-clock representation is within established stochastic corner-growth/last-passage methods (e.g. [arXiv:1908.09319](https://arxiv.org/abs/1908.09319)). The constructions and explicit bounds here concern the stated law, resources and preparations; they are not claims of priority over that literature.

## 7. Reproduction and checks

The four protocol hashes are archived in their result files. The raw saturated-disorder CSV can be recreated from the executable; its SHA-256 is stored with the results. The regression checks include exact small-system enumeration, C++ involution and energy checks, local growth gate/inverse, hopping-return moments, the explicit labeled quantum reduction, the age-history check, and preservation of adverse gates.

Numerical environment: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, pytest 8.4.2; C++17. From this directory:

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
g++ -std=c++17 -O3 formation_engine.cpp -o "$work/formation"
"$work/formation" --self-test
"$work/formation" > "$work/trials.csv"
"$work/formation" --diagnose > "$work/diagnostic.csv"
python formation_analysis.py --trials "$work/trials.csv" --diagnostic "$work/diagnostic.csv" --output "$work/results.json"
python development.py --output "$work/development_results.json"
python unitary_growth.py --output "$work/unitary_results.json"
python recorded_growth.py --output "$work/record_results.json"
python -m pytest -q test_organization.py
~~~

Compare the regenerated outputs to [disorder](results.json), [development](development_results.json), [stationary growth](unitary_results.json), and [recorded growth](record_results.json) with floating-point tolerances appropriate to the numerical stack.

This turn ran all four calculations and obtained 7/7 new regression passes, 64/64 passes in the integrated checkpoint suite, and a broad repository replay (excluding the same two legacy standalone script paths as the preceding audit, collecting remaining tests despite errors) of 304 passed, 10 failed, 1 skipped and 2 collection errors. The 10 failures and 2 collection errors match the prior-head baseline; the new tests add seven passes. They remain repository limitations, not hidden green results. No external replication or experimental validation is claimed.
