# Recognizing a vertex after a detour

19 December 2026 · GRUT research continuation

**Result.** A signed port graph can check that a proposed vertex is genuinely new by sending comparisons along its existing birth links. The rule reproduced the one-ballot-per-bond construction without a preloaded list of sites. In all 72 histories it spent the entire record budget without duplicating a signed address. Communication grew with the graph.

On twelve of the 4,096-record histories I coupled the actual growing edge sets to a scalar pulse, a live shear field and local edge exchanges. An extra free-energy cost for disturbing the approvals that formed each bond protected the original squares. A constant barrier matched to the mean initial rate also protected them. **The discriminating observable is which bonds redirect at fixed loading.** A large pulse change also needed a control for motion of the entire sample.

[Plan before production](PROTOCOL.md) · [All histories](results.json) · [Conditional comparison](discriminator.json) · [Earlier failure](../torsion_stitching_retention/REPORT.md)

## 1. What the continuation keeps

The active predecessor was [c9acbb2](https://github.com/ryangrvr/TestingGRUT/commit/c9acbb2e09b7d13078fc1d649493e265dfe52ab1). That snapshot contains 115 files and omits imports required by its own torsion replay. The [continuation tree](https://github.com/ryangrvr/TestingGRUT/commit/46bb9f81675e7ad8cea78203b7e295af06bb2ace) overlays all 115 blobs on the last complete ancestor [61604ef](https://github.com/ryangrvr/TestingGRUT/commit/61604ef047f2a6bd8f7142f76050a36915a6b161). The three [previous replays](../torsion_stitching_retention/REPORT.md#replay) reproduced the archived JSON byte for byte. This is a replay of existing implementations. Independent replication remains separate.

The [material theory](../WORKING_MODEL.md) couples reciprocal records to a gauge field and rulers. It predicts frequency-dependent response on a supplied background. The [finite-bank comparison](../native_banks_and_axes/REPORT.md) and [spatial torsion calculation](../torsion_stitching_retention/REPORT.md) leave the origin of a freely responding gravitational metric open. Here the graph experiment uses an explicit reduced shear Hamiltonian. It does not evolve the entire material theory or derive the gravitational constraints.

## 2. When a birth is allowed

Each record has three signed pairs of ports. Keep the preceding FIFO order and five-of-eighteen ballot with independent qualification probability $p=0.36376186080424283$. An unsuccessful ballot seals the bond, including its opposite when that endpoint becomes known. Only a successful ballot to an absent target creates a record. The local square and cube checks still run first. A miss now triggers a search.

The identity premise is that inverse ports cancel and steps in distinct port directions commute. A route therefore has a signed sum in $\mathbb Z^3$. A mechanical shear can change a link's measured length while leaving that label intact. Dislocations with nonzero translation around a purportedly equivalent loop require a different identity law.

**Search invariant.** Each birth stores one reverse port pointing to the parent. Each record encloses the signed offsets of its descendants and itself in three inclusive intervals relative to that record. A new leaf extends the ancestor intervals along its path until its offset already lies inside a box. A parent box contains the translated child box, so all higher boxes already contain that offset as well. This proves the invariant by induction.

A request begins with the proposed step $w$ at its source. Traversing port $p$ replaces the residual with $w-e_p$. A zero residual identifies a match. A box that excludes the residual certifies absence in that subtree. Search the source subtree, then each successive ancestor and its other branches. These pieces partition the existing tree. Pruning cannot exclude a match. If none exists, a successful birth is unique. A match connects the existing endpoint or copies its earlier rejection. The argument also proves that each tested unoriented bond draws exactly one ballot.

This construction uses distributed signed arithmetic, an ordered scheduler and arbitrarily long comparisons. There is no table of sites in growth. Rootward requests can carry a full relative coordinate. Branch intervals and message words require growing precision. In particular this construction supplies a physical convention for identity, with timing and storage demands that have yet to be charged. It does not deduce commuting, globally aligned ports from unlabelled relations.

### Checks and costs

The [growth program](grow.cpp) separately reconstructs coordinates after each run. It checks every target, vote count, sealed edge and reverse connection against an address dictionary, including previously absent targets. It also tests rectangles with detours of 7, 25, 127 and 513 edges. The earlier seven-edge fixture created a duplicate. All four now close on their original endpoints.

Each row reports medians over the same 24 starting seeds as the preceding fixed-rank replay. The two rules consume randomness differently after their first differing decision. The caps are budgets, with no external walls.

| Records | Distinct with old short routes | Distinct with routed search | Six-neighbor fraction | Ball exponent | Counted hops per record |
|---:|---:|---:|---:|---:|---:|
| 4,096 | 1,303 | 4,096 | 28.87% | 2.825 | 239.17 |
| 32,768 | 3,036.5 | 32,768 | 32.15% | 2.915 | 365.14 |
| 262,144 | 5,858 | 262,144 | 33.89% | 2.954 | 630.41 |

For final maximum tree depth $D$, the exponent is $\log_2[B(2r)/B(r)]$ with $r=\lfloor D/3\rfloor$ and $B$ the number of records within that many original links of the root. The FIFO depth is an exact distance here. Each tree path realizes its label and the program verifies that each accepted edge changes depth by one. Finite growth close to cubic scaling is consistent with the supplied rank.

Count a traversal and reply for each traversed edge of each attempted short route, each explored tree edge and each propagated interval update. This excludes the queue, ballots, message length, physical clock and the audit. At the largest cap the median cost was 13,788,378 elementary qualification draws. A median 15,137.5 routed matches used a tree path longer than five. The largest matched path observed was 115 edges. The most expensive single routed search at the largest cap used 1,506 traversals including replies and side branches. An exhaustive search costs at most a traversal and reply on each tree edge. This is a finite upper bound for a fixed graph. Bounded latency per new record remains open.

## 3. What actually runs together

The [driver](experiment.py) uses the first twelve small histories in seed order. It replays the ordered stream of accepted edges in twelve nearly equal batches at times 1 through 12. At a new record all dynamical variables start at zero. The prepared root has scalar displacement 0.6 and zero momentum. The jump process and propagation operate between batches and continue to time 120. The schedule uses the length of the accepted stream. One time unit is a chosen model interval. It carries no calibration to the number of message hops or peer ticks.

A newly completed signed square can support a switch if none of its vertices has been assigned to a previous one. The newest edge and its parallel opposite exchange destinations, forming two diagonals. Both side links remain. Each redirected comparison edge is still traversable in two hops using one diagonal and one side. Switches are vertex disjoint, so these repairs of the comparison routes cannot obstruct one another. Retained port records identify the original neighbors. The actual pulse and shear use the changed links. A switch changes no degree. New births follow the retained record stream, without feedback from the material fields to the birth probability.

For each completed square, count the switches that spoil at least one of its edges. At most two disjoint motifs can touch it. The program tracks actual losses after every change and independently recounts original faces from live links at each integer time. During growth a new motif can touch an older face, so incidence and interactions are rebuilt for every prefix. The final graphs have 4,797–5,121 original squares and 686–721 eligible switches. The mean number of interacting neighbors ranges from 0.85 to 1.06. The older periodic six-neighbor tile model has a different interaction graph.

### Mechanical law

Let $(\phi,\pi)$ be the scalar and $s=(u,v)$ the two shear coordinates with conjugate momenta $P$. Every positive outgoing link $e$ at a vertex has signed displacement $d_e$, a unit axis or the sum or difference of two orthogonal axes. Write $w_e=1/|d_e|^2$ and $G_i=\sum_{e:i\to j}w_e d_e(\phi_j-\phi_i)$. Take $a=\exp[-u/(2\sqrt{2})]$ and $c=v/\sqrt{2}$ at each source. The frame and the positive inverse metric are

$$
L=\begin{pmatrix}a&0&0\\-c&1/a&0\\0&0&1\end{pmatrix},\qquad q^{-1}=L L^\mathsf T,\qquad \det q=1 .
$$

With $I=1.7$ as in the earlier shear calibration, the Hamiltonian is

$$
H=\frac12\sum_i\left[\pi_i^2+\frac{|P_i|^2}{I}+|L_i^\mathsf T G_i|^2+I\omega_0^2 |s_i|^2\right]
+\frac I2 \sum_{i\to j} w_e|s_j-s_i|^2.
$$

Both scalar propagation and shear forcing come from this energy. For $r=aG_x-cG_y$ and $z=G_y/a$, the scalar contribution to $(\dot P_u,\dot P_v)$ is $((raG_x-z^2)/(2\sqrt2),rG_y/\sqrt2)$. The reciprocal response vanishes in a clamped run with $q=1$. The two shear coordinates describe a chosen plane. No transverse-traceless projection, lapse, shift, spin connection or constraint closure is inferred on these irregular graphs.

### Recorded switches

For indicators $b_i$, let $i\sim j$ mean that two eligible motifs could spoil the same original square. Use dimensionless bath units and

$$
U=\sum_i (2+C_i)b_i-\sum_{\{i,j\}:i\sim j}b_i b_j.
$$

Each eligible motif attempts a flip at Poisson rate 0.1. At each attempt, accept with probability $\exp[-(\Delta U)_+-(\Delta H)_+]$, where $(x)_+=\max(0,x)$. The forward-to-reverse ratio at fixed fields is $\exp[-\Delta U-\Delta H]$. This specified factorization also caps the uphill rate regardless of field history. Other rates satisfying detailed balance need not obey that cap. The [integrator](live.cpp) alternates blocks of jump attempts of duration $1/16$ with field evolution, applying attempts in order. Work from growing the graph, structural jumps and mechanical jumps is recorded separately. The bath, preparation and growth work are external inputs to this effective experiment.

The approval hypothesis assigns $C_i=n_i\ln 2$ to the total number $n_i$ of approving votes on the two redirected bonds. One way to obtain this cost is for each approval to have two equal-weight internal states when valid, only one compatible with redirection, and fast equilibration of all these independent states. The compatible fraction is $2^{-n_i}$. The ballot data do not establish the proposed degeneracy, its independence or its equilibration.

## 4. What survives

A violation means more than 1% of the original completed squares are damaged at any time from completion at $t=12$ through $t=120$. A single value at the endpoint would miss transient damage. The basic and one-bit arms were specified in the [plan](PROTOCOL.md). All other prices, the shear controls, the conditional test and their interpretations are follow-up diagnostics. Attempt times and marks are paired within a graph.

| Extra cost $C_i$ per switch | Paths violating the limit | Median peak loss | Largest peak loss | Accepted flips across 12 paths |
|---|---:|---:|---:|---:|
| 0 | 12/12 | 9.700% | 11.736% | 26,391 |
| Two shared bits, $2\ln2$ | 12/12 | 2.880% | 3.378% | 6,439 |
| Half a bit per vote, $n_i\ln2/2$ | 0/12 | 0.237% | 0.403% | 254 |
| One bit per vote, $n_i\ln2$ | 0/12 | 0 | 0.0803% | 10 |
| Matched constant, 8.869136 | 0/12 | 0 | 0 | 0 |

Every zero-cost history was already over the limit on completion. In the one-bit arm only five graphs experienced a switch and none switched during growth. The half-bit arm had flips in every history, including five flips during growth on four graphs. This is the clearest joint example of birth, actual rerouting, a live response and finite retention. At the nominal one-bit price the evidence is predominantly for suppression of flips. Copying one shared bit per redirected bond did not give comparable protection.

### Finite path bound

The next calculation uses the actual eligibility times $t_i$, final neighbor counts $d_i$, approval totals $n_i$ and numbers $k_i$ of original faces touched by each switch. Condition on the receipt graph. Each initially off motif can turn on only if its Poisson stream carries a mark below

$$
a_i=\min\{1,\exp(d_i-2-C_i)\}.
$$

Indeed, it has at most $d_i$ active neighbors and the mechanical acceptance factor is at most one. Mark this motif permanently at the first such opportunity, even if its flip is rejected. The indicators $X_i$ of marks through the observation end $T$ are independent Bernoulli variables with probabilities $1-\exp[-0.1a_i(T-t_i)]$ for $T\ge12$. Here $T$ is at a completed jump-block boundary. The damage at **every** time from completion through $T$ is at most $\sum_i k_i X_i$. This overcounts shared faces and ignores spontaneous recovery. For $F$ original faces the bound is the tail above $\lfloor F/100\rfloor$ of

$$
\prod_i\big[(1-p_i)+p_i z^{k_i}\big],\qquad p_i=\Pr(X_i=1).
$$

A positive-coefficient recurrence collects all terms above the threshold in one absorbing bin. A binomial special case agrees to within $7\times10^{-21}$. On the twelve graphs at one bit per vote, the largest numerical upper bound on violation through 120 is $2.54\times10^{-8}$, rounded up. The smallest interpolated horizon at which the bound reaches 1% is 618.89, giving a conservative common horizon of 618 in this specified process. A cost of 0.554 bath units per approval suffices for the bound through 120 on all twelve. These are numerical evaluations of a conditional inequality. They give neither a lower limit on the true price nor a guarantee for unseen graphs or a permanent phase.

### Which part of the shear changes a pulse

The comparison uses the same jump log in each mechanical control. The response is the endpoint Euclidean norm of the difference in $(\phi,\pi)$ divided by the corresponding norm for a clamped flat metric. This is a waveform difference in the declared dimensionless units. It can exceed one. The shear power fraction is $N|\bar s|^2/\sum_i |s_i|^2$ on the completed graph at the endpoint. This statistic measures coordinate power. A spatially uniform offset can carry zero gradient energy.

| Median pulse difference | No extra cost | One bit per approval |
|---|---:|---:|
| Free shear, $\omega_0=0$ | 80.315% | 90.173% |
| Uniform force projected out | 2.416% | 2.406% |
| Local restoring frequency 1.174171 | 1.151% | 1.130% |

In the free one-bit arm the median uniform shear power fraction was **99.9966%**. The nearly uniform response dominates the headline pulse difference. Subtracting the mean of each shear force constrains the spatial average to zero given zero initial shear and momentum. This global operation is a diagnostic. The local pin instead uses the earlier finite-bank tangent gap as a frequency in the present quadratic shear potential. It does not simulate the exact finite bank. At least 0.281 model energy units appeared as peak scalar kinetic energy at original graph depths five and beyond in every free one-bit history. Both controls retain a smaller response. No measurement here isolates a massless gravitational wave.

### Numerical checks

The field step is a symmetric fourth-order composition of velocity Verlet with weights $w,1-2w,w$, $w=1/(2-2^{1/3})$. Each jump block carries four such steps of size $1/64$ in production. The separate resolutions use the same recorded jump history. The calculation omits the full material theory’s pressure test, gauge field and continuum constraint algebra.

| Check across both primary arms | Largest discrepancy |
|---|---:|
| Mechanical directional derivatives and local jump energy against total energy differences | $2.35\times10^{-9}$ |
| Absolute field energy residual after growth and switch work, production | $2.51\times10^{-7}$ |
| Absolute total scalar momentum at the endpoint | $2.21\times10^{-14}$ |
| Relative endpoint pulse change from step $1/16$ to $1/32$ | $1.847\times10^{-2}$ |
| From $1/32$ to $1/64$ | $1.150\times10^{-3}$ |
| From $1/64$ to $1/128$ | $7.18\times10^{-5}$ |

The zero-cost paths incurred median absolute cumulative mechanical switch work 0.22396 and median net switch work 0.00435. Growth added median net mechanical work 0.91079. A small net contribution would hide substantial transfers. Resolution checks control propagation on a fixed jump history. They do not prove convergence when the jump block duration, graph preparation, or stochastic acceptance histories change together.

## 5. An experiment that would distinguish the two mechanisms

The constant comparison matches the mean initial flip probability for a fresh isolated switch with no field load and two independently accepted bonds. Write $Y\sim\operatorname{Binom}(18,p)$ conditioned on $Y\ge5$. Let $n=Y_1+Y_2$. Then

$$
C_*=-2\log\mathbb E[2^{-Y}]=8.86913614088226,\qquad
\mathbb E[e^{-2}2^{-n}]=e^{-2-C_*}.
$$

The equality holds on that calibration ensemble. A finite graph selects a particular set of bonds, neighborhoods and loads. Matching the ensemble mean does not enforce equal rates on every sample. At fixed clean preparation the constant model leaves the conditional count distribution unchanged among accepted attempts. The independent-approval law reweights it by $2^{-n}$. At the central calibration the mean shifts from 14.250 to 11.720 approvals and the single-event total variation distance is 0.49290.

**Balanced test.** Prepare fresh isolated squares with no active neighbors and zero mechanical load. At each new attempt choose one of two approval totals by an independent fair draw. Use five approvals on each redirected bond in the first group and nine on each in the second. Match all other state and attempt parameters. Record both successful and rejected proposals. Prepare afresh after each attempt. Sampling the first event from a fixed supply of motifs and leaving those motifs to age would define a different experiment.

| Prediction | Per-approval cost | Count-independent constant cost |
|---|---:|---:|
| Relative rate for the five-plus-five group versus nine-plus-nine | 256 | 1 |
| Probability of the lower count conditional on a successful redirection | $256/257$ | $1/2$ |

Stop at eleven successful redirections. Call the per-approval law if at least ten come from the lower-count group. Under the constant model the false-call probability is $12/2048=0.58594\%$. Under the one-bit model the miss probability is $0.08135\%$. This rule compares the specified simple hypotheses. Other count-dependent barriers could imitate it. A direct simulation using 128 groups per arm and all rejections gave 128 per-approval calls in that arm and two in the constant arm. The test is expensive. The expected number of fresh attempts is roughly 166,000 and 578,000 respectively, excluding preparation and selection of the two groups. These numbers and the error rates concern the proposed models. They are not observations of nature.

[Conditional calculation](discriminator.py) · [Probabilities, alternative calibrations and direct simulated attempts](discriminator.json)

## 6. What to carry forward

The demonstrated route to coherence is an explicit search with a resource cost. A causal continuation should let those messages consume the same local clocks as the defects. It should measure backlog and loss when failed comparisons must remain pending. A second test should obtain the number of independent states disturbed by redirection from actual carrier dynamics. The two rates above then become predictions to check with that microscopic model. A fixed barrier fits the same retention criterion today. The free shear law also leaves its uniform motion largely unconstrained. A gravitational interpretation would have to establish the constraints and a universal stress response independently.

## Replay

The archived environment used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and g++ 14.2.0. Run from this directory. The program compiles executables and records temporary event streams in a fresh directory. A short smoke test uses the first 4,096-record history and can be selected with `--fast`. The full run below refines all 24 primary histories.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
trial=$(mktemp -d)
python -B experiment.py --jobs 7 --check-all --output "$trial/results.json"
python -B discriminator.py > "$trial/discriminator.json"
cmp results.json "$trial/results.json"
cmp discriminator.json "$trial/discriminator.json"
~~~

The growth calibration comes from [the archived rank probabilities](../torsion_stitching_retention/tombstone_stitching_results.json). The result file includes each growth history, the order-sensitive receipt and accepted-event digests, control outcomes, individual refinements and bounds. Empty event logs share their digest. Numerically close results from different compilers may have different final digits.
