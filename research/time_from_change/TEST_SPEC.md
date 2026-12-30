# Does the first change give a clock?

Research branch `codex/time-from-change`, parent `c3760b06352424f513c335cbcfc9c9c46bd761d7`. Frozen before implementing or scoring. No selection by best time. Keep failures and subsequent changes separate. This is a model test, with no claim of new experimental evidence.

## Question and separation

Ryan proposes that with anything that happens there is already a form of time. Ask what is accessible from inside a closed system when the simulation log and time origin are unavailable. Separate existence, motion, temporal direction, a usable memory and calibration in seconds. Existence from nothing and the origin of the evolution law are beyond this test.

Start from [GRUT's six halves](../reality_framework/grut_reciprocal_record_20261215/on_paper/RECORD_IN_ZERO.md). Use its double star with five unit spin exchanges on 02, 12, 23, 34, 35. Pairs are 01, 23, 45. Use their total-spin labels within total spin zero. Blank is 000. Call 101 and 111 states 0 and 1. Set hbar and each exchange to one. Define the active gap as 2J. Prior work gives J = sqrt(2). Choose phases with positive coupling.

### A. Can a single event tell time?

Compute directly using the six spins. On the active pair of states use W for the middle triplet projector, Z = I − 2W, Q = i[H,W]/J. From state 0 predict (Z,Q) = (cos 2Jt, sin 2Jt) in expectation. Test 257 phases including a full cycle, the stationary blank, and two states a quarter and three quarters of the way round. Predict a tie on **all fifteen individual pair questions** for those two states and perfect separation with Q. Test noncommutation, full recurrence and the ambiguity of scaling H and time inversely. A static state or identical readings after one cycle refute automatic *unique elapsed time*. A phase is an ensemble statement unless a single-shot discriminator is exhibited.

### B. Is relative timing available without an outside clock?

Prepare a signal displaced by + or − a quarter cycle relative to an independent reference in state 0, with equal priors. Average the common phase exactly, then supply only the resulting density matrices to the readout. For Q and Z zero on the blank, use D = (Q ⊗ Z − Z ⊗ Q)/2. Binary effects are (I ± D)/2. Predict 75% success once, optimal by trace distance, and 50% for either block alone, independent phase averaging, unordered interchange of the roles and measurements real in this basis. Score against an explicit common-phase sum. Count the reference, its preparation, roles and the ability to read Q as assumptions.

### C. Can a physical record change what happens later?

**Extra transport rule.** Two impenetrable mobile blocks move on an open path. The first one carries the signal from B. The second starts blank. A middle block, also blank, sits at the center cut. The reference stays on the receiving side. Every block evolves under the same six-spin Hamiltonian. All nearest-neighbor hops have magnitude one. On crossing the cut either carrier exchanges its entire internal state with the middle block. The reverse hop uses the adjoint. This is one time-independent Hamiltonian. It supplies a path and a memory interaction. It does not derive those from gravity.

Use q, the number of carriers to the right of the cut. At q=1 read the memory. At q=2 use the trailing carrier on the right and the reference alone, with D. The trailing carrier is the one closer to the cut. At the two stages the leading carrier must look identical for both messages in the ideal model. No label from the simulator enters the decoder. Use the full infinite-time mean starting from two localized carriers. Report availability P(q) and unconditional accuracy with guesses outside q=2 as well as conditional results. Count returns. This is a state condition, with no assumption of first arrival.

Controls on every transfer, always undoing on the reverse hop

- No exchange.
- A reversible reset of the memory after each forward exchange using a spare initially blank. Same incoming probe, same read rule. Check where the information went.
- A phase flip Z on the active memory directly after each forward exchange. For this control specify the flip in the **energy basis** so it commutes with H, i.e. exchange 0 and 1 in the above writing basis. The same decoder should reverse its answer.
- A partial exchange exp[i b(I − SWAP)] at b = 0, π/8, π/4, 3π/8, π/2. Predict accuracies 1/2 + sin²(b)/4 on the memory and 1/2 + sin⁴(b)/4 on the trailing carrier. Only the full swap demands no leading-carrier leakage.
- A stationary state with no probability current as a false-history control. Can conditioning on q still give the same answers?

Uniform test sizes L = 12, 16, 24, 32. Initial positions 0 and floor(L/3) on sites 0 through L−1. Test open clean chains and eight PCG64 seeds 36001 through 36008 per size at each of two independent, frozen site potential ranges [−0.5,0.5] and [−3,3], shared by the carriers. Restart each seed per range and size for paired comparison. Report every row. Gate for availability per chain is P(2) ≥ 0.10, equivalently at least 52.5% unconditional accuracy under ideal transfer. For each range require all clean or at least 6 of 8 disordered chains **at each size**. Report mechanism separately from delivery.

### D. Does the receiver have to keep the same time?

Give only the memory a rate error of ±1% with no change to the readout. Test the clean chain and seed 36001 in the weaker range at every size, with the same starts. Average uniformly from launch to T = L, 4L and 16L in inverse hopping units and compute the infinite-time mean separately. Include matched rates. Report real contrast and modulus before any phase correction. Test whether fixed-read accuracy is ≥70% conditional on q=2 for both signs and every world at 4L and 16L separately. Test the infinite limit as a distinct question. These windows stress the apparatus and are supplied externally. The detector receives no timestamp.

### Checks and decisions

Use absolute tolerance 1e−9 for predicted identities and controls. Group exact numerical degeneracies to 1e−10 in hopping units. Repeat the late averages with 1e−8 and 1e−12. Flag any change above 1e−7. Check the reduced calculation against an independent explicit Hamiltonian including internal states and both directions of travel on a smaller chain. Verify norm, energy, reversal, receiver intervention and equal energy distributions for the messages. A failed check blocks the affected interpretation. Numerical gates are research choices, not laws of nature.

The central distinction is between evidence of a **relative phase**, evidence of a **causal relay**, and evidence of a **unique arrow or age**. Passing one cannot score another. No threshold here can promote GRUT to an empirically established theory.
