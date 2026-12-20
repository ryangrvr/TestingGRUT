# Frozen formation comparison

10 December 2026 · GRUT research path

The candidate has three reversible link types, represented by permutations on $N$ distinguishable material records. Independent random permutations are the initial disorder. No coordinate chart, target graph, periodic array, or initial long-range alignment is supplied. The microscopic energy in units of one quantum is the number of failed two-type path comparisons.

At a collision, choose either a link switch or heat transfer with equal probability. For a switch choose a type, a distinct supporting type, an anchor and a direction uniformly. Swap the two outgoing links of the first type at the anchor and its neighbor of the supporting type. The support link is retained. If the discrepancy count increases, withdraw that many energy quanta from distinct local reservoir slots at the anchor. If it decreases, deposit the released quanta. Draw the slots uniformly without replacement. A failed energy transfer leaves the state unchanged. For heat transfer choose a type, anchor, direction and one slot at each endpoint uniformly. Exchange their occupations. The law remains the same throughout a run.

Each site initially has either 8 reservoir slots (resource control) or 256 reservoir slots (larger resource). Total graph plus reservoir energy is $3N$. For the initial graph, place the residual energy uniformly into distinct slots. Use the same initial permutation draws in both arms. Test all draws, without discarding disconnected configurations.

Use the fixed sizes $N=5,11,23,47,97$, 32 histories per arm and size, with the seeds in the executable. One sweep means $2N$ attempted collisions, so it includes $N$ graph attempts in expectation. Observe sweep counts $0,10,100,1000,10000$. Record defects, root component size and cubic-ball radius for zero-defect states. Record the fraction of all sampled collision steps with zero defect after sweep 1000 and whether zero defect persists without interruption over that entire window.

The finite formation gates for the 256-slot arm are:

1. At least 24 of 32 histories end with zero defect, separately at every size.
2. The mean zero-defect occupation after sweep 1000 is at least 0.90 at every size. Report uninterrupted persistence as a separate, stricter observable.
3. At least 16 of 32 histories end in a connected zero-defect configuration with a seven-site radius-one ball, at each of sizes 23, 47 and 97. Also report radius two and the exact uniform zero-defect comparison at each prime size.

Count the exact connected energy distribution for sizes 3 through 6. Compare the microcanonical equilibrium at the same energy and storage capacities with the finite-run results. Count the prime-size zero-defect geometry independently of the dynamics and calculate a rigorous large-size bound. Report every failed gate.

The prescribed random choices are equivalent to an independent internal instruction tape. Every elementary micro-operation is a deterministic involution at fixed instruction. Each changes only occupied-link-supported endpoints and finite path comparisons. A counter and fresh instruction resources are supplied. This is a reversible discrete-time construction, not a demonstration of formation under a continuous-time local quantum Hamiltonian or a physical derivation of the three link types.
