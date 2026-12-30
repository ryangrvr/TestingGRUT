# Follow-up after the first score — can the clocks act on a path?

This is a second experiment. The first score at `c7744df` stands. Two issues motivated this addition. The first decoder asks for a signed current and a reference. A counter watching the path of a later carrier has access to neither. Also, the ±1% trial lost its long-window contrast. Can a reader turn a difference of rates into a physical trace even if the clocks start together?

## Added apparatus

Use exactly the same Hamiltonian and blank probe as before, with one two-way path at the right end of the transfer bond. At a forward crossing, after exchanging with the memory, route the active outgoing state and the reference with the real unitary

    R = P_even ⊗ I_path + P_odd ⊗ X_path
    P_even,odd = (I ± SWAP_signal,reference)/2.

A blank does nothing. Start on path 0. On returning, undo the reader before undoing the exchange. The reference is adjacent to the memory. The two outputs have identical propagation. This coupling is an explicit new assumption. A path-1 occupation requires no hand-chosen read time inside the Hamiltonian. The time windows for scoring are external. This is a coherent path splitter, with no irreversible detector.

**Clock settings.** Exchange and hopping constants are one. Subtract the common blank energy from each clock. During storage, change the rate of the memory by ε. In the joint control give the reference the same rate change while the memory is active, by a local projector on that memory. There is no time-dependent drive. The two clocks start at relative Bloch phase d. The strongest test starts at d=0.

## Predictions before building the path reader

1. With equal clock rates the conditional side-path probability when both carriers have crossed is (1−cos d)/4. Test 17 evenly spaced d on [0,2π]. Thus opposite readings 0 and π are distinguishable at 75% with equal priors. The two **signed** offsets ±π/2 from the original study both give 1/4. They are indistinguishable to this reader. The sign of time is a harder claim than the amount of change. Resetting the stored state into a spare before the second transfer should give no side occupation. Inverting the memory with X after the first write should interchange the two extreme results.
2. The first write fraction for phase d relative to a blank reading of the active clock is sin²(d/2). Without detuning the side fraction is half that. For unknown duration this calibrates a fraction of the first half cycle. It cannot separate later cycles.
3. Initially identical clocks, different rates. For four sites start at (0,1) with the transfer bond 1–2. Put x = Pr(at least one on the right), p = Pr(both on the right), b = Pr(both on the right and side path). At small times x ~ t², p ~ t⁸/144. Two shortest routes each spend three of their five amplitude intervals in storage. Hence b ~ ε² t¹⁰/400 and b/x⁵ → ε²/400. Doubling the time should multiply the leading side probability by 1,024. This is a prediction for this small Hamiltonian with these initial conditions. It uses a clock rate relative to the hopping rate.
4. Same start, common rate change in storage. The odd path must stay empty even if the common rates vary. For d=π the **unconditional** side weight should be exactly half the matched-rate probability of both carriers crossing. Conditioning on a detection can reweight clock sectors, so do not impose exactly 75% conditional accuracy for this control.

## Independent checks

Use the full Hamiltonian on four sites and the specified x, p, b for ε=±0.01 and ±0.2 on a clean path and with width 0.5, seed 37000. Compute the leading Taylor coefficients, the absence of lower powers and the doubling at t=0.01 relative to 0.005. Require coefficient agreement to 1e−9 relative, lower amplitude coefficients smaller than 1e−12 absolute, and the doubling and eliminated-time ratios within 1%. Include reset and inversion at ε=0. On L=6,8,10 with a clean path and width 0.5, seed 37000+L, check the port against direct evolution for matched, single and joint rate changes at ±0.01 and ±0.2 for times 0.7L, 1.3L and 4L. Compare unconditioned probabilities within 1e−9 and score identities at matched rates conditional on p>1e−8. Include a stationary no-flow example. No changes to the earlier gates.

Fresh delivery check for L=14,20,28 on clean paths and four weak seeds 37001–37004 per size. At 16L and in the infinite time mean, score 0 versus π with equal priors and ε=0, ±0.01 for single and joint rate changes. Predict all conditional scores ≥70% for joint changes. For single changes I predict failure of that all-world criterion at 16L and chance in the infinite limit. Record every availability and both conditional and unconditional scores. Retain tolerance checks. This proposal does not repair strong-disorder delivery.
