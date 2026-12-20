# One Hamiltonian for memory, readout, repair and fuel recharge

3 December 2026. Fixed before executing the numerical comparison. This test follows the published R2 working paper and the separate preliminary repeated-repair check. It is the integration step on a prepared four-site cycle. The supplied cycle, processing route, encoding, and finite supply are explicit model inputs.

## Preparation and conserved energy

Prepare four data bits in the repetition code \(\{|0000\rangle,|1111\rangle\}\). Include both basis preparations and the codeword entangled with an untouched reference. Each site has a battery initially holding one quantum, an adjacent reserve initially holding two, two initially blank audit bits, two empty waste slots, and two prepared fault-source bits. Each of two rounds permits zero or one armed site. The nominal family covers all sixteen ordered placements of two flips, including same-site, adjacent-site and opposite-site pairs. Include eight single-flip and one no-flip controls. The fault-source bits are data in the preparation. No external pulse acts after preparation. The repair term reads neighbors and the local battery and audit, with no coupling to the prepared fault flags.

For battery \(F_i\), reserve \(R_i\), and waste \(W_{ir}\), use the bare resource energy \(E=\sum_i(F_i+R_i+\sum_r W_{ir})\) in units of one packet energy. A fixed, populated clock excitation can carry an additive constant energy. The data, fault, and audit alternatives have matched energies in this finite model. Every repair moves one battery quantum to waste in the same exchange that restores the bit and writes its position and round to the audit. A separate refill exchange moves a reserve quantum into the depleted battery, enabled by this round's audit. Earlier audit slots are independent of the slot used by a later repair. The reserve and waste are included in the evolving device.

## One fixed Hamiltonian

One clock excitation can move along a supplied track of 31 cells. For \(j=0,\ldots,29\), take a link of rate \(g\sqrt{(j+1)(30-j)}\), \(g=1/16\), multiplying \(|j+1\rangle\langle j|\otimes U_{j+1}\) and its adjoint. The resource energy is included in the Hamiltonian. Each \(U_j\) is a local involution.

| Clock destinations | Operation |
|---|---|
| 1–4, 13–16 | Visit each site in order 0 through 3. Flip its data bit if its prepared fault-source bit for this round is armed. |
| 5–8, 17–20 | Visit each site again. When its two neighbors agree, exchange a disagreeing data bit with blank audit, charged battery and empty waste for an agreeing bit with written audit, empty battery and filled waste. |
| 9–12, 21–24 | Visit each site again. With this round's audit written, exchange an empty battery and positive reserve for a charged battery and a reserve lower by one. |
| 25 | At site 0 exchange a blank three-state pointer with the value of the local data bit. |
| 26–30 | Propagate the track excitation without acting on the device registers. |

Clock hops connect physical cells at the same or adjacent sites. The operation rides on the hop, and its support is local to the site and, for repair, its two neighbors. A reverse hop applies the exact inverse. The track is supplied, including the order of the visits. Couplings are fixed throughout a run and are identical across the preparations.

## Shared acceptance window and controls

Choose \(t_*=\pi/(2g)=8\pi\), and the common window \(0.90t_*\le t\le1.10t_*\). The primary threshold is 0.99 for a **joint, unconditional** successful outcome throughout the window for all sixteen double-fault preparations. Test the other nine preparations for consistency. For basis histories require the correct codeword and written pointer, the correct two audit/waste patterns, full batteries, and exactly the matching local reserve debit. The coherent target is the logical Bell state **including the pointer copy** with those same resource records, after tracing out the clock. Check that the codeword majority label is preserved throughout each nominal trajectory. A reduced memory Bell test after discarding an informative pointer is a separate observable.

Construct the reachable sectors from the elementary transitions, including backward hops, and propagate both logical labels by matrix exponentiation. Verify each gate on the basis states of its local support for involution and exact resource conservation. Use the analytic spin-chain distribution and the monotonicity of the completion tail to certify the whole window. Numerical samples at \(t/t_*=0.90,0.95,1,1.05,1.10\) check that distribution and the output probabilities at absolute tolerance \(10^{-10}\). Require an actual charged-to-empty transition during each nominal repair and an empty-to-charged transition with matching reserve debit in the same trace.

Use matched cuts of the repair, refill, and readout terms. Each cut replaces the appropriate attached gate by identity and leaves the other gates and clock rates in place. Compare an empty reserve on the twice-faulted site, and check that the first repair consumes the only available battery and the second cannot be paid. Include a constant unit-rate clock with the same operations and the same readout times as a timing comparison. Report its measured minimum with the original outcome definitions. Record model scope separately from achieved yield. This test uses a prepared host and two finite fault opportunities. It does not address typical formation, geometry, or external validation.
