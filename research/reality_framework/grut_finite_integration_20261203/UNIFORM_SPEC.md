# Uniform coupling extension

3 December 2026. This extension was specified after the short equal-rate clock missed the first integration window and before running the longer clock. Keep the four-site apparatus, input ensemble, physical gates, observables and 0.99 joint threshold from TEST_SPEC.md. The original short-clock comparison retains its original verdict.

Use a track of 1,024 cells. The first 25 hops apply the original gates. All subsequent hops act as identity on the apparatus. The additional inert cells form a supplied tail. Every hop, including those that carry an operation, has rate one. The prepared excitation starts in the first cell. Use the common window \(225\le t\le275\) in unit-rate model time and sample at \(225,237.5,250,262.5,275\).

The joint target for each intact nominal preparation is reached on cells \(j\ge25\). Require an analytical lower bound of at least 0.99 over the entire window, using the half-line reflected amplitudes and a controlled finite endpoint correction. Verify the short prefix against the original reachable-sector code for both logical labels and all 25 preparations. Compare the finite-chain sine representation against a sparse exponential action at the five times, with both normalization and the leading-cell probabilities within \(10^{-10}\). The phase including the conserved bare energy has no effect on the common completion probability.

Count the extra time and the extra initialized clock support explicitly. This comparison changes the clock apparatus and its observation window. The encounter cycle, gate order, one excitation, local energy supply, selected preparation, and tail remain supplied.
