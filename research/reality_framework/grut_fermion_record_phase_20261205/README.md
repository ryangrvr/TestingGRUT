# A record phase from fermionic exchange

5 December 2026 · GRUT U₁ · Chapter 22

**Result.** The same stationary Hamiltonian gives a bright or dark physical receiver depending on where two identical fermions are placed. The active pair exchanges position along one work route and returns to its original occupation. Its relative minus sign follows from anticommutation. A pair parked outside the loop supplies the positive control with the same total particle count. Neither initial state contains a coherent branch phase. [Frozen test](TEST_SPEC.md) · [Derivations](ANALYSIS.md)

The work route uses the square formed by the two old and two new clasp bonds of the earlier exchange. Their union is a supplied encounter support in this extension, which adds fermionic orbital moves. This test changes only matter occupation when comparing the primary preparations. The emitter, couplings, receiver, and observation time are the same. [Selective-contact baseline](https://github.com/ryangrvr/TestingGRUT/blob/17684f331a1d5baee49091040f304ddb10cadcd4/research/reality_framework/grut_selective_contact_20261205/ANALYSIS.md) · [Receiver reopening target](https://github.com/ryangrvr/TestingGRUT/blob/f40ad999d2105d6b0f9744415aa030ff37cf2c5f/research/reality_framework/grut_encounter_constraints_20261205/REOPENING_TEST.md)

## What the fixed receiver sees

The passive fraction is the occupation of the balanced record mode divided by the summed occupation of the two ports, measured in the detector-cut reference at $t_*$. The active column uses the same always-coupled physical detector. Tiny positive readouts in exact dark sectors arise from floating-point roundoff.

| Matter preparation or control | Relative transport overlap | Passive fraction | Active detector at $t_*=\pi/2$ |
|---|---:|---:|---:|
| Parked fermions $(4,5)$ | $+1$ | 100% | 100% |
| Active fermions $(0,2)$ | $-1$ | 0 | 0 |
| Opposite active preparation $(1,3)$ | $-1$ | 0 | 0 |
| Different final occupations $(0,1)$ | $0$ | 50% | — |
| Unsigned hard-core swap, active pair $(0,2)$ | $+1$ | — | 100% |
| Additional spectator phase, active pair $(0,2)$ | $+1$ | 100% | 100% |

The constructive case has at least **88.3485%** detector probability over the entire registered interval $[0.9t_*,1.1t_*]$. The destructive case is dark at every time under the matched arm dynamics, including the paired rate and energy changes. With independent ordinary hopping at strength $0.005$ on the four sides, the formerly dark preparation gives $6.480\times10^{-7}$ at $t_*$, below the declared upper bound $9.870\times10^{-4}$. All five registered samples pass. [Results](data/results.json) · [Trajectories](data/trajectories.json)

The source responses and both individual port populations in the passive comparison coincide. The effective coupling to the exchange port divided by the coupling to the reference port is $-1$ for the active pair and $+1$ for parked matter. This follows at every energy where the ratio is defined by eliminating the identical arms. Both active histories use only occupied-to-empty elementary hops. Removing the two-occupied gate blocks leaves the phase and active receiver predictions unchanged.

At $t_*$ the initial-matter effect of the detector is exactly $(I+M)/2$, with $M$ the physical second-quantized orbital permutation. This determines the readout even for superpositions or mixtures of the tested occupation patterns. The primary comparison uses single occupation states.

## Which assumption does the work?

The sign follows from the parity of the permutation of **occupied** orbitals. The unused orbital permutation and arbitrary Fock ordering carry no independent receiver setting. The assumed physical operation is a calibrated orbital exchange supported on two modes per work step. Since the declared paths visit only the zero- and one-particle blocks of those two modes, any same-pair two-particle phase is irrelevant to this comparison.

A real extra phase conditioned on a third orbital defeats that restriction in a larger microscopic model class. It changes the observed receiver even while preserving all vacuum and single-fermion calibration, all matrix-element magnitudes, the passive source spectrum and both individual port populations. The effect can therefore be inferred from composition plus verified pair support. Exchange statistics alone leaves room for such spectator interactions. [Pair-support proof and matched adverse arm](ANALYSIS.md)

This is a conditional construction of the relative phase requested by the reopening test. Its physical ingredients and its predictions fit ordinary fermion quantum mechanics. It leaves formation of the exchange loop, independent certification of the pair-supported interactions in a real organization, and a distinctive experimental comparison outstanding. The foundational verdict remains B/C. [S2 criteria](https://github.com/ryangrvr/TestingGRUT/blob/54ef3edfc186dcaa86307e3b91fd59220e302a0d/research/reality_framework/grut_s2_final_synthesis_20261128/RESEARCH_REOPENING_CRITERIA.md)

## Reproduction

Frozen locally in `9b036d8472efa9c142a521cc245e69b2dbaf1845` before propagation. Run with Python 3.12, NumPy 2.3.5, and SciPy 1.17.0.

```bash
python research/reality_framework/grut_fermion_record_phase_20261205/replay.py --output /tmp/grut-fermion-phase
```

The full two-fermion, one-work-excitation basis has 150 states. The exterior-power calculation matches the anticommutator implementation exactly across all seven matter-number sectors. The signed basis change and passive tree reduction also agree exactly. Full diagonalization and sparse evolution agree within $1.8\times10^{-14}$ in the tested state vectors. A fresh replay produced identical trajectory bytes. These are in-house checks. Independent replication is pending. [Manifest](MANIFEST.sha256)
