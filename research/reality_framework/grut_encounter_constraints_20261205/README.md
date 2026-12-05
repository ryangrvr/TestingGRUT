# Encounter constraints after selective composition

5 December 2026 · GRUT U₁ · Chapter 22

**Result.** A relative-displacement symmetry ties the resonance compensation to the same coupling that creates dock access. The compensated hub result reproduces. With the hub removed, moving particles generate contact opportunities through actual co-location. The protected reference mode survives, while efficient occupation fails in the fixed-rate local models. For the constant free start on the one-dimensional relative ring, an exact bound excludes order-one dock occupation at large length for any scalar detuning and any time. This narrows the candidate architecture. The encounter substrate and the form of the local symmetry remain inputs.

This work continues the [partner selection note in PR #35](https://github.com/ryangrvr/TestingGRUT/pull/35#issuecomment-7440608912). Its original search theorem is valid under the stated access assumptions. Dock occupation needs the nonzero reference allowance already identified in that note. The extension bounds the difference using the phase-rotated tunneling operator, so an arbitrarily strong local detuning does not increase the available tunneling budget. In the one-excitation cases the sum of squared physical couplings stays bounded even when the number of candidate outputs changes. [Access and symmetry derivations](ANALYSIS.md)

## Is the compensation physical?

For a free amplitude $p$ and available dock amplitude $d$, a local term $\Delta|d+(g/\Delta)p|^2$ ties the free shift $g^2/\Delta$ to the tunneling $g$. It follows from a weighted relative-displacement form. Each mobile sector has an unmarked common zero mode sustained by its motion and these squares. The positive kinetic Laplacian in a moving dock still contributes to the eliminated generator away from that mode. The mass or field normalization, the relative-displacement form, and the allowed microscopic objects remain physical hypotheses.

At $M=32768$ and the declared $T_M$, the compensated hub gives 99.0108% probability in the marked dock and the uncompensated arm gives 1.1946%. The matched all-incompatible compensated reference has 3.1477% total dock occupation, distributed equally across the $M$ docks. The same reduction reproduces all eight sizes. [Hub replay](data/hub.json)

## Generated encounters on a supplied line

One work excitation and ordered hard-core peers move with fixed nearest-neighbor rates. Any two particular bodies acquire access only when work and a peer actually occupy the same site. A docked composite and the other peers can still move. There is no hub, meeting tile or count-dependent rescaling of its couplings. The line is supplied and the compatibility marker is carried by a peer. The following are mean marked-dock probabilities for the compensated mobile law, including every possible marked peer.

| Sites and peers | Constant free state at $T_M$ | Separated start at $T_M$ | Constant free state at $L/1.5$ | Separated start at $L/1.5$ |
|---|---:|---:|---:|---:|
| 6 and 2 | 36.93% | 3.75% | 41.68% | 13.80% |
| 8 and 3 | 32.82% | 2.56% | 24.94% | 11.12% |
| 10 and 4 | 28.45% | 1.70% | 13.51% | 9.25% |
| 12 and 5 | 24.49% | 1.13% | 7.41% | 7.84% |

Every registered mobile comparison misses the 80% diagnostic, including the uncompensated and frozen-peer controls. These are fixed samples. The numerical diagonalization and sparse propagation audits agree within $6.8\times10^{-15}$ on the small line. [Per-peer, motion-cut and no-marker data](data/mobile_line.json)

The separate mobile-pair ring closes the detuning loophole in the stated single-channel family. At rates $g=1$, relative hopping $1.5$ and unmarked gap $10$, length $L$ satisfies

$$
P_{\operatorname{dock}}(t;\Omega)\le\min(1,19.36/L)
$$

for the constant relative free start, every time and every dock energy $\Omega$. Even allowing size-dependent calibration of that energy leaves the same bound. At $L=512$, the original zero-energy mark has a spectral envelope of 1.15120% and gives 0.19674% at the prescribed sample. The theorem applies to the specified relative propagator and start. It leaves other spectra, channel structures, and many-peer asymptotics open. The relative ring and the line control different aspects of selection. [Ring results](data/relative_ring.json) · [Detuning and return-function audits](data/detuning.json)

## A held-out observable and a sharper reopening requirement

If the eliminated sector has positive gap, the static self-energy, frequency slope and virtual loading arise from the same $B,D$ in the block generator. Their moments obey a positivity inequality. A held-out even combination of inverse responses at $\pm\omega$ is at least the linear loading squared divided by the static shift, measured in the same drive. For $g=1,\Delta=10,\omega=5$ the response is $1/750$ in inverse-energy units. A direct response matched to the same intercept and slope gives zero. The test distinguishes the declared mediator from an instantaneous reduction once calibration is fixed. This comparison is calculated. Conventional gapped mediation shares the prediction. [Response derivation and replay](ANALYSIS.md#a-held-out-measurement-from-the-same-eliminated-sector)

There is also a challenge to the assumption that a selected $H_{\rm eff}$ determines causal accessibility. Two unitary placements of the same hidden coupling have identical projected resolvents at every energy. The receiver fixed to one physical hidden mode sees 3.9212% number contrast in one placement and zero in the other. An architecture test must therefore predict a physical receiver algebra in addition to the effective generator. Agreement of that generator leaves this measurement unresolved. [Fixed-receiver control](data/response.json)

| S2 route | Standing after this calculation |
|---|---|
| Independent premise that restricts physical law | Relative-displacement invariance forces compensation and yields an exact constraint inside the class. The class itself remains a hypothesis. |
| Reproducible observation outside established physics | Open. These comparisons are calculations. |
| Distinctive measurable prediction | The held-out response distinguishes two stated models. Established gapped mediation can reproduce it. |
| Link from organization to fundamental architecture | Co-location generates the candidate set on a supplied substrate. The substrate, dispersion and physical access algebra still need a derivation. |

The next foundational decision is whether one independent microscopic assumption can force both an encounter return spectrum and the accessible receiver factors. A new selector on another fixed support would leave that question open. The all-time bound rules out rescuing this specific channel by varying a scalar energy. **B/C remains the controlling verdict.** [S2 reopening criteria](https://github.com/ryangrvr/TestingGRUT/blob/54ef3edfc186dcaa86307e3b91fd59220e302a0d/research/reality_framework/grut_s2_final_synthesis_20261128/RESEARCH_REOPENING_CRITERIA.md)

## Replay

The main comparison was frozen in local commit `0830de7a1febf861379ca3bb9711c7d142cfad2a`. The arbitrary-detuning audit was frozen in `9ebe43a1e4689680678f2c048da4ef41620f90b2`. Their digests and the raw trajectories at the declared times are included. Use Python 3.12, NumPy 2.3.5, and SciPy 1.17.0.

```bash
python research/reality_framework/grut_encounter_constraints_20261205/replay.py all --output /tmp/grut-encounter-replay
```

The in-house verification includes an exact weighted access support check, labelled ring propagation, a dense line comparison, a full resolvent check, and a fresh replay. Independent replication is pending. [Frozen test](TEST_SPEC.md) · [Detuning audit specification](DETUNING_AUDIT.md) · [Replay comparison](data/replay_verification.json) · [Manifest](MANIFEST.sha256)
