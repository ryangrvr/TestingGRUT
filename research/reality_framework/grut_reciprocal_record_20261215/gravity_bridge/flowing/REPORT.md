# A network that can flow gives the tensor wave no measurable mass

23 December 2026. The test was [fixed](TEST.md) in commit `21d647f3` and scored once. **All eight gates passed**, as expected.

[Gate 1](../REPORT.md) failed because a shear of space changes the zero-point energy of waves on a pinned lattice. That gave the gravity wave a mass. Here the sites can move and links form by nearness. The mass is then too small to measure. The price is an added rule: GRUT's grown networks do not yet move this way.

| Network | Cost of a uniform shear | Cost of a tensor wave |
|---|---:|---:|
| Pinned lattice, side 4 | 0.303 | 0.337 |
| Pinned lattice, side 5 | 0.311 | 0.320 |
| Flowing, side 4 | $-0.007\pm0.002$ | $-0.001\pm0.002$ |
| Flowing, side 5 | $-0.001\pm0.002$ | $0.001\pm0.002$ |
| Flowing slower, side 4 | $0.002\pm0.002$ | $0.005\pm0.003$ |
| Flowing faster, side 4 | $-0.006\pm0.002$ | $0.000\pm0.003$ |
| Same rule, frozen into a crystal, side 4 | $0.220\pm0.005$ | $0.240\pm0.006$ |

Costs are energies per site for a shear of mean square one. A mass would show as a positive cost.

## 1. What this shows

**Flow removes the mass.** Read as a mass, the pinned costs give a gap of 0.61. With flow, the wave's gap is below 0.06 at two standard errors, from sides 4 and 5 together. Side 5 alone gives 0.05 for the uniform shear and 0.07 for the wave.

**Motion is what does it.** The crystal has the same Hamiltonian and the same rule for links. Its sites are only heavier, so it stays frozen. It still pays 71% to 73% of the pinned cost.

**It holds when the metric moves.** We let the shear be a quantum variable, bounded at $\pm1$. On the pinned lattice it stays near zero. On the flowing network it spreads over the whole range. The scored run at side 4 passed but held only a few independent histories. Eight more seeds, [run after the score](more_moving.json), gave a mean square of $0.44\pm0.10$. A free shear would give 0.33 and a pinned one 0.008.

**The tensor waves still travel.** The upper bound on the lowest frequency falls from 2.00 to 1.46 to 1.11 on sides 3, 4 and 5. That is 0.95, 0.93 and 0.88 of the wavenumber.

The reason is simple. The energy of a liquid depends on its density and not on its shape. A shear leaves the density alone, so the sites rearrange and nothing is left to pay. A crystal remembers its shape. That solids resist shear and liquids do not is standard physics. The new part is the calculation for this network, where the tensor waves supply the forces between the sites.

## 2. Random but frozen is not enough

A frozen network with sites placed at random also has no average cost, $-0.002\pm0.002$ and $0.002\pm0.002$. But each patch pushes on the metric with a random force of $0.30/\sqrt N$ per site that never averages away. Long waves respond most, so the distortion grows with size. Our estimate is that space would be bent by order one at about 3,000 spacings. Motion averages these pushes out.

| Network | Mass | Static distortion |
|---|---|---|
| Ordered, pinned | Yes | None |
| Random, frozen | No | Grows with size |
| Flowing | None measured | None expected |

## 3. What it does not solve

- **Mobility is put in by hand.** The sites of the grown networks stay put at rest, and only links are repaired. A growth law has to produce this motion, or this route is closed.
- **Vacuum energy.** The box holds the sites at density one, and the network has zero-point energy of 2.87 per site. In Einstein's equations with the same coupling, that would curve space at a rate of about 0.4 in these units, as large as the mass we removed. A medium can also give the graviton a gap [in other ways](https://arxiv.org/abs/1712.09378), and pressure is one place to look. A network that holds itself together has no pressure at rest, and [Volovik has argued](https://arxiv.org/abs/gr-qc/0505104) that such a quantum liquid has no net vacuum energy. We have not tried it.
- **Equal speeds.** A liquid has a rest frame. Nothing here makes tensor waves and light travel at the same speed. At side 5 the network changes the tensor wave's squared speed by $0.1\%\pm0.1\%$. Observation allows a mismatch with light of only [a few parts in $10^{15}$](https://arxiv.org/abs/1710.05834).
- **A sound wave.** The liquid adds a scalar wave that Einstein gravity does not have.
- **Damping** was not measured. At zero temperature a quantum liquid should damp long waves very weakly, but that is an argument and not a result.
- The metric, the two tensor waves, their inertia and the constraints are supplied, as before.

**Added later on 23 December.** With a binding rule the network holds itself together at zero pressure and still flows. Its energy density remains. [Self-bound network](../self_bound/REPORT.md)

**Added later on 23 December.** Asking growth to produce the motion turned out to be the wrong question. In the grown networks the mass comes from links that stay as they are while space is sheared, and it survives when they change partners freely. Here links are chosen by distance and follow the shear, but the distance belongs to ordinary space that we supplied. [Labels and the mass](../../no_outside_mirror/REPORT.md)

Gate 1 is not rescored. Its limit was 0.05 and it was defined for the pinned lattice with witness banks. The B/C verdict stands, and the number of confirmed novel predictions is still zero. No outside group has repeated this.

## 4. Checks and blemishes

- Sites without interactions have zero energy in any wave. The simulation gives $-0.009\pm0.005$, inside its gate of 0.016. Halving the time step changes the energy by 0.003.
- On the pinned lattice the simulation gives 2.259 per site, against 2.258 from exact diagonalization.
- The uniform shear at side 4 has a small negative cost, $-0.007\pm0.002$, more than three standard errors from zero. It falls to $-0.001\pm0.002$ at side 5, as an effect of the periodic box should. A negative value makes the limit on the gap printed in [flow.json](flow.json) for the uniform shear meaningless, so we do not quote it.
- The random frozen networks were scored with the same seed the dry run had used, so we had seen those numbers before the test was fixed. That gate was not blind. The other runs used new seeds.

## Files

[flow.json](flow.json) holds the verdicts. [liquid.cpp](liquid.cpp) is the simulation, [frozen.py](frozen.py) the exact reference and [flow.py](flow.py) the cases and scoring. [replay.sh](replay.sh) runs everything in about 25 minutes on four cores.
