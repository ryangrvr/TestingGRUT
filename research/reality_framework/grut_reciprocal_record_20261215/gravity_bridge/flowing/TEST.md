# Does the tensor mass survive when the network can flow?

23 December 2026. Fixed before the scored runs. Development used other seeds, listed at the end.

[Gate 1](../REPORT.md) failed because the lattice axes are fixed. A shear of the metric then changes the zero-point energy of the tensor waves, and this gives the waves a mass. Here the sites may move and links form by nearness. A liquid at rest has no stiffness against a slow shear, so the mass should vanish. That is ordinary physics of liquids. What is tested is whether it holds for this network, where the tensor waves themselves supply the forces between the sites.

## Model

There are $N$ identical sites at density one in a periodic box, two wave amplitudes $\phi_a$ on each site, and a metric $q$ with unit determinant.

$$
H=-\lambda\sum_a\partial_i\,q^{ij}\partial_j-\frac1{2I}\sum_a\partial_{\phi_a}^2+\frac I2\sum_{a<b}w(r_{ab})\,|\phi_a-\phi_b|^2,\qquad r^2=\Delta y^i q_{ij}\Delta y^j .
$$

$w(r)=6.2\,(1-r/1.8)^4(1+4r/1.8)$ inside $r=1.8$ and zero outside. A link is a pair within reach, so moving sites change their links. On a held cubic lattice this gives waves of speed one. $I=1.7$, as in gate 1.

Two shears are used, both with mean square one. The **uniform** one is $q=\exp(t\,\mathrm{diag}(1,-1,0)/\sqrt2)$ with $t=1$. The **wave** has $t=\sqrt2\cos(2\pi z/L)$ with the distance taken at the midpoint metric. A change of coordinates can absorb the uniform shear except at the box edges. It cannot absorb the wave, so the wave is the stricter test.

The ground energy comes from diffusion Monte Carlo, which has no sign problem here. Averages of quantities that do not commute with $H$ use forward walking.

## Cases

| Case | Sites | Mobility $\lambda$ |
|---|---|---|
| Flowing | side 4, side 5 | 0.1 |
| Flowing, slower and faster | side 4 | 0.03, 0.3 |
| Crystal. Same Hamiltonian, started on the lattice | side 4 | 0.0005 |
| Pinned lattice, exact | sides 4, 5 | none |
| Random and frozen, exact, 80 samples | 216 sites | none |
| Moving shear. $t$ is a quantum variable with inertia $NI$, starting at 0, with walls at $\pm1$ | sides 3, 4, flowing and pinned | 0.1 or none |

## Gates

| Gate | Passes if | Expected |
|---|---|---|
| uniform_is_free | Cost plus two errors at most 10% of the pinned cost, in all four flowing cases | Pass |
| wave_is_free | The same for the wave | Pass |
| crystal_still_pays | The crystal pays at least 50% of the pinned cost for both shears | Pass |
| random_frozen_is_free_but_pushes | Mean cost at most 5% of pinned, and a random force per site of $(0.25$ to $0.45)/\sqrt N$ | Pass |
| moving_shear_is_free | Late mean square of $t$ at least 3 times the pinned value, both sides | Pass |
| tensor_waves_soften | The upper bound on the lowest tensor frequency falls by at least 20% from side 3 to 5. A linear law gives 40% | Pass |
| step | Halving the time step changes the energy by at most 0.01 or three errors | Pass |
| free_sites_cost_nothing | Without interactions the energy in the wave is zero within 0.01 or three errors | Pass |

The claim that flow removes the mass needs the first three together. The first gate of gate 1 asked for a gap below 0.05. These runs cannot reach that precision with certainty, so the upper limit on the gap is reported and gate 1 is not rescored.

## What a pass would not show

- **The moving sites are our addition.** GRUT's grown networks repair links, but their sites stay put at rest. Growth has not produced this mobility or its size.
- **The box holds the density.** Nothing here keeps the network together, and its vacuum energy is not addressed.
- **A liquid has a rest frame and a sound wave.** The first can give tensor waves and light different speeds. The second is an extra scalar. Neither is tested. The energy of the wave gives only the part of the speed change that comes from this network.
- **The metric, the two waves, their inertia and the constraints are supplied**, as before. Damping of the wave is not measured.
- The B/C verdict and the count of confirmed novel predictions, zero, do not change whatever the result.

## Development

Seen before this file was fixed, at side 4 unless stated: costs of $-0.000$ and $+0.001$ at $\lambda=0.1$, $-0.011$ and $+0.007$ at 0.3, $-0.004$ and $-0.013$ at 0.03, each with errors of 0.004 to 0.007. The crystal paid 71% and 74%. At side 3 the uniform shear cost $-0.005$ at $\lambda=0.1$ and $-0.014$ at 0.3, a finite-box effect that should shrink. Side 5 has been run only as a check of the code with 12 walkers.

An earlier version of the time step ignored that the hopping rate varies along the wave. It gave a false cost of $-0.086$ at $\lambda=0.3$. The step now treats the wave symmetrically, and the last two gates guard against a repeat. An unbounded moving shear at side 3 ran away until the box was thinner than the reach of a link, which is why walls were added.

`python flow.py scratch run` and then `python flow.py scratch score`. Seeds are 26122300 upward in the order of the cases, and 26122399 for the random networks.
