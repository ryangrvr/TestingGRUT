# Can the network hold itself together and still flow?

23 December 2026. Fixed before the scored runs. Development used other seeds and is listed at the end.

A [flowing network](../flowing/REPORT.md) gave the tensor wave no measurable mass, but a box held it at density one. Without the box it must hold itself together. If it can do that only by freezing, the mass returns and this route to gravity closes.

## 1. The old network cannot hold itself together

This needs no simulation. Stretch every distance by a factor $b>1$. The kinetic energy of the sites falls by $b^2$. Each $w(r)$ falls or stays the same because $w$ decreases with distance, and it multiplies a square. So every term of the energy falls or stays the same, and the ground energy never rises with volume. It is never negative, and it goes to zero as the sites disperse. The network of the last test evaporates, whatever its mobility. Three densities are run as a check.

## 2. The added rule

Something must bind the sites. The book already has a rule for this. A new link binds [half a unit at each end](../../../../../books/GRUT_WORKING_THEORY.md#can-the-network-pay-for-its-own-interior), and a site has a fixed capacity for links. We write this as

$$
H_{\rm bind}=-\frac{\epsilon}{2}\sum_a\min(z_a,6),\qquad z_a=\sum_b c(r_{ab}),
$$

where $c$ is one inside $r=1.2$ and falls smoothly to zero at 1.8, the reach of a link. The limit of six is needed. Without it the energy has no lower bound per site and the network collapses.

This is the **second supplied ingredient**, after mobility. Its form follows the book. Its size $\epsilon$, the shape of $c$ and the use of six are choices made here, and $\epsilon$ was picked because development showed that it binds.

| Liquid | Mobility $\lambda$ | Binding $\epsilon$ |
|---|---:|---:|
| Main | 0.1 | 2 |
| Weak | 0.1 | 1 |
| Slow | 0.02 | 2 |

## 3. Stages

1. **Energy against density.** Six densities at 64 sites for each liquid, five at 125 for the main one. A weighted cubic fit gives the density of lowest energy, where the pressure is zero. The density used later is this value rounded to three digits. Nothing is chosen by hand.
2. **Shear at that density.** The uniform shear and the tensor wave of the last test, for all three liquids at 64 sites and the main one at 125. The control has the same rule and density at $\lambda=0.0005$, started as a crystal.
3. **Open space.** Droplets of 32, 64 and 128 sites with no box.

## 4. Gates

| Gate | Passes if | Expected |
|---|---|---|
| no_binding_no_rest | Without binding the energy is positive and rises with density | Pass |
| finds_rest | Every liquid has a minimum inside its scan, with negative energy (5 errors) and positive stiffness (3 errors) | Pass |
| larger_box_agrees | 125 sites give the same density within 6% and energy within 3% | Pass |
| frozen_pays | The crystal pays at least 0.2 per site for both shears | Pass |
| **flows_at_rest** | Cost plus two errors at most 10% of the crystal's, for both shears in all four cases | Pass. The slow liquid is the closest |
| crystal_melts | A crystal start and a random start end alike. Neighbor memory within 0.1 and energy within 2%, main and slow | Pass, less sure for slow |
| droplets_hold | Energy per site is negative and falls from 32 to 64 to 128 sites, each by two errors, with at most 2% of sites loose | Pass |
| droplets_point_to_rest | Energies extrapolated in $N^{-1/3}$ reach the boxed value within 10% | Pass |
| droplets_flow | Droplets keep at most 30% of their first neighbors, and a frozen one at least 80% | Pass |
| sound_can_be_slower | In the slow liquid, sound is slower than the tensor wave by at least one error | Pass, not certain |
| method | Halving the time step changes the energy by at most 0.02. A different trial droplet changes it by at most 0.05 | Pass |

The route survives only if finds_rest, frozen_pays, flows_at_rest and droplets_hold all pass.

## 5. Four points to get right

- **Stiffness.** With $e(n)$ the energy per site, $P=n^2e'$ and $K=n\,dP/dn$. At zero pressure this is $K=n^3e''$. The sound speed is $c_s^2=K/(mn)=2\lambda n^2e''$, since the site mass is $1/(2\lambda)$.
- **Tensor speed.** Give the first wave a uniform gradient $g$. The energy per site rises by $\tfrac12Ic_T^2g^2$, which measures $c_T$ directly. On the pinned unit lattice this gave 1.00.
- **A uniform shear of an open droplet is not a test.** With no box, a change of coordinates absorbs it exactly, for a crystal as well. So a droplet's flow is judged by whether its sites change neighbors.
- **Zero pressure is not zero vacuum energy.** It removes the push on space. The energy density $n\,e(n)$ is still there, and it is large and negative. It cancels only if gravity couples to $H-\mu N$, with $\mu=e(n)$ at rest. That is the same as giving each site a rest energy of exactly $-\mu$. Our supplied gravity couples to energy itself, so this is one more number to be explained. Both values are reported and neither has a gate.

Small droplets should be denser than the resting value, because surface tension squeezes them, by an amount that falls as $N^{-1/3}$.

## 6. What a pass would not show

Mobility and binding are both supplied. Growth has produced neither. The metric, the two waves and the constraints are supplied, and there is still a sound wave and a preferred rest frame. A crystal of some other kind could have lower energy than the liquid, as metastable liquids do. The B/C verdict and the count of confirmed novel predictions, zero, do not change whatever the result.

## 7. Development

At $\epsilon=0$ the energy rose with density. Minima appeared near $n=0.51$ for the weak liquid, 0.57 for the main and 0.54 for the slow one, at energies of $-0.96$, $-3.86$ and $-4.21$. Shear costs were within 0.014 of zero with errors near 0.01, except one value of $0.025\pm0.008$ for a slow liquid that had not settled, which is why slow runs now warm up for longer. The crystal paid 0.34 to 0.49. Droplets of 32, 64 and 128 sites gave $-3.15$, $-3.28$ and $-3.33$. Rough ratios of sound to tensor speed were 1.8 for the main liquid and 0.75 for the slow one. Two earlier trial droplets gave energies that depended on their settings and were dropped. A dry run of the whole path used separate seeds for every part.

`python bind.py scratch run`, then `python bind.py scratch score`. Seeds start at 26122600 and 26122800 in the order of the cases.
