# The network can hold itself together and still flow

23 December 2026. The test was [fixed](TEST.md) in commit `9c129dc0` and scored once. **Ten of eleven gates passed**, including all four that the route to gravity depends on. The gate on sound failed.

| Question | Answer |
|---|---|
| Does the old network hold itself together? | **No.** It evaporates, and this can be proved |
| Can it with a binding rule? | **Yes.** The book's own link rule gives a resting density with no pressure |
| Does it still flow there? | **Yes.** Shear costs at most 6% of what a crystal pays, two errors included |
| Does it survive without a box? | **Yes.** Droplets of 32, 64 and 128 sites hold together and keep flowing |
| Is the vacuum energy gone? | **The pressure is. The energy is not** |
| Is the extra sound wave harmless? | **Not shown.** It is about as fast as the tensor wave or up to twice as fast |

Binding is now the second supplied ingredient, after mobility. Growth has produced neither.

**Added later on 23 December.** Asking growth to produce the motion turned out to be the wrong question. In the grown networks the mass comes from links that stay as they are while space is sheared, and it survives when they change partners freely. Here links are chosen by distance and follow the shear, but the distance belongs to ordinary space that we supplied. [Labels and the mass](../../no_outside_mirror/REPORT.md)

## 1. Binding has to be added

Stretching the old network lowers every term of its energy, so it disperses at any mobility. The [proof](TEST.md#1-the-old-network-cannot-hold-itself-together) is three lines. At densities 0.3, 0.6 and 1 its energy per site was 1.24, 2.05 and 2.86.

The book already says that a new link binds half a unit at each end and that a site has a fixed capacity. We used that form with six links per site. Its size $\epsilon$ is our choice.

| Liquid | Mobility | $\epsilon$ | Resting density | Energy per site |
|---|---:|---:|---:|---:|
| Main | 0.1 | 2 | 0.568 | $-3.873$ |
| Main, 125 sites | 0.1 | 2 | 0.571 | $-3.855$ |
| Weak | 0.1 | 1 | 0.507 | $-0.972$ |
| Slow | 0.02 | 2 | 0.543 | $-4.197$ |

## 2. It flows at its own density

| Case | Uniform shear | Tensor wave |
|---|---:|---:|
| Main, 64 sites | $-0.003\pm0.002$ | $0.003\pm0.003$ |
| Main, 125 sites | $0.009\pm0.004$ | $0.000\pm0.004$ |
| Weak, 64 sites | $-0.003\pm0.003$ | $0.006\pm0.003$ |
| Slow, 64 sites | $0.002\pm0.008$ | $0.009\pm0.006$ |
| Main rule, frozen crystal | $0.438\pm0.008$ | $0.357\pm0.008$ |
| Weak rule, frozen crystal | $0.584\pm0.015$ | $0.378\pm0.009$ |

For the main liquid both sizes together put the tensor wave's gap below 0.09. The pinned lattice at this density has 0.70. Starting from a crystal or from random positions gives the same liquid.

One value stands out. The uniform shear at 125 sites cost 2.5 errors more than nothing. [Six more seeds](after.json) gave $0.004\pm0.004$, and all nine together $0.006\pm0.003$. That is 1.5% of the crystal's cost. It may be chance or a small effect of the box. We have not settled it.

## 3. It holds together in open space

| Sites | Energy per site | Radius of gyration | Density near the center |
|---:|---:|---:|---:|
| 32 | $-3.157\pm0.003$ | 1.56 | 1.05 |
| 64 | $-3.282\pm0.003$ | 2.08 | 0.68 |
| 128 | $-3.358\pm0.004$ | 2.67 | 0.64 |

Larger droplets are more tightly bound, so a droplet gains nothing by splitting. Fewer than 0.1% of sites are loose. Surface tension squeezes small droplets, and the center relaxes toward the resting density as they grow. Extrapolated in $N^{-1/3}$, the energy reaches $-3.71$, within 5% of the boxed value. The droplets keep 14% to 25% of their first neighbors over the run, and a frozen one keeps 95%.

## 4. Vacuum energy is half solved

At rest the network pushes on nothing. Its pressure is zero without tuning, because it chooses its own density. That removes the pressure the box used to supply.

The energy density is still there. For the main liquid it is $-2.20$ in these units, as large in size as what we set out to remove. It cancels only if gravity responds to $H-\mu N$, with $\mu=-3.873$, and not to $H$. Our supplied gravity couples to energy itself. Giving each site a rest energy of exactly 3.873 would do the same, and that is one number tuned by hand. [Volovik's argument](https://arxiv.org/abs/gr-qc/0505104) needs this step as well.

## 5. Sound

| Liquid | Sound speed | Tensor speed | Ratio |
|---|---:|---:|---:|
| Main | 1.36 | 0.67 | $2.04\pm0.04$ |
| Weak | 1.03 | 0.62 | $1.66\pm0.04$ |
| Slow | 0.61 | 0.58 | $1.05\pm0.06$ |
| Slower, run after the score | 0.46 | 0.71 | $0.65\pm0.05$ |

We expected sound to be slower than the tensor wave in the slow liquid, and **that gate failed**. After the score we halved the mobility again. Sound then fell below the tensor speed, but shear began to cost something, $0.031\pm0.009$ and $0.021\pm0.009$. With two errors that is 11% and 11% of the crystal's cost, which would have failed the flow gate. Either stiffness is returning or the runs had not settled. So the two demands pull against each other, and no liquid tested meets both.

Our gate also asked for the wrong thing. A slower sound wave is not simply better. Fast particles would lose energy to it, and [cosmic rays limit that strongly](https://arxiv.org/abs/2109.10812) if ordinary matter couples to the wave. A faster one breaks the common speed limit. The sound wave needs a reason to decouple from matter. Tuning its speed is not enough.

## 6. Limits

Mobility, binding, the metric, the two tensor waves and the constraints are supplied. The liquid has a rest frame, and nothing here makes gravity and light equally fast. Some other crystal could still have lower energy than the liquid. We tried one lattice of each of two kinds, simple cubic in the controls and face-centered in the melting test. The B/C verdict stands, and the number of confirmed novel predictions is still zero. No outside group has repeated this.

## 7. Checks

Two sites bound in open space can be solved exactly on a grid. The simulation agrees within 0.5% at two settings ([two.py](two.py), [two.json](two.json)). Halving the time step changed the energy by 0.003, and a different trial droplet by 0.009.

[bind.json](bind.json) holds the verdicts. [bound.cpp](bound.cpp) is the simulation, [bind.py](bind.py) the cases and scoring, and [after.py](after.py) the two follow-ups. [replay.sh](replay.sh) runs everything in about 35 minutes on four cores.
