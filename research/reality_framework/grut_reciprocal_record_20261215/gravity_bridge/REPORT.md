# Gravity bridge, gate 1: the lattice axes give the tensor wave a mass

23 December 2026. The test was [fixed](TEST.md) in commit `c2482e22` and scored once. **Gate 1 fails**, as forecast there. The cause is not the banks. Of the nine conditions scored, seven passed. Condition 1b failed, as expected. One more failed because of our own mistakes, described in section 3.

| Question | Result |
|---|---|
| Do long waves keep their share of the response? | **Yes.** $5/17$ per polarization, independent of side |
| Is a uniform shear free? | **No.** A gap of 0.4575 remains at any bank size and any lattice size |
| Are the finite banks to blame? | **No.** Their own gap closes as they grow, very slowly for an isolated pair |
| What is to blame? | The zero-point energy of the tensor waves depends on the shear, because the torsion energy is taken along fixed lattice axes |

Units are $\hbar=c_T=$ spacing $=1$, with inertia $I=1.7$.

## 1. The floor

Multiply every coframe by one constant matrix. The local kinetic energy does not change, which was the point of the proposed lock. The torsion energy does change, because its differences run along the three lattice directions. In a uniform metric $q$ both tensor waves then have $\omega^2=q^{ij}d_id_j$ with $d_i=2\sin(k_i/2)$. We checked this from the full torsion energy on 400 random shears to $1.4\times10^{-14}$.

Each wave has zero-point energy $\omega/2$, so the vacuum energy depends on $q$. It is lowest for the unsheared lattice, and it rises by $\tfrac12(0.3559)\,t^2$ per site for a unit-normalized shear $t$. With the local inertia this gives an oscillation instead of free motion.

| Side | Lowest classical tensor wave | Uniform gap from zero-point energy |
|---:|---:|---:|
| 4 | 1.4142 | 0.4542 |
| 8 | 0.7654 | 0.4574 |
| 16 | 0.3902 | 0.4575 |
| 32 | 0.1960 | 0.4575 |
| infinite | 0 | 0.4575 |

From side 16 on, the floor is larger than the frequency of the lowest wave. The $5/17$ waves reported earlier on sides 4 to 16 are right as classical waves. The quantum lattice does not keep them massless.

Four checks:

- **An exact calculation.** On eight sites the uniform shear and its fourteen waves were solved together as one quantum system, without the estimate. The gap is 0.41195, against an estimate of 0.41256. Going from three to four levels per wave pair changes it by 0.01%.
- **The cause.** Waves at right angles to the sheared plane give exactly zero.
- **It acts on long waves as well.** After the score we replaced the uniform shear by one that varies as a long wave. The restoring energy is 1.002, 1.0006 and 1.0003 times the uniform value at the longest wave of sides 8, 16 and 24 ([slow.py](slow.py)). So it is a mass for the tensor wave and not a peculiarity of exactly uniform shear. That check leaves out terms with derivatives of the background, which vanish in the same limit.
- **The other polarization.** The cross shear gives 0.4766, with one extra choice of how to average on the lattice.

Adding light in the same metric makes it worse. Two photon waves double the restoring energy and give 0.647.

## 2. The banks

The recorded gap of 1.17417 at pump 128 was never a floor. It is a mean-field value that falls as the inverse square root of the pump, to $4\times10^{-7}$ at $10^{15}$. The recorded values already showed this trend. They also contain no truncation error. The earlier calculation used every state, and ours agrees with it to six figures.

The exact gap of an isolated pair is a stricter measure. With no pump limit the lock is a function of $g_+^{-1}g_-$ alone, and the pair is a free particle on the hyperbolic plane. The pump builds a wall, and the distance to the wall grows only as a logarithm.

| Pump | Exact pair gap | Full law, no fitted number |
|---:|---:|---:|
| 128 | 4.23708 | |
| $10^5$ | 0.60848 | 0.70878 |
| $10^8$ | 0.120347 | 0.122301 |
| $10^{10}$ | 0.053170 | 0.053343 |
| $10^{12}$ | 0.0274911 | 0.0275085 |
| $10^{15}$ | 0.0125032 | 0.0125038 |

There is no power law. The gap falls as the inverse cube of $\ln P$, and at a pump of $10^{100}$ it would still be $3\times10^{-5}$. In a lattice with torsion energy, neighbors hold each pair near the center, so this slow approach matters for isolated pairs only.

The controls behave as recorded. The additive lock gives 0.152112 at pump 128. The differenced lock has no gap, and its share of the response falls to 0.0448 at side 16.

## 3. What we got wrong

The part called "banks close slowly" failed, for two reasons of our own.

- **The law in TEST.md kept only its first term.** At the pumps tested that is 32% to 41% too low, where we allowed 10%. This alone fails the part.
- **Our scorer ran out of precision.** It used ordinary double precision with matrix elements near $10^{13}$. Its gaps are 1% off at pump $10^{13}$ and 6% to 11% off above.

The verdict stands as scored. [limit.py](limit.py) repeats the calculation in quadruple precision with the law written in full, and the table above comes from there. The local power at $10^{15}$ is $-0.101$. Neither error touches the floor.

## 4. What it means

**A better lock or a bigger bank will not help.** The floor needs only three things: a metric that sets the wave speed, fixed lattice axes, and no counterterm. Connection variables on the same axes would not remove it by themselves.

This is a known kind of problem. Matter loops on a lattice with a preferred frame generally bring back large violations of relativity unless something is tuned ([Collins and others, 2004](https://arxiv.org/abs/gr-qc/0403053)). Here it appears in the gravity sector of this model, with a number attached.

**How large it would be in nature.** Read the lattice as physical space and $I$ as the Einstein coupling. This is our estimate, to leading order. The mass is then about six Planck lengths over the spacing squared. Gravitational-wave data bound the graviton mass by [$1.92\times10^{-23}$ eV$/c^2$](https://arxiv.org/abs/2603.19020), which would need a spacing of at least about one nanometer. That is excluded many times over by ordinary physics. So this version of the model, with fixed axes and nothing tuned, is ruled out as a description of gravity.

Three ways out remain, and none is free:

| Way out | Price |
|---|---|
| Cancel the floor with a counterterm | A number tuned by hand, more finely for longer waves. For a wave of a million sites, to about two parts in $10^{10}$ |
| Keep an exact shift symmetry on the lattice | An [earlier result](../reversible_ruler/REPORT.md#a-local-route-to-the-missing-tensor-stiffness) found $\omega\propto k^2$ for the compact version, which is not gravity |
| Let the network's axes follow the metric | The network has to rewire. Moving sites with the links unchanged can follow only a strain that is a gradient, and that has no transverse-traceless part |

The third is the one that belongs to GRUT, because its networks grow and rewire. If links re-form so that their spacing stays even in the metric $q$, the zero-point energy per volume no longer depends on the shear. Whether live rewiring does this fast enough, and without damping the wave, has not been computed.

**Added later on 23 December.** We then tested this. In a network whose sites can move, the cost of a shear disappears and the gap falls below 0.06. The motion itself is a supplied rule. [Flowing network](flowing/REPORT.md)

## 5. Limits

The estimate is leading order in $1/I$. The eight-site check is exact for the shear and its waves with their speed law, and leaves out scattering between waves. The metric, the torsion energy, the constraints and the local inertia are supplied, as before. Gates 2 to 4 were not started. Gate 3 asks for a wave that stays massless at zero field, and on fixed axes this floor already answers that.

The B/C verdict and the count of confirmed novel predictions, which is zero, are unchanged. No outside group has repeated this.

## Files

[scores.json](scores.json) holds the verdicts, [limit.json](limit.json) and [slow.json](slow.json) the two later checks. [banks.py](banks.py), [shear.py](shear.py) and [eight.py](eight.py) are the calculations. [replay.sh](replay.sh) runs everything in under two minutes.
