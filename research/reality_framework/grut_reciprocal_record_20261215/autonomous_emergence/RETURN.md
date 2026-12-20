# What survives the first return of the stored energy?

20 December 2026 · [Working Theory](../../../../books/GRUT_WORKING_THEORY.md#when-the-links-return) · [Previous repair calculation](REPORT.md) · [Reproduce this extension](return_replay.sh)

**The network recovered its ability to transmit a new pulse. A pulse already in flight changed substantially.** A finite, reversible gate resolved a specific energy problem in the previous repair rule. It lets a full bond lose its original witness without switching off the energy of the bond. In eight new growth histories we found repeatable intervals of complete repair. On four of them we carried the same infinitesimal neutral pulse through the first withdrawal and reassembly. All four failed the stationary waveform prediction.

![Intervals with all repairs occupied and the distortion of a pulse crossing the first return](return_result.png)

Green bars require *every* reachable repair link to be fully occupied. The lower left plot shows the mean and range across 150–153. The lower right compares the final current map with the stationary gauge prediction and then allows even the frozen carrier response an arbitrary amplitude and a fitted time.

## Decisions and controls

| Decision fixed before scoring | Prior information | New test |
|---|---|---|
| [Finite return](https://github.com/ryangrvr/TestingGRUT/commit/c9ab8fa9b5a6aae0d27103b1be7405fc5c4e50ad) | The earlier slides could lose their supporting paths at a nonzero energy | 146–149, five arms per history |
| [Independent hand phases](https://github.com/ryangrvr/TestingGRUT/commit/e8849a43702f527a225536db9a37917eac0d71aa) | Aligned hands passed, independent hands failed. A second interval had been seen. | 150–153, three arms per history |
| [One pulse through the interruption](https://github.com/ryangrvr/TestingGRUT/commit/17b8902cb0eaba188ed1205ef3edd14281853389) | The completion windows were known. | 150–153, launch at 1050, controls at 600 |

The phase and time fit at the end is a retrospective diagnostic. No score was changed after running it. The timing of the second full interval was chosen after seeing 146 and tested prospectively on 150–153. All eight charts completed growth. Streams 148 and 153 failed the earlier, stricter growth criterion and are included here.

## 1. Pay for the gate without erasing a bond

Use the [symmetric stationary branch](DERIVATION.md#3-why-the-revised-law-has-an-exact-stationary-solution) with $n_i=30$, $q_i=30-d_i/2$ and $m_i=60-d_i$. Here $d_i$ sums fractional occupations. Matter remains half filled, with aligned phases. Each unit of progress $b$ takes one free unit out of circulation and costs $1/2$ in hopping energy. This leaves a force of $1/2$ along the activating coordinate.

On the connected raw chart every site has at least one neighbor. Each incident original bond has already put $1/4$ unit into a local reserve. Each unused **positive** port receives a moving pilot with energy $1/16$ and a uniform rotating hand with energy $1/64$. Even a one-neighbor site with three unused positive ports has $1/4-3(5/64)=1/64$ left. Ports that never connect are included in this charge. The balance remains inert. The raw graph stays occupied. The rule redistributes the earlier stored energy in the preparation. No dynamics for that redistribution or for writing the marks is claimed.

Let $j$ be the first successful batch of five out of eighteen, from up to eight prepared batches. Use $a=3j+2$, mass $M=9a^2/2$, and $b(x)=\min(1,\max(0,x))$. The changing part of the energy of one track is

$$
\frac{P^2}{2M}-\frac{b(x)}{2}=\frac1{16}.
$$

The pilot crosses the lower waiting chamber at speed $1/(6a)$ and the upper plateau at $1/(2a)$. The ramp takes $3a$. At elapsed fraction $u$ on the upward ramp, $b=(u+u^2)/2$ and $K=(1+2u)^2/16$. The reverse trip follows the same curve backwards. At full occupancy, $K=9/16$. The two outer walls reflect. The hand period is $6a$, with moment of inertia chosen to realize that period at the stated energy.

* At $x=0$ a complete three-edge route is required for passage in either direction. A failed test causes elastic reflection. The second design also checks the phase here.
* At $x=1$ the gate transmits within one eighteenth of a hand cycle and reflects otherwise. The angle advances regardless of collisions. A shutter is idealized as a static wall at the instant of a blocked collision. Grazing, simultaneous gate events and contact mechanics at a moving edge are outside this model.
* A link away from a gate is unaffected by the loss of its witness. In particular, its energy cannot jump when a neighboring gate changes. This is the crucial difference from multiplying a loaded potential by a changing permission bit.

[The input generator](return_inputs.py) computes an upper bound on reachable ports by monotone local closure. A first activation must be in that set, by induction on prior completed routes. The [event solver](return.cpp) rechecks the actual currently full links at each required contact. It uses integer times in units of $1/(3\times10^{12})$ of the service time. The event queue calculates contact order. It supplies no instruction to repair a missing site by a deadline. Depth is measured only after evolution.

We checked 32 trajectories and 44,464,874 forward gate encounters, excluding the return integrations. All 32 retraced the active candidates exactly after reversal at time 2300, using the reversed hand and the end states alone. Never-reachable ports remain independent free motions. Maximum absolute stock and energy residuals at seven samples were below $8\times10^{-12}$. The analytic identity above also holds between contacts. The test covers a mechanical trajectory with the carrier phase aligned. It gives no reversal result for a perturbed nonlinear carrier field.

## 2. A timing failure and a local remedy

On the first four charts the lower chamber width was $1/2$, so the pilot returned to its entrance after precisely one hand period. Aligning the hand with the first possible arrival at the upper gate let the pilot enter. Starting independently usually returned the pilot at the same wrong phase indefinitely. The upper track width $37/12$ advances the hand by $37/18$ turns per excursion. Seventeen encounters reflect. The eighteenth transmits, after $222a$ on the plateau. The fastest pilot can start leaving near time 1125.

| 146–149 | Complete and coherent through 600–865 | First loss or obstruction |
|---|---:|---|
| Aligned | 4/4 | First exit near 1125 |
| Always-open upper gate | 0/4 | No fully closed interval |
| Independent hand | 0/4 | No fully closed interval |
| Aligned, 1% shorter | 4/4 | First exit near 1724 |
| Aligned, 1% longer | 0/4 | First exit near 825 |

Time to release depends on return phase. A longer path can allow an earlier exit. The trial measures survival through a specified interval, so an earlier or later plateau may still exist in a failed arm. [All five arms](return_run.json)

In the second design the lower chamber width is $1/36$. The pilot revisits the bottom every $a/3$ and samples eighteen equidistant angles in one hand period. The lower gate also requires the aperture opposite the upper gate. With a persistent witness, one of those angles is admitted, apart from an exact endpoint tie. The ramp then takes half a turn. Nothing resets the hand. Delayed entry preserves the correct passage phase.

| Stream | Sites | New bonds | Deep sites at time 600 | Deep sites at 1200 | Deep sites at 1600 | Stationary wave error |
|---|---:|---:|---:|---:|---:|---:|
| 146 | 32,768 | 14,672 | 249 | 0 | 249 | 0.5095% |
| 147 | 32,768 | 14,979 | 198 | 0 | 198 | 0.3823% |
| 148 | 65,536 | 29,791 | 3,610 | 0 | 3,610 | 0.0000092% |
| 149 | 65,536 | 29,632 | 1,840 | 0 | 1,840 | 0.2546% |
| 150 | 32,768 | 14,864 | 316 | 0 | 316 | 0.3872% |
| 151 | 32,768 | 14,673 | 9 | 0 | 9 | 1.1278% |
| 152 | 65,536 | 29,617 | 3,358 | 0 | 3,358 | 0.000284% |
| 153 | 65,536 | 29,773 | 2,207 | 0 | 2,207 | 0.4544% |

Rows 146–149 are the aligned design. Rows 150–153 have independent hand phases with local search. Depth ≥21 counts only fully occupied links. At 1200 even the unsupported completed bonds retain their energy. Between 32 and 64 such bonds had no full witness in those eight samples.

All four independent-search charts stayed complete over 600–865 and 1450–1715. Both intervals can hold the $12/c_*=264.545$ service units required for a wave comparison. The same stationary operator applies twice, so the one computed error per row applies to a fresh launch in either interval. Those are not two independent wave measurements. The core vanished again by 2300 on all eight charts. Stream 151 had only nine deep sites. Neither persistence nor macroscopic coverage follows from passing.

### Sensitivity to local variations

In a separate setting use width $99/32$ with independent deviations up to 0.1%. The phase advance modulo a turn lies between 0.0604375 and 0.0645625. For the first fourteen excursions the cumulative shift stays between $1/18$ and $1-1/18$. No entry position inside the slot can exit that soon. This is a finite lower bound. The first interval passed on 4/4, while none remained complete throughout the later fixed interval. With deviations up to 1% at the same nominal width, all four lost the first interval too. These were single realizations of each disorder setting per chart. The data do not locate a universal tolerance. [All phase trials](phase_run.json)

## 3. Carry one signal through the loss of the core

Launch at 1050 on each independent-search trajectory. Use the same compact carrier phase impulse as before. No new impulse is applied at reassembly. The frozen reference is the gauge circulation on the completed network at the same carrier-rescaled time. It tests the range of the earlier stationary prediction. An electromagnetic evolution law on partially occupied plaquettes is still missing.

Let $L_b$ be the instantaneous weighted graph Laplacian and $d_i$ the weighted degree. Put $\tau=1/1458$, $c_*=\sqrt{3\tau}$, $s=c_*(t-t_{\rm launch})$, $p=-27\,\delta\theta$ and $\eta=(c_*/\tau)\delta n/27$. At aligned half filling the carrier force and its mixed linear derivative with link progress vanish. For the neutral tangent the unperturbed track schedule is sufficient. With primes denoting derivatives in $s$,

$$
\eta'=L_b p,\qquad p'=-X\eta,\qquad
X_{ii}=\frac{d_i}{6}\left(\frac{54}{60-d_i}\right)^2.
$$

The readout is $L_b p$. In units of $\tau/2$, the wave energy $p^TL_bp+\eta^TX\eta$ has derivative $p^TL_b'p+\eta^TX'\eta$. Thus the moving medium can do work on a wave. The [code](crossing.cpp) tracks that work independently, using the change of weights at fixed wave state and a midpoint-in-time split step. The mechanical reversal score concerns the zero-amplitude background. A nonlinear simulation would also have to debit this second-order work to the moving links.

| Stream | All twelve times | Final reading | Net wave energy gained | Best final error after fitting age and amplitude |
|---|---:|---:|---:|---:|
| 150 | 79.53% | 89.65% | 19.46% | 84.66% |
| 151 | 77.68% | 87.45% | 21.24% | 82.40% |
| 152 | 76.75% | 86.94% | 20.37% | 82.87% |
| 153 | 76.13% | 86.30% | 19.86% | 81.90% |

**The time-dependent test failed on all four.** Before the first exit the largest error among the first three readings was under 0.012%. The fourth reading already missed by 17.8–19.5%. The full topology had returned on each trajectory before the last sample at 1314.545. The signals remained distorted.

The time-600 controls reproduced the uninterrupted carrier fields to 0.029% in relative norm. The moving run used 16, 32 and 64 steps per rescaled time. The last refinement changed the combined field by less than 0.192%. The largest fine-grid wave work balance error was $5.88\times10^{-5}$ relative to initial wave energy and the absolute sum of the rescaled density perturbation stayed below $1.4\times10^{-14}$ at the readings. [Wave histories](crossing.json)

### Could a change of clock explain the final map?

Give the frozen carrier law a free signed amplitude and any rescaled age between 0 and 24. At every age the best amplitude is the orthogonal projection onto the stationary map. We optimize on a grid spaced by $1/512$. This comparison is deliberately more permissive than the scored prediction.

For $y=Lp$ on a frozen chart, $Y=\sqrt X y$ obeys $Y''=-H Y$ with $H=\sqrt X L\sqrt X$ and zero initial derivative. Its spectrum lies in $[0,12]$ from the degree bound and $0<X\le I$. [The fit](retime.py) evaluates the cosine by Chebyshev interpolation at 160 nodes and checks the result at age twelve against time stepping. For scale, the Taylor remainder on that interval is bounded by $(24\sqrt{12})^{320}/320!$ before interpolation. The cosine coefficients of a bounded interpolation remainder at these nodes cost at most twice the node count in the uniform norm.

The map derivative is bounded by $\sqrt{Y_0^THY_0}/\min_i\sqrt{X_i}$. The change in the projection onto a line is at most the change in its generating vector divided by the vector's original norm. Applying this to the closest grid point bounds the possible improvement between samples by 0.00973 in relative norm. Even with this allowance the smallest residual exceeds 80.9% on the computed final maps. The numerical wave integration has separate errors above. The best ages were 11.59–11.66. A single change of clock and gain cannot account for this spatial change. [Fit details](retime.json)

## 4. Scope and reproduction

The mechanism replaces a gate that could erase energy with a finite reversible contact on an aligned branch. It also shows that a local periodic search can remove the need to align the pilot with the mechanical hand at preparation. The 18 positions, service marks, waiting chamber, hand period, path test, initial alignment of matter, field Hamiltonian and raw growing substrate are supplied. The stock calculation charges the kinetic energies of the extra coordinates, leaving the cost of constructing the devices and their memories open. Nothing here derives gravity, chart dimension or a common causal speed. The first pulse failure tests a stationary law on a changing medium. It does not show destruction of all information.

The next physical question is whether sequential, locally staggered replacements can keep both the conductance and the local compressibility nearly constant during a return. It would require testing one wave through the event, giving the gauge variables a rule on partially occupied squares and accounting for all work exchanged with the wave.

Run from the packet directory in the full repository using the [parent environment](REPORT.md#reproduction-and-provenance).

~~~bash
python return_verify.py
bash return_replay.sh
~~~

The first checks the archived decisions. The second rebuilds histories 146–153, reruns 32 trajectories, differentiates the moving response, fits the final maps and compares four JSON files and one figure byte for byte. The earlier ten archives and figure have a separate [replay](replay.sh). These checks address reproducibility in one environment. Independent replication is still needed.
