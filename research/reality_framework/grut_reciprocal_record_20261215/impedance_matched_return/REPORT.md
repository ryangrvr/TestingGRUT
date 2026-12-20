# What survives when a bond is replaced?

20 December 2026 · [Working theory](../../../../books/GRUT_WORKING_THEORY.md) · [Equations and limits](DERIVATION.md) · [Original return test](../autonomous_emergence/RETURN.md)

**A supplied finite channel carried a five-unit pulse through bond replacement. A one-unit pulse failed the same test.** On four new networks an input chosen from the line spectrum gave 2.58–6.12% error against the stationary gauge prediction. The same five-unit drive on the original network law gave 81–85% error. With the source off before withdrawal the new line still passed on all four. None met the stricter 0.5% total-error standard. Two missed an older growth criterion.

The channel needs approximately one additional oscillator per site. Its full cost is open. A separate closed calculation on one track shows why those oscillators matter. Putting the same energy into an internal mode instead of a linear profile changed the on-time score from 8/8 to 0/8. The original failure can be explained within the moving wave equations without assuming a static defect, a field reset or a thermal cause.

![Signal errors on the original and new histories, and energy leaving the core](result.png)

## 1. The old failure occurred during transit

The original four histories were regenerated, including the comparison with mechanical controls on four preceding histories. The previous 32 reversals and 44,464,874 forward gate encounters reproduced. The neutral moving fields agree with the previous implementation to relative norm below $1.6\times10^{-15}$. Mechanical reversibility concerns the unperturbed branch.

The observable is the full current divergence $y$ at all original sites, stacked over twelve readings. The error is $\|y-D\|_2/\|y\|_2$, with $D$ the stationary gauge circulation prediction on the completed chart. The separate measure of switching is $\|y-y_{\rm static}\|_2/\|y_{\rm static}\|_2$ in the same medium. The launch is at service time 1050, readings are at $s=1,\ldots,12$, and $s=(t-1050)/\sqrt{486}$. No fit of amplitude, propagation speed, time or receiver mask enters the scores. The initial compact phase and gauge source are the parent pair. The stationary comparator is a prediction from another sector. Its agreement does not make these two fields identical.

| Test on the original histories | 150 | 151 | 152 | 153 |
|---|---:|---:|---:|---:|
| Sites | 32,768 | 32,768 | 65,536 | 65,536 |
| Original moving wave | 79.53% | 77.68% | 76.75% | 76.13% |
| New pulse at 600 or 1450, and frozen at 1050 | 0.388% | 1.128% | 0.029% | 0.456% |
| Only link conductances move | 67.86% | 64.39% | 63.81% | 63.82% |
| Only on-site pressure changes | 52.23% | 51.73% | 50.64% | 48.47% |
| Park stock, lose pressure contribution | 77.69% | 75.55% | 74.69% | 74.13% |
| Uniform clock change, fixed impedance | 27.90% | 27.58% | 27.57% | 27.72% |
| Parallel shunts on existing sites | 85.30% | 84.23% | 82.91% | 81.66% |
| Isolated massless shunts, squares only | 11.43% | 10.19% | 7.52% | 8.61% |

The fresh launches before and after recovery agree exactly with the frozen calculation at the same resolution, even with the mechanical hands and weights moving on their plateaus. Their motion has no linear field coupling there. The prior heating trial had a different initial state. The parent neutral equations already carry their canonical variables continuously through withdrawal. Static disorder after return, a disappearing electromagnetic coordinate and retained heat therefore cannot explain this particular loss. A direct test of scattering from a thermally excited, nonlinear state remains open.

Conductance and pressure changes both matter. Their responses are correlated. The normalized inner product of the two field differences is 0.142–0.151 in units of the squared total change. The interaction with the conductance difference has negative sign. The [full matrices](results.json) preserve these cross terms. Uniform modulation produced a different error that fell below 0.042% at the final reading after integrating its known clock.

At the most interrupted sample, over all three axes at sites of depth at least 12, the native speed proxy had 21.3–21.6% RMS departure from its reference. The impedance proxy had 23.8–37.9% RMS departure on directions of nonzero conductance. Another 84–313 directions per chart had zero conductance. Both proxies returned to their reference values by the end. In the archive each map summary gives the number of directions, zero count, speed and impedance RMS, and their two maximum absolute departures. These are local coefficient diagnostics. A finite-frequency impedance measurement would also see the memory of every line.

## 2. What a replacement needs

Among 14,673–29,773 replaceable bonds per original chart, 554–1,124 had no permanent three-edge bypass. Even in the deep interior some squares depend on another replaceable edge. We counted all shortest permanent squares and used one shortest permanent detour of five, seven or nine legs for each remaining bond. Up to nine routes share a raw edge in the original all-squares test. [Path counts](paths.json)

Adding equal series conductance on shared paths increases the field energy for a bent phase profile. It also changes the forces on intermediate sites. [The operator proof](DERIVATION.md#why-adding-conductance-on-existing-paths-fails) rules out exact all-signal replacement by changing other positive scalar edge weights on the same vertices. Eliminating isolated massless routes reproduces the original operator within $2.3\times10^{-15}$ in relative waveform norm when the long detours are included. This is an identity. Restricting even this idealization to squares passes the 10% test on only two charts.

The finite version gives each replaceable bond a private sequence of internal phase and density pairs following one permanent path. While the direct conductance varies from $7/8$ to zero, the line carries the complementary static conductance. It stays weakly coupled when the direct bond is present. At zero frequency both the original pressure coefficient and the terminal conductance are fixed. At finite frequency the line stores kinetic energy. Uniform static matching alone does not remove that cost.

| Preparation on 150–153 | Wave error | Interpretation |
|---|---:|---|
| Initially disconnected private paths, all squares and fallback, inertia 1/256 | 41.7–45.3% | Step refinement changes the field by 3.8–5.5%. Use only as a failure diagnostic. |
| Single line, no standby coupling, inertia 1/1024 | 30.9–34.8% | A cold line has to catch up during withdrawal. |
| Standby coupled, sharp kick on vertices only | 55.3–65.5% | The kick leaves internal stages out of equilibrium. |
| Standby coupled, interpolated phase, inertia 1/256 | 1.69–2.49% | Internal inertia remains visible. |
| Standby coupled, interpolated phase, inertia 1/1024 | 0.446–1.234% | This prepared finite model passes four of four at 10%. |

The parent ramp lasts 15–69 service units on 150–153, or 0.68–3.13 in $s$. Compressing the transfer into its middle half, quarter and eighth usually worsened the error. The dependence was not uniformly monotone. The tests provide no adiabatic theorem or general result for ramps much longer than a wave period.

## 3. Transfer to four further charts

The [standby law](STANDBY.md) was fixed before scoring the prepared line. The four additional histories below all contain 65,536 records. The source phase extends linearly between the endpoints on each line, with all density perturbations zero. Only physical vertices are read. The refinement compares 128 to 256 steps per unit. The 10% waveform test and the stricter test including timely completion are distinct.

| Stream | Against gauge | Switching alone | Incomplete at reading 12 | Complete again at | Older growth test |
|---|---:|---:|---:|---:|---|
| 154 | 0.463% | 0.137% | 1 | 1319.903 | Pass |
| 155 | 0.412% | 0.153% | 0 | 1293.317 | Pass |
| 156 | 0.423% | 0.154% | 1 | 1318.969 | Pass |
| 157 | 0.480% | 0.190% | 0 | 1275.686 | Pass |

The last reading was at 1314.545. All four passed the wave-only comparison at 0.5%. **Two of four** met the combined rule by the deadline. Charts 154 and 157 each contain one additional magnetic cycle. The first implementation assumed only squares and stopped. Before scoring the new waveforms we retained the extra cycles in the parent vacuum operator $C^T\operatorname{diag}(1/(U\mathbf{1}))C$ and kept only squares at source and receiver. Only 155 passes the combined test with a square-only chart. No histories were removed. The older growth test also missed original stream 153.

At 512 steps the four errors were 0.465%, 0.412%, 0.424% and 0.482%. The change in waveform was at most 0.0216%. One extra reading after every bond had returned raised 157 to 0.5034% over thirteen readings. This sensitivity matters near a hard tolerance. The extra time does not repair the original deadline misses. The 1450 launch agrees with the finite stationary line on all eight histories. Across the eight moving prepared waves the largest relative change from switching was 0.222% rounded upward. The net work fractions at 256 steps were smaller than the numerical balance residual of about $3.7\times10^{-6}$.

[Original controls](standby.json) · [Transfer](transfer.json) · [Mechanical intervals](chronology.json) · [Extra reading](extension.json)

## 4. The cost in speed and bandwidth

A [one-unit smooth source](LAUNCH.md) applied only to vertices from rest gave 0.627–1.304% error on 150–157 with the fast lines. All eight passed at 10% and none at 0.5%. The source work is counted separately. These lines have inertia $1/1024$. The maximum group speed of their uniform continuation, in raw hops per service time, can reach 4.35 times the ordered gauge speed.

For a path of $l$ legs and fractional conductance $w$, the [speed control](SPEED.md) fixes the internal inertia at $l/486$. The corresponding long-wave coefficient is then $\sqrt{w}\le1$. This local calculation supplies neither a sharp front bound for the full network nor a universal metric. The prepared pulse gave 2.74–4.69% error. Debiting the common-motion inertia from the endpoint susceptibilities reduced this to 1.52–2.56%. Every remaining endpoint inertia was positive, with minimum 0.829. But the same one-unit source applied to the original sites alone gave 21.34–37.43% error with fixed endpoints and 21.18–37.19% with the debit.

We also reversed the 16 prepared tests, generating the reverse gate events from the mechanical endpoint. No stored field history was used. The largest absolute phase and density discrepancies were $3.34\times10^{-15}$ and $1.60\times10^{-15}$. The relative energy discrepancy after the round trip was below $2\times10^{-15}$. These are inversion errors. During the forward propagation alone the maximum relative energy balance residual at 256 steps was $3.72\times10^{-6}$ for the prepared pulse and $8.29\times10^{-5}$ for the one-unit source. The work includes a prescribed mechanical schedule. A full wave reacting on the gates is a different experiment.

[Fast smooth launch](drive.json) · [Speed limits and backward checks](speed.json)

## 5. A prediction on four new growth histories

The lowest fixed-end frequency is $2\sqrt{486w}\sin(\pi/(2l))$ under the speed rule. The observed routes of length up to nine and standby fraction $w\ge1/8$ give a floor near 2.71 in the carrier clock. A raised cosine's first spectral zero is $4\pi/T$. We committed to the shortest integer duration that puts that zero below the floor, **five**, before generating 158–161. The envelope still has side lobes. The calculation selects a trial duration from the isolated line spectrum and cannot establish a cutoff for the loaded network.

Start all fields at rest and drive only the ordinary vertices with the old spatial source. For $0\le s\le T$, add $(1-\cos(2\pi s/T))/T$ times that source to the phase rate. Apply the identical envelope to the gauge impulse. All twelve times count, including four during the long drive. The table uses fixed endpoint susceptibilities and 256 steps per unit. All four new charts had 65,536 sites and no extra rings.

| New stream | One unit | Five units | Five units with stationary line | Switching alone | Full again at | Older growth test |
|---|---:|---:|---:|---:|---:|---|
| 158 | 30.40% | 4.01% | 3.98% | 0.63% | 1275.887 | Miss |
| 159 | 32.45% | 6.12% | 6.08% | 0.79% | 1300.216 | Pass |
| 160 | 32.36% | 2.90% | 2.77% | 0.92% | 1285.574 | Pass |
| 161 | 31.02% | 2.58% | 2.51% | 0.61% | 1280.588 | Miss |

**Four of four passed the five-unit waveform, refinement and completion rule.** None met 0.5%. Only two also passed the earlier growth criterion, which includes local loss checks during construction. No growth runs were replaced. The worst moving waveform, 159, already had a 6.08% stationary error. The error vectors need not be parallel. Subtracting the two percentages does not measure the change caused by switching.

On all twelve charts the short drive failed twelve times and the longer drive passed twelve times at 10% for waveform alone. Ten completed by the last reading. Six satisfy all of timely completion, waveform, earlier growth and a square-only chart. The inertia debit reduced the five-unit discrepancy on every chart, to 1.28–5.95%. That control changes the local susceptibility. It is excluded from the primary decision.

At the primary step size, total neutral displacement summed over all original and internal sites stayed within $8.1\times10^{-15}$ of zero. On a second generation of 158–161 the inputs reproduced byte for byte. A direct Taylor evolution of the forced gauge equation and a Chebyshev expansion integrated against the source agreed within $6.1\times10^{-15}$ in relative norm. Doubling to 512 carrier steps changed the four waveforms by at most 0.00374%. The signed mechanical work received by the wave was $2.32\times10^{-5}$ to $7.50\times10^{-5}$ of the drive work, with balance residuals below $8\times10^{-7}$. Even this successful replacement still draws measurable work from its prescribed motion.

[Growth including both misses](band_inputs.json) · [Complete comparisons](band.json) · [Higher resolution and direct propagation](refine.json)

### Two controls after the new histories were scored

The longer pulse overlaps withdrawal. We used the [same four networks](FREE.md) to distinguish the effects of pulse shape, the new channel and forcing during withdrawal. These contrasts are follow-up diagnostics.

| Stream | Original law, five-unit drive at 1050 | Original law, drive ends at 1050 | Private line, drive ends at 1050 | Switching alone, drive ends at 1050 |
|---|---:|---:|---:|---:|
| 158 | 81.14% | 78.34% | 6.31% | 0.62% |
| 159 | 84.63% | 78.96% | 8.42% | 0.61% |
| 160 | 83.96% | 78.82% | 3.90% | 0.65% |
| 161 | 84.11% | 78.78% | 3.65% | 0.66% |

The same envelope in the original medium failed. In the last three columns all external forcing ended about 75 service units before the first withdrawal. We counted the extra propagation time in the gauge comparator and retained the twelve original sample times. With no source present the wave received 21.4–23.4% of the initial drive work from the original moving coefficients, versus 0.0034–0.0040% with the finite line. Refining the time step changed the fields by less than 0.014%. The reduction therefore persists during free propagation in these four tests. [Source-off results](free.json)

### Allow the wave to react on one track

One trial goes beyond prescribed motion. For an isolated pilot and one private line, the force from the field depends on the squared departure of the internal phase profile from linear interpolation. We included its full derivative in the pilot equation, reflected at the lower endpoint and scored arrival at the upper gate. The [Hamiltonian and return bound](REACTION_RESULT.md) give a sufficient condition for every initial wave shape with energy below 0.00140149 in the isolated pilot's units.

At wave energy $1/64$, all eight interpolated profiles returned on time. At exactly the same energy all eight internal sine profiles reached zero occupation but missed the opening on return. At $1/16$ all eight internally loaded pilots turned before reaching zero. The 72 trajectories preserved total energy to within $8.4\times10^{-10}$ absolute error over both directions and reversed within $4.0\times10^{-9}$ in state coordinates. This local example demonstrates that a reversible energy exchange can change whether repair occurs. It supplies a force law to test on a chart. The full-network scores above still use the zero-amplitude mechanical history.

![Occupation and gate timing of one returning pilot as a function of the prepared field](gate.png)

## 6. Charge and circulation are different tests

A bypass potential and the old direct potential differ by the loop circulation. Identifying them discards a physical degree of freedom whenever that flux is nonzero. For each retiring direct bond the [canonical map](DERIVATION.md#a-charged-field-requires-a-memory-of-circulation) moves that difference and its conjugate into a spare pair, reroutes the electric displacement and shifts the gate momentum. It permits overlapping oriented paths. The measured electric charge is unchanged throughout the rotation by the path incidence identity.

On 150–153 a nonzero longitudinal charge distribution and a transverse Maxwell impulse were evolved on the completed chart. We encoded the actual solution at twelve times through withdrawal, using extended precision for the map. The maximum absolute divergence residual was $1.36\times10^{-20}$. Omitting redistribution on the bypass gave errors of 0.0139–0.0345. Decoded circulation recovered the original within $1.28\times10^{-21}$ and the relative recovered wave energy error was below $1.01\times10^{-15}$. The canonical one-form test with independent spare data closed within $2.55\times10^{-19}$. Omitting the gate momentum term left errors up to $1.31\times10^{-4}$ in this test.

**A receiver reading only the visible curl still saw a peak relative discrepancy of 62.6–63.0%.** The extra pair makes the information recoverable. The test transports the known Maxwell solution in a moving representation. It supplies neither native Maxwell evolution on disappearing faces nor the physical readout of that pair. No charge-accuracy claim for an integrated nonlinear medium follows. [Charged checks at every sample](circulation.json)

## 7. The core remained hot

The [separate radiation experiment](RADIATION.md) uses completed charts 150–153. At each site of depth at least twelve that owns a new bond to another such site, half a unit from one bond is assigned to an oscillator with initial momentum of random sign and magnitude one. Each energy deposit is counted once. We pin mobile transport and the rest of the tracks. That energy cannot simultaneously power the returning pilot. The emitter and record are a deliberately supplied test of frequency and frontier loading.

For record displacement $r_i$, mass $m_i=(30-d_i/2)/27$ times the outer profile, and emitter coordinate $a_i$, the potential contains

$$
\frac12\sum_i m_i r_i^2+
\frac12\sum_{ij\ \mathrm{active}} \frac{2m_im_j}{m_i+m_j}(r_i-r_j)^2+
\frac12\sum_{i\ \mathrm{emitting}}[(\omega_0^2-1/4)a_i^2+(a_i-r_i)^2/4].
$$

The emitters have unit mass. The low control uses $\omega_0^2=1+4\sin^2(\pi/8)$, inside the uncoupled ordered record band. The high control uses $\omega_0=5$. Loading shifts the coupled normal modes. The outer profile is unchanged, stepped to a quarter for the six outer layers, or tapered geometrically from one at depth 12 to a quarter at the surface. The last six layers join at intervals of eight. Their new spring energy is charged to a prescribed expansion schedule. With no switching inside the fixed depth-12 surface, the drop in the enclosed energy, assigning half each crossing spring, is the time-integrated signed outflow. Recrossing subtracts from the total.

| Fraction of initial deposit at time 224 | In band | Above band |
|---|---:|---:|
| Net exported from depth ≥12 | 3.396–5.257% | 0.01345–0.01708% |
| Still in emitter terms | 92.08–94.03% | 99.97% |
| Added by outer growth | 1.40–2.62% | 0.00085–0.00144% |
| Maximum depth-21 RMS over last four samples, in field units | 0.0264–0.0472 | 0.00169–0.00237 |

The matched export ratios ranged from 237 to 322. The largest earlier in-band export was 5.37%. Tapering helped on some histories and hurt on others. The energy residual after charging expansion was below $4.24\times10^{-13}$, including both higher-order propagation controls on 150. The change in final export under those two refinements was below $4\times10^{-13}$ of the deposit. All 24 primary cases exceeded the $5\times10^{-6}$ cold threshold. Even the seemingly quiet high-frequency record leaves almost all energy in the emitters. [Full histories and refinement](cooling.json)

A time of 224 spans only about 1.21 of the earlier estimated 185-unit slow periods, and the moving test spans 1.43. Neither includes a cold, isolated magnetic background with the requisite long observation. No three-line recovery is claimed or scored. The radiating control and the neutral impulse do not establish that heat caused the original waveform failure.

## 8. What remains physical work

The speed-limited model uses 30,480–62,218 extra neutral canonical pairs on the twelve charts, near one additional pair per original site. Every route, internal store, pressure compensation and endpoint interaction has to be built and maintained. The stock equation prices the parked bond only. The charged map needs a further loop pair per replaceable bond if that representation is used. There is no shared hardware or energy proof connecting all three comparisons.

A decisive next test is to construct a line from a finite local allocation on the original carrier banks, activate it through receipts while the network grows, and apply the single-track force to all active gates together. Hold the source band fixed and include the stationary finite line as a control. Count time missed, remaining field energy, peak load on a shared port and how a local charged receiver reads the stored circulation. The slower pulse can succeed for a supplied channel even if the autonomous model cannot afford that channel.

## Reproduction and timing of decisions

From this directory in a checkout of the full research branch run

```sh
python verify.py
bash replay.sh
```

The first checks the archived results and the series-line equations. The second rebuilds the parent inputs, reruns the experiments and compares JSON files byte for byte. It prints the temporary directory and leaves the simulated histories there. An absolute scratch directory may be supplied. The graphics are regenerated from the tables. The test environment used Linux x86-64, g++ 14.2.0, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. The scripts set single-thread numerical libraries and use up to seven worker processes. Exact floating-point byte identity can depend on platform, including long-double precision. The parent generators and their sibling research directories are dependencies.

| Decision committed before its corresponding scores | Information already available |
|---|---|
| [Original crossings and ablations](https://github.com/ryangrvr/TestingGRUT/commit/774ef108dc9c3243af3d049fb8bfff1eea30a343) | Earlier 609fc04 outcomes |
| [Finite standby](https://github.com/ryangrvr/TestingGRUT/commit/eacf1bdec9be4e40819a9ec11b852c27063457ca) | Failures of the shared paths and cold starts |
| [Radiation](https://github.com/ryangrvr/TestingGRUT/commit/07130e2838f8a06505a163411e07d3150fb64f1b) | Standby waveform scores |
| [Smooth vertex launch](https://github.com/ryangrvr/TestingGRUT/commit/e2b162501e84cc55242b0caa9bd16e46210e08b7) | Prepared and sharp impulse outcomes |
| [Speed and inertia](https://github.com/ryangrvr/TestingGRUT/commit/5db2b635bd05d954326e7f289214c39f571186a3) | Fast-line controls on 150–157 |
| [Duration from the line spectrum](https://github.com/ryangrvr/TestingGRUT/commit/1f04a8fc87476137b6afc225b310ac273419f3e7) | Initial speed-limited results on earlier histories, before generating 158–161 |
| [Original law and source-off controls](https://github.com/ryangrvr/TestingGRUT/commit/ab082129494cca034f9ced4f89353f98f28e2050) | All twelve five-unit comparisons |
| [One closed mechanical track](https://github.com/ryangrvr/TestingGRUT/commit/ba531abf857be601c0752400f298533cb24400f9) | Network comparisons with prescribed motion |

All results are numerical or mathematical tests of the stated models within this project. A new growth stream is an internal holdout. External replication and a measurement on a physical system remain separate requirements.
