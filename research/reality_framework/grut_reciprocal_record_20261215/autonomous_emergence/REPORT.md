# Can a grown network pay for its own coherent interior?

20 December 2026 · [Working Theory](../../../../books/GRUT_WORKING_THEORY.md#can-the-network-pay-for-its-own-interior) · [Derivations](DERIVATION.md) · [Replay](replay.sh) · [Finite return follow-up](RETURN.md) · [Previous vacuum experiment](../emergent_vacuum/REPORT.md)

**The strongest construction is a conditional, energy-conserving solution for repair.** It keeps the carriers in equilibrium as links form. Four fresh growth histories developed a depth-21 region and passed a prospective wave test with no fitted speed. This required a new particle–hole symmetry, one available place per unoccupied port, prepared qualification marks and a way to retain energy as mechanical motion. The original carrier Hamiltonian did not do this. In particular, the tested networks failed to cool by radiating their binding energy.

The calculations here are dimensionless classical or coherent-state model experiments. An independent microscopic derivation, a laboratory observation, a universal light cone and a closed account of growth remain outstanding.

![Repair depth, live pulse timing, held-out wave errors and a matched magnetic pulse](result.png)

The top panels use the original hopping interaction. The lower left panel tests the revised interaction. The lower right panel uses a separate fixed-number equilibrium preparation. The dashed horizontal threshold in the wave error plots is 10%.

## What was fixed before measurement

| Decision | Histories | Timing of the decision |
|---|---|---|
| [Stock, pivots, energy and fallback](https://github.com/ryangrvr/TestingGRUT/commit/3d5951e65a829c1ab7ce8230497d0f47f466d521) | 136–141 | Earlier topologies and coverage known |
| [Matched spatial aperture](https://github.com/ryangrvr/TestingGRUT/commit/1c62948aa0aacb51c7b3ff4bb2be884d97f53eda) | 140–141 | First equilibrium solves known, before scoring the traces |
| [Ideal retention of the surplus](https://github.com/ryangrvr/TestingGRUT/commit/aad3a1d71ac02b3d21f4f059158f81157f69c387) | 136 and 138 | Heating failures known, before evolving the stored-energy arm |
| [Symmetric mechanical repair](https://github.com/ryangrvr/TestingGRUT/commit/ec885e431e6076a5d93796351187a77043a99fa4) | 142–145 | New law chosen after the earlier failures, before generating these four histories |

The extra flux decomposition, the detailed arrival and magnetic tests on 142–145 and the stability bounds are follow-ups. The histories share a generator and the replays share an implementation.

## 1. What the population can buy

One bond costs one carrier in the primary ledger, split equally between endpoints as a coherent mean. The total is $\sum q_i+E$ for $E$ occupied edges. The older per-site condition $q_i+\deg_i=Q$ would instead charge **two** per link and prohibit independent net inflow at a site. We ran both prices at rest. During migration only the current equation and the global total are imposed.

Start with 30 free units at each prospective site. All sites are endowed before the first birth. Charge the birth tree, every other original admission and each eventual repair in order. At zero gap the first bond already needs positive work. A proposed unit difference in internal energy between a free and a bound unit funds every event at rest in the primary run. The highest required work was 0.59687929 for the first bond. The minimum free stock after completion was 27. On 136 the 15,026 repairs increased the hopping energy by 6,427.06 and left 8,598.94 to store or release. This includes the changed energy of neighboring links.

The [integer sweep](ledger.json) tests initial stocks 1–54. Requiring a mobile unit at every site and at most one unit of work per link gives **4–38** with half an endpoint unit and **7–39** with a whole endpoint unit. For the latter we keep one energy unit per bond, halving the energy per free unit. Low stock fails the mobile reserve. At high stock the very first edge costs too much. These are construction thresholds. They cannot guarantee a stable magnetic state or pay for votes, preparation and clocks.

| Stream | Sites | Initial edges | Added | Rejected votes | Non-square edges | Local rotations | Routed moves | Routed max depth | Fully paid sites at depth ≥21 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 136 | 32,768 | 78,286 | 15,026 | 2,802 | 3,405 | 1,012 | 1,327 | 10 | 303 |
| 137 | 32,768 | 78,490 | 14,801 | 2,742 | 3,311 | 1,011 | 1,292 | 11 | 302 |
| 138 | 65,536 | 158,745 | 29,817 | 5,425 | 5,997 | 1,911 | 2,423 | 10 | 3,713 |
| 139 | 65,536 | 158,690 | 29,878 | 5,516 | 6,109 | 2,056 | 2,526 | 13 | 2,378 |

A two-link path ends on the same parity of the chart where it began. A single pivot onto that endpoint would violate the nearest-neighbor port grammar. A leaf cannot donate its sole link without losing connectivity. The raw charts had respectively 462, 484, 647 and 591 bridges. Even sacrificing every edge outside squares falls far short of the **full** invoice. That count alone cannot rule out a small deep interior.

The [two relocation controls](ledger.py) preserve the birth tree, leave mobile stock unchanged, recheck square membership and move an individually transferable bound unit. One shares an endpoint, the other can bring capacity from anywhere on the tree. The latter costs at least the counted 85,768–204,972 endpoint hops under the selected route rule, before search and queueing. No donor delivers more than one counted edge. Neither strategy attained depth 21. They are greedy controls and give no optimality bound on other schedules. [Inventory](controls.json)

## 2. Where the released energy went

Use the first chart at each smaller size. The same new link may now be unaffordable because carriers and radial records move. The eight rounds submit the archived successful proposals over the first eight service units. Each local change pays its exact instantaneous work or is refused. Compare releasing the assembly surplus at time zero with retaining it in an internal store. Both arms release accepted repair surplus to record momentum. There is no damping, outside field or imposed site potential.

| Stream and release | Accepted repairs | Overdrafts | Lost witnesses | Max depth | Sites ≥21 | Net radial export by 32 | Total export by 32 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 136, all | 14,631 | 391 | 4 | 8 | 0 | 342.09 | 277.04 |
| 136, repair only | 15,023 | 3 | 0 | 20 | 0 | 59.01 | 74.46 |
| 138, all | 29,133 | 683 | 1 | 9 | 0 | 643.94 | 508.93 |
| 138, repair only | 29,811 | 6 | 0 | 30 | 2,560 | 150.38 | 125.55 |

The results distinguish outward radiation from cooling. In the larger full-release trial the integrated mechanical record current across the **fixed target** depth-12 shell was −13.91, 343.80, 523.35 and 643.94 at times 8, 16, 24 and 32. Carrier rest energy moved inward by 133.13 through time 32. The moving core would give a different budget. These currents describe the planned interior of a fixed-size support. The exterior was free to interact, with no growth during the observation.

**Zero of the four thermal trials passed.** In the sole surviving core the actual RMS record deviation at times 28–32 was 0.207–0.212 against the required 0.000005. This threshold borrows the scale of a static estimate. There is no proof that a hot state should satisfy it. Failure through time 32 leaves late cooling open.

Time steps of 1/32 and 1/64 gave identical edge lists for each pair. The largest fine-step relative energy drift sampled at integer times was $1.29\times10^{-8}$ and number drift rounded to zero. Relative to the initial total the energy includes stored and free rest energy. The largest absolute jump residual was below $3\times10^{-14}$. The mechanical exports changed by less than 0.05 under refinement. A preliminary step of 1/8 reached an invalid filling in a trial. Coarser runs also changed decisions. They were excluded as numerical failures. The update is symplectic between events only. [Trajectory data](heating.json) · [Mechanical and transported flux](flux.json) · [Integrator](thermal.cpp)

### A harder control for energy storage

Put every surplus in a free link coordinate. Both networks completed every repair and the radial record stayed at rest. The carrier field was still evolving. We differentiated the time-dependent transport itself with respect to an applied phase kick, kept the background history moving and compared its response with independent gauge evolution at all sites. The clock was set by the mean deep filling at each launch.

| Stream | Error for launch at 32 | Error for launch at 320 | Maximum relative change of the measured field under step refinement |
|---|---:|---:|---:|
| 136 | 15.47% | 85.88% | 2.48% |
| 138 | 3.61% | 36.75% | 1.78% |

Only one of four comparisons passed. At time 320, the smaller network's mean core stock was 21.80, while solving for a cold equilibrium independently gives 25.21. Lossless retention prevents the initial radial heating but leaves coordination-dependent chemical forces. [Live derivatives and conserved quantities](stored.json)

## 3. A constructive change to the microscopic law

Interchange occupied places and holes in the original edge hopping energy and average the two expressions. Let each unoccupied port carry one additional available place. For degree $d_i$ the new law is

$$
m_i=60-d_i,\qquad q_i=30-d_i/2,\qquad f_i=q_i/m_i=1/2,
$$

$$
h_{ij}=1-2\sqrt{f_i(1-f_i)f_j(1-f_j)}\cos(\theta_i-\theta_j).
$$

The stated $q_i$ describes the stationary branch. Subsequent carrier motion obeys a current equation. On that branch a link removes exactly the mean content of the place it consumes. The first derivative of $h$ vanishes at either endpoint. All sites keep the same chemical potential even as their degrees differ. Controls keeping just one of the two changes left a nonzero chemical-potential spread on every chart.

A three-edge witness unlocks a mechanical coordinate on a qualified missing bond. Each completed bond holds half a unit as hopping energy and half as kinetic energy while the original free stock has fallen by one. The [piecewise solution and a stability inequality](DERIVATION.md#3-why-the-revised-law-has-an-exact-stationary-solution) show why it works and specify the assumptions. The [program](symmetry.py) calculates the first available witness and finite completion time. Prepared marks and masses determine delays. The event queue solves this rule on the raw chart. It does not consult a depth or a pulse.

| Fresh stream | Sites | Completed repairs | Last completion | Max depth | Depth ≥21 | All-site wave error | Error using old coefficient |
|---|---:|---:|---:|---:|---:|---:|---:|
| 142 | 32,768 | 14,843 | 22 | 24 | 230 | 0.4715% | 2.987% |
| 143 | 32,768 | 15,036 | 25 | 24 | 297 | 0.4061% | 2.977% |
| 144 | 65,536 | 29,608 | 23 | 30 | 3,285 | 0.0000494% | 2.951% |
| 145 | 65,536 | 29,782 | 20 | 32 | 3,542 | 0.0000106% | 2.951% |

**Four of four passed the prospective zero-field test.** No extra rings remained. The largest absolute energy residual was $2.33\times10^{-10}$ on a total up to 1,966,080. The stock residual was zero. All four retained degree defects. No discovered candidate exhausted all eight ballots. Stream 145 completed its growth history but failed the earlier, stricter growth criterion. It remains in the denominator here. These are four correlated-model histories, with no frequency or amplitude fit. The small errors at the larger size describe an early compact signal summed over all sites. They do not establish system-wide plane waves. [Full results](symmetry.json)

The revised half-filled bulk predicts a zero coefficient for the old third-derivative correction. The old coefficient also met the 10% gate. The improved residual, especially its scaling, is more informative than the binary gate. At fixed topology a positive bound on excess energy limits filling excursions, but a conservative trajectory need never relax. Both storage and the symmetric rule assume that free mechanical motion can continue indefinitely. An isolated finite store with a return path could send energy back.

### How long can finite tracks protect the experiment?

As a follow-up, put a perfectly reflecting wall at coordinate $X$ on **new repair tracks only**. Hold the original raw links occupied as before. The fastest sliders start immediately, reach full progress at time 5, then move at $2/5$. Reflection preserves their kinetic energy. On their first return they reach the activation boundary at $5X$. Until then the entire field calculation on the completed graph is unchanged.

The last signal is sampled at $t_{\rm close}+12/c_*$, between 284.545 and 289.545. A wall at 16 or 32 returns too soon. A common integer wall of **58** is sufficient for this measurement. At 64 the first return is at time 320. The wall positions are sensitivity checks chosen after measuring the waveforms.

The [recrossing diagnostic](returns.json) exposes a cost of long-term retention. At the first return 11,986–24,193 links simultaneously start to lose full occupancy. If only fully occupied edges can witness another closure, 284–491 other occupied links then lose their last witness. The graph of still-full edges has maximum depth two in every case. This counts the first change in a binary eligibility test. Partially occupied edges can still carry signals. Simply switching off the unsupported gates can change the Hamiltonian at nonzero progress. The forward solution gives no work-conserving rule for that cascade. Thus finite storage suffices over the experiment, and persistence after return remains unresolved.

### Independent probe checks after the change

In the [follow-up](probes.json), compact pulses at a 1% cap-energy threshold gave gauge speeds 0.7529–0.7534, carrier speeds 0.03467–0.03469 and massive record speeds 0.5457–0.5474. The carrier/gauge ratio was 0.04605. At 0.1% it was 0.04515. Record/gauge ratios changed from 0.725–0.727 to 0.644–0.645. Speed here means inverse slope of first arrival against axial distance 5–14. A shared limiting speed has not been established.

A separate externally maintained unit magnetic background was solved at fixed total population, with no prescribed site potentials. Mean deep stock was 26.898–26.917, compared with 27 at zero field. The quadratic stability check passed in all four cases. Doubling the short interval from 1/16 to 1/8 multiplied the density norm by 31.83–31.90 and the paired electric response by 254.85–255.40. The leading coefficients are positive in the radial channel. The powers five and eight describe a local response. They carry no guarantee of an observable third line.

## 4. Could the missing resonances be a boundary effect?

We returned to the original hopping law for this question. Since dynamical cooling failed, we computed an independent cold state with the same total stock on the fully paid geometry. This requires removing or storing energy. At zero field the energy left over from the initial total was 1.466–1.480 per site. If all that excess had to fit on sites below depth 12, the required capacity per such site rose from 1.76 to 2.32–2.35 across the size series. A shell of subextensive volume with bounded storage per site cannot absorb an extensive surplus at arbitrarily large volume. This is conditional on those scalings. Mobile transport into new sites or bulk storage could change the conclusion.

For 136–139 the stationary current-divergence prediction with its own filling gave 0.020–0.353% relative error. Keeping the old coefficient on that clock gave 1.93–2.28%. The older clock and coefficient together gave 2.69–3.19%. [Stationary profiles and controls](cold.json)

### Directly controlling the aperture

The earlier 7,892 of 7,892 count was for **sampled antinodes** on the two largest histories. Their actual depth-21 populations were 14,463 and 17,029 of 131,072. The earlier 22.92% pass fraction counted both successes at shallower depths and the deep receivers. Its complement counts unsuccessful receivers.

We applied unit background flux to the two large cold states and sent a tapered, divergence-free impulse with all excited endpoints at depth ≥21. The response was compared with two independent computations on ordered material. One uses the axial plane wave at $\pi/4$. The other Fourier-transforms precisely the same finite impulse on a periodic cube. The chemical potential fixes the bulk reference. A holding current of RMS 0.157–0.158 is required. There is no chemical holding field.

| Stream | Grown vs identical aperture, largest relative error | Grown vs axial plane wave | Radial mobile mass in the three ±0.05 windows, 192 steps | Ordered slow period |
|---|---:|---:|---:|---:|
| 140 | $2.33\times10^{-9}$ | 40.2–46.0% | 24.51% | 184.54 |
| 141 | $1.82\times10^{-9}$ | 32.8–37.9% | 42.78% | 184.53 |

There are four channels per stream, two polarizations each with a mobile and a clamped population. The paired difference of the two radial traces also agrees with the aperture calculation to relative error below $2.8\times10^{-9}$. Even the small mobile signal survives this test. Through time 12 the finite source alone explains the large mismatch to a plane wave to the measured precision. Longer paths can encounter the actual exterior. This comparison cannot identify a late scattering rate or explain all earlier global failures.

The mobile radial ordered line near 0.03405 carries only about $4.28\times10^{-5}$ of the ideal gauge weight. Twelve units cover 0.065 cycles. At 96 instead of 192 Krylov steps the window masses were 32.88% and 40.49%. The difference warns against reading exact line weights from those bins. All eight channels failed the 95% mass gate at both resolutions, and the transport distances exceeded 0.11 against a 0.05 cutoff. The largest change in the short traces was below $6\times10^{-15}$. **No resolved triplet.** [Trace and quadrature data](window.json) · [Fourier construction](aperture.py)

The taper also tilts the local polarization. A single curl intended as a null had 5–7% of the radial eighth-order coefficient. Replacing the source by a double curl of a compact z-directed packet reduced that ratio to $3.46\times10^{-18}$ and $3.56\times10^{-18}$ on the same preparations. The double curl suppresses the z component of magnetic curl algebraically. These are coefficient ratios computed by positive quadratic forms, far below the resolution of subtracting two unit fields in double precision. They concern the leading term only. [Polarization control](controls.json)

## 5. What is still borrowed

* **Supply and timing.** The entire finite population is present at the start. The earlier shared-clock generator already used ten carriers per bank for receipts. We price its archived admissions. A synchronized microscopic simulation in which those same individuals pay, queue and move during births is missing. None of the traces prices the memory, reset, inactive variables or comparison machinery. The mechanical arm starts on a raw grown support, with the previous bonds already occupied and energized. It prescribes the local delay mass and compiled success marks. A physical implementation of the witness gate is open.
* **Dilution.** Magnetic stability imposes a separate lower bound on free stock. The [ordered microscopic test](../micro_to_mobile_continuum/ordered.py) in the complete bulk uses $\nu=q/27$ and $u=(1+B^2/\nu)^{-1/2}$. Its long-wave stability margin is $3u-(u-1/u)^2/(4\nu)$. Holding $B=1$ gives a critical free population of 9.413, so one mobile unit would be inadequate there. Starting at $q=27,B=1$ and imposing $q\propto a^{-3},B\propto a^{-2}$ gives the infinite ordered onset $a=12.472$. This comparison is stable at eight. It is a different calibration from the previous graph and continuum thresholds. It supplies no instability measurement on a live magnetized growth history. [Numerics](controls.json)
* **Gravity and dimension.** The earlier finite lock has uniform Hessian $2K/(P-1)$ at fixed pump size $P$. Increasing the number of sites at fixed local stock cannot take $P$ to infinity. A fixed positive lock coefficient and bounded pump leave a positive curvature. There is no identification of the 54 material places with an independent arbitrarily large pump, no subtraction and no new result for the $5/17$ residue. Three commuting port pairs were used throughout. The results do not select three axes or establish thermodynamic gauge deconfinement. [Lock calculation](../native_banks_and_axes/REPORT.md)

**Next discriminating experiment.** Keep the symmetric law fixed. Give every returning gate an energy-conserving release or requalification rule and price the physical witness and reset operation. Inject finite phase and filling noise at fixed energy per site before formation. Test the same wave comparison after the first return of the stored energy. An equilibrium branch alone cannot answer that question.

## Reproduction and provenance

Start from this directory in the full repository. The parent generation, route audit, shared clock and finite gauge operators are dependencies. The scripts create temporary scratch files and leave source archives unchanged.

~~~bash
python verify.py
bash replay.sh
~~~

The quick check reads the archived arrays. The second command regenerates all ten histories and compares the ten JSON files and figure byte for byte. It compiles C++17 programs and uses up to eight workers. The two executions used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, g++ 14.2.0 and one BLAS thread per worker. Exact bytes can depend on platform, libraries, fonts and compiler. This is repeatability in the same environment. No external replication is claimed.

[Original plan](PROTOCOL.md) · [Window comparison](WINDOW.md) · [Storage test](STORE.md) · [Revised law](SYMMETRY.md) · [Checks](verify.py) · [Figure source](figure.py)
