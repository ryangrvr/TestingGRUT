# When a local failure leaves a distant signal intact

20 December 2026 · GRUT working calculation · [Equations and limits](DERIVATION.md) · [Reproduce](replay.sh) · [Working theory](../../../../books/GRUT_WORKING_THEORY.md#when-the-wave-moves-the-network)

A strong disturbance turned the pilot of one withdrawing link around in each of four 65,536-site tests. **No second pilot turned early, missed its upper opening or remained away at either deadline.** The pulse changed by 0.006–0.121% at receivers four or more hops away. Over the whole chart all four failed the same 1% disturbance limit. The local failure is real, and the duration and extent of the measured protection are finite.

With the same energy distributed across thousands of lines, damage depended strongly on how it was loaded. The historical cooling experiment left most of its deposit in the emitters themselves. A calculation using the local spring strengths increased outward transfer on all twelve random-sign radiator comparisons. It made the late interior fluctuation larger on all twelve.

![Localized wave changes and the sign-dependent effect of radiator frequency](result.png)

The left panel uses paired subtraction on the host-funded harmonic lines. Its dashed line marks 1% disturbance. The right panel uses the separate historical radiator with prescribed outer growth. The panels do not describe consecutive stages of one trajectory.

## First fix the comparison

[The parent](../impedance_matched_return/REPORT.md) used prescribed pilot histories for the large network and live feedback on an isolated track. Here each pilot in the network feels its own wave force. The original admissions, actual square witnesses, independent hand phases and chamber geometry are retained. Motion after the start is solved jointly. Growth, mechanical preparation, application of a pulse and subsequent free evolution remain distinct operations.

The receiver samples the spring gradient on all original sites at integer carrier times 1 through 12. The mechanical run continues through 16. The smooth input uses the duration-five envelope **before** the free interval and is normalized by its initial energy. The comparison field $D$ is the stationary gauge prediction with the same drive, scale and start. The neutral response $Y$ and $D$ have no fitted lag, amplitude or spatial window. For a matched fixed line $Y_f$ and clean moving response $Y_c$ use

$$
\epsilon_{\rm prediction}=\frac{\|Y-D\|}{\|Y\|},\qquad
\epsilon_{\rm switching}=\frac{\|Y-Y_f\|}{\|Y_f\|},\qquad
\epsilon_{\rm disturbance}=\frac{\|(Y_{\rm both}-Y_{\rm seed})-Y_c\|}{\|Y_c\|}.
$$

Each norm pools sites and readings. The incremental prediction uses $Y=Y_{\rm both}-Y_{\rm seed}$. A refinement change compares the two fields using the finer norm. The 10% prediction, 1% switching or disturbance and 1% step tests answer different questions. The earlier 0.5% precision goal is retained separately. The input convention differs from the parent's driven-during-service comparison. Reported changes between those two experiments cannot be attributed solely to backreaction.

## Local stress and the clean network

On a descending ramp the pilot's energy reserve is $1/16+x/2$. At the first early reversal it must have delivered more than $1/16$ to the wave. The [work integral](DERIVATION.md#work-on-one-track-inside-a-many-body-system) requires a peak internal gradient excess $B>1/14$ on that descent, even while other paths move. This is a necessary condition for that event. A late return can result from a much smaller timing shift. An early turn also leaves a finite line present. A stalled pilot need not become a missing spring.

In the open $16^3$ patch we used two or six neighboring lines. At each of five smooth energies from zero through 0.1 we tried no seed, $1/64$, $1/16$ and $1/4$ in one internal sine mode. The first pilot was late in 28 of 40 cases. Twenty of those turned early. All 84 other pilot exposures in the late cases returned on time. We found no secondary timing threshold in this sweep. The largest sampled $B$ on track two was $1.473\times10^{-5}$ at 2,048 steps per unit. In the two-line case at smooth energy 0.1, adding a $1/4$ seed changed this peak from $1.419\times10^{-5}$ to $1.281\times10^{-5}$. The total response cannot be estimated by adding two positive scattering powers. All discrete counts persisted across five resolutions. Twenty-six waveforms failed the first 1% refinement comparison. All passed the last, with maximum change 0.296%. [Patch histories](cluster.json)

The first large comparison used the earlier free-standing stage inertia $l/486$. Of 119,254 pilots, 100,330 withdrew in the observed interval. At both initial energies 0.0001 and 0.1, all those pilots touched zero and returned by reading 12. Some lower contacts lacked a square witness. No upper opening was missed.

| Stream | Original growth | Withdrawals | Prediction error, 0.1 | Switching change | Initial seed trial, all-site prediction | Four hops or farther |
|---|---|---:|---:|---:|---:|---:|
| 158 | Fail | 25,024 | 6.306% | 0.619% | 87.48% | 6.40% |
| 159 | Pass | 24,990 | 8.423% | 0.613% | 92.76% unresolved | 7.76% |
| 160 | Pass | 25,104 | 3.895% | 0.649% | 4.74% | 3.95% |
| 161 | Fail | 25,212 | 3.652% | 0.663% | 3.83% | 3.73% |

The zero-field occupancy counts agree with the archived twelve readings. The largest 128-to-256 clean waveform change was 0.0138%. The largest absolute energy residual was below $4.75\times10^{-8}$ at energy 0.1. Reversal recovered the discrete states with maximum continuous error below $4.82\times10^{-14}$. Muting the force on the pilots changed the clean response by at most $1.24\times10^{-8}$ in relative norm, well below the resolution change. The clean pulse survived feedback. We cannot measure a clean-pulse improvement from feedback here.

At time 3.375, before the first departure, we put an extra $1/4$ in the earliest scheduled three-leg line within four coordinate units of the source. In the paired run we added this energy to the same smooth wave. Every seed caused a turn and missed an upper opening. There were no additional early turns, upper misses or changes in lower witness counts through 16. The largest sampled off-seed $B$ at final resolution was 0.02218. The seed returned by 12 only on 160. On 159 it returned around 12.88 and on 158 and 161 it remained absent through 16.

The seeded columns retain the finest readings. On 158 and 159 we increased resolution through 8,192 steps. The final changes were 0.423% and 1.69% respectively. Keep 159 unresolved. Streams 160 and 161 used 1,024 with changes of 0.140% and 0.099%. Small energy errors can coexist with a large timing error. Matching added energy changes the initial displacement slightly when the incident pulse overlaps the seed. A secondary test held displacement fixed. At 1,024 steps on 158 the all-site error changed from 88.0% to 6.35%. The four-hop result stayed at 6.40%. This sensitivity is one reason to test a new receiver region on other charts. [All histories and resolutions](results.json) · [Exploratory distance and normalization scan](distance.json)

## Can a local bank carry the stages?

A continuous debit from each actual host gave 2.71–8.46% clean prediction error and 0.618–0.670% switching change on 158–161. Taking a whole free unit per stage was solvent but yielded 19.07–21.68% and 9.31–9.51%, with one late pilot on 160. The mass per stage matters.

We also revisited the original early growth failures. A new local rule requires two distinct neighboring tiles sharing admitted original faces for either direction of a switch. With ten occupied places per 18-place bank, 7 of 10 original histories met the old criteria and all ten passed with this change on the same admission streams. The extra condition reduced the number of switches from 26,734–28,558 to 6,142–8,312 and made some peak losses worse. The six earlier histories were already known. Four additional streams 162–165 passed both rules. [Matched runs](maturity.json)

The [next declared calculation](CAPACITY.md) used that rule and an integer number of inertia shares on eight networks. Each free unit has 18 shares. Each intermediate position uses $l$ shares at its host. The local ledger never overdraws. A chart uses 192,828–196,388 shares for 61,368–62,196 stages. At least 424 shares, equivalent to 23.56 units, remain at every host. No whole carrier is created. Even if the debits are packed into separate whole-unit containers with unused shares left on site, each chart needs 36,730–37,055 such containers. The bank has the capacity. A voting place has no demonstrated rotor dynamics simply by virtue of being counted.

| Stream | Peak face loss | Withdrawals | Prediction | Switching | Additional rings | Joint result |
|---|---:|---:|---:|---:|---:|---|
| 162 | 0.141% | 24,926 | 2.687% | 0.593% | 0 | Pass |
| 163 | 0.850% | 25,159 | 3.042% | 0.634% | 0 | Pass |
| 164 | 0.262% | 25,247 | 5.401% | 0.589% | 0 | Pass |
| 165 | 0.622% | 25,171 | 2.548% | 0.645% | 1 | Pass |
| 166 | 1.773% | 24,954 | 2.691% | 0.603% | 0 | Fail growth |
| 167 | 0.170% | 24,937 | 2.559% | 0.603% | 0 | Pass |
| 168 | 0.226% | 25,157 | 3.781% | 0.603% | 1 | Pass |
| 169 | 0.155% | 25,208 | 2.878% | 0.606% | 0 | Pass |

Of 238,374 available pilots, 200,759 withdrew and all returned by reading 12. The maximum waveform step change was 0.0139%. Reversal gave zero chamber disagreements and maximum continuous error below $5.01\times10^{-14}$. The total prediction passed 10% on 8/8 and 0.5% on 0/8. The combined result is **7/8**, including 3/4 wholly fresh growth streams. Five of six square-only cases passed, or 5/8 if additional rings disqualify a case. On 166 the very first switch at 314 records temporarily removed 5 of 282 faces. It restored them 2.34 clock units later. This happened during assembly before the pilot experiment. It rules out the proposed two-neighbor rule as a guarantee. [Growth trace](growth_failure.json) · [Inputs and ledger](capacity_inputs.json) · [Final scores](capacity.json)

### A new test of localization

The [four-hop rule](DISTANT.md) was fixed after the exploratory scan and before seeding 166–169. We included the failed growth history. Distances use shortest paths on the completed graph for the readout alone. Each far region retains 65,448 of 65,536 receivers and 94.76–97.14% of the squared gauge prediction. Compare the same paired experiment with the clean moving response. The seed energy is $1/4$ and the pulse energy is 0.1.

| Stream | All-site disturbance | Distant disturbance | Distant prediction error | Distant step change |
|---|---:|---:|---:|---:|
| 166 | 201.78% unresolved | 0.1210% | 2.690% | 0.0451% |
| 167 | 5.01% | 0.0258% | 2.532% | 0.00081% |
| 168 | 15.80% | 0.0061% | 3.808% | 0.00079% |
| 169 | 7.94% | 0.0091% | 2.799% | 0.00136% |

All four distant comparisons passed. None passed all criteria over all sites. The 512-to-1,024 change for the full incremental signal on 166 was 44.2%, so the size of that global error is unreliable. For the other three histories the all-site disturbance alone is sufficient to fail. The seed turned in both paired preparations on every chart. No secondary early turn, missed upper opening, change in witness count or absence at 12 or 16 was seen. This is a paired response requiring a known background. Longer service, repeated seeds and a receiver in an unknown background remain untested. [Scores](distant.json)

### A periodic realization of the debit

The [local factorization](DERIVATION.md#a-local-realization-and-a-constraint) realizes the target mass from equal half-unit inertias. A positive phase average cannot do it on 494,672 of 494,688 stages. Signed phase differences can. The longest local list had twelve stages. Disjoint triples fit at all 524,288 sites, leaving at least eighteen half-units outside the triples. The worst local matrix error was $1.43\times10^{-14}$. For 35,516 stages the required squared coefficient norm is nonintegral, obstructing a linear compact angle map. [All layouts](bank_modes.json)

We then gave each half-unit a periodic rotor, used signed combinations of unit complex amplitudes and ran the [two preselected networks](COMPACT.md). The same operator is recovered at small amplitude. These additional internal states, the interaction between them and their aligned preparation are assumptions. Grouping identical unused cells by symmetry leaves 249,640 and 251,812 evolved pairs respectively.

| Stream | All withdrawals returned | Prediction error | Switching | Difference from harmonic pulse | Step change |
|---|---:|---:|---:|---:|---:|
| 166 | 24,954 | 2.691% | 0.603% | 0.0148% | 0.0129% |
| 169 | 25,208 | 2.877% | 0.606% | 0.0124% | 0.0139% |

The maximum half-cell occupation excursion was 0.00245 from 0.5. Sampled total momentum error was below $4.63\times10^{-15}$ and maximum energy residual below $4.85\times10^{-8}$ with initial energy near 0.1. Reversal on 166 recovered every chamber and continuous data to $6.32\times10^{-14}$. The harmonic discrepancy and step change are comparable. The result establishes agreement within tolerance for these two pulses. It cannot resolve a nonlinear correction at that scale. [Periodic runs](compact.json)

## The thermal bottleneck

All 24 original radiator histories were regenerated and compared to the stored rows. Their Hamiltonian contained no private lines. At time 224 the twelve in-band cases retained 92.08–94.03% of the initial deposit in the emitter terms including the coupling spring. A further 2.05–2.78% remained in the inner record field and 3.40–5.26% had left depth twelve, net. The above-band sources retained about 99.97%. The sum of inward net changes over eight-unit intervals was 0.0305–1.407% for the in-band cases. It gives a lower bound on reverse transport. It cannot identify a reflected ray or attribute the retained energy to the exterior.

### A frequency test that changes sign

Let $R$ be the mass-normalized record stiffness and $U$ select emitting sites. For independent signs $\sigma$ on $n_s$ emitters,

$$
\mathbb E\left[\frac{\sigma^T U^T R U \sigma}{n_s}\right]
=\frac{\operatorname{tr}(U^T R U)}{n_s}.
$$

The diagonal is $1+6+1/4=7.25$ in the uniform interior. The actual moments ranged from 7.2293 to 7.25. We chose that single squared frequency before the comparison. It is a testable choice of where to couple, with no claim of optimality. The earlier squared frequency was $1+4\sin^2(\pi/8)$. Preparation with equal signs probes a different spectrum.

| Emitter signs | Squared frequency | Energy in emitters | Net exported | Late inner RMS |
|---|---:|---:|---:|---:|
| Independent | 1.586 | 92.08–94.03% | 3.40–5.26% | 0.0264–0.0472 |
| Independent | 7.25 | 59.29–73.53% | 14.84–31.18% | 0.0588–0.0674 |
| Aligned | 1.586 | 40.26–62.52% | 18.81–44.39% | 0.0877–0.3424 |
| Aligned | 7.25 | 70.24–80.19% | 11.24–22.86% | 0.0433–0.0556 |

For independent signs export increased by factors 4.11–6.02 in 12/12 matched trials. For aligned signs it fell to 0.422–0.740 times the earlier value in 12/12. Neither result reached the $5\times10^{-6}$ late RMS ceiling at depth 21. The higher frequency raised the inner fluctuation for every random-sign case. Work done opening exterior springs is tracked separately and can reach 18.76% for aligned low-frequency sources. The largest change in final export on increasing polynomial order from 44 to 56 was below $1.1\times10^{-13}$ on the two specified checks. [Frequency control](EMISSION.md) · [Data](emission.json)

### Where does an equal energy budget do damage?

For two original 65,536-site thermal histories and four repetitions of the original rule on 158–161, we transferred the complete uniform in-band energy at time 224 into a new neutral initial condition. The budgets range from 2,841 to 3,450 and include the opening work. The field contribution is split over sites including half of each adjacent spring. A signed momentum carries each site's share. We remove uniform drift and renormalize to preserve the total. The emitter contribution either joins its owner in the bulk or goes into a first-mode displacement in its owner's private line. Neither transfer is a derived canonical evolution from the historical radiator. Both spend the deposit once, and neither adds a second source during the subsequent free run. [Reconstruction](thermal.json) · [Transfer code](thermal.py)

| Same budget on each chart | Pilots turning early per chart | Absent at 12 | Absent at 16 | Waveform change, 256 to 512 |
|---|---:|---:|---:|---:|
| Bulk momenta | 59–101 | 1,173–1,413 | 1,152–1,397 | 0.37–0.54% |
| Concentrated private lines | 4,760–5,811 | 3,255–3,979 | 2,690–3,314 | 52.5–53.6% |

At 512 steps the totals were 512 versus 31,880 early turns. Of the latter, only 119 were outside the directly loaded set. That is evidence of direct overload in this diagnostic. These data do not demonstrate a propagating failure front. Concentrated counts totalled 31,881, 31,864 and 31,880 across the three resolutions, yet the identities of 894–1,115 incomplete links per chart changed on the last refinement. The two attempted hot reversals of this preparation missed 7 and 11 chamber states. Both bulk reversals agreed within $2.5\times10^{-9}$. At 512 steps the largest sampled relative energy residuals were $2.76\times10^{-6}$ in the bulk and $5.37\times10^{-5}$ on the lines. Treat the concentrated trials as aggregate stress indicators. A converged trajectory-level phase boundary remains open.

A follow-up superposed the same clean pulse on each preparation, including the measured cross energy, and subtracted the corresponding hot-only history. The initial three readings gave 1.4–4.7% prediction error. The twelve-reading incremental responses changed by 93–148% on refinement. **None of these twelve hot pulse comparisons is numerically resolved.** [Hot subtraction](bath_pulse.json)

### What stays invisible?

Equal endpoint phases do not imply zero force on the endpoints. On the six frozen charts we found 166–210 independent modes with exact endpoint-force cancellation. Each chart has 61,276–62,218 internal stages. Only 0.183–0.384% of the mapped emitter energy projected into them. Each isolated seed had zero such projection. A deliberately balanced four-path cycle on 159 gave exactly zero visible signal with pilots fixed. When motion was restored all four pilots turned early, no others did, and the visible signal became nonzero. The late projection was sensitive to resolution and could draw work from pilots. No asymptotic retained fraction follows. [Mode histories](dark.json)

## A path can carry magnetic information with a second register

On 159 we used the actual clean pilot positions at integer readings to rotate a separate charged gauge state between 29,705 direct edges and 91,227 private legs. The [routing identity](DERIVATION.md#readout-of-charge-and-magnetic-circulation) includes the raw-edge correction to the electric displacement and the conjugate correction when the angle changes. Omitting the former produced an absolute divergence error of 0.0121. Including it reduced the sampled maximum to $3.39\times10^{-21}$ at nonzero peak charge 0.1875. In a separate arbitrary-state differential check the canonical one-form residual was $1.02\times10^{-19}$ with the mechanical correction and $9.82\times10^{-5}$ without it.

Every one of 180,740 static face curls was recovered within $8.48\times10^{-21}$ throughout, with final error $1.70\times10^{-21}$. In the evolving control, recovery was within $5.08\times10^{-19}$ of the unchanged gauge evolution at the **same time**. Reading only the direct edge gave up to 64.33% relative error. The loop difference by itself is blind halfway through the rotation. Both encoded coordinates and the background path are required. This is a reversible encoding check. The neutral bank has yet to supply that extra gauge pair or to evolve it jointly with the mechanical pilot. [Full readout](magnet.json)

## What would change the conclusion?

The central new result is finite localization of the paired signal under one strong defect on four additional networks. The experiment supplies a prepared background, directional ports, the hand mechanism, a permanent private route, fixed background susceptibility and the extra bank variables. It covers one service interval. The stock comparison is a sequence of preparations. It does not show that the apparatus can assemble its own internal modes, pay for all their couplings, lose its residual heat and operate indefinitely.

The next test should leave the emitter energy in live emitter coordinates, couple them locally to the periodic bank and let the return times evolve without a separate energy transfer. Compare paired pulse responses in successive service intervals, outside the same four-hop region and across all sites. Require energy closure, the stock interval, step and reverse agreement alongside the original cold and signal criteria. Determine whether the same local phase information that controls export can reduce the deep fluctuation. No resolved magnetic triplet or continuum derivation follows from these calculations.

## Audit trail and reproduction

The tests were staged. Follow-ups inherit knowledge from earlier stages. The linked commits record when each decision was fixed.

| Scope | Recorded decision |
|---|---|
| Cluster, live feedback, matched controls, gauge and thermal accounting | [Initial protocol](https://github.com/ryangrvr/TestingGRUT/commit/11cf3531f87243bd840f309c150cc768803fef25) |
| Exactly silent modes | [Projection and cycle](https://github.com/ryangrvr/TestingGRUT/commit/a637cb40416d3d27cd46b8369a18f8eb38c24bb4) |
| Local growth eligibility | [Two-neighbor condition](https://github.com/ryangrvr/TestingGRUT/commit/a157eb30999f9d296a12a338bf51b1a49190c36d) |
| Discrete inertia and joint gate | [Eight histories](https://github.com/ryangrvr/TestingGRUT/commit/e83dddfb2d89890f3f03a5ff4e85f8af0e0331c1) |
| Frequency and launch phase | [Thermal comparison](https://github.com/ryangrvr/TestingGRUT/commit/51bf0e11b37aad65eb218e8e7db18aa2a11f42e1) |
| Test outside the seed neighborhood | [Four different histories](https://github.com/ryangrvr/TestingGRUT/commit/0ae5f4e166d1a79e258c0deb1fc40f687ac3d3ce) |
| Periodic channels | [Two endpoint streams](https://github.com/ryangrvr/TestingGRUT/commit/d25d1a877a4003fbf681d23db1a354ae8bcb4ba4) |

From this directory use `python verify.py` for the archived checks. For regeneration, run `bash replay.sh /absolute/empty/scratch`. An optional second absolute path to a finished [parent replay](../impedance_matched_return/replay.sh) allows reuse of its return histories. Use separate scratch directories. Allow several GB and substantial CPU time for the 8,192-step comparisons. The script tests numerical assertions and compares every JSON output byte for byte. The figure is regenerated separately.

The recorded environment used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and g++ 14.2.0 with single-threaded BLAS. Different compilers, extended precision or sparse libraries can change the last digits and hot gate decisions. The comparisons here are internal replications. After generating the data we rebuilt the inputs for 159 and 166 and checked the field, occupation, pilot, log and energy files byte for byte for the clean 159 pulse, share-funded 166 pulse and concentrated 159 load at 256 steps. The complete new campaign was executed in stages. A second independent end-to-end reproduction is outstanding.
