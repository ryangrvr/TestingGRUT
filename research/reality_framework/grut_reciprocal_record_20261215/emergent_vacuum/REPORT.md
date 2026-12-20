# Where the grown network behaves like a wave medium

20 December 2026 · [Working Theory](../../../../books/GRUT_WORKING_THEORY.md) · [Derivations](DERIVATION.md) · [Parent comparison](../micro_to_mobile_continuum/REPORT.md)

**The new result is a conditional local prediction.** On six additional charts the distance to incomplete coordination predicted which receivers could reproduce an ordered magnetic response. Every sampled antinode at depth 12 or more passed the short waveform comparison. Every sampled antinode at depth 21 or more passed both that comparison and a separate test of whether two exact cosines suffice. The coverage of both tests over the largest two samples was 22.9%. No tested grown sample established a common band of narrow plane waves.

The result relies on an added repair rule, a chosen hopping amplitude, supplied directional ports and a prepared medium. The original switches cannot perform the repair. All observations below are numerical experiments within the candidate. The local tests show how an ordered response can appear in some regions of a finite graph. They leave its prevalence in the large-volume limit open.

![Measured open spectra, central response, success by depth and total coverage](result.png)

## 1. The measurements that changed the conclusion

The first [vacuum protocol](PROTOCOL.md) and [arrival supplement](FRONT.md) used the same two terminal supports as the parent, seeds 1554724 and 5576292. They were open, with 4,096 and 32,768 sites, ten carriers per bank, no active redirects and respectively 1,020 and 8,985 additional circulation records. In the mobile extension the site occupancy is a continuous mean and the record shear is held fixed. We compared the raw histories, a driven two-route repair, open cubes of equal site count, and later a different driven repair with renewed qualification. All amplitudes and times use the parent normalization.

| Measurement | Outcome | What it establishes |
|---|---|---|
| Plane-wave concentration over both volumes | Failed on every arm, including open cubes | The original detector is sensitive to boundaries even on an ideal grid |
| Predicted carrier field after two-route repair | 4 of 6 below 10% error, required 5 | Better on all six, insufficient on its own test |
| Same transfer after renewed qualification | 8 of 8, then 8 of 8 further samples | Reproduced a finite relation between two independent readings |
| Magnetic response at the origin | 8 of 8 passed both decisions | A short local reading detects a contribution beyond an exact doublet |
| Same readout throughout those charts | 3,752 of 65,665 antinodes passed both | The origin was unusually well coordinated |
| Prospectively selected depths in six further charts | 35,318 of 35,318 at depth ≥12 passed time, 9,583 of 9,583 at depth ≥21 passed both | A conditional spatial prediction survived a fourfold volume change |

The sites on a chart share the same growth history, field and pulse. The last row represents **six histories**, with nested site subsets. Treating every receiver as an independent experiment would grossly overstate confidence.

## 2. What can actually heal

At rest a clock toggle exchanges two endpoints and transfers the matching flux to an intact side. It cannot erase a receipt, add a missing port or turn a long comparison into a new square. Using the parent quiet rates for one million extra service units with freshly initialized clocks, the two supports saw 50 and 424 flips. Both ended with zero active redirects. No additional comparison disappeared. A transported test circulation reached maximum Gauss residual $1.12\times10^{-15}$ or less. Using uncorrected flux gave errors up to 4.94. The circulation was a passive test of the jump map. This experiment does not evolve energetic wave packets through those events. [Switch code](rest.cpp) · [Controls](controls.json)

We introduced two distinct post-growth interactions.

* **Two routes.** Two intact, edge-disjoint three-step routes around a missing positive bond must name the same free partner. Add all qualified links simultaneously and repeat until no more qualify. Neighbor lookup uses the signed ports. No global address search is used for these decisions.
* **Renewed ballot.** Allow one intact three-step route to name the partner. In each of eight rounds require a fresh five-of-eighteen vote at the original individual probability 0.36376186. A failed qualification can return on the next round. Use separate random numbers from the growth history. This reverses the original rule that made a rejection permanent.

In either case, activate all squares that close and initialize the newly available gauge pairs to zero at rest. Old electric flux is extended by zero, so the Gauss vector is unchanged even between individual additions. A new link closes at least one independent cycle. An old ring is retired only when signed integer row elimination proves its circulation is a linear combination over the rationals of square rows within one hop of its vertices. Linear dependence preserves the rank of the measurements. Discarding redundant terms **changes their energy**. The two effects of adding bonds and changing stiffness have not been separated here.

| Support of 32,768 sites | Links | Squares | Extra rings | Missing nearest bonds between present sites | Six neighbors |
|---|---:|---:|---:|---:|---:|
| Original | 78,611 | 44,815 | 8,985 | 14,722 | 10,752 |
| Two routes | 92,555 | 87,394 | 1 | 778 | 28,860 |
| Renewed ballot | 93,333 | 88,573 | 0 | 0 | 29,394 |
| Open cube | 95,232 | 92,256 | 0 | 0 | 27,000 |

No new sites were introduced. The two selected ballot charts eventually connected all available neighboring pairs. Absent vertices and the external edge of the sample remain. A count of missing links at each site, centered by the sample mean, gave normalized correlation 0.176 at one hop in the original large chart and 0.309 after two-route repair. Both first fell below $1/e$ at lag one. The ballot arm had zero variance for this measure on the two selected charts, so its correlation length is undefined. A large drop in the number of defects does not imply a monotonically shorter correlation length. [Supports](supports.json) · [Renewed supports](new_supports.json)

**Cost.** The first eight fresh large ballot runs added 14,658 to 15,074 links each, with 311,922 to 321,948 individual draws. Each new bond costs $2f^2=50/81$ of neutral hopping energy at the held initial state, before the readjustment of the holding bias and other work. The ledgers count link variables, rounds, successful one-way traversals during route search and candidate square checks. These are partial costs. Synchronous updates, storage, unpriced traversal time, new gauge pairs and resetting the holding fields are supplied. Growth still adds sites using external stock. These are externally enabled changes of Hamiltonian and preparation. A closed autonomous annealing mechanism remains an open problem.

## 3. Why the vacuum spectrum was broad

The measured structure function is the normalized electric impulse spectral measure of $V=C^T{\rm diag}(1/(U\mathbf1))C$. For each k project a y or z plane impulse onto $\ker G^T$, normalize each real phase separately, and combine them with equal weights. Drop the identically zero phase at the axial cutoff. The projected constant field at k = 0 vanishes on this open chart. Use the first positive scalar Laplacian scale as one diagnostic, then the grid $m\pi/N^{1/3}$ through $\pi$, plus k = 1. These are source labels. The graph has no translation quantum number.

The stored arrays contain 416 polarization-specific measurements across the four arms and two sizes. Each row gives the median, central 68% half span, peak, half width, fraction within 10% of the median, periodic overlap and a histogram of bin width 0.02. The displayed peak uses Gaussian smoothing of width 0.02 on a finer 0.002 grid. Half width is half the connected width at half maximum. The comparison at 192 and 384 Krylov steps is stored with the scores.

| At k = 1, large chart | Median y / z | Mass within 10% of own median, y / z |
|---|---:|---:|
| Raw | 0.605 / 0.592 | 14.5% / 14.3% |
| Two routes | 0.955 / 0.956 | 70.2% / 70.3% |
| New ballot | 0.956 / 0.956 | 71.1% / 70.9% |
| Open cube | 0.948 / 0.948 | 84.7% / 84.7% |

We required three consecutive grid points at or below k = 1 with at least 80% mass in each polarization and medians within 5%, on both volumes. The large open cube had only one passing point. At the three lowest grid k on the raw large graph, the y peak-to-half-width ratios were 1.94, 1.74 and 1.07. On the two-route chart they were 3.11, 3.37 and 5.25. These finite, multimode envelopes do not establish a Rayleigh exponent, a scattering lifetime or an Ioffe–Regel mobility edge.

**Boundary control.** On an open cube of side L an xy face sine with factors $\sin[m\pi(x+1)/L]\sin[\pi(y+1)/L]$, constant in z, gives a transverse electric eigenvector by the adjoint curl. Its squared frequency is $4\sin^2(m\pi/(2L))+4\sin^2(\pi/(2L))$. All 46 cases gave residual below $10^{-11}$. The original plane profile mixes these boundary modes. On the irregular chart there is further evidence of weakly extended low modes. Among the first 20 eigenvectors of $V+1.25GG^T$ on the raw large graph, all 20 were transverse and eight had participation below 1% of bonds. On the two-route graph eight of the first 20 were transverse and none of those eight were that concentrated. We removed longitudinal vectors by checking $G^T$. The first transverse frequency changed from 0.03343 to 0.14087, compared with 0.13878 on the open cube. This is a low-mode sample. A density of localized states in a thermodynamic gap has not been measured. [Spectra](scan.json) · [Second repair scan](ballot_scan.json) · [Low eigenvectors](soft.json)

## 4. What travels

We used the Chapter 12 arrival definition with a specific resource and receiver. The readout is excess positive quadratic energy in a signed axial cap, divided by injected energy. This is a classical operational proxy for a distinguishable signal. It is not a quantum trace distance. We compared a compact adjoint-curl electric pulse averaged over three orientations and a neutral phase pulse with the same radial bell. The generator uses only the incidence, circulation and material data. Coordinates recovered from the receipts locate the source and receivers.

The first crossings were measured over radii 5 to 7 or 5 to 14, for thresholds 1% and 0.1%. A directional speed requires all radii. We fit time versus radius with a free intercept, invert its slope and average complete directions. The maximum change of RMS radius after halving the step was below 0.004 bond for the original three arms. A separate lower-frequency preparation applied $(1-KM/(24 c^2))^{60}$ to the pulse, with $c=1$ or $c_*$ from the microscopic generators. Over 97.9% of its spectral mass was below angular frequency $c$ on every arm. The filter is an extended preparation with small initial tails, which were subtracted from the cap readings. It does not give a strict front bound.

| Large support, 1% threshold | Gauge speed | Carrier speed | Ratio | Complete directions, gauge / carrier |
|---|---:|---:|---:|---:|
| Original compact | — | 0.02554 on two directions | — | 0 / 2 |
| Two routes compact | 0.75072 | 0.03448 | 0.04592 | 6 / 6 |
| Ballot compact | 0.75299 | 0.03453 | 0.04586 | 6 / 6 |
| Open cube compact | 0.75010 | 0.03445 | 0.04592 | 6 / 6 |
| Original filtered | — | 0.02686 | — | 0 / 6 |
| Two routes filtered | 0.88313 | 0.03944 | 0.04465 | 6 / 6 |
| Ballot filtered | 0.88520 | 0.03955 | 0.04468 | 6 / 6 |

No complete direction does not imply no signal. The raw compact electric pulse reached 11 of 60 individual caps at 1% and 25 at 0.1%. Its RMS radius over times 3 to 12 fit square-root growth better than linear, with residuals 0.00363 versus 0.0352. After two-route repair the order reversed, with 0.234 versus 0.0431. The corresponding compact gauge directional range divided by mean decreased from 1.21% over the nearer five radii to 0.96% over the farther five. Some boundary influence is possible even in these early windows. At the 0.1% threshold the filtered ballot gauge speed reached 1.069. Arrival slopes depend on preparation and threshold. These comparisons support nearly isotropic, approximately ballistic transport in a finite interior after repair. They cannot define a universal limiting speed or a diffusion exponent. [Compact pulses](fronts.json) · [Filtered pulses](filtered.json)

## 5. A prediction from one probe to the other

The ordered value $c_*=0.04508005$ comes directly from the hopping Hessian. It differs from the earlier neutral curvature scale of 0.03413 because the earlier measurement used a finite, irregular support and a different preparation. The larger discrepancy with 0.70711 was already present in the chosen hopping dynamics on an ordered grid.

For a new measurement, launch the same site-anchored bell on the positive square of each orientation separately. Take half the sum of the three matched curls of the gauge response, called $D$. The measured gauge field predicts the neutral current divergence after a fixed change of clock,

$$
L p(t/c_*)\simeq D(t)-\frac{t}{960} D^{(3)}(t).
$$

The small correction is set by the known density gradient. [Derivation](DERIVATION.md) and [test code](transfer.py) give the operators. Scores divide the norm of the complete residual, over every site at times 1 through 12, by the norm of the measured scalar response. No speed or receiver was fitted on the scored data.

The [first reserved test](TRANSFER.md) on six other large growth successes required five errors below 10%. It failed at four. The largest error was 100.36%. Every repaired graph still beat its raw partner. On the outlying chart a degree-one site, vertex 260, lies at $(-1,0,1)$ within the formation region of the pulse. Its five absent links cannot be restored by the two-route rule. The initial mismatch alone was 49.9%. The new ballot repair brought this example to 0.605% integrated error. This was an exploratory revisit. Many edges changed, so this comparison cannot assign the full discrepancy to that single vertex. [Six results](transfer.json) · [Defect locations](defects.json)

The [next eight histories](BALLOT.md) were generated after freezing the revised rule. All eight passed, with median 0.533% and maximum 4.60%. On these same samples two routes gave median 8.88%, and the raw chart 149.58%. Omitting the correction on the ballot chart gave median 2.99%, and reversing it gave 5.92%. Only three of eight met the separate earlier growth criterion. On the following eight unfiltered histories the ballot rule again passed all eight transfers, median 0.555% and worst 1.63%. Six of those eight passed the earlier growth criterion. The computations use the complete terminal chart even when it once exceeded the allowed damaged-face fraction. [Paired trials](ballot.json) · [Second set](local.json)

## 6. Magnetic response at two levels of observation

**Whole sample.** No common vacuum window qualified. The agreed fallback at $k=\pi/4$ used independently measured vacuum medians for each polarization, the zero-field record squared moment $1+\sum_e4\sin^2(k(GX)_e/2)/N$, the static weak-field scale and the neutral curvature at this same k. These replace the vacuum diagonal frequencies in the parent fluid prediction while retaining its record coupling and material normalization. The radial live arm admits a predicted third mode. The orthogonal arm predicts a doublet in both cases. This is an off-band diagnostic, including on the new ballot arm. It cannot establish the requested transfer inside a confirmed band.

| Large sample | Radial fixed | Radial mobile | Orthogonal fixed | Orthogonal mobile |
|---|---:|---:|---:|---:|
| Original | 25.26% | 26.00% | 21.74% | 20.53% |
| Two routes | 56.64% | 55.37% | 55.51% | 54.74% |
| New ballot | 56.81% | 56.35% | 55.37% | 56.59% |
| Open cube | 49.74% | 50.16% | 46.15% | 46.22% |

Entries are fractions of the electric impulse within 0.05 of a predicted line. Every one of the 32 comparisons across both sizes missed the required 95%. The other gates were negligible negative mass, Wasserstein distance under 0.05 and aggregate residue error under 0.10. The hard-window mass moved by at most 2.67 percentage points between 384 and 768 Krylov steps across the first three arms. [Forecasts](forecast.json) · [Spectra](magnetic.json) · [Ballot forecasts](ballot_forecast.json) · [Ballot scores](ballot_magnetic.json)

**Ordered control.** With a periodic cubic background and the natural cell loading $B=\sqrt{\nu}$ the same microscopic matrices at $\pi/4$ give 0.580300 and 1.499679 in the clamped arm. Mobility gives radial frequencies 0.034019, 0.580315 and 1.499685. The slow line carries only 0.00325% of the electric weight. The orthogonal channel stays a doublet. The full invariant-chain calculation agreed with the analytic reduction to within $10^{-14}$ in frequency. The control isolates the microscopic law with the actual small hopping amplitude. It supplies the regular geometry.

**Interior readout.** Following the [local prediction](LOCAL.md), measure the electric constitutive response on one bond at an antinode of a square-curl excitation and compare with the ordered microscopic formula using the independently measured field b of each whole graph. The source is extended. It excites many sites simultaneously. This differs from both a point-to-point flight and the spectral weight of a whole probe. Test both polarizations at the same fixed origin.

On all eight charts the radial mobile-minus-fixed signal agreed with the ordered prediction, and the orthogonal change was very small. The largest relative error in the radial difference over times 1–6 was $2.46\times10^{-7}$ or less. The orthogonal difference norm was at most $9.25\times10^{-12}$ of the predicted radial difference norm. The absolute radial change in the first chart was about $9.56\times10^{-5}$ of the initial reading at time six. Step halving on that chart changed the traces by at most $1.06\times10^{-14}$. The later 7–12 comparison also passed on all eight, with relative error in the change rising as high as $2.81\times10^{-4}$. [Traces](local.json)

For each normalized detector, collect even time derivatives through order eight from the generator, $m_j=(-1)^j y^{(2j)}(0)$. The determinant of the matrix with entries $m_{i+j}$ for $0\le i,j\le2$ must vanish for two exact cosines. For the first chart the predicted radial mobile value was $8.87\times10^{-6}$. All eight central detectors passed the registered relative tolerances on this nonzero determinant and on all three small control values. The other arms' residuals are nonzero on irregular samples, and the derivatives were computed directly from the simulator. Estimation from experimental data would be a different measurement. The predicted slow periods were about **185 time units**, far longer than the 12-unit observation. The test is sensitive to the presence of an additional response. It cannot count the modes or demonstrate three resolved spectral lines.

## 7. Which receiver can see it?

Testing all antinodes with x divisible by four avoids dividing by a node of the input sinusoid. The denominators in [coverage](coverage.json) retain sites with absent detectors or vanishing initial reading. Of 65,665 such sites on the eight ballot samples, 60,367 could take both readings. Only 16,670 passed the waveform test and 3,752 passed both tests. The 80% coverage requirement failed on all eight. The companion original support had zero combined passes among 8,210 potential sites. This exposed a selection effect in the successful central readings.

Depth is a measurable property of the graph. It is the shortest occupied path to any site of degree below six. We chose the two distances from those first coverage charts, then [froze them](DEPTH.md) before generating six more growth histories. Each size used a pair of new streams. The two required conditional rates were 99% for the waveform at depth at least 12, and 95% for both tests at depth at least 21. All six met both rates. No receivers were excluded from the separate whole-sample calculation.

| Sites per chart | All antinodes | Waveform passed | Both passed | Waveform at ≥12 hops | Both at ≥21 hops |
|---:|---:|---:|---:|---:|---:|
| 32,768 | 16,429 | 25.53% | 6.20% | 2,733 / 2,733 | 158 / 158 |
| 65,536 | 32,902 | 35.33% | 13.03% | 8,636 / 8,636 | 1,533 / 1,533 |
| 131,072 | 65,614 | 45.34% | 22.92% | 23,949 / 23,949 | 7,892 / 7,892 |

The [scaling data](depth.json) include the full depth histograms. The two largest streams used 137,998,253 and 141,356,623 service units. The larger-volume protocol allowed 500 million, whereas both would exceed the earlier 100 million deadline. Their reported damage and load checks passed under the longer allowance.

An analytic [boundary estimate](DERIVATION.md) bounds deviations of the stationary radial record by a decaying exponential on square-only supports. In all six validation charts the record error at depth 21 was below $3.28\times10^{-7}$, compared with an upper bound below $5\times10^{-6}$. The operator equations then give a conditional local limit for any fixed observation interval. These results do not require an infinite-volume extrapolation. The selected numerical depths remain tied to the specified field, source, accuracy and observation times. The sufficient condition for concentrating the entire spectrum is stronger. With only eight independent ballot retries a residual probability of rejection remains. [Record checks](screen.json) · [Bulk bounds](bulk.json)

## 8. Is dilution stability just a small box?

At eightfold dilution the original large support has $k_J=0.472266$ under the previously calibrated homogeneous proposal. The ratio $k_J L/\pi$ is 4.81 for $L=N^{1/3}=32$ and 7.67–7.82 using the coordinate spans. A less arbitrary scale is the square root of the first positive scalar Laplacian eigenvalue, 0.084405. The proposed cutoff is 5.60 times that scale. Low spatial frequencies were available. This comparison alone does not assign a coupled magnetic eigenvector to a scalar Laplacian eigenvalue.

A direct counterfactual separates a second effect. Keep the finite graph, stationary field, bias, hopping current and total population constraint, and delete only the gradient contribution $\chi L$ to the number curvature. With zero magnetic variation, minimize in the remaining density at fixed radial record subject to zero total change. In the coordinates $(\sqrt\nu\,\delta r,\delta\nu)$ the resulting trial direction has Rayleigh value **−0.31514**. Restoring the gradient term on the same vector gives **+163.04**. Its density participation is about 1.02 sites. This is a localized instability of the modified model. It cannot be identified with a long-wave cosmological clump.

The full original curvature passed the relaxed-flux lower-bound test. On the two-route support tested at its own remeasured scale 1.08232, the homogeneous comparison had no open band at factor eight. At the original stronger field the unconstrained lower bound initially failed. Requiring fixed total population settles this instance. For the shifted lower matrix $H$ and normalized total-number direction $e$, the line spanned by $H^{-1}e$ is $H$-orthogonal to the allowed subspace. The numerical symmetric factorization found exactly one negative pivot and $e^T H^{-1}e=-1.31063$. The forbidden direction thus accounts for the negative inertia. The constrained lower matrix remained positive after subtracting $10^{-5}$ on the diagonal. This is a floating-point check with solve residual below $1.1\times10^{-11}$.

Finite size can still matter for the **microscopic** band. The ordered hopping comparator at the original applied field, including gradient pressure, predicts a cutoff only 0.09288 and a minimum periodic side about 67.65 bonds. The original and two-route scalar scales straddle this cutoff. A claim of stability in the thermodynamic limit would require a separate fixed-load calculation with the actual irregular coupled eigenmodes. [Ablation and cutoffs](pressure.json) · [Fixed-stock check](constraint.json)

## 9. Provenance and replay

The individual decisions precede their respective scoring runs. Later protocols use the earlier outcomes. The selected source, charts and acceptance rules were not all fixed in a single original registration.

| Frozen decision | GitHub snapshot |
|---|---|
| Original samples and spectral rules | [a0b7231](https://github.com/ryangrvr/TestingGRUT/commit/a0b7231d3262252e29d50bc7d4dd36317061b0f2) |
| Arrival rules after the first small cube readings | [2fd325c](https://github.com/ryangrvr/TestingGRUT/commit/2fd325cf6cde5f03eae84d56be9901bd94b8f11d) |
| Magnetic frequencies, residues and initial transfer protocol | [77e477e](https://github.com/ryangrvr/TestingGRUT/commit/77e477e48f40c7d241a7dc14e8de29e788b7763d) |
| Failed transfer and proposed fresh ballot | [84e9d4c](https://github.com/ryangrvr/TestingGRUT/commit/84e9d4c039b43db6cb24ad8d0753fb8307a98ce6) |
| Central detector and two-frequency null | [6b1fbc1](https://github.com/ryangrvr/TestingGRUT/commit/6b1fbc1e7904e22f77d522ee14efc1088da7d0d8) |
| Coverage after central successes | [2290d90](https://github.com/ryangrvr/TestingGRUT/commit/2290d90c4f87d152102485a7e2bfe5b1005634d4) |
| Depth cutoffs before three-size validation | [a8ec10f](https://github.com/ryangrvr/TestingGRUT/commit/a8ec10fe09d91e81bb6f02c81a9b0932776161f4) |
| Second repair magnetic forecast | [ff5ef5c](https://github.com/ryangrvr/TestingGRUT/commit/ff5ef5c8f4dfb1730184525e943c540be6f7fd5c) |

Use a checkout of the whole branch. The scripts import the parent and common-clock packets and regenerate the original streams. The local environment used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and g++ 14.2.0. From this directory run

~~~sh
python verify.py
bash replay.sh
~~~

The first command tests the archived results. The second rebuilds the supports, executes the comparisons in two stages and checks every array and the rendered figure. The same-environment second run matched all 22 numerical JSON files and the PNG byte for byte. This is a reproducibility check by the same implementation. Platform, sparse solver, floating-point, eigenspace basis and font changes can alter bytes. No external replication is claimed.

The most informative next comparison would make the ballot repair and the work of holding the medium compete for a conserved finite budget during growth. Test whether the fraction of receivers meeting the same depth and waveform criteria increases without extending the cost per site or choosing the receiver after the pulse.
