# Can the network lose heat and still carry a signal?

**The three original proposals fail together on chart 169.** Energy crosses the core boundary, but repeated returns break down. A new symmetric interaction protects quiet renewal on two charts. The moving network still changes the distant pulse by about twice the allowed amount in the first transfer. A fully decoupled heat channel trivially preserves the pulse. It cannot explain how a signal-bearing network cools itself.

[Mechanical derivation](MECHANICS.md) · [Scores](scores.json) · [Reproduction](REPLAY.md) · [Response and evidence matrix](MATRIX.md) · [TT cut](CUT.md) · [Photon comparator](COMPARATOR.md)

![Heat transfer and distant pulse tests](service.png)

## What was tested

The [parent](../collective_backreaction/REPORT.md) had eight whole-network withdrawal histories. Its one combined miss, chart 166, occurred during growth at 314 records. A switch temporarily removed 5 of 282 faces, 1.773% against the 1% ceiling. It restored them 2.34 clock units later. This happened before the pulse. [Trace](../collective_backreaction/growth_failure.json)

This experiment fixes each completed graph, then renews **every repaired link with both ends at depth 21 or greater**. The original exterior links remain available to the field. There is no ongoing growth. Chart 169 has 3,552 deep sites, 1,505 pilots and 3,060 internal stages, 66 hosted outside the deep set. Chart 162 has 3,706 deep sites, 1,536 pilots and 3,140 stages, 67 outside. Both have 65,536 sites. Their launch centers have depths 32 and 30. The first is the development sample. The second had prior growth and service results and was reserved for the new overlap comparison. These are two histories, with many correlated measurements in each.

Inject one half energy unit per deep site in opposite bank momenta at time zero. Follow each mechanical clock and count full trips through time 900. Nothing reloads the banks. A pilot must reach the lower chamber and return to the upper one five times. Repeated service under a **single deposit** tests persistence after loading. It does not establish a steady balance under continual renewal heating.

## 1. The excess noise was mostly in the middle of the graph spectrum

Regenerating 48 parent runs reproduced their archived aggregate outputs exactly. For each of 12 random-sign pairs the change was from squared emitter frequency $1+4\sin^2(\pi/8)$ to 7.25. We split the completed, unweighted graph Laplacian eigenvalues at 3 and 9 in the band $[0,12]$. These are spatial measures on the graph. They are independent of the mass taper and are only a proxy for squared wavenumber.

For the last four readings through time 224 the upper quarter supplied **−0.03% to 9.58%** of the increase in deep mean squared displacement. The middle supplied **85.43% to 156.82%**. These are changes in band powers divided by the total change. A negative low-band change allows another share above 100%. The 96-term check gave at most 9.62% in the upper band, against 192 terms in the main calculation. With the signed core-to-full cross measure the upper contribution was at most 2.86%. The unwindowed field after the shift had 96.12–98.51% of its displacement power in the middle.

Thus 0/12 support the proposed majority at the upper edge. Hard windowing mixes bands. These old radiator histories contain no moving pilots or private stages, so they supply no historical $B(t)$ or direct evidence of dark-mode trapping. Live roughness is measured below. [Method](spectrum.py) · [48 spectral records](spectrum.json)

## 2. The original coupling moves energy but disrupts service

All three arms use the same signs and deposit of 1,776 on 169. A uses independent relative oscillators and a host weight asymmetry of 1/8. B adds conservative nearest-neighbor alignment. C keeps B, grades the frequency with depth and reduces the asymmetry by $\sqrt5$. This changes two parameters together. No imposed phase gradient, damping or timed release is used.

| Arm, 96 steps per unit | Exterior energy / deposit | After net pilot debit and drift | Pilots turned early | Five trips | Full trips in total | Peak sampled $B$ |
|---|---:|---:|---:|---:|---:|---:|
| A | 98.60% | 63.91% | 1,505 | 0 | 461 | 10.50 |
| B | 101.14% | 66.15% | 1,504 | 0 | 774 | 11.46 |
| C | 101.12% | 66.31% | 1,505 | 0 | 1,257 | 11.76 |
| Each unloaded control | — | — | 0 | 1,505 | 24,000 | below $10^{-28}$ |

Pilots supplied 616–622 units. That accounts for the possibility of exterior totals above the deposit. Finite-site energy accounting uses half of each boundary spring and includes the emitter energy only once. At the finer step, conserved total bank momentum deviated by less than $1.4\times10^{-12}$, maximum energy residual was below 0.0068% of the deposit and no cell exhausted its half-unit margin. Mean phase order over the last 100 readings was 0.011, 0.016 and 0.022. This gives little evidence for global synchronization. Mean line roughness in the same interval was 0.52–0.56, well above the first-descent warning.

**Numerical failure matters.** At 48 steps A, B and C completed 437, 788 and 1,269 trips. One pilot in C met the five-trip count. The reverse runs disagreed on 174, 171 and 146 chamber assignments, while the unloaded A run recovered every chamber to continuous error below $1.75\times10^{-11}$. The detailed hot paths and their pulse errors are unresolved. The large failure of repeated service is common to both steps. Even the unloaded probes at 96 steps missed the 10% worst-reading requirement in all three arms. Adding the emitter to the visible host already changes the medium before any heating.

## 3. A protected solution and its price

The new symmetric proposal lets internal angles move without changing the host output at fixed center. It introduces a relative-angle coupling on all original permanent edges and uses unused cells throughout the exterior. Heat travels in that sector. On the unperturbed solution the signal remains exactly quiet and the mechanical force from the field vanishes. This is an invariant preparation established by the equations. It is not a claim that an arbitrary configuration relaxes into it.

| Chart | Heat beyond depth 21 | Beyond depth 12 | Minimum full trips | Total trips | Final internal phase RMS |
|---|---:|---:|---:|---:|---:|
| 169 | 83.26% | 56.09% | 5 | 24,000 | 0.4003 |
| 162 | 83.80% | 56.85% | 5 | 24,531 | 0.3976 |

Fractions use time 900 and 128 steps per time unit for the reduced thermal equation. The 64-step depth-21 values were 83.21% and 83.78%. The relative energy residual stays below 0.0034% at 128 steps. Both pilot resolutions agree on the counts. On 169 every integer position agrees exactly with the unloaded simulator. The full unforced branches have zero measured signal. The terminal RMS uses the chord distance $|e^{i\psi}-1|$ in the core. A visibly quiet record and a cold internal bank are different tests. A residual near 0.4 cannot establish internal cooling to the earlier 0.000005 standard. The old test used a different field.

## 4. Probe what the quiet solution hides

The same smooth source as the parent drives the first five units of each branch. Twelve readings follow. Subtract the paired undriven field from the driven one. Let $S$ be this difference, $C$ the matched unloaded pulse and $D$ the previous stationary gauge prediction at the inherited amplitude. Report pooled and worst-time core norms $\|S-D\|/\|S\|$ and the remote change $\|S-C\|/\|C\|$. Remote means at least four hops from the launch center on the completed graph. It includes 65,473 sites and about 94% of the squared cold signal. It includes other heated sites. The previous single-defect study used distances from the seeded edge.

| Interaction on 169 | First remote change | Launch at 864 | Interpretation |
|---|---:|---:|---|
| Opposite rotations | 32.92% | 8.25% | Quiet torque cancels, stiffness changes. Both waveforms fail refinement |
| Same preparation with 1% imbalance | 75.36% | — | Background alone is 80% of the cold signal norm. Unresolved |
| Independent heat | 0 | 0 | Exact decoupling control |
| Mismatch-dependent split | 0.653% | 0.240% | Core remains within 10%, remote changes exceed 0.1% |
| Same split, 1/10 drive | 0.652% | 0.238% | The effect persists in weak response |
| Transfer overlap | 0.211% | 0 | No transfer in the second window |

These are 96-step pulse comparisons using a 64-step thermal history. The symmetric split was also evolved **continuously** on 169 after the first launch. Both resolutions completed 24,000 trips with all 1,505 pilots meeting the five-trip criterion and no early turn or upper miss. The fine run had about 84% of the initial deposit outside the core in relative-angle energy. Its sampled peak $B$ reached 0.0003394 versus 0.00000913 at the coarser step. This discrepancy precludes claiming a converged roughness plateau. The measured fine source work was 0.100009 and final total energy error after removing it was 0.07328 on a background of 1,776. That error is small on the thermal scale but large next to the pulse. The continuous experiment tests mechanical counts. It cannot quantify the final signal energy precisely.

The **overlap** law couples heat to the service split only while both moving fractions are present. The zero late result called for an extra test. The original launch at 864 misses the ramps. Hundreds of links are in transfer around 853–856, so we added a launch at 849 and retained the original windows. [Decision before the added launches](ACTIVE.md)

| Launch | Chart | Core pooled | Worst core reading | Remote change | Last change in the remote difference vector |
|---|---:|---:|---:|---:|---:|
| 0 | 169 | 3.116% | 7.876% | 0.20975% | 0.476% |
| 0 | 162 | 2.852% | 6.491% | 0.20258% | 0.438% |
| 849 | 169 | 3.099% | 7.764% | 0.11127% | 1.808% |
| 849 | 162 | 2.835% | 6.498% | 0.12942% | 1.307% |

Early readings use 768 steps, active late readings 384, each compared to half that resolution. The last column uses the difference itself as denominator. The full response changes by less than 0.01% in these last comparisons. The early failure is resolved on both charts. The late rows use a fixed 64-step thermal history and are sensitive to its resolution. Using the 32-step history gave 0.0752% and 0.0882% with 96-step probes. Repeating with a 128-step history and 192-step probes gave 0.1002% and 0.0872%. At the same 192-step probe setting changing just the saved thermal history from 64 to 128 steps changed the difference vector by 96% and 116% of its finer norm. **Late classification is unresolved.** None of these comparisons establishes the joint gate.

The [line calculation](MECHANICS.md#why-exact-static-matching-can-miss-a-finite-frequency-pulse) explains why static matching leaves a frequency-dependent error. It does not set a numerical floor for the distant observable. No additional coupling was chosen to bring the score below threshold.

## 5. Magnetic memory and finite occupation

A separate, charged test field was encoded on seven sampled mechanical histories at every integer reading. The two charts have 180,773 and 180,741 faces. Of those, 4,835 and 4,960 touch moving lines. The other curls are unchanged by construction. With the direct and private coordinates retained, the maximum absolute circulation error was $8.48\times10^{-21}$ and the maximum divergence error $6.78\times10^{-21}$ or less. Dropping the compensating current or using only the direct edge produced errors above 0.001. This is a reversible readout of a fixed independent field. The Maxwell field, its energy and its mechanical force have yet to be included in one dynamics. [Encoding](gauge.py) · [Checks](gauge.json)

The two-mode doublet provides a sharp resource test. In a clamped three-leg line with two quantum stages, the ground-state work cost for full withdrawal is 0.06267089 at $N=311$ quanta per stage and 0.06246979 at $N=312$, bracketing the pilot budget $1/16$. Both calculations kept the full spin bases. The former excludes that isolated ground-state withdrawal. The latter only removes the energy obstruction. The original threshold $1/14$ is a necessary roughness condition for early reversal on the first descent of the original law. It is not a guarantee of reversal at a particular occupation.

The 0.015% harmonic impulse test is much more demanding. All four comparisons first passed on the powers-of-two sweep at $N=131{,}072$. In a refined scan the worst errors at 87,295 and 87,296 were 0.0150000185% and 0.0149998467%. Both projection sizes 176 and 224 agree on the side of the crossing. **The smallest passing occupation tested is 87,296 per stage**, or $s=43{,}648$ under the chosen normalization. This is a local numerical crossing. We have no monotonicity theorem or evidence the original half-cell stock supplies this many quanta. The benchmark is an impulse on one or two clamped internal stages, with a prepared two-mode Hamiltonian. [Sweep](doublet.json) · [Full-basis and bracket checks](boundary.json) · [Refined crossing](crossing.json)

## Decision

Keep the causal, conservation and static results at their recorded scope. The three original arms fail. The new symmetric channel can transport a single heat deposit and support repeated mechanical service. Its nontrivial coupling still fails the distant pulse target. The joint gate for a cooled interior was unmet. No new three-resonance or gravitational-gap result is claimed.

The next discriminating experiment should start from the actual work left by a completed repair. Measure conversion from that work into the relative mode without loading it by hand, then score successive deposits and signed outward flux on the same trajectory. Use an independent receiver without paired background subtraction. The current quiet manifold alone cannot explain the transfer into that manifold.
