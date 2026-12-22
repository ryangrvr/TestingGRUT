# Autonomous conversion: results

22 December 2026. This reports the test frozen in [f4c2e6a](https://github.com/ryangrvr/TestingGRUT/commit/f4c2e6ad). The question was whether a grown network can turn the work of repairing itself into heat that leaves its core, on schedule and without disturbing a signal, and whether a finite quantum supply can pay for it. The scorer, the transit control and our readings of the text were [fixed](IMPLEMENTATION.md) in [e344aa5](https://github.com/ryangrvr/TestingGRUT/commit/e344aa50), before any scored run here. These are computer experiments on the model. They are not measurements of nature.

## Outcome

| Test | Gate | Result |
|---|---|---|
| Heat from repair | Full service, over 70% of transferred heat leaves the core, and exported heat at least 70% of gross repair work | **Fails.** Service and transport pass at the weakest coupling. The gross-work part misses by eight orders of magnitude and cannot be met on the available energy |
| Signal | Conversion changes the distant signal by under 0.05% | **Passes** in all eight windows, largest change 0.00018% |
| Finite stock, $s=256$ to 8192 | Five trips per link, no missed gate, signal kept | **Fails at every size** |
| First rejection, two original charts | Precision and recall at least 80% on each | **Passes**, 15 of 15 with no false call. This repeats a known result |
| First rejection, six further charts | Pooled precision and recall at least 80%, all contacts resolved | **Passes**, 95.7% and 92.4% |
| Transit control | Is the heat tied to repair passages? | Only about a quarter as much heat appears when the coupling acts during passages alone |

The heat mechanism as specified does not cool the network with its own repair work. The effective timing law does predict which pilots first miss their gate on histories where that had not been computed.

## 1. Heat

All strengths moved heat outward. Only $2^{-16}$ kept the repair schedule on both charts. Values are for charts 169 and 162 at time 900.

| Strength | Heat made | Leaves depth 21 | Exported heat over gross repair work | Pilots with a missed gate |
|---|---:|---:|---:|---:|
| $2^{-8}$ | 5.02, 4.98 | 82.2%, 82.6% | $4.3\times10^{-4}$, $4.2\times10^{-4}$ | 889, 908 |
| $2^{-12}$ | 0.0312, 0.0310 | 80.4%, 80.1% | $2.1\times10^{-6}$, $2.0\times10^{-6}$ | 19, 19 |
| $2^{-16}$, refined | $1.254\times10^{-4}$, $1.225\times10^{-4}$ | 79.8%, 79.7% | $8.3\times10^{-9}$, $8.0\times10^{-9}$ | 0, 0 |

- Repair itself is conservative. A pilot spends one half on the way down and gets it back on the way up. What it can give away is its initial reserve of $1/16$. The 24,000 trips on chart 169 do gross work of 12,000, and the total reserve is 94, or 0.78% of that. So 70% of gross work was never available in this design. At $2^{-16}$ the exported heat is about one millionth of the reserve.
- With every gate held shut, so that no repair happens, the same coupling makes 91% and 97% as much heat. Work done while pilots simply wait accounts for 85% of the heat in the ordinary run. The heat is mostly a tax on waiting pilots.
- About half the heat passes depth 12. The integrated current agrees with the energy balance to 0.006%, and the ledger closes to 0.002% of the heat, four times better than at the coarser step. Short reversals return to the start within $2\times10^{-13}$. The symmetric control made no heat, and the uncoupled run reproduces the parent's 24,000 and 24,531 trips.

## 2. Signal

With the strongest passing coupling, turning conversion on changes the distant receiver by at most $1.8\times10^{-6}$ of its value, over both charts, both pulse lengths and both launch times. The worst core error is 7.8% against a 10% gate. Halving the step changes readings by at most 0.13%. The largest $B$ is $7.1\times10^{-6}$, far below either warning.

This pass is weak evidence. The coupling that passes hardly converts anything, so there is little to disturb. The moving bank itself still differs from a stationary one by 0.23% to 0.40% at distant sites. Against the independent gauge prediction the distant error is 2.3% to 2.4% for the standard pulse and 10.6% to 10.8% for the stretched one, with or without conversion.

## 3. Finite stock

Each path now carries its own evolving quantum state of $s$ units per stage. Its ground energy costs the pilot a little speed on each ramp. The delay is $0.0012$ of a hand period per ramp on a three-leg path at $s=8192$. The gate is open for $1/36$ of a period on either side, so late departures miss it.

| $s$ | Pilots with a missed gate, 169 and 162 | Early turns | Largest $B$ | Distant signal change, standard pulse |
|---:|---:|---:|---:|---:|
| 256 | 1505, 1536 (all) | 1139, 1165 | 0.328, 0.289 | 1.5%, 1.6% |
| 512 | 1505, 1536 (all) | 15, 25 | 0.160, 0.158 | 2.0%, 2.0% |
| 1024 | 1461, 1480 | 0, 0 | 0.064, 0.068 | 2.0%, 1.9% |
| 2048 | 1352, 1377 | 0, 0 | 0.037, 0.041 | 1.4%, 1.0% |
| 4096 | 1205, 1244 | 0, 0 | 0.017, 0.020 | 1.0%, 0.6% |
| 8192 | 973, 1015 | 0, 0 | 0.010, 0.011 | 0.6%, 0.3% |

Early turns stop from $s=1024$ and $B$ stays under $1/14$ there, so the ramps survive. The gate schedule does not. No tested size qualifies, and we do not extrapolate to one that would. The model evolves each path separately and omits entanglement between paths, so it does not set a minimum for other quantum versions. The largest energy drift in these runs is 0.018, at $s=4096$, against a ground-energy cost of 2.0. A finer run with twice the states and half the step gives the same misses to time 24 at $s=256$, and 53 and 65 against 53 and 63 at $s=8192$.

> **Correction, 22 December 2026.** The counts in this table after the first trips carry a numerical error. Six spin levels put the first spin gap 2% too high, so the ripple left by one ramp met the next with the wrong phase. With the full spin space, 869 three-leg pilots on chart 169 miss a gate at $s=8192$, about 890 with five-leg paths, against 973 above. The comparison at early times, section 4 and the verdict are unaffected. See [the next test](../closed_escapement/REPORT.md).

## 4. Predicting the first missed gate

The rule uses a pilot's stored departure phase and the ground energy of its path. It has no fitted number. The calls were committed on 21 December, and no earlier run of this simulation on charts 163 to 168 is recorded.

| Chart | Three-leg pilots | Called | Rejected | Correct calls | Precision | Recall |
|---:|---:|---:|---:|---:|---:|---:|
| 163 | 904 | 39 | 41 | 37 | 94.9% | 90.2% |
| 164 | 300 | 13 | 14 | 12 | 92.3% | 85.7% |
| 165 | 1463 | 64 | 65 | 63 | 98.4% | 96.9% |
| 166 | 1058 | 51 | 54 | 49 | 96.1% | 90.7% |
| 167 | 1444 | 69 | 68 | 64 | 92.8% | 94.1% |
| 168 | 467 | 17 | 20 | 17 | 100% | 85.0% |
| **All** | **5636** | **253** | **262** | **242** | **95.7%** | **92.4%** |

Every contact was resolved, and 64 steps give the same matrix as 128. Five-leg paths were scored separately and are weaker: 10 correct of 17 calls, with 11 real rejections. Those paths can lack the square witness that the rule assumes.

We tried to break this result in two ways.

- **Another integrator.** [check_contacts.py](check_contacts.py) follows each pilot and its spin state with an adaptive method that shares no stepping code or tables with the solver. It agrees on all 5,636 three-leg contacts. It differs on 6 of 170 five-leg contacts, all where a neighbour blocked the lower gate, which this check leaves out.
- **Simpler rules.** With the same number of calls, picking the pilots closest to a gate edge gives 51% precision and 50% recall. Picking the latest departures gives 52% and 50%. This comparison was made [after the score](baseline.py).

What it shows is limited. A short formula reproduces the first event of our own detailed simulation on new networks from the same growth rule. It concerns the first encounter only, and it is not a prediction about an experiment.

## 5. Transit control

An extra flat section carries the coupling, so waiting pilots feel nothing. With the gates shut the heat is exactly zero. At $2^{-16}$ the heat to time 900 is $2.85\times10^{-5}$ and $3.08\times10^{-5}$, about a quarter of the original amount, and 77% to 79% of it leaves depth 21. Most of that work, 65%, is done just after an ascent.

The extra track takes time. At 900 one pilot on each chart has made four trips instead of five, and the same is true with the coupling off. The strict combined service flag is therefore false. At 960 every pilot has five trips and no gate is missed. The strength $2^{-12}$ again causes a few misses. The section also changes the distant signal by 0.7% for the standard pulse and 0.4% for the stretched one, with or without the coupling. That is above the 0.1% gate relative to the original device.

Heat spreads before a pilot leaves again. A kicked pair keeps under half of its energy after 5 to 7 time units, while the shortest wait in an unmissed schedule is 50.

## 6. Dispersive control

The two fixed families differ in the order-six coefficient by $\eta=60.61197808698499$, or $0.0287872$ after normalization. The separate coefficients are $-283.754$ and $-223.142$ in the stated logarithm convention. Direct and lagged evaluations converge to them within $6\times10^{-7}$. At zero midpoint the lag ratio grows from 1.0004 at $H\Delta=0.25$ to 2.861 at 4.

Away from zero midpoint the ratio depends on how the family is extended. At midpoint $U=\pm1/256$ and $H\Delta=4$, two extensions with the same zero-midpoint slice give 2.861 and either 2.459 or 3.369, depending on the sign of $U$. The construction does not select one. A measurement of the lag response at a second, nonzero midpoint would be needed.

## What this changes

1. Repair cannot be the energy source in this design, because the cycle returns what it spends. A sustained version needs a supply with its own ledger and a stated end.
2. The binding limit for a finite supply is timing. A pilot keeps no correction for a small, steady delay.
3. The first-miss law can be used to state failures in advance on new networks of this kind.

The foundational B/C verdict, the count of confirmed novel predictions, which is zero, and the open gravity bridge are unchanged.

## Files

[scores.json](scores.json) has every arm and verdict. [transfer.json](transfer.json), [delay.json](delay.json), [check_contacts.json](check_contacts.json) and [baseline.json](baseline.json) hold the contact tests, [spin.json](spin.json) the spin blocks and [dispersion.json](dispersion.json) section 6. `python verify.py .` rebuilds the contact matrices from pilot identities and checks the stated results. [replay.sh](replay.sh) lists the full calculation; we ran its steps in parallel instead of through that script, so an end-to-end run of it and an outside replication are both outstanding.
