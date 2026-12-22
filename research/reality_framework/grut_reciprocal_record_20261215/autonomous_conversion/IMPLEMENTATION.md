# Implementation choices, fixed before the runs

22 December 2026. Parent [f4c2e6a](https://github.com/ryangrvr/TestingGRUT/commit/f4c2e6ad), which holds the specifications and code for this test without results. The four specifications, the solvers and [forecast.json](forecast.json) are unchanged. This page and the files named below were committed before any scored history was run here. The specifications themselves say which earlier results their author had seen: the 32-step strength scan, the blocked gates, the six-size service runs, and the first events to time 24 on the fastest hands. So the thermal and finite-stock parts repeat known outcomes on a second machine. The transfer test on charts 163 to 168 has no recorded outcome.

## Inputs

Charts 162 to 169 were regrown from their seeds with the committed growth, routing and capacity functions. The regrown record equals [capacity_inputs.json](../collective_backreaction/capacity_inputs.json) in every field, including the stream hashes. The prepared charts 169 and 162 equal the parent [scores.json](../phase_organized_cooling/scores.json) entries. `transfer.py forecast` reproduces `forecast.json` byte for byte. The machine has Python 3.13.18, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and g++ 13.3.0, against Python 3.12.16 and g++ 14.2.0 for the parent.

## New code

- `transit.cpp` and `transit.py` implement [TRANSIT.md](TRANSIT.md), which had no code. The section sits between the ramp and the upper aperture. The coupling acts only there. A rejected upper return crosses the section again in both directions. As in the parent, a neighbouring link can serve as a witness only while its pilot is in the upper waiting chamber, so a pilot on the section is not a witness. The work is split into the first descent, ascents and later descents.
- The code was checked on chart 163 at strength $2^{-7}$, which is not a scored transit setting. A run to time 40 reversed to $2\times10^{-14}$ in the angles and $3\times10^{-13}$ in the contact times. The energy residual fell from $3.5\times10^{-5}$ to $7.0\times10^{-6}$ when the step was halved. Pilots behind a shut gate produced exactly zero heat.
- `extra.py` launches arms that the specifications name and the committed drivers omit: the no-load limit, blocked gates, and the stretched pulse with finite spins.
- `score.py` applies the gates.

## Readings of the text

1. Net transport efficiency is the relative energy at depth below 21 divided by the signed work done on the relative sector, at time 900. It must exceed 70% on both charts. The depth-12 value is reported without a threshold.
2. "A signed current must agree with the energy balance" has no tolerance in the text. We require the integrated current across depth 21 to match the exterior energy within 1%, the tolerance used elsewhere for refinement.
3. The 70% figure is scored separately against net transfer and against gross closure work, $1/2$ per completed trip. The heat claim passes only when service, transport, current balance and the gross-work figure all pass at the refined step on both charts.
4. Excess conversion effect is the remote vector difference of live and cold receiver output divided by the cold norm. It must be below 0.05% in all windows. The 0.100% gate is also shown separately for both pulses.
5. Windows are the two launches, two pulses and two charts at 96 steps. The 1% refinement gate covers core and remote readings, 48 against 96 steps, and 32- against 64-step heat for late launches.
6. A finite stock qualifies on a chart only with five trips on every link, no turn, no upper miss, largest $B$ at most $1/14$, and both pulses inside the excess, remote and 10% core gates. It must do so on both charts. The finite pulses use one step size, 48. The value $2/35$ and the 0.015% harmonic figure are diagnostics.
7. The transit setting is chosen by the stated rule at 32 steps and time 960, then scored at 64 steps at times 900 and 960.
8. The local dispersion check kicks the deepest admitted pair, lowest index first, with the sign of the coupling. It reports when less than half of the energy remains on the pair and within two and four raw steps.

No threshold will be changed after this commit. A code error found later will be corrected in a separate commit and described.

## Correction after the first launch

The transfer run stopped on chart 164 before computing a history. The parent constructor requires a three-leg pilot within four sites of the origin and stores it as a seed for an older experiment. Chart 164 has none; its nearest is 5.8 sites away. The seed is not read by any calculation in this test. [timing_open.py](timing_open.py) builds the same solver from a scratch copy with only that condition removed. Outputs already written for the other charts are kept and compared byte for byte with the new build. This was committed before any contact on charts 163 to 168 was read or scored.

Two further steps needed care. `pulse.py` defines the reference for the stretched pulse but its main block never calls it, so the function was called directly. It confirms the parent's standard reference bit for bit before writing the stretched one. `check_contacts.py` and `baseline.py` are extra checks. The first was written before the transfer score was read and its sample was then extended to every contact. The second was written after the score. Neither affects a gate. `score.py` and its thresholds are unchanged since [e344aa5](https://github.com/ryangrvr/TestingGRUT/commit/e344aa50).
