# A clock that nearly keeps time, and cannot pay for itself

22 December 2026. The test was [fixed](TEST.md) in commit `631223f7` before any motion was computed on the new charts, and [score.py](score.py) was run once on the finished files. Eighteen of nineteen gates passed. The nineteenth, on long runs, failed. The two demands carried over from the previous test failed, as stated in advance.

| Question | Result |
|---|---|
| Why does the finite clock slip? | The spins slow each ramp a little. Each trip is then a fresh risk of arriving after the gate shuts. A forecast from that rule matched the counts of late pilots within 12% at every time |
| Can the slip be removed? | **Mostly.** A lower chamber of the right computed length cuts the pilots that ever slip from 58% to 3.4%. Weak teeth on a recoiling hand bring that to 2.0% |
| Does it keep service? | **No.** Some pilots still slip on every chart, and they keep slipping at a steady rate |
| Can the hands pay for heat? | **No.** They supply about 2% of it. Once the pilots pay for noticeable heat, the clock fails |

Both added parts are supplied by hand. Nothing here shows that growth would produce them.

## 1. Keeping time

Three-leg pilots with at least one missed gate by time 900, $s=8192$. These paths are 98% of each core.

| Arm | Chart 170 | 172 | 173 | 175 | All | Gate |
|---|---:|---:|---:|---:|---:|---|
| paths | 1443 | 1456 | 1483 | 1468 | 5850 | |
| original | 872 | 859 | 834 | 824 | 57.9% | at least 45%, passed |
| matched chamber | 51 | 46 | 59 | 41 | 3.4% | at most 8%, passed |
| matched, with teeth | 40 | 30 | 30 | 19 | 2.0% | at most 4%, passed |
| teeth reversed | 402 | 415 | 383 | 418 | 27.7% | at least 15%, passed |
| teeth on a light hand | 504 | 539 | 533 | 546 | 36.3% | at least 20%, passed |
| chamber made for $s=4096$ | 678 | 659 | 694 | 680 | 46.3% | at least 25%, passed |

- **The cause is the ramp delay.** The matched chamber uses only the computed delay and ground energy of the spins. No number in it was fitted to a missed gate.
- **It has to be right.** The mismatched chamber is only 1.2% shorter, and with it nearly half of the pilots slip. This is a precise setting that something would have to supply.
- **The teeth lock the pilot to its hand.** Reversing their sign turns a small gain into a large loss.
- **The hand must be heavy.** With only its original $1/64$ of energy it is thrown about by its pilot. It works when it also holds its share of the formation energy left unspent at its site. That energy serves as a flywheel: over a whole run the hands gave up 0.03 of the 1,273 units available on chart 170.

The same parts, computed for smaller supplies, also work there. Three-leg pilots missed on charts 170 and 172:

| $s$ | original | matched | with teeth |
|---:|---:|---:|---:|
| 4096 | 1304, 1289 | 114, 112 | 48, 45 |
| 2048 | 1026, 1049 | 243, 247 | 65, 87 |

## 2. What failed

**The long run.** By time 2700 the teeth were to halve the misses of the matched chamber alone. They left 100 of 176 on chart 170 and 93 of 174 on chart 172, which is 57% and 53%. In a rougher calculation on a used chart the gain had looked larger, and the gate was set from that.

**What is left.** Each ramp leaves about half a percent of a path's spins excited. After the score we repeated the matched arm with spins that never leave their ground state ([ripple.py](ripple.py)). Then 27 pilots slip instead of 197, all in their first trips, and none after that. So the continuing loss is the ripple.

**Strict service.** No arm reached zero. With teeth, about ten more three-leg pilots per chart slip in every 300 time units, with no sign of stopping. With the matched chamber alone the rate rises from about 15 to 25. Some five-leg pilots slip as well, and on both charts of the full run at least one pilot completes no trip.

**Paying for repair.** At the strongest coupling the heat was $5\times10^{-4}$ of the gross repair work, against a target of 0.7. No better coupling can rescue this. The repair work of one run is about 11,600 units and all the unspent formation energy of the core is about 1,270, or 11%.

## 3. Heat

Machine solver, with matched chamber and teeth.

| Coupling | Three-leg pilots missed | Heat | Over gross repair work | Left the core | Paid by hands |
|---|---:|---:|---:|---:|---:|
| none | 27, 36 | 0 | | | |
| $2^{-12}$ | 25, 32 | 0.040, 0.028 | $3\times10^{-6}$ | 81%, 82% | see below |
| $2^{-10}$ | 153, 114 | 0.49, 0.37 | $4\times10^{-5}$ | 83%, 82% | 15%, 26% |
| $2^{-8}$ | 830, 804 | 4.8, 4.7 | $5\times10^{-4}$ | 83%, 81% | 2%, 2% |

At $2^{-12}$ the hands lose about as much as the heat, but they lose nearly the same with no heat at all, so little of it is payment. From there the heat grows by more than a hundred times and the hands' loss by two or three. Teeth weak enough not to throw pilots out are too weak to refuel them.

## 4. Two forecasts made in advance

**How many slip, and when.** Pooled over four charts, original arm:

| By time | 60 | 120 | 240 | 480 | 900 |
|---|---:|---:|---:|---:|---:|
| Forecast, fresh risk each trip | 379 | 633 | 1152 | 2082 | 3575 |
| Found | 396 | 695 | 1210 | 1866 | 3389 |
| Rival, delays add up | 1782 | 3319 | 5434 | 5829 | 5850 |

The rule gives counts. After the first trips it does not say which pilots.

**Which five-leg paths slip first.** On 484 five-leg paths of fourteen new charts, 41 missed their first return. The forecast named 40, and 39 were right (precision 97.5%, recall 95.1%). Leaving out the neighbours, as the previous test did, gives 32 of 41 with 9 false calls. A five-leg gate opens only if the paths around it are closed, so these failures depend on who is away at that moment.

## 5. Checks

- **Two solvers.** `batch.py` keeps every spin state of a three-leg path and `wheel.cpp` runs the whole core with 24 levels. They share only the spin matrices. All four main arms meet the same limits in both.
- **A third integrator.** [verify.py](verify.py) follows single pilots adaptively. It agrees with `batch.py` on 62 of 64, by name and time, half of them pilots that slipped. The other two are teeth-arm calls that `batch.py` itself reverses at twice the steps. Doubling the steps changes 8 of 1,443 outcomes in that arm and moves the count from 40 to 39.
- **Conservation.** With heat, every coordinate returns within $1.5\times10^{-9}$ after 60 units each way. The largest energy drift in any run is $1.6\times10^{-4}$.
- **Counts, not names, from the machine solver.** It places about as many late pilots as `batch.py` but often not the same ones.

## 6. Correction to the previous report

Its finite-stock table used six spin levels. Each ramp leaves a small ripple in the spins, and six levels put the ripple's frequency 2% off, so its effect on later trips was wrong. First trips and the first-contact forecasts are unaffected. At $s=8192$ on chart 169 it reported 973 pilots with a missed gate, and the better figure is about 890. That test's verdict, that no size keeps service, stands. A dated note has been added there.

## What this changes

1. The binding limit found last time, timing, is mostly a matter of one length. A finite supply a quarter as large now does better than the full one did before.
2. The remaining steady loss comes from the ripple each ramp leaves behind. Removing it needs a gentler ramp or a way to absorb the ripple, and an absorber would have to be paid for.
3. Repair cannot run on what formation left behind. A lasting version needs an outside supply, or a cycle that costs far less than half a unit per trip.
4. The chamber length is now the most exact thing the model asks for, and it is put in by hand. The open question is whether growth can set it.

The distant signal was not retested with the new chamber. Entanglement between paths is still left out. The foundational B/C verdict, the count of confirmed novel predictions, which is zero, and the open gravity bridge are unchanged. No outside group has repeated any of this.

## Files

[scores.json](scores.json) has every count and verdict, [forecast.json](forecast.json) the forecasts, [charts.json](charts.json) the seeds and hashes, [verify.json](verify.json) the third check, [ripple.json](ripple.json) the run without ripples, and [DEVELOPMENT.md](DEVELOPMENT.md) what was tried first and dropped. [replay.sh](replay.sh) lists the steps. We ran them one at a time, so an end-to-end run of that script is outstanding.
