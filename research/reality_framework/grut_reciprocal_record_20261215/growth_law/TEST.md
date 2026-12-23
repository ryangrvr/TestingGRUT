# Does the growth of these worlds become ordinary as they get larger?

23 December 2026. A new charter. Written, committed and pushed before the scored run.

## Question

[A world written once, with a fair lottery](../inside_clock/REPORT.md), settles and keeps pace. Between 1,000 and 8,000 cells its duration grew as a power of the number of cells that is above one third. An ordinary three-dimensional spacetime has duration N^(1/3) and space N^(2/3).

**At a fixed price of sites, does the power fall toward one third as worlds get larger, or has it stopped above it?**

"Three-dimensional" here means the volume of spacetime. The cells give two dimensions of space plus time. Three dimensions of space need four-dimensional cells and are not part of this test. Neither are the link clock or an arrow of time.

This does not reopen the gate that failed last time. A pass here does not erase that failure.

## Design

- **Rule:** the fair lot, with every piece written once.
- **Prices:** a = −4 and a = −2. Both are scored, and both must pass. They are the two prices that missed the growth gates before. A scan in development, at 2,000 and 8,000 cells, also tried 0, −3, −6 and −8. Some looked closer to one third. They were not chosen for that reason.
- **Sizes:** a small window of 500, 1,000 and 2,000 cells, and a large window of 8,000, 16,000 and 32,000.
- **Starts:** at each size one world is aimed to start too short and one too long, by about 15 to 25% of the duration expected. Each is first stretched to a chosen duration and then fed to full size. Settling is counted from there: 40,000 sweeps at 32,000 cells, followed by 100,000 that are scored. Where each run really began is recorded.
- **Duration** is counted in rounds, the unit that the world can count for itself. One round is one turn for each open wall, on average.

The power in each window is a straight line through the logarithms, weighted by the errors. The error at each size is the larger of two: the one from the number of independent readings, and half the difference between the two starts.

## The rule for the verdict

Let e be the power less one third. Write e₁ for the small window and e₂ for the large one.

- **Falls:** the power drops by more than two standard errors, at least half of the excess is gone (e₂ ≤ e₁/2), and it has not overshot (e₂ ≥ −0.05).
- **Stopped:** otherwise, if e₂ is above zero by more than two standard errors.
- **Undecided:** anything else.
- **Too rough:** if the error of the large window is above 0.015, no verdict is given.

A power that is flat and above one third is a failure of the ordinary-growth claim. It is not a call for still larger worlds.

## Can this rule tell the answers apart?

Worked out before the run, with the errors expected from development ([numbers](power.json)):

| If the truth were | Verdict "falls" | Verdict "stopped" |
|---|---|---|
| One third with a fixed offset, a = −4 | 93% | 7% |
| One third with a fixed offset, a = −2 | 99.9% | 0.1% |
| A steady power of 0.385 | 0.1% | 99.9% |
| A steady power of 0.40 | 0% | 100% |
| Falls until 2,000 cells, then stops at 0.385 | 6% | 94% |

The rule was also tried where the answer is known. With two-dimensional cells the limit is one half, and duration can be sampled exactly. At the same sizes the power goes from 0.552 to 0.514, and the rule says that it falls.

## Gates

1. The engine matches brute-force counts, in 4 ratios.
2. Settled at a = −4: short and long starts agree within 8% at all six sizes.
3. Settled at a = −2: the same.
4. At a = −4 the verdict is "falls".
5. At a = −2 the verdict is "falls".

**Recorded and not scored:** the power for the middle distance in both windows. It was 0.24 to 0.27 before, too slow for three dimensions. Volume can look three-dimensional while distances do not, so this is reported next to the verdict whatever it is. Also recorded are the power for space, duration counted in steps of writing, and two fits to all six sizes: one third with an offset, and one steady power.

## What I have already seen

In development and in earlier tests, durations up to 16,000 cells at these prices. At a = −4 they fit 1.53·N^(1/3) − 2.8 up to 8,000 cells, which is why "falls" is plausible. **No duration at 32,000 cells has been looked at.** The two answers differ there by about 4%, and the run is sized for an error of about 1%.

## Faults found and fixed before the freeze

- Some long starts were impossible. A thread needs about 12 open walls, so a small world cannot be stretched far.
- One setting made the world shrink to 5 cells after it was stretched and grow again. Both starts would then have been the same start, and would have agreed for the wrong reason.
- A run that never reached its start would have gone unnoticed. It now fails.

## Decision

- **Gate 1 fails:** nothing else counts.
- **Gate 2 or 3 fails:** the verdict at that price is not counted, for or against.
- **Gates 4 and 5 pass:** the duration and space of these worlds approach the volume growth of ordinary three-dimensional spacetime, at two prices. For the link-only network, the shared clock is then struck from the [ledger](../no_outside_mirror/LEDGER.md), and the premise that every order of writing counts takes its place. If the middle distance is still too slow, that is said in the same sentence.
- **Either verdict is "stopped":** the claim that these worlds grow like ordinary spacetime is withdrawn for good at these prices. The clock stays on the ledger.
- **One falls and one is undecided, or both are undecided:** nothing is claimed and nothing changes.
- **Either way** the B/C verdict stands.

Seeds are new, from 27124401.
