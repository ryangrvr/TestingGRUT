# Is there a range of prices at which these worlds are ordinary?

23 December 2026. A new charter. Written, committed and pushed before the scored run.

## Question

[Worlds of four-dimensional cells](../four_dimensions/REPORT.md) have three dimensions of space plus time. At a price of sites of −8 they settled. Their volume grew nearly as ordinary spacetime does, and their distances did not.

**Is there a range of prices at which such worlds settle into one extended body whose volume and middle distance both grow as in ordinary spacetime?**

A single price that makes both come out right is a tuned point. A range, fixed before the run, is evidence that the rule makes such worlds. This charter is built so that the two cannot be confused.

## What counts as a range

**Three prices, −6.5, −5.5 and −4.5, and all three must pass.** They span a width of 2.

The rule that chose them looks at no growth number. The middle one is halfway between the two prices of the last charter, −8 and −3. The others lie one step to each side.

If only one or two pass and another clearly fails, the verdict is "a point, not a range", and nothing is claimed.

## What counts as ordinary

Ordinary spacetime with three dimensions of space has duration N^(1/4), space N^(3/4) and middle distance N^(1/4). At each price:

- **Volume.** Over the last two doublings, from 4,000 to 16,000 cells, the powers of duration and of space are within 0.025 of 1/4 and 3/4, with errors of at most 0.02.
- **Distance.** The power of the middle distance is within 0.025 of 1/4 over the last two doublings, **and** over the last doubling alone, with an error of at most 0.015.
- **No slipping.** That power is not still falling. It is compared between the last doubling and the first, and between the last and the second. A drop of more than two standard errors in either is enough to deny a pass.

**Three answers, not two.** Each of volume and distance is "yes", "no" or "unclear". "No" needs more than three standard errors, outside the tolerance or falling. What lies between is unclear. So noise cannot pass for a "no".

| Verdict | When |
|---|---|
| **A range** | All three prices settle, are one body, and are ordinary in volume and distance |
| **No range** | They settle, at least one is clearly not ordinary, and none passes |
| **A point, not a range** | They settle, at least one passes, and at least one is clearly not ordinary |
| **Undecided** | They settle, and nothing above applies |
| **Not decided** | Some price does not settle |

## Can this rule tell the answers apart?

Worked out before the run, with the noise seen in development at the new prices ([numbers](power.json)). Each row supposes that all three prices are of the same kind.

| If the truth were | A range | A point | No range | Undecided |
|---|---|---|---|---|
| Ordinary, exactly | 71% | 3% | 0% | 26% |
| Ordinary, with a fixed length of +1.5 added to every distance | 0% | 0% | 100% | 0% |
| Volume ordinary, distances with a steady power of 0.21 | 0% | 0% | 100% | 0% |
| Volume ordinary, distances slipping as at a = −8 | 0% | 0% | 100% | 0% |
| Volume ordinary, distances passing 0.25 on the way down: 0.27, 0.25, 0.23 | 0% | 6% | 94% | 1% |
| Everything as at a = −8: duration 0.278, distances slipping | 0% | 0% | 100% | 0% |
| Distances ordinary, duration 0.30 | 0% | 5% | 94% | 1% |

**The second row is a weakness.** A world that is ordinary at large size but carries a fixed offset would be turned down here. So "no range" means "not ordinary at these sizes". It does not mean "never ordinary".

## Design

- **Rule and sizes** as in the last charter: every piece written once, a fair lottery, and 2,000, 4,000, 8,000 and 16,000 cells.
- **Starts:** one short and one long at every size. Where each really began is recorded. A run that never reaches its start fails.
- **Length:** from 30,000 sweeps to settle at 2,000 cells to 200,000 at 16,000. Then 120,000 to 200,000 are scored, three to five times as many as in the last charter.
- **Equal size.** Every reading is carried to the target number of cells before anything is compared.

- **Engine:** the same, with one slow search replaced by a table it already kept. Before and after, the output is identical to the last digit in four test runs.

## A fault found before the freeze

The first draft of this charter could not have worked. It kept the run lengths of the last one. At the new prices durations wander more, and the error of a power would have been about 0.03, more than the tolerance. An ordinary world would often have failed by chance. I found this from the size of the noise alone, without looking at a duration or a distance. Longer runs, more readings and the three answers came from it.

## Gates

1. The engine matches brute-force counts, in 4 ratios.
2. **All three prices settle.** At every size the starts begin at least 25% apart in duration and end within 10%.
3. All three are one extended body, by the coarse test of the last charter.
4. Volume is ordinary at all three.
5. The middle distance is ordinary, and not still falling, at all three.

**Recorded, and reported next to the middle distance:**

- the share of all sites that the busiest one is linked to,
- the dimension of space at one instant, by distance and by walking, at each size.

If the middle distance passes and these do not move toward ordinary values as worlds grow, the range is not evidence for ordinary space, and the report says so.

## What I have already seen

**The check on settling.** Before this was written I ran −5.5 and −4.5 at 8,000 cells from two starts each. The scripts printed only how far apart the starts were and how noisy the readings were, in percent. They ended 5.4% and 6.3% apart. So prices between the last two do settle at that size. −6.5 was not tried, and none was tried at 16,000 cells.

From the last charter I have seen everything at −3 and −8, and so I expect prices between them to fall between. Development runs at −4, −5 and −6 at 4,000 cells were printed on my screen while I was working on settling, with durations and distances. They did not choose the prices, but I have seen them. **No duration, size or distance at −6.5, −5.5 or −4.5 has been looked at.**

## Decision

- **Gate 1 fails:** nothing else counts.
- **Some price does not settle:** the range does not exist yet. No verdict on growth is given, at any price.
- **A range:** there is a width of 2 in the price over which worlds with three dimensions of space settle and grow as ordinary spacetime does, up to 16,000 cells. The first gate in the [ledger](../no_outside_mirror/LEDGER.md) is then *entered*. It is not passed, because the cells still supply the dimension.
- **No range:** the rule does not make ordinary worlds over this width of prices, at these sizes. If every price has distances that are too short or still falling, that is a result about the rule.
- **A point, or undecided:** nothing is claimed and nothing changes.
- **Whatever happens, I will not scan further prices to look for a point.**
- The clock stays on the ledger, and the B/C verdict stands, either way.

Nothing from the two-dimensional charters is used. Seeds are new, from 27124801.
