# Does the pull of counting ways keep up as space grows? Asked again, from both sides

24 December 2026. A new charter. Written, committed and pushed before the scored run.

## Question

Spaces that can be built in more ways, one cell at a time, lie farther across than typical spaces with the same counts. That is a candidate for what holds space in shape. Ordinary space pulls away from typical space as it grows. **Does the pull of counting ways keep up?**

[The last test](../size/REPORT.md) asked this and could not answer. It was scored as "falls behind", but its runs remembered how they had begun. The question is the same here, and so is the rule. What is new is a sampler that forgets, and starts from both sides that have to meet.

## The new sampler

A past could only be changed from its surface before. To rewrite its oldest part, everything above had to be peeled off first, and that hardly ever happened.

[The new sampler](past.cpp) also changes the past **in place, deep inside**. It replaces a few neighbouring cells by the others that fill the same place, and lets two neighbours trade who was written first. These moves come from the sampler that rewrote whole histories in [an earlier test](../holding/REPORT.md). Every piece is still written once, and every past still counts once. Only the way of moving is new.

What was shown before this charter was frozen:

- **It gives the right answer where that is known.** It matches the exact count of every past of up to six cells, 91 kinds of 91, also when the inside moves do nearly all the work and with a price of sites on.
- **It agrees with the old moves where those settle.** At 120 cells the mean distance is the same within 0.1 points. At 474 cells the past was first settled with all moves. Then the old moves went on alone for ten minutes in four runs. The lead stayed where it was, at 4.0 ± 0.1.
- **It forgets.** At 448 cells far starts begin 18 to 23 points above typical space. They meet the near ones at once, near 3.5 points, and stay there. The old sampler had left one such run near 11 for two million sweeps.
- An earlier idea, letting the past shrink back to its first cell and grow again, also worked in principle. It was far too slow for large spaces, and I dropped it.

## Design

Four sizes, each about twice the one before. The largest is new.

| Cells and sites | Past, in cells for each cell of space | Runs | Sweeps to settle, to read |
|---|---|---|---|
| **448 and 80** | 5 | 8 | 15,000 and 45,000 |
| **963 and 160** | 5 | 8 | 15,000 and 35,000 |
| **2,010 and 320** | 5 | 8 | 15,000 and 35,000 |
| **4,144 and 640** | 5 | 8 | 20,000 and 30,000 |
| 448 and 80 | 2.5 | 8 | 10,000 and 40,000 |
| 963 and 160 | 2.5 | 8 | 10,000 and 30,000 |
| 2,010 and 320 | 2.5 | 8 | 10,000 and 30,000 |
| 4,144 and 640 | 2.5 | 6 | 20,000 and 30,000 |
| 448 and 80 | 10 | 8 | 8,000 and 32,000 |
| 963 and 160 | 10 | 8 | 10,000 and 30,000 |

Half the runs in each row are **near starts**, grown quickly from the first cell. The others are **far starts**. There busy sites are made less likely while space grows, which drives space and the whole past below it much too far across. Then that is switched off for good.

**Each space turns up as often as there are ways to build it.** The price of sites is off and writing once is on. No price is tried, there is no lottery, and nothing about the arrow of time is part of this.

**Longer pasts are the control.** The past grows in proportion to space, at 5 cells for each cell. Beside that stand pasts half as long at every size, and twice as long at the two smaller ones.

Leads are in points: 100 times the logarithm of our distance over the typical one. A point is close to one percent. Errors come from the scatter between independent runs. Typical spaces are started from the smallest space and from ordinary ones. Ordinary space comes from 200 random spheres at each size.

## Gates

1. The sampler matches [the exact count](../ways/exact.py) of every past of up to six cells, with mostly surface moves, with mostly inside moves, and with a price of sites. Each frequency agrees within five standard errors or 2%.
2. The old moves agree. At 120 cells, from their own start, within half a point. At 474 cells, going on alone from a settled past, within 1 point.
3. **The two sides meet.** Every far start is held farther across than ordinary space, and at every size and length far and near runs end within 1.5 points of each other.
4. Nothing drifts. At every size and length the later half of the reading is within 1 point of the earlier half.
5. Typical spaces from both sides agree within 1 point.
6. There is something to keep up with: ordinary space gains at least 10 points on typical space between the smallest size and the largest.

If any of these fails, the verdict is "not decided". That includes the case that the two sides do not meet.

## The rule

It is the rule of [the last charter](../size/TEST.md), word for word in its limits, now between 448 and 4,144 cells.

**1. Does it keep up?** Take the points our spaces gain as a share of the points ordinary space gains. A share of 1 is keeping up.

| Answer | When |
|---|---|
| **Falls behind** | The share is below 1 by three errors in the least favourable reading, where all of the smallest lead is taken away and none of the largest. The last doubling must also fall short by three errors |
| **Falls behind, and would even if both halves of a history pulled** | The same, and still short by two errors after multiplying our lead by 2.5. The count covers one half of a history |
| **Keeps up** | The share is at least 0.8 and within two errors of 1 or above it, with an error of at most 0.15, and every lead has levelled off |
| **Not yet known** | The same, but a lead is still falling |
| **Unclear** | Anything else |

**2. Does the lead grow at all?**

| Answer | When |
|---|---|
| **Not yet known** | Any lead is still falling as pasts get longer. A lead has levelled off if it falls by less than 1 point when the past gets twice as long, by two errors. This is asked in all six comparisons |
| **Grows** | All have levelled off, and the largest lead is more than 1 point above the smallest, by three errors |
| **Does not grow** | All have levelled off, and it is less than 1 point above, by two errors |
| **Unclear** | Anything else |

**How often the rule would say so** ([numbers](power.json)), with runs that stray as in the pilots:

| Lead at 448 and at 4,144 cells | Keeps up? | Grows? |
|---|---|---|
| 3.5 and 3.5, levelled off | Falls behind, even with both halves 100% | Does not grow 99% |
| 3.5 and 5, levelled off | Falls behind, even with both halves 100% | Unclear 55%, grows 45% |
| 3.5 and 8, levelled off | Falls behind, even with both halves 100% | Grows 99% |
| 3.5 and 8, still falling by 0.4 | Falls behind, even with both halves 100% | Grows 66%, not yet known 34% |
| 3.5 and 14, levelled off | Falls behind 100% | Grows 99% |
| 3.5 and 20, levelled off | Falls behind 100% | Grows 99% |
| 3.5 and 31.2, levelled off | Keeps up 97%, unclear 2% | Grows 99% |
| 3.5 and 31.2, still falling by 0.8 | Not yet known 98%, unclear 2% | Not yet known 100% |

Here a lead of 31.2 is what keeping up exactly would take, because ordinary space gains about 27.7 points between these sizes.

## What I have already seen

- **Leads at 448 cells**, from this sampler: near 3.5, and about the same with pasts from 2.5 to 20 cells for each cell of space (3.8, 3.3, 3.6 and 3.7).
- **At the larger sizes I have not looked at any lead from this sampler.** In the pilots I had it print only the gap between far and near runs, and how each run drifts. So this test is blind at 963, 2,010 and 4,144 cells, but for the last test, which put 2,010 cells between about 7 and 19 points.
- In those pilots the far runs met the near ones within 1,000 sweeps at 963 and 2,010 cells. At 4,144 cells it took about 6,000, from 52 points apart, and then they stayed within a point. In a shorter pilot there, from other seeds, they were still 3 points apart after 8,000 sweeps. I settle for 20,000.
- **Two earlier numbers look wrong.** At 474 cells this sampler gives 3.7 ± 0.1 from both sides. The [ways test](../ways/REPORT.md) had 2.9, and the last report said that 2.8 held from both sides. The old moves, started from the new sampler's settled state, do not go down to it. So the old runs had most likely not quite settled either, and their leads are about a point too low. That spaces with more ways lie farther across is not in doubt. I will correct both reports along with this one.
- In the last two tests leads kept falling as pasts got longer. At 448 cells that is gone now, so it was probably the same fault.
- What I expect: falls behind.

## Decision

- **"Falls behind" rules out counting ways alone as a route to ordinary distances**, as far as 4,144 cells can show. Then the rule needs something it does not have.
- **"Keeps up" keeps the candidate alive.** It enters no gate of the [ledger](../no_outside_mirror/LEDGER.md) and removes no line, because the lead would still be too small at the sizes that can be run.
- **If the two sides do not meet, nothing is decided.**
- No price is tried. The B/C verdict stands, with zero confirmed novel predictions.

## Limits, known in advance

- One half of a history, and not the whole. The factor 2.5 comes from two measurements with the old sampler, which made the half look smaller than it is. So it is generous.
- Four sizes and a factor of 9 in cells. A pull that only wakes up in much larger spaces would be missed.
- The counts of space are held by hand. A world without a price of sites does not hold a space this large by itself.

Seeds are new, from 27129000.
