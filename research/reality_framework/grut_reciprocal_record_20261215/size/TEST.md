# Does the pull of counting ways keep up as space grows?

24 December 2026. A new charter. Written, committed and pushed before the scored run.

## Question

[The last test](../ways/REPORT.md) found that spaces which can be built in more ways, one cell at a time, are farther across than typical spaces with the same counts. That is a candidate for what holds space in shape, and it is too weak at the sizes tried.

Ordinary space pulls away from typical space as it grows. **Do spaces weighed by the ways to build them pull away as fast?** If they do not, counting ways alone cannot give ordinary distances, and the rule needs something it does not have.

## Design

Three sizes, each about twice the one before. The counts are those of ordinary spaces of 80, 160 and 320 sites, so all three kinds of space can be compared at the same counts.

| Cells and sites | Lead of ordinary space over typical, from trials on spaces that are not ours |
|---|---|
| 448 and 80 | 6.5 |
| 963 and 160 | 14.3 |
| 2,010 and 320 | 23.9 |

The lead is 100 times the logarithm of one distance over the other, and I call the unit a point. So between the smallest and the largest, ordinary space gains about 17 points on typical space. The question is how many our spaces gain.

**Each space turns up as often as there are ways to build it.** The price of sites is off and writing once is on. No price is tried, there is no lottery, and nothing about the arrow of time is part of this. The price of a cell only sets how long the past is, and that is steered by hand.

**The past grows in proportion to space.** It wanders between 2 and 6 cells for each cell of space, and the lead is read between 4 and 6.

**Longer pasts are the control.** In the last test the larger lead was still falling as pasts got longer. So at each size I compare pasts of 2 to 4 with pasts of 4 to 6, within each run. At the smallest size a second set of runs goes on to 12, and there I compare 4 to 6 with 9 to 12.

| Set | Runs | Sweeps to settle, to read |
|---|---|---|
| 448 cells | 8 | 1.0 and 2.4 million |
| 963 cells | 8 | 1.0 and 2.4 million |
| 2,010 cells | 8 | 0.8 and 2.2 million |
| 448 cells, longer pasts | 8 | 1.5 and 7.5 million |
| 474 cells, exactly as in the last test | 8 | 0.5 and 1.0 million |

Half the runs start from a space first grown twice too large. Errors come from the scatter between independent runs. Typical spaces come from four runs at each size, and ordinary ones from 200 random spheres.

**The sampler is new.** [It](ways.cpp) weighs the same pasts as the last one, but picks from a list of the cells that can be taken back instead of hunting for one. That makes it four to five times faster, which is what makes 2,010 cells possible. [The reading of distance](far.cpp) is also a faster version, and agrees with the old one.

## Gates

1. The sampler matches [the exact count](../ways/exact.py) of every past of up to six cells, with the price of sites off and on. Each frequency agrees within five standard errors or 2%.
2. It finds the last test's lead with the price off again, 2.9 at 474 cells, within 1 point.
3. Unlike starts agree within 2 points at every size, and at least six of eight runs reach pasts of the lengths that are read.
4. Typical spaces from unlike starts agree within 1 point.
5. There is something to keep up with: ordinary space gains at least 10 points on typical space between 448 and 2,010 cells.

If any of these fails, the verdict is "not decided".

## The rule

**1. Does it keep up?** Take the points our spaces gain between 448 and 2,010 cells, as a share of the points ordinary space gains. A share of 1 is keeping up.

| Answer | When |
|---|---|
| **Falls behind** | The share is below 1 by three errors in the least favourable reading, where longer pasts would take all of the smallest lead and none of the largest. The last doubling, from 963 to 2,010, must also fall short by three errors |
| **Falls behind, and would even if both halves of a history pulled** | The same, and still short by two errors after multiplying our lead by 2.5. The count covers one half of a history. Whole histories had 2.2 and 2.4 times the lead of one half in the last test |
| **Keeps up** | The share is at least 0.8 and within two errors of 1 or above it, with an error of at most 0.15, and every lead has levelled off |
| **Not yet known** | The same, but a lead is still falling |
| **Unclear** | Anything else |

A lead that is still falling can only come out smaller, so it cannot rescue "falls behind". It can spoil "keeps up", and there it counts as not yet known.

**2. Does the lead grow at all?**

| Answer | When |
|---|---|
| **Not yet known** | Any lead is still falling as pasts get longer. A lead has levelled off if it falls by less than 1 point, by two errors. This is asked at all three sizes and in the longer control, and at least six runs must show it |
| **Grows** | All have levelled off, and the largest lead is more than 1 point above the smallest, by three errors |
| **Does not grow** | All have levelled off, and it is less than 1 point above, by two errors |
| **Unclear** | Anything else |

**How often the rule would say so** ([numbers](power.json)), with runs that stray as in the pilots:

| Lead at 448 and at 2,010 cells | Keeps up? | Grows? |
|---|---|---|
| 3 and 5, levelled off | Falls behind, even with both halves: 100% | Grows 32%, unclear 60% |
| 3 and 9, levelled off | Falls behind: 100% | Grows 92% |
| 3 and 20.4, levelled off | Keeps up: 90% | Grows 92% |
| 3 and 5, still falling by 0.6 | Falls behind, even with both halves: 100% | Not yet known 99% |

**The first question will get a clear answer. The second may well not.**

## What I have already seen

- **I have a good idea of the answer to the first question, and that has to be said.** While checking the new reading of distance I saw the distances of a few pilot spaces, on other seeds. Next to the trials above they put the lead near 3 at 448 cells and near 5 at 2,010. That is far from keeping up. The limits in the rule were not fitted to this, but I cannot call the test blind. Fresh seeds and a mechanical score are what is left.
- The last test's whole histories, at a price of −8, went from 4.2 at 474 cells to 7.0 at 1,236. Ordinary space gained 11 points there. So whole histories with a price already fell behind.
- In the pilots distance fell by about 2 points as pasts went from 1 to 12 cells for each cell of space.
- The push that keeps the length of the past wandering does little to distance: 0.1 ± 0.1 points overall at 120 cells between a push and one 20 times weaker, and at most 0.3 at any length.
- What I expect: falls behind.

## Decision

- **"Falls behind" rules out counting ways alone as a route to ordinary distances**, as far as 2,010 cells can show. Then the rule needs something it does not have.
- **"Keeps up" keeps the candidate alive.** It enters no gate of the [ledger](../no_outside_mirror/LEDGER.md) and removes no line, because the lead would still be too small at the sizes that can be run.
- Either way the last test's verdict stands, and no price is tried.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits, known in advance

- One half of a history, and not the whole. The factor 2.5 is taken from two measurements and is not a derivation.
- Three sizes and a factor of 4.5 in cells. A pull that only wakes up in much larger spaces would be missed.
- The counts of space are held by hand. A world without a price of sites does not hold a space this large by itself.

Seeds are new, from 27127000.
