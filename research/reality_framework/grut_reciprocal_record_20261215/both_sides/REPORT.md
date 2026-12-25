# Counting ways falls behind as space grows

25 December 2026. [Charter, fixed in advance](TEST.md) · [Scores](both_sides.json) · [Further readings after the score](after.json) · `bash replay.sh scratch`

## Result

**The verdict is "falls behind". The lead grows with size, but not nearly fast enough.** All six gates passed, and this time the two sides met at every size. The run was scored once.

By the charter, **this rules out counting ways alone as a route to ordinary distances**, as far as 4,144 cells can show.

| Cells of space | Our lead | From near starts | From far starts | Lead of ordinary space | How much of the way |
|---|---|---|---|---|---|
| 448 | **3.8 ± 0.1** | 3.7 | 3.8 | 6.8 | 55% |
| 963 | **6.3 ± 0.1** | 6.2 | 6.4 | 14.2 | 45% |
| 2,010 | **9.1 ± 0.2** | 9.3 | 8.9 | 23.6 | 39% |
| 4,144 | **11.3 ± 0.1** | 11.4 | 11.2 | 34.3 | 33% |

Leads are over typical space with the same counts, in points. A point is close to one percent. Every space turns up as often as there are ways to build it, one cell at a time, with no price of sites and no lottery.

**Our spaces gain about 2.5 points each time space doubles. Ordinary space gains 7, then 9, then 11.** So the gap widens with every doubling.

## Against the frozen rule

Between 448 and 4,144 cells ordinary space gains 27.5 points on typical space. Ours gain 7.5 ± 0.1.

| Reading | Share of what ordinary space gains | Needed for "falls behind" |
|---|---|---|
| As measured | 0.274 ± 0.005 | |
| Least favourable: all of the smallest lead taken away and none of the largest | 0.411 ± 0.003 | Below 1 by three errors |
| The last doubling alone | 0.205 ± 0.018 | Below 1 by three errors |

Doubling by doubling the share is 0.35, 0.30 and 0.21.

**The stronger answer was not given.** "And would even if both halves of a history pulled" needed 2.5 times the least favourable reading to stay below 1 with room to spare. That came to 1.04. With the measured share it would be 0.69, but that is not what the rule asks. So this test rules out one half of a history, the ways to build a space. It does not by itself rule out both halves pulling together. See [below](#whole-histories).

**The lead grows.** It has levelled off with the length of the past in all six comparisons. The largest change when the past got twice as long was a rise of 0.26 ± 0.18 points. The limit was a fall of 1.

| Gate | Result |
|---|---|
| 1. The sampler matches the exact count of all pasts up to six cells | Passed: 91 of 91, three times |
| 2. The old moves agree | Passed. At 474 cells to 0.03 points. **At 120 cells only just:** 0.48 apart, where the limit was 0.5. The old moves are the noisy side there, ± 0.19 against ± 0.03 |
| 3. The two sides meet | Passed: at most 0.36 points apart, limit 1.5. Far starts were held 13 to 67 points above typical space, always farther than ordinary space |
| 4. Nothing drifts | Passed: at most 0.25, limit 1 |
| 5. Typical spaces from both sides agree | Passed: at most 0.22, limit 1 |
| 6. Ordinary space gains at least 10 points | Passed: 27.5 |

## Checked after the score

Nothing here is part of the charter. It changes no gate and no verdict. The script is [after.py](after.py). I wrote it before I saw the score, and added one setting later, because the runs with a price of sites would not start without it.

**How fast distance grows.** If distance grows as a power of the number of cells, ordinary space needs one third.

| Power, from each size to the next | 448 to 963 | 963 to 2,010 | 2,010 to 4,144 |
|---|---|---|---|
| Ordinary space | 0.331 | 0.323 | 0.317 |
| **Ours** | **0.268** | **0.234** | **0.200** |
| Typical space | 0.234 | 0.196 | 0.169 |

Ours falls at every step, as typical space does. **Counting ways slows the crumpling and does not stop it.**

**Other code reads the same distances** in 144 of our spaces and 36 typical ones, to within 0.0001 points. All are closed and have the right counts.

**Busy sites.** In our spaces of 4,144 cells the busiest site touches 4.1% of all cells. In typical space it is 4.9%, and in ordinary space 1.2%. So the crowding that chance brings is still nearly all there.

**The leads of the ways test were too low.** I ran both of its spaces again with the new sampler, at the prices of sites it had. Each case has two near starts and two far ones, except 474 cells with the price off. There I took the four scored runs of gate 2, which are all near starts. At 448 cells, nearly the same space, the two sides met.

| Space | Lead as published | Lead now | The two sides apart |
|---|---|---|---|
| 474 cells, price of sites −8 | 1.9 ± 0.2 | **2.8 ± 0.2** | 0.1 |
| 474 cells, price off | 2.9 ± 0.2 | **3.8 ± 0.1** | near starts only |
| 712 cells, price of sites −5.5 | 2.8 ± 0.2 | **4.5 ± 0.2** | 0.7 |
| 712 cells, price off | 4.0 ± 0.2 | **5.2 ± 0.2** | 0.1 |
| 712 cells, price off, past twice as long | | **5.2 ± 0.2** | 0.1 |

- They were 0.9 to 1.7 points too low.
- "The lead falls as the past gets longer" is gone. It came from runs that had not settled.
- Its main answer stands, and is stronger: more ways goes with farther across.
- The price of sites is still not needed. By that test's own bands the share left without it is 1.35 ± 0.11 and 1.16 ± 0.08, which comes to "not needed".
- Its runs with rewriting allowed have not been done again. Their leads may be too low as well.

Both the [ways report](../ways/REPORT.md) and the [size report](../size/REPORT.md) now carry a dated correction. The size report said that 2.8 at 474 cells held from both sides. That was wrong.

## Whole histories

One past is one half of a history. A finished world also has to be taken down again, and that half may pull as well.

The factor of 2.5 in the rule allowed for that. It came from the old leads of one half, which were too low. With the corrected ones, whole histories have **1.5 ± 0.1 times** the lead of one half, at both sizes (4.2 against 2.8, and 6.7 against 4.5).

With 1.5 in place of 2.5, the least favourable reading comes to 0.62 and the measured one to 0.41. So **the two halves together would fall behind too**, if that factor holds in larger spaces. *Corrected later on 25 December:* it does not hold. [Whole histories in the same spaces](../repaired/REPORT.md#whole-histories-hold-space-better-than-one-half-of-a-history-does) have 1.5 times the lead at 448 cells, 1.7 times at 963 and 1.9 times at 2,010. With 2 in place of 1.5, the least favourable reading here comes to 0.82. That still falls behind, with much less to spare.

This was worked out after the score, and it is not the frozen answer. It agrees with whole histories measured directly, in the [size report](../size/REPORT.md): they kept 0.23 to 0.47 of the pace, up to about 1,300 cells.

## Blindness

At 448 cells I had seen leads from this sampler before the freeze, near 3.5. At the other three sizes I had seen only the gap between the two sides and the drift, and never a lead. I had written that I expected "falls behind".

## What this means for GRUT

- **Counting the ways to build a space is a real pull, and it is not enough.** Spaces with more ways lie farther across, more so in larger spaces. But each doubling leaves them further behind ordinary space.
- **The rule needs something it does not have.** The lottery was not what holds space, and now the ways alone are not enough either.
- No gate of the [ledger](../no_outside_mirror/LEDGER.md) is entered, and no line leaves it. No price was tried, and nothing about the arrow of time was part of this.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits

- One half of a history, and not the whole.
- Four sizes and a factor of 9 in cells. A pull that only wakes up in much larger spaces would be missed. Nothing here points to one: the share falls at every step.
- The counts of space are held by hand. A world without a price of sites does not hold a space this large by itself.
- This is about the rule as it was, where a piece may be written only once in all of history.
