# Does it hold at twice the size?

26 December 2026. **Sections 1 to 3 were frozen and pushed before the run.** [Test](larger.py) · [When cells hold as well](BOTH_HOLD.md)

## 1. The question

With 24 or 32 kinds of thing held at places and at cells, a crumpled and a stretched space turned into the same one, close to ordinary, up to 8,300 cells. But the test was [not fully passed](BOTH_HOLD.md#6-the-score): 32 kinds missed one check, because distance grew faster than the limit. And 16 kinds had looked right at 2,010 cells and had stretched at 4,144. So the number of kinds needed may go up with size. If it does so without end, there is no such state.

## 2. The test

16,600 cells, with 24 and 32 kinds, from a crumpled and from a stretched beginning, with new seeds. The sizes 4,144 and 8,300 are the ones already scored. The program is the same. It now also writes down the space every 2,000 sweeps while it settles, so that one can see whether it has. The time to settle is 31,000 sweeps for 24 kinds and 24,000 for 32. At 8,300 cells it was 22,000 for both.

*The four conditions.* **It can change** whether this counts as a state of space at all. **I expect** both to hold, with a distance of about 303 points for 24 kinds and 301 for 32, where ordinary space should have about 314. **It can say no:** nothing held must fail, and at the last doubling 16 kinds would have. **It takes** about an hour and a half, with the owner's go-ahead.

## 3. The rule for the answer

**The checks are those of the last test, one size up. I do not loosen the one that 32 kinds missed.**

- **The two beginnings meet,** within 4 points of distance and 1 of crowd, at all three sizes. Otherwise "not decided".
- **1.** The gain in distance for each step of N^(1/3), from 8,300 to 16,600 cells, is that from 4,144 to 8,300, within 15%.
- **2.** The number of cells within 8 steps grows at most 1.5 times as much as in ordinary space.
- **3.** The share of the busiest place falls to 0.6 or less at each doubling, and the mean crowd is at most 30.
- **4, new.** The spread of distances is between 0.27 and 0.36 of their mean. Ordinary space has 0.33. Crumpled space was at 0.22 and falling, and stretched space at 0.37 and more.

| What comes out | What it means |
|---|---|
| Both hold | **The state holds,** over eight times the size at which 16 kinds looked right |
| 32 holds and 24 does not | **The number needed goes up.** Then the idea is in trouble |
| Neither holds | There is no such state at this size |
| The beginnings do not meet | Not decided |

Whatever comes out, the number of kinds and the number of places for each cell stay put in by hand, and this is space at one moment.

*Sections 1 to 3 end here and are unchanged.*

## 4. The run was cut off, and how it is finished

26 December 2026, **written and pushed before any distance was looked at.** The run took longer than I had worked out and was stopped at its limit of two hours. No reading had been kept.

- **How far it came.** Each run had saved its space every 2,000 sweeps. The last saved spaces are those at 30,000 of 31,000 sweeps of settling for 24 kinds, and at 20,000 of 24,000 for 32 kinds.
- **What is done.** Each run [goes on](larger_rest.py) from its last saved space, does the settling that is left and then the 20 readings as planned. The number of sweeps is the frozen one.
- **What was lost.** The ties, which had not been saved. For a given space the law says how often each set of ties occurs, so they can be drawn again on that space, and this is itself a step of the same rule. I do so for 4,000 sweeps in which only ties change. On a finished space of 8,300 cells their number no longer changed after 500.
- **What does not change.** The checks, the limits and the table in section 3. With the new option left out, the program gives the same output as before, byte for byte.
- **Time.** About 50 minutes more, so about three hours in all, and not the hour and a half I had said.

**The scoring program was mended once, before it had given any number.** Check 4 needs all the distances, and the program that counts them listed only those up to 40 steps. At 16,600 cells even ordinary space goes beyond that, and the program stopped by itself. It now lists 120 steps. It also uses four cores. The checks and their limits are the same.

*Everything below was written after the score.*

## 5. The score

[Raw score](larger.json). **Not decided. The two beginnings did not meet.** The limit was 4 points.

| At 16,600 cells | 24 of each | 32 of each | Ordinary | Nothing held |
|---|---:|---:|---:|---:|
| Distance, from crumpled | 299.9 | 296.5 | 314.2 | 257.6 |
| Distance, from stretched | 307.8 | 300.7 | | |
| **Apart** | **7.9** | **4.2** | | |
| Mean crowd, from crumpled and from stretched | 28.10, 28.11 | 27.36, 27.35 | 28.2 | 117 |

With the two beginnings averaged, both numbers of kinds pass checks 1 to 4, and nothing held fails, as it must. But the rule asks for the meeting first, so this does not count. I had expected 303 and 301. The averages are 303.9 and 298.6, and they are averages of two different things.

## 6. Why they did not meet

[Read after the score](larger_after.json) ([program](larger_after.py)).

**Close up they are the same space.** The mean crowd agrees within 0.01, and the number of cells within 8 steps within 1%. What differs is the length of the whole. The spread of distances is 0.30 and 0.35 for 24 kinds, and 0.29 and 0.32 for 32.

**From crumpled, nothing moves any more.** From sweep 10,000 on, 24 kinds stayed between 298.9 and 301.5, and 32 kinds between 295.7 and 297.2.

**From stretched, it was still getting shorter at the end:**

| Sweep | 0 | 4,000 | 8,000 | 12,000 | 16,000 | 20,000 | 24,000 | 28,000 | 30,000 | last reading |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 24 of each | 366.7 | 320.0 | 316.6 | 318.2 | 316.4 | 315.8 | 316.5 | 311.8 | 308.3 | 307.3 |
| 32 of each | 353.6 | 309.5 | 303.6 | 302.1 | 302.9 | 304.4 | | | | 299.0 |

The last reading is at sweep 36,000 for 24 kinds and at 28,000 for 32.

So the likely reason is that I gave the stretched beginnings too little time. **But this is not shown.** With 24 kinds the space stood between 312 and 321 for 20,000 sweeps before it went down. That could also be a second state that lasts for a while. If so, the number of kinds needed does go up with size.

**A warning, if the lower values are the right ones.** From the crumpled beginnings alone, distance grows with the power 0.289 for 24 kinds and 0.280 for 32 at the last doubling. At the one before it was 0.308 and 0.316. Ordinary space has 0.316, and nothing held 0.142. Check 1 would still pass, at 0.92 and 0.86 where 0.85 is the limit. From 6 to 12 steps the number of cells grows 8.1 and 8.3 times, and it goes up with size. In flat space of three dimensions it is 8. So the space may be slowly falling behind ordinary distances.

## 7. What this says

1. **It is not decided whether this is one state at this size.** Nothing was confirmed, and nothing was closed. *Added the same day: [with more time the two beginnings met](LONGER.md#4-the-score). 24 kinds pass every check, and 32 miss one.*
2. **Close up it holds.** There is no crowded place, from either beginning, up to 16,600 cells.
3. **What would decide it** is more time for the two stretched beginnings, and only for those. The number of sweeps has to be fixed beforehand, and staying apart has to count as two states. Going on until they meet would prove nothing. That is about two more hours, and it waits for the owner's word.

**Mistakes of mine.** I worked out the time too short, twice: for the computer, and for the stretched space to settle. The readings were kept only in memory. And the program that counts distances stopped at 40 steps.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
