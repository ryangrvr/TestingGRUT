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
