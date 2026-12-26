# Do the two beginnings meet, given more time?

26 December 2026. **Sections 1 to 3 were frozen and pushed before the run.** [Test](longer.py) · [Does it hold at twice the size?](LARGER.md)

## 1. The question

At 16,600 cells the space that began crumpled and the one that began stretched [had not met](LARGER.md#5-the-score) when the run ended. They were 7.9 points apart with 24 kinds of thing and 4.2 with 32. The one that began stretched was still getting shorter. Either it needed more time, or there are two states.

## 2. The test

All four runs go on from their last reading. 24 kinds get 17,000 more sweeps and 32 kinds get 14,000. Then each gives 20 readings, as before. The program is the same. The two crumpled ones go on as well, though they had stopped changing. That costs no time, since the computer has four cores, and it shows whether they stay where they are. The ties had not been saved, so they are drawn again first, as in [LARGER.md](LARGER.md#4-the-run-was-cut-off-and-how-it-is-finished).

*The four conditions.*

- **It can change** whether this counts as a state of space at 16,600 cells.
- **I expect,** worked out before the run: over the last 10,000 sweeps the distance between the two about halved. If that goes on, they end about 2 points apart with 24 kinds and 1 with 32. The means are then about 301.2 and 296.9. For check 1 the mean must be at least 299.6 with 24 kinds and 297.2 with 32. **So I expect 24 kinds to hold, and 32 kinds to miss check 1 by a little,** because distance falls behind.
- **It can say no:** staying apart counts as no.
- **It takes** about two hours, with the owner's go-ahead. The number of sweeps is fixed, not the time.

## 3. The rule for the answer

The checks and limits are those of [LARGER.md](LARGER.md#3-the-rule-for-the-answer). **One thing is stricter: staying more than 4 points apart now counts as two states, and no longer as "not decided".** There will be no third helping of time.

| What comes out | What it means |
|---|---|
| Both hold | **The state holds** up to 16,600 cells |
| Only 32 kinds hold | The number of kinds needed goes up with size. Then the idea is in trouble |
| Only 24 kinds hold | With 32 kinds distances are not ordinary. Then it hangs on the number of kinds, which is put in by hand |
| Neither holds | There is no such state at this size, for these numbers of kinds |

Whatever comes out, the number of kinds and the number of places for each cell stay put in by hand, and this is space at one moment.
