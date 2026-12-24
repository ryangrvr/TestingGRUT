# Why space grows shortcuts: the rule resists chance, but not well enough

24 December 2026. [Charter, fixed in advance](TEST.md) · [Scores](shortcuts.json) · [Further reading of the runs](after.json) · `bash replay.sh scratch`

## Result

**The verdict is "held", at all three prices.** Space at one instant is farther across than a typical random space with exactly the same number of cells and sites. So the shape of space is not left to chance alone. Something in the rule holds it.

**It does not hold it well enough.** Space is still less far across than ordinary space, and it falls further behind as it grows.

| Gate | Result |
|---|---|
| 1. Generator against the exact list of small spaces | Passed, 7 of 7, all within 0.3% |
| 2. Worlds last as long as before, within 10% | Passed, but two of the twelve only just |
| 3. The shortcuts are there again | Passed |
| 4. The comparison can be trusted | Passed, starts within 0.7% everywhere |

At the largest size, worlds of 16,000 cells:

| Price | Cells and sites in space | Typical | **Ours** | Ordinary | Ours over typical | Answer |
|---|---|---|---|---|---|---|
| −8 | 1,311 and 188 | 8.42 | **9.11** | 10.35 | +7.8 ± 0.3 | Held |
| −6.5 | 1,221 and 185 | 8.40 | **9.22** | 10.11 | +9.3 ± 0.8 | Held |
| −5.5 | 1,122 and 176 | 8.30 | **9.18** | 9.84 | +10.0 ± 0.3 | Held |

The three middle columns are the mean number of steps between two cells. Gaps on this page are logarithms times 100, which is close to percent. The rule asked for more than 3, by more than three standard errors.

## The lead is real, but I read it too early

**This is my mistake, and it makes the lead look bigger than it is.** At the largest size the last charter let worlds settle for 200,000 sweeps. I cut that to 60,000. The charter does not say so, and it should have.

Worlds from a short start first grow too long and then come back. At 16,000 cells that takes 100,000 to 120,000 sweeps. One world at −5.5 was still coming down while it was scored, from 22.6 rounds to 19.3. And in all six large worlds the lead over typical slipped between the first fifth of the scored run and the last, by 0.3 to 2.5.

A lead that keeps slipping could slip to nothing. So I looked in the longer runs of the last two charters, which also recorded distance across space. **It stops slipping.** After that the distance stays level, wandering by about 1 either way, for as long as those runs last: 200,000 sweeps at −8 and 400,000 at the other two. Short and long starts end at the same place, within 1.

Set against those older worlds, mine were read too long by 1.3 to 2.2 at the largest size:

| Price | Lead as scored | Lead in worlds as old as those | Error of that |
|---|---|---|---|
| −8 | 7.8 | **6.5** | 0.4 |
| −6.5 | 9.3 | **7.1** | 2.0 |
| −5.5 | 10.0 | **7.8** | 0.9 |

By the frozen rule, the smaller leads at −8 and −5.5 would still be "held". At −6.5 the correction is too uncertain, and that one would be "unclear". The verdict was scored once and stands as scored. **The size of the lead to carry forward is about 6.5 to 8, not 8 to 10.**

This is an estimate. The older runs never printed how many sites space had, so it is made at a fixed number of cells only.

## Winning against chance, losing against ordinary space

These columns use the smaller, corrected leads.

| World size | Lead over typical, at −8 / −6.5 / −5.5 | How far along the way from typical (0) to ordinary (1) |
|---|---|---|
| 2,000 | 4.0 / 3.9 / 3.5 | 0.84 / 1.03 / 0.97 |
| 4,000 | 4.3 / 5.7 / 5.7 | 0.50 / 0.73 / 0.89 |
| 8,000 | 6.2 / 5.6 / 6.6 | 0.46 / 0.42 / 0.57 |
| 16,000 | 6.5 / 7.1 / 7.8 | 0.32 / 0.38 / 0.46 |

The lead over chance grows with size. But ordinary space pulls away from typical space faster. Small spaces are ordinary. At about 1,200 cells our space has gone a third to a half of the way.

## The signature, as recorded

Not scored, and not corrected for the early reading.

| At each doubling of space, from about 300 to 1,200 cells | Typical | Ours | Ordinary |
|---|---|---|---|
| Distance added, −8 | 1.15, 1.12, 1.05 | 1.28, 1.43, 1.23 | 1.64, 1.86, 2.15 |
| Distance added, −6.5 | 1.14, 1.09, 1.16 | 1.39, 1.35, 1.53 | 1.62, 1.86, 2.13 |
| Distance added, −5.5 | 1.20, 1.13, 1.13 | 1.49, 1.43, 1.54 | 1.60, 1.81, 2.08 |
| Dimension by distance, −8 | 3.9, 4.5, 5.3 | 3.7, 3.7, 4.9 | 3.0, 3.0, 3.1 |
| Dimension by distance, −6.5 | 4.0, 4.6, 4.8 | 3.4, 4.0, 3.9 | 2.9, 3.0, 3.1 |
| Dimension by distance, −5.5 | 3.7, 4.4, 4.9 | 3.1, 3.7, 3.9 | 2.9, 3.0, 3.1 |

- **Our space has the same kind of growth as a typical one:** about the same distance added each time, only more of it. Ordinary space adds more each time.
- **The busiest site** touches about 7% of the cells in our space, 9% in typical and 3.5% in ordinary.
- **Sites grow** as the 0.83 to 0.86 power of cells, so the average site gets busier. In the trial's ordinary spaces it was 0.89.
- **Closing the busiest sites** lengthens the ways through our space by about 9%, and closing random ones by 7%. For typical spaces it is 12% and 11%. As the charter expected, this does not separate anything.

## Checked after the score

Nothing here was fixed in advance. It changes no gate.

- **Other code reads the same distances,** in 120 spaces, to the last digit printed.
- **The typical spaces are well shuffled.** Both scored starts were farther across than typical, so a poor shuffle would have hidden there. I added a start that was much shorter (7.4 to 7.6 steps) and one that was much longer (17 to 19). All ended within 0.5% of the scored value.
- **The errors on distance are fair.** The spread between fifths of each run gives a smaller error in all twelve cases. The errors on duration are too small. Three of the twelve durations, all at −8, differ from the earlier charters by three to five of them. The early reading is part of the reason.
- **The quieter busiest site does not account for the lead.** Among typical spaces of the same size, those with a quieter busiest site are not farther across. So whatever holds our space works on more than its busiest site.

## What this means for GRUT

- **A simple explanation is ruled out at these sizes.** Space is not just a random joining of the cells and sites it happens to have. In [a related model with one dimension less](https://arxiv.org/abs/2208.12718) space at one instant did look like that. Here it does not.
- **The rule does something for the shape of space, and chance is winning.** That is the clearest statement so far of why the stage fails.
- **What does the holding is not known.** It could be the price of sites, writing once, the lottery, or the cells themselves. This test cannot tell them apart.
- As the charter said, this is not a reason to go back to the price scan. The first gate of the [ledger](../no_outside_mirror/LEDGER.md) is not entered and no line is removed.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits

- Space has at most about 1,300 cells here. Whether the lead ever turns into ordinary growth in much larger worlds is not known. Nothing seen here points that way.
- The largest worlds were read early, as said above.
- "Ordinary" means a round space from random points, compared at the same number of cells. Other ordinary spaces read a little differently.
