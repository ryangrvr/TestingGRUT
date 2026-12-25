# Counting ways and the size of space: scored as "falls behind", but the runs had not settled

24 December 2026. [Charter, fixed in advance](TEST.md) · [Scores](size.json) · [Further readings after the score](after.json) · `bash replay.sh scratch`

> **Correction, 25 December 2026.** [The test has been repeated](../both_sides/REPORT.md) with a sampler that forgets how it started. Near and far starts now meet at every size, and the leads are 3.8, 6.3, 9.1 and 11.3 points at 448, 963, 2,010 and 4,144 cells. The verdict there is "falls behind", and it can be relied on.
>
> One statement below is wrong: that the last test's lead of 2.8 at 474 cells holds from both sides. It is 3.8 ± 0.1 with the price of sites off, and 2.8 ± 0.2 with it on. The old sampler stopped too low from either side.

## Result

**By the frozen rule the pull of counting ways "falls behind", and whether its lead grows at all is "not yet known".** All five gates passed. The run was scored once, and that verdict stays as it was scored.

**I do not stand behind it, and it rules nothing out.** After the score I started runs from the other side, with spaces much too far across. They did not come back to the scored leads. So the scored leads at the larger sizes depend on how the runs began, and the gate that should have caught this could not see it.

| Cells of space | Scored lead | Lead of runs from the far side | Lead of ordinary space |
|---|---|---|---|
| 448 | 2.3 ± 0.2 | 5.9 ± 1.8 | 6.5 |
| 963 | 4.5 ± 0.2 | 11.6 ± 2.5 | 14.2 |
| 2,010 | 6.7 ± 0.3 | 19.1 ± 1.9 | 23.5 |

Leads are over typical space with the same counts, in points. A point is close to one percent.

If the truth lies between the two sides, then at 2,010 cells it is somewhere between 7 and 19 points. **That runs from falling far behind to nearly keeping up. The question is open.**

## What was scored

Between 448 and 2,010 cells ordinary space gains 17.0 points on typical space. The scored spaces gain 4.4 ± 0.4.

| Reading | Share of what ordinary space gains | Needed for "falls behind" |
|---|---|---|
| As measured | 0.26 ± 0.02 | |
| Least favourable: longer pasts take all of the smallest lead and none of the largest | 0.39 ± 0.02 | Below 1 by three errors |
| The last doubling alone | 0.24 ± 0.04 | Below 1 by three errors |

- The stronger answer, "and would even if both halves of a history pulled", was not given. It needed 2.5 times the least favourable reading to stay below 1 with two errors to spare. That came to 1.06.
- Growth is "not yet known" because at 963 cells the lead still fell by 0.73 ± 0.19 as the past got longer. With two errors that is 1.11, and the limit was 1. The other three checks passed.

These errors only say how far the runs strayed from each other. They say nothing about a mistake that all runs share, and that is what went wrong.

| Gate | Result |
|---|---|
| 1. The sampler matches the exact count of all pasts up to six cells | Passed: 91 of 91 with the price of sites off, 91 of 91 with it on |
| 2. It finds the last test's lead again within 1 point | Passed, but not by much: 2.1 ± 0.3 against 2.9 ± 0.2 |
| 3. Unlike starts agree within 2 points, and six of eight runs can be read | **Passed, and should not have been trusted.** At most 0.5 apart, all eight read |
| 4. Typical spaces from unlike starts agree within 1 point | Passed: at most 0.3 |
| 5. Ordinary space gains at least 10 points | Passed: 17.0 |

## What went wrong

**Both kinds of start were on the same side.** One grew space to the right size and the other to twice that and back. Both grew it quickly from one first cell, and neither was made to begin far across. Two runs that share a mistake agree with each other.

**The past was never written anew.** I let its length wander between 2 and 6 cells for each cell of space, and expected it to go back and forth. In the scored runs at the three sizes it reached an end of that range twice at most, and at 2,010 cells five of eight runs never did. So the oldest two cells of past for each cell of space stayed much as they were first written, and space remembers them.

I found this because gate 2 passed by so little. The short set at 474 cells was still rising within its own runs, by 0.7 ± 0.2 points.

## Checked after the score

Nothing here was fixed in advance. It changes no gate and no verdict. The scripts are [after.py](after.py) and [far_start.py](far_start.py).

**From the far side.** For the first part of these runs busy sites are made less likely. That drives space 19, 45 and 68 points above typical at the three sizes. Then this is switched off for good, and the sampler is the frozen one again. There are four runs at each size, each as long as the scored ones. The table above reads their later halves.

- At 2,010 cells the lead read 38, 32, 28, 23, 21, 20, 19 and 19 points over the eight parts of the runs. It was still far above the scored 6.7.
- At 448 cells one run came all the way back, to 2.4. Another stayed near 11 for more than two million sweeps.
- When the past got shorter, the lead went back up. That is the old past showing through.

**The last test holds at its smaller size.** The same check, with that test's own settings:

| 474 cells | From the near side | From the far side |
|---|---|---|
| Price of sites off | 2.9 ± 0.2 as published, 2.8 ± 0.2 again on new seeds | **2.8 ± 0.4** |
| Price of sites on | 1.9 ± 0.2 as published | **2.1 ± 0.2** |

There the past could shrink to about one cell for each cell of space, and the runs were longer. So spaces with more ways to be built do lie farther across, and by the amount reported. The last test's larger space, 712 cells, has not been checked from the far side.

**The sampler itself is sound.** It matches the exact counts, and it finds the last test's lead again: 2.8 ± 0.2 over twelve new runs of full length. Other code read the same distances in 264 of the scored spaces, to within 0.0001 points, and found every one closed and with the right counts. The fault is in how long and how freely the past was moved.

**Whole histories do fall behind, with the lottery and a price of sites.** The [shortcuts test](../shortcuts/REPORT.md) measured them up to about 1,300 cells of space, with another sampler. There short and long starts were compared and ended in the same place. Its scores, read as shares:

| Price of sites | Cells of space | Lead of our spaces | Lead of ordinary space | Share |
|---|---|---|---|---|
| −8 | 317 to 1,311 | 4.2 to 7.8 | 4.7 to 20.6 | 0.23 ± 0.03 |
| −6.5 | 304 to 1,221 | 3.8 to 9.3 | 3.8 to 18.6 | 0.38 ± 0.06 |
| −5.5 | 298 to 1,122 | 3.8 to 10.0 | 3.6 to 17.0 | 0.47 ± 0.03 |

That does not depend on this test. It is why I would still bet on "falls behind" here. But it is a bet, and the count of ways alone has not been shown to do it.

## What the next test needs

- **Starts from both sides,** near and far, and a gate that they meet at every size.
- **A past that is written anew,** by letting it shrink much further before it grows again.
- **A better sampler.** I tried one whose past shrinks back to its first cell, with space shrinking along with it. At 448 cells two far starts fell from about 18 points to between 1 and 3 after such a return. But then the past sticks at its longest. That is a trial and not a measurement, and the sampler needs more work before a charter can use it.

## What this means for GRUT

- **Nothing is ruled out and nothing is gained.** The charter said that "falls behind" would rule out counting ways alone. I do not draw that conclusion, because the runs do not carry it.
- The last test's verdict stands: more ways goes with farther across. It has now been checked from both sides at 474 cells.
- No gate of the [ledger](../no_outside_mirror/LEDGER.md) is entered, and no line leaves it. No price was tried, and nothing about the arrow of time was part of this.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits

- One half of a history, and not the whole.
- The far side was tried with four runs at each size, and at 963 cells one of them could not be read at the right lengths.
- Whether the truth lies between the two sides is likely and not proven.
