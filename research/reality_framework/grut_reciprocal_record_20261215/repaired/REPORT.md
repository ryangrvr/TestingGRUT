# The repaired rule: not decided, because two checks failed

25 December 2026. [Charter, fixed in advance](TEST.md) · [Scores](repaired.json) · [Further readings after the score](after.json) · `bash replay.sh scratch`

## Result

**The verdict is "not decided" on all three questions.** All 118 runs finished, and the run was scored once. Two of the six gates failed, and the charter says that any failure means "not decided".

| Question | Answer |
|---|---|
| Do worlds under "not twice while open" settle into one extended body? | Not decided |
| Do their distances keep up with ordinary space? | Not decided |
| Do they keep a larger share of that pace than under the old wording? | Not decided |

So the repaired rule is **not ruled out and not kept**. Nothing enters the [ledger](../no_outside_mirror/LEDGER.md) and nothing leaves it.

| Gate | Result |
|---|---|
| 1. The engine matches the exact counts | Passed: 63 of 63 |
| 2. Free worlds settle: the starts end within 15% | **Failed** in one case of eight. At −5.5 with 500 cells they ended 30% apart. In the others it was 0.2% to 11% |
| 3. Where space is held, the two sides meet within 2 points | **Failed** in two cases of sixteen, both under the repaired rule at −5.5: 3.7 apart at 2,010 cells, and 2.07 at 448 cells with a history twice as long |
| 4. Nothing drifts there: at most 2 points | Passed: at most 1.3 |
| 5. Typical spaces from both sides agree within 1 point | Passed: at most 0.2 |
| 6. Ordinary space gains at least 10 points | Passed: 17.0 |

**Both failures are at −5.5.** At −3 every check passed. The charter says two things here: each price is judged by itself, and any failed gate means "not decided". The frozen code applies the gates to both prices together, and I follow it. Read the other way, −3 alone would say: one extended body, distances unclear, no clear difference from the old wording. So for distances it makes no difference.

## What was measured

These are readings, not a verdict. Leads are over typical space with the same counts, in points. A point is close to one percent.

| Cells of space | Repaired, −5.5 | Repaired, −3 | Old wording, −5.5 | Old wording, −3 | Ordinary space |
|---|---|---|---|---|---|
| 448 | 7.0 ± 0.5 | 6.3 ± 0.4 | 5.6 ± 0.3 | 6.3 ± 0.2 | 6.6 |
| 963 | 10.2 ± 0.4 | 10.2 ± 0.5 | 10.5 ± 0.2 | 12.0 ± 0.4 | 13.9 |
| 2,010 | 16.7 ± 1.1 | 16.3 ± 0.7 | 17.0 ± 0.4 | 17.8 ± 0.2 | 23.5 |
| **Share of what ordinary space gains** | **0.57 ± 0.07** | **0.58 ± 0.05** | **0.67 ± 0.03** | **0.67 ± 0.02** | 1 |
| Least favourable reading, which had to be below 1 by three errors | 0.98 ± 0.06 | 0.96 ± 0.04 | 1.00 ± 0.02 | 1.05 ± 0.01 | |

- **Nothing here points to a larger share under the repaired rule.** Repaired less old comes to −0.10 ± 0.08 and −0.09 ± 0.05.
- At 448 cells our spaces are about as far across as ordinary ones. They fall behind from there.
- The plain shares are well below 1, by 6 to 18 errors. But that is not the reading the charter asked for, and by the frozen rule all four cases come out "unclear".

## What went wrong

**The runs wander much more than I had planned for,** and under the repaired rule some had not forgotten how they began.

| How far one run strays from the next | Planned | Seen |
|---|---|---|
| Held spaces, repaired rule | 0.4 to 0.5 points | 0.9 to 2.1 |
| Held spaces, old wording | 0.4 to 0.5 points | 0.1 to 0.9 |
| Free worlds of 500 cells at −5.5, duration | 2% | 14% |

- **Gate 2 failed by wandering.** I ran eight more worlds of 500 cells at −5.5, exactly like the two scored ones but from other seeds. Their short and long starts ended within 0.2% of each other. With one run from each side, as in the charter, runs that stray by 14% miss the limit almost half the time.
- **Gate 3 failed for a better reason.** In all eight cases under the repaired rule the far starts ended farther across than the near ones, by 1.0 to 3.7 points. By chance that would happen about once in 128 times. So these runs were too short. Under the old wording the far starts ended farther across too, but by at most 1.0.

**And the rule could hardly have answered the distance question, even with every gate passed.** That is a fault in my planning, and I should have seen it.

- My table of chances put the smallest lead at 4 points. That is the lead of *one half* of a history. Whole histories have more, and I had that number: about 5.7. What came out was 6.3 to 7.0.
- With that lead and these errors, the rule says "falls behind" only for shares below about 0.4 to 0.5. From there up to about 0.8 it says "unclear".
- Even worlds that keep up fully would have come out as "not yet known", 98 times in 100, because the control with a longer history wandered too much.

## Read after the score

Nothing here is part of the charter. It changes no gate and no verdict. The script is [after.py](after.py), written after I had seen the score.

### Free worlds under the repaired rule grow long and narrow

This is the finding that matters most for what comes next. The charter's test for a body is coarse. It asks whether space at least doubles, and it did. It does not ask whether the world grows like spacetime.

| At −5.5 | Duration in rounds | Mean space | Busiest site's share of cells |
|---|---|---|---|
| Old wording, 4,000 cells | 12.2 | 328 | 9% |
| **Repaired, 4,000 cells** | **37.6** | **106** | **26%** |

**With the same number of cells, worlds last three times as long under the repaired rule, and their space is a third of the size.** And the gap widens as they grow:

| Grows as a power of the number of cells, from 2,000 to 4,000 | Duration | Space |
|---|---|---|
| Ordinary spacetime | 0.25 | 0.75 |
| Old wording, −5.5 | 0.35 ± 0.02 | 0.65 ± 0.02 |
| **Repaired, −5.5** | **0.50 ± 0.06** | **0.52 ± 0.05** |
| **Repaired, −3** | **0.49 ± 0.03** | **0.54 ± 0.03** |

At −3 the power of the duration rose with every doubling: 0.35, 0.44, 0.49. Under the old wording it came down to about 0.3 in larger worlds.

**One half and one half has a simple reading.** Under the repaired rule what comes next depends only on the space there is now. If nothing steers the size of space, it wanders like a population in which births and deaths balance. Such a population, if it adds up to N in all, lasts about √N and has about √N alive at a time. A world like ours needs something that holds its size against that wandering. This is an argument and not a derivation, and one doubling does not show that the powers stay at one half.

### Whole histories hold space better than one half of a history does

The same three sizes, under the old wording:

| Cells of space | One half, [as measured before](../both_sides/REPORT.md) | Whole history, −5.5 | Times the half |
|---|---|---|---|
| 448 | 3.8 ± 0.1 | 5.6 ± 0.3 | 1.5 |
| 963 | 6.3 ± 0.1 | 10.5 ± 0.2 | 1.7 |
| 2,010 | 9.1 ± 0.2 | 17.0 ± 0.4 | 1.9 |

The half was measured with no price of sites. A price made its lead a little smaller, so that is not where the difference comes from.

Over these sizes one half keeps 0.32 of the ordinary pace, and whole histories 0.67. **This corrects something I wrote.** In the last report I said, after the score, that two halves together would fall behind too *if* the factor of 1.5 held in larger spaces. It does not hold. It grows toward 2. With 2 the largest space there would still fall short, at 0.82 in the least favourable reading. So the conclusion probably stands, with much less to spare. The scored verdict there was about one half, and does not change.

### How the distance itself grows

| Power of the number of cells | 448 to 963 | 963 to 2,010 |
|---|---|---|
| Ordinary space | 0.331 | 0.323 |
| Repaired, −5.5 | 0.277 | 0.280 |
| Repaired, −3 | 0.286 | 0.274 |
| Old wording, −5.5 | 0.300 | 0.279 |
| Old wording, −3 | 0.310 | 0.270 |
| Typical space | 0.236 | 0.191 |

### Other code reads the same distances

In all 400 of our spaces that I read again, 100 in each column, the two agree to within 0.0001 points. All are closed and have the right counts.

## Blindness

I had seen no lead under either wording before the score, and only volumes of free worlds. I had written that I expected "falls behind". The verdict is not that.

## What this means for GRUT

- **The repaired rule is still open.** This test neither rules it out nor supports it.
- **"Every order counts" stays on the ledger,** and so does the clock. The B/C verdict stands, with zero confirmed novel predictions.
- **The next question should be growth, and not distance.** If duration keeps growing as fast as the whole of space does, these worlds do not become spacetime at any size, whatever their distances do. Nothing has to be held to test that, and the targets are known: one quarter and three quarters. A clear miss would rule the rule out at these prices.
- If the distance question is asked again, it needs runs several times as long under the repaired rule, a fourth size, and a rule checked against the leads seen here.

## Limits

- At its largest, space in a free world of 4,000 cells has about 145 to 165 cells on average. The held spaces begin at 448, so they are much larger than what free worlds made.
- Three sizes and a factor of 4.5 in the size of space.
- The cells still supply the dimension.
- The equation is in imaginary time. Nothing here tests a quantum prediction.
