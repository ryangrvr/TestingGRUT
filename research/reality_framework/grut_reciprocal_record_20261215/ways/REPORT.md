# Spaces with more ways to be built lie farther across

24 December 2026. [Charter, fixed in advance](TEST.md) · [Scores](ways.json) · [Further readings after the score](after.json) · `bash replay.sh scratch`

> **Correction, 25 December 2026.** The leads below are too low, by 0.9 to 1.7 points. The runs had not quite settled. A [better sampler](../both_sides/REPORT.md#checked-after-the-score) gives 2.8 ± 0.2 at 474 cells and 4.5 ± 0.2 at 712, in place of 1.9 and 2.8. With the price of sites off it gives 3.8 ± 0.1 and 5.2 ± 0.2, in place of 2.9 and 4.0.
>
> The verdict stands, and the main answer is stronger. Three things said below do not hold: that the larger lead falls as the past gets longer, that one half has a bit less than half the lead of whole histories (it has two thirds), and that nothing can be said about growth with size. The runs with rewriting allowed have not been repeated.

## Result

**The verdict is "more ways to be built goes with farther across; which part does it is unclear".** All four gates passed. The run was scored once.

When every history counts once, a space turns up as often as there are ways to build it, one cell at a time. Such spaces are farther across than typical spaces with exactly the same counts. So the explanation is not ruled out. **It is now a candidate for the holding, and it is still not enough.**

| Space | Lead of spaces weighed by their ways | Lead of whole histories, last test | Ordinary space would need |
|---|---|---|---|
| 474 cells, 82 sites, price −8 | **1.9 ± 0.2** | 4.2 ± 0.2 | about 7.6 |
| 712 cells, 121 sites, price −5.5 | **2.8 ± 0.2** | 6.7 ± 0.3 | about 10.8 |

A lead is 100 times the logarithm of our distance over the typical one. I call the unit a point, and it is close to one percent.

## Which part does it

The frozen answer is "unclear". These are the numbers behind it.

| Switched off | Smaller space: lead, share left | Answer | Larger space: lead, share left | Answer | Together |
|---|---|---|---|---|---|
| **Price of sites** | 2.9 ± 0.2, 1.53 ± 0.18 | Works against | 4.0 ± 0.2, 1.43 ± 0.15 | Works against | **Works against** |
| **Writing once** | 4.0 ± 0.4, 2.07 ± 0.27 | Unclear | 5.1 ± 0.4, 1.85 ± 0.21 | Works against | **Unclear** |
| **Both** | 4.6 ± 0.4, 2.41 ± 0.30 | Unclear | 6.3 ± 0.6, 2.27 ± 0.29 | Unclear | **Unclear** |

"Works against" means that the lead is larger without that part.

**The "unclear" comes from a limit I set badly.** The rule calls a part unclear if the error on its share is above 0.25. I chose that with shares between 0 and 1 in mind. The shares came out near 2, and there an error of 0.27 is a small one. The verdict stays as it was frozen.

**My reading, which is not the verdict: neither part is needed.** With either part off the lead goes up, not down, at both sizes. The gap is 1.0 ± 0.2 and 1.2 ± 0.3 points for the price, and 2.1 ± 0.4 and 2.4 ± 0.4 for writing once. No case points the other way.

That fits with the last test. There, no large whole space was left without the price or without writing once. Here space is held whole and at a fixed size by hand, and both of them turn out to rein the stretch in. **So they make a large whole space possible, and they are not what stretches it.** What is left when both are off is only that each cell changes space in one small place.

## The smallest spaces

Every past of up to seven cells was counted: 390 spaces, up to 23 cells in size. Take two spaces with the same counts. **In 68% of the 4,062 pairs the one with more ways is also farther across.** The frozen answer is "more ways, farther". With the price off it is the same 68%.

This gives a direction and no more. In spaces so small the ways differ little, and weighing by them lengthens distances by only 0.03 points.

## Gates

| Gate | Result |
|---|---|
| 1. The sampler matches the exact count of all pasts up to six cells | Passed in all four cases: 91 of 91, 91 of 91, 93 of 93, 93 of 93 |
| 2. Unlike starts agree within 2 points | Passed: 0.0 and 0.4 apart |
| 3. Typical spaces agree with the last test's, and between starts, within 1 point | Passed: at most 0.2 |
| 4. The price of a cell is the one the grown worlds had, within 0.05 | Passed: 1.394 against 1.365, and 1.434 against 1.414 |

## Checked after the score

Nothing here was fixed in advance. It changes no gate and no verdict. The script is [after.py](after.py).

**The larger lead is partly a matter of how long the past is.** The charter said that distance levels off within about 0.4 points for longer pasts. At the smaller size that holds. At the larger size it does not. I ran the rule as it is again with pasts twice as long, eight new runs at each size:

| Cells in the past, smaller space | Lead | Cells in the past, larger space | Lead |
|---|---|---|---|
| 1,000 to 1,500 | 2.5 ± 0.4 | 1,400 to 2,100 | 3.5 ± 0.2 |
| 1,500 to 2,000 | 2.1 ± 0.3 | 2,100 to 2,800 | 3.3 ± 0.2 |
| 2,000 to 2,500 | 1.8 ± 0.2 | 2,800 to 3,500 | 2.8 ± 0.2 |
| 2,500 to 3,000 | 1.9 ± 0.2 | 3,500 to 4,200 | 2.6 ± 0.3 |
| 3,000 to 3,500 | 2.1 ± 0.2 | 4,200 to 4,900 | 2.2 ± 0.3 |
| 3,500 to 4,000 | 1.8 ± 0.3 | 4,900 to 5,600 | 2.0 ± 0.3 |

- Read from the longer half as in the charter, the leads are **1.9 ± 0.2 and 2.3 ± 0.3**. By the frozen bands both would still be a "yes".
- At the larger size the lead was still falling at the longest pasts, and I cannot say where it stops. Unlike starts also ended 1.3 points apart there.
- So **nothing can be said yet about whether this lead grows with size.** The scored numbers alone would suggest that it does.

**One half accounts for a bit less than half of the lead of whole histories:** 0.46 ± 0.04 and 0.42 ± 0.04. If the way in and the way out each pulled once and did not disturb each other, whole histories would have about twice the lead of one half. That gives 3.8 ± 0.3 and 5.5 ± 0.5, against 4.2 ± 0.2 and 6.7 ± 0.3. So counting ways could account for most of the lead of whole histories, with something left over at the larger size. There is no exact rule here, because the two halves must also fit.

**The stretch is not branching.** Space could be long because pieces hang off it on narrow necks, like a tree. That would be the wrong kind of long. It is not so here. A neck is four sites with all four triangles between them and no cell there. Typical spaces have 20 and 35 of them. Ours have about half as many, 9 and 17, and practically none cuts off a twentieth of space. Fewer necks do not explain the lead either. With both parts off there are more necks than under the rule, 13 and 21, and the lead is larger.

**Other code reads the same distances** in 40 of these spaces.

## What this means for GRUT

- **The holding has a candidate cause.** It needs no lottery, no price and no ban on rewriting. If every way of building counts once, spaces that lie farther across have more ways to be built.
- **This cause belongs to more than GRUT's rule.** It is there without the parts that make the rule special. That makes it simpler, and also less a mark of GRUT.
- **It is too weak as it stands,** as the holding itself is. It enters no gate of the [ledger](../no_outside_mirror/LEDGER.md) and removes no line.
- **The next question is size.** Ordinary space pulls away from typical space as it grows. Does the pull of counting ways keep up? If it does not, counting alone can never give ordinary distances, and the rule will need something it does not have. The sampler can test that without a new price: price off, writing once on, several sizes, with the past growing in proportion.
- No price was scanned, and nothing about the arrow of time was part of this.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits

- One half of a history, and not the whole.
- Two sizes, each at its own price, so size and price are mixed.
- With rewriting allowed the runs jam and never return to a short past. They show no drift, and unlike starts agree within 0.6 points. But they stray much more from each other, by 1.4 to 2.3 points from run to run, against 0.4 to 0.6 with writing once on.
- "Writing once off" here means that space is held whole by hand at one instant. A real world without it falls to pieces.
