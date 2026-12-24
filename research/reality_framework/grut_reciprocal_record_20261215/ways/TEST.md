# Do spaces that can be built in more ways lie farther across?

24 December 2026. A new charter. Written, committed and pushed before the scored run.

## Question

[The last test](../holding/REPORT.md) found that the lottery is not what holds space in shape. The price of sites and writing once were left over, because without either one there was no large space to look at.

**When every history counts once, are spaces that can be built in more ways, one cell at a time, also farther across than typical spaces with the same counts? If so, is it because of the price of sites, or because of writing once?**

## A correction first

The last report suggested that a space turns up as often as the ways to reach it times the ways to go on from it. **With writing once that is not right.** The two halves must also fit. A link or triangle that was sealed on the way to a space may not be written again on the way on. So the number of whole histories is not a product.

What can be counted cleanly is one half: **the ways to build a space.** Read backwards, they are also the ways to take it down. That is what this test counts.

## The idea

A **past** of a space is everything written before it: one first cell, and then cells that each read 1 to 4 pieces of the space there was and write the other 4 to 1. Only who reads what counts, and not the order of writing. So there is no lottery.

**In the smallest spaces every past can be counted one by one.** But the smallest spaces cannot decide the question. In the last test the lead over typical was 0.4 points at 91 cells and 7 at 1,200. A "no" from spaces of 20 cells would rule out nothing.

So I do both. The exact count gives an answer of its own, and it checks a [sampler](ways.cpp) that works at any size. The sampler holds a space to exact counts of cells and sites and lets its past come and go. Each space then turns up as often as there are ways to build it.

**This does what the last test could not.** The counts of space are held by hand, so the price or writing once can be switched off and space neither thins out nor falls apart.

## Design

Two spaces, both from the last test's worlds without a lottery:

| | Cells and sites | Price of sites | Lead of whole histories there |
|---|---|---|---|
| Smaller | 474 and 82 | −8 | 4.2 ± 0.2 |
| Larger | 712 and 121 | −5.5 | 6.7 ± 0.3 |

Four cases for each:

| Case | What changes |
|---|---|
| **As the rule has it** | Nothing |
| **Price of sites off** | Sites sealed in the past cost nothing. Zero is the price switched off. No new price is used |
| **Writing once off** | A past may write again a link, triangle or wall that it has sealed. Only the space it ends in has to be whole |
| **Both off** | Both |

The control is a typical space with the same counts, as in the last two tests. The **lead** is 100 times the logarithm of our distance over the typical one. This is close to percent, and I call the unit a point.

**The past keeps being rewritten.** In the pilots a long past froze: two runs ended up to 3 points apart, and each looked settled by itself. So the past is made to shrink almost to its shortest and grow again, over and over, while the counts of space stay fixed. The lead is read only from the longer half of its range, where pilots showed that distance has levelled off within about 0.4 points.

| | Range of the past | Sweeps to settle, to read | Independent runs |
|---|---|---|---|
| Smaller, writing once on | 500 to 2,000 cells | 2.0 and 3.0 million | 8 for each case |
| Smaller, writing once off | the same | 2.0 and 0.8 million | 24 for each case |
| Larger, writing once on | 700 to 2,800 cells | 3.0 and 3.0 million | 6 for each case |
| Larger, writing once off | the same | 3.0 and 1.0 million | 16 for each case |

Half the runs of each case start from a space first grown 2.5 times too large. **Errors come from the scatter between independent runs**, because one run cannot see its own frozen part.

With writing once off the runs jam: they never shrink to a short past. A cell cannot be taken back while what it would restore is already there. That is why they get more runs, and a condition of their own below.

## Gates

1. The sampler matches [the exact count](exact.py) of every past of up to six cells, in all four cases. Each frequency agrees within five standard errors or 2%.
2. With the rule as it is, unlike starts agree within 2 points at both sizes.
3. Typical spaces agree within 1 point with the last test's, and between two unlike starts.
4. The price of a cell that the sampler settles to is the one the grown worlds had, within 0.05: 1.365 and 1.414. This checks that both weigh the same histories.

If any of these fails, the verdict is "not decided".

## The rule

**Do more ways go with farther across?** Take the lead with the rule as it is, at both sizes.

| Answer | Lead |
|---|---|
| **Yes** | More than 1, by three errors |
| **The other way** | Less than −1, by three errors |
| **No** | Within 1 of zero, by two errors |
| **Unclear** | Anything else, or the two sizes differ |

"No" and "the other way" **rule the explanation out**.

**Which part does it?** Only if the answer is yes. Take the share of the lead that is left with a part off, with the bands of the last test:

| Answer | Share left |
|---|---|
| **Needed** | Less than half, by two errors |
| **Works against** | At least 1.25, and more than 1 by two errors |
| **Not needed** | At least 0.8 |
| **Helps** | Less than 1 by two errors |
| **Unclear** | Anything else, or an error above 0.25, or unlike starts more than 2 points apart (3 with writing once off) |

They are tried in this order. The two sizes must agree. "Needed" with "helps" counts as "helps", and "not needed" with "works against" as "not needed".

**The verdict:**

- ruled out, or
- more ways go with farther across, because of the price, or because of writing once, or it takes both, or neither is needed, or it is unclear which, or
- unclear.

If neither is needed, what is left is that each cell changes space in one small place.

**The smallest spaces get their own answer,** which does not change the verdict. All pasts of up to seven cells are counted. Among pairs of spaces with the same counts, in what share is the one with more ways also farther across? At least 60% is "more ways, farther". At most 40% is "more ways, less far". Between them there is no clear order. Counted at a price of −8, and recorded at zero.

**How often the rule would give each answer** ([numbers](power.json)), from how far runs strayed in the pilots:

| Lead really | Yes | No | Unclear |
|---|---|---|---|
| 0 | 0% | 71% | 29% |
| 1.5 | 2% | 0% | 98% |
| 2 | 50% | 0% | 50% |
| 3 | 99.9% | 0% | 0.1% |

With a lead of 3, a part that does everything is called "needed" 87 to 94% of the time. A part that does nothing is called "not needed" 77 to 85% of the time. **With a lead near 2 the parts will mostly come out unclear.**

## What I have already seen

- Everything in the earlier charters.
- In the pilots, on other seeds: the lengths of pasts, prices, sites sealed, how far runs stray from each other, and how distance changes with the length of the past inside one case. **I have not looked at any lead, nor compared the distance of one case with another or with typical.**
- For the smallest spaces: how many there are, and not which has more ways.
- What I expect: a yes. Whole histories without a lottery do have a lead, and it has to come from somewhere. Which part does it I do not know.

## Decision

- **A yes names a candidate for the holding.** It is still not enough. It enters no gate of the [ledger](../no_outside_mirror/LEDGER.md) and removes no line.
- A "no" or "the other way" rules out this explanation. Then the lead of whole histories would have to come from how the two halves fit together.
- How the lead of one half compares with that of whole histories is recorded, and not scored. There is no exact rule for it.
- No new prices are tried. Nothing about the arrow of time is part of this test.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits, known in advance

- One half of a history, and not the whole.
- Two sizes, each at its own price. Pasts of up to about four cells for each cell of space.
- "Writing once off" here is not the same switch as in the last test. There, space itself fell apart. Here it is kept whole by hand at one instant.
- In the smallest spaces the count stops at seven cells, so spaces that need longer pasts are left out.

Seeds are new, from 27126000 and 27126200.
