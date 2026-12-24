# Which part of the rule holds space?

24 December 2026. A new charter. Written, committed and pushed before the scored run.

## Question

[The last test](../shortcuts/REPORT.md) found that something in the rule holds space at one instant in shape better than chance would, though not well enough. It could not say what.

**Which part does it?** The report named four: the price of sites, writing once, the lottery, and the cells.

## The idea

Switch each part off, one at a time. Take the space that is left at its widest moment. Set it against typical random spaces with exactly the same number of cells and sites, as before. How much farther across it is than typical is its **lead**.

If the lead goes when a part goes, that part does the holding. If the lead stays, it does not.

The lead grows with the size of space, and switching a part off also changes that size. So each lead is compared with the full rule's own lead **at the same number of cells**. The answer is the share of the lead that is left.

## What switching off means for each part

Short trials on other seeds showed that the four parts are not alike. This shaped the test, so it is said here first.

| Part | Switched off | What the trials showed | What is scored |
|---|---|---|---|
| **The lottery** | Every finished history counts once, whatever the pace | One whole space of nearly the usual size | The share of the lead that is left |
| **The price of sites** | The price is zero | The world becomes a thread. Space has about 60 cells, whether the world has 1,000 or 4,000 | Whether space still grows with the world. If not, there is no large space left to hold |
| **Writing once** | Sites, links and triangles may be written and sealed many times | In no reading was there one whole space | Whether one whole space is left |
| **The cells** | They cannot be switched off. Without them there is nothing to compare | – | The nearest thing: the same rule with cells of four sites, whose space has two dimensions |

A price of zero is the price switched off. It is one value and not a scan. No other new price is used.

**Cells of four sites need another reading.** In two dimensions typical spaces of these sizes are farther across than ordinary ones, and not less far, by [a trial on spaces that are not ours](trial.json). So "farther than typical" cannot mean "held" there. Instead I read how far space has gone on the way from typical (0) to ordinary (1). At about 400 triangles the two lie 7% apart. In [a closely related model](https://arxiv.org/abs/2208.12718) such spaces were found to be typical, so I expect "not held there".

## Design

- **The full rule** at a price of −8, in worlds of 300 to 16,000 cells. It is run again, because the last charter read its largest worlds too early.
- **No lottery** at −8 with 1,000, 4,000 and 16,000 cells, and at −5.5 with 8,000. The full rule at −5.5 is run at 4,000 and 8,000 to match. Both prices are among those that have settled.
- **No price** with 500 to 8,000 cells.
- **Rewriting allowed** with 1,000, 4,000 and 16,000 cells.
- **Cells of four sites** at −4, a price that settled [before](../growth_law/REPORT.md), with 1,000, 2,000 and 8,000 cells.
- **Neither price nor lottery** with 1,000 and 4,000 cells. Recorded, not scored.
- Two worlds each, from two unlike starts.
- **The widest moment** is found by a reading that needs no clock, since some of these worlds have none. A cell stands halfway between its earliest and its latest place along chains of writing. For the full rule the old reading is recorded next to it.

**Sweeps, stated here because last time they were not:**

| Worlds | To settle | To score |
|---|---|---|
| Full rule, 16,000 / 8,000 / 4,000 cells | 130,000 / 100,000 / 50,000 | 60,000 / 60,000 / 40,000 |
| Full rule at −5.5, 8,000 / 4,000 cells | 110,000 / 60,000 | 60,000 / 40,000 |
| No lottery, 16,000 cells, and 8,000 at −5.5 | 30,000 / 20,000 | 40,000 / 40,000 |
| No price, 8,000 cells | 110,000 | 40,000 |
| Rewriting allowed, all sizes | 5,000 | 5,000 |
| Cells of four sites, 8,000 cells | 30,000 | 90,000 |

The rest are in [the code](hold.py). In the last charters the full rule at 16,000 cells took 100,000 to 120,000 sweeps to settle. Without the lottery, worlds of 2,000 cells settled within a few thousand.

## Gates

1. The engine matches [exact counts](exact.py) of the smallest worlds for every switch: 10 ratios, each within four standard errors or 1%.
2. **The worlds the verdict rests on have settled.** These are the full rule at 4,000, 8,000 and 16,000 cells, and at −5.5 with 4,000 and 8,000. They are also no lottery at 16,000, and at −5.5 with 8,000, and cells of four sites at 8,000. In each, the leads from the two starts agree within 3 points. The two halves of the runs, both starts together, agree within 2.5.
3. **The full rule is held again:** at 16,000 cells its lead is more than 3, by more than three standard errors.
4. Typical spaces from two unlike starts agree within 2 points everywhere.
5. Without the lottery, space at the largest size falls inside the range of sizes run with it.

If any of these fails, the verdict is "not decided".

A point is a logarithm times 100, close to one percent.

## The rule

**The lottery.** Take the share of the lead that is left, at −8 with 16,000 cells and at −5.5 with 8,000.

| Answer | Share left |
|---|---|
| **Holds** | Less than half, by two errors |
| **Works against** | At least 1.25, and more than 1 by two errors |
| **Not needed** | At least 0.8 |
| **Helps** | Less than 1 by two errors |
| **Unclear** | Anything else, or an error above 0.2 |

They are tried in this order. The two prices must agree. "Holds" and "helps" together count as "helps". "Not needed" and "works against" together count as "not needed". Any other mixture is "unclear".

**The price.** "Needed for space to grow" if, without it, space grows with less than half the power it has with it. Otherwise it is judged by the share of the lead, as the lottery is.

**Writing once.** "Needed for one whole space" if, without it, fewer than 5% of readings at every size show one whole closed space.

**Cells of four sites.** "Held there too" if space has gone more than 0.2 of the way from typical to ordinary, by three errors. "Not held there" if less than 0.2, by two. Otherwise, or with an error above 0.1, "unclear".

**The verdict:**

- the lottery holds space, or does part of the holding, or
- it is not the lottery. If the price and writing once are both needed as above, then the holding comes with the parts that make a large whole space at all, and it cannot be taken from them by this method, or
- unclear.

How often the rule would give each answer about the lottery, if each mean lead is uncertain by 0.6 points ([numbers](power.json)):

| Share really left | Holds | Helps | Not needed | Works against | Unclear |
|---|---|---|---|---|---|
| 0 | 99% | 1% | 0% | 0% | 0% |
| 0.25 | 42% | 58% | 0% | 0% | 0% |
| 0.5 | 0% | 92% | 0% | 0% | 8% |
| 0.8 | 0% | 13% | 24% | 0% | 64% |
| 1 | 0% | 0% | 79% | 0% | 21% |
| 1.5 | 0% | 0% | 19% | 28% | 54% |

So the test is good at telling "all of it" from "none of it", and weak near 0.8. Worlds that have settled would miss gate 2 by bad luck about 3% of the time.

## What I have already seen

- Everything in the earlier charters. At 8,000 cells and a price of −8 space has about 780 cells, and the full rule's lead is about 6.
- In the trials: sizes, settling, how long worlds last, and whether space is whole. **I have not looked at any lead over typical space with a part switched off.**
- Ordinary and typical spaces of two dimensions.
- The trials gave away most of the answers about the price and writing once. Those two parts of the test confirm at larger sizes what small worlds showed. The lottery and the cells of four sites are the open questions.

## Decision

- **A part that is named has been shown to do work that is still not enough.** It enters no gate of the [ledger](../no_outside_mirror/LEDGER.md) and removes no line.
- If the lottery holds space, the next question is why a fair pace keeps space in shape, and whether anything in GRUT would make it do so more strongly.
- If it is not the lottery, the lottery can be left out of the search, and the next question is about the price and writing once together.
- **None of this is a reason to go back to the price scan.** Nothing about the arrow of time is part of this test.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits, known in advance

- The lottery is judged at two prices and one large size each.
- Without a part, space may have more or fewer sites for each cell. Typical spaces match both counts. The full rule's own lead is matched in cells only.
- "Cells of four sites" changes the dimension of space as well as the cells. It can show whether the holding is special to cells of five sites. It cannot show how the cells do it.

Seeds are new, from 27125200, 27125300 and 27125500.
