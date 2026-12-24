# What holds space in shape: not the lottery

24 December 2026. [Charter, fixed in advance](TEST.md) · [Scores](hold.json) · [Further reading of the runs](after.json) · `bash replay.sh scratch`

## Result

**The verdict is "not the lottery".** With the lottery switched off, space at one instant is still farther across than a typical random space with the same counts, by about as much as before.

By the frozen rule, the holding comes with the parts that make a large whole space at all: the price of sites and writing once. This method cannot take it away from them, because without either one there is no large whole space left to measure.

| Part | Switched off | Answer |
|---|---|---|
| **The lottery** | At −8, 1.05 ± 0.07 of the lead is left. At −5.5, 0.88 ± 0.05 | **Not needed** |
| **The price of sites** | Space grows only as the 0.12 power of the world, against 0.69 with the price. Worlds of 8,000 cells have a space of 62 cells | **Needed for space to grow** |
| **Writing once** | No reading out of any world shows one whole space. At 16,000 cells it lies in about 200 pieces | **Needed for one whole space** |
| **The cells** | Cannot be switched off. With cells of four sites the frozen answer is "held there too" | **Do not rely on this one.** See below |

All five gates passed:

| Gate | Result |
|---|---|
| 1. The engine matches exact counts for every switch | Passed, 10 of 10 |
| 2. The worlds the verdict rests on have settled | Passed. Starts within 1.2 points, halves within 1.4 |
| 3. The full rule is held again | Passed. Its lead at 16,000 cells is 7.1 ± 0.2 |
| 4. Typical spaces from two starts agree | Passed, within 0.8 points everywhere |
| 5. The lottery is compared inside the sizes run | Passed |

A point is a logarithm times 100, close to one percent.

## The lottery

| Price and world | Cells in space | Lead without the lottery | The rule's own lead at that size | Share left | Answer |
|---|---|---|---|---|---|
| −8, 1,000 | 191 | 1.1 ± 0.2 | 2.6 ± 0.2 | 0.43 ± 0.09 | Not scored |
| −8, 4,000 | 474 | 4.2 ± 0.2 | 5.2 ± 0.3 | 0.81 ± 0.06 | Not scored |
| **−8, 16,000** | 1,236 | 7.0 ± 0.4 | 6.7 ± 0.2 | **1.05 ± 0.07** | Not needed |
| **−5.5, 8,000** | 712 | 6.7 ± 0.3 | 7.5 ± 0.2 | **0.88 ± 0.05** | Not needed |

**The lottery is not what holds space. It seems to help a little.** Three things point that way, and none was scored:

- In small worlds the lottery does matter. At 191 cells more than half the lead goes with it.
- At −5.5 the share left is below 1 by a little over two errors. The frozen rule calls anything from 0.8 up "not needed".
- Without the lottery, space has a few percent more sites for each cell, and more sites go with a larger lead. The charter named this limit in advance. Matched in sites as well as cells, the share left is about 0.8 at both prices, each ± 0.08. That comes from a plane fitted to only six readings of the full rule, so it is rough.

So at the largest sizes about four fifths of the holding or more is there without the lottery.

**One of the scored worlds had not finished settling.** At −5.5 without the lottery, the lead in one world fell from 8.4 to 5.4 while it was scored. The gate looks at both worlds together, so it passed. I therefore grew four more such worlds from new seeds and let them settle twice as long. Their mean lead is 6.7 ± 0.2, and the share left is **0.87 ± 0.03**, against 0.88 as scored. The answer holds.

Across those four the lead still slips a little, from 7.1 in the first fifth of the run to 6.5 in the last. Taking only the last two fifths would make the share 0.83. So at −5.5 the lottery does do a small part, about an eighth to a sixth. It does not do most of it.

## The price and writing once

These went as the short trials had shown.

- **Without the price** space stays between 45 and 62 cells while the world grows from 500 to 8,000. Its lead is zero within errors. That says nothing about holding, because the full rule's own lead is also near zero in spaces that small.
- **With rewriting allowed** the front breaks up: about 14, 52 and 200 pieces in worlds of 1,000, 4,000 and 16,000 cells. There is no single space to compare.

**One recorded reading is a hint.** With neither price nor lottery, a small space is left, of 101 and 139 cells. Its lead is small but not zero: 1.0 ± 0.3 and 1.9 ± 0.5. The full rule has 0.6 and 1.5 at those sizes. What the two have in common is writing once and the cells. This was not scored, and the spaces are too small to rest anything on.

## Cells of four sites: the answer came out, but the reading was a poor one

I expected "not held there". The frozen rule gave **"held there too"**. I do not think it shows that, and the fault is in the reading I chose.

I measured how far space has gone on the way from typical (0) to ordinary (1). At the scored size it had gone 1.31 of the way, so past ordinary.

| Triangles in space | Ours over typical | Ordinary over typical | Way |
|---|---|---|---|
| 120 | −6.9 | −9.7 | 0.71 |
| 182 | −8.5 | −10.0 | 0.85 |
| **416** | −8.4 | −6.4 | **1.31 ± 0.07** |

Our distance is about 8% below typical at both of the larger sizes. It is the yardstick that shrinks, because ordinary and typical spaces cross near 1,000 triangles. A steady gap on a shrinking yardstick looks like progress and is not.

What can be said is less. At these sizes two-dimensional space inside our worlds is not quite typical either: it is about 8% less far across, and its busiest site is quieter. A fixed gap like that does not contradict [the finding](https://arxiv.org/abs/2208.12718) that such spaces behave as typical ones do when they grow. In three dimensions the lead grows with size. Here it does not, as far as three sizes can tell.

So **whether the holding is special to cells of five sites is still open**, and nothing should be built on this answer.

## Checked after the score

Nothing here was fixed in advance. It changes no gate.

- **Other code reads the same distances,** in 82 spaces with the lottery, without it, and with cells of four.
- **The reading without a clock agrees with the old one.** For the full rule the two give the same lead within 0.4 points at every size.
- **Settled worlds agree with the last charter.** At −8 the full rule's lead at 16,000 cells is 7.1, where the correction made then gave 6.5 ± 0.4. The way from typical to ordinary is still a third.

## What this means for GRUT

- **The pace is not what gives space its shape.** The lottery is still what gives time its length. It can be left out of the search for what holds space.
- **The holding is there when every finished history simply counts once.** Then only three things are left that could do it: the price, writing once, and the cells. The next question is about the price and writing once together, as the charter said.
- **There is now a sharper way to ask it.** If every history counts once, how often a space turns up at an instant is the number of ways to reach it, times the number of ways to go on from it. Writing once means each cell changes space in one small place. So the question becomes: are spaces that can be built up and taken down in many ways, one cell at a time, also the ones that are farther across? That can be counted exactly in small spaces. It is a suggestion and has not been tested.
  *Corrected later the same day:* the product is not right when pieces are written once. The two halves must also fit, because a piece sealed on the way to a space may not be written again on the way on. [The next charter](../ways/TEST.md) counts one half, the ways to build a space.
- **The holding found here is still not enough.** With or without the lottery, large spaces have gone only about a third of the way from typical to ordinary at −8, and 0.6 at −5.5 in smaller ones. The first gate of the [ledger](../no_outside_mirror/LEDGER.md) is not entered and no line is removed.
- This is no reason to go back to the price scan. Nothing about the arrow of time was part of it.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits

- The lottery is judged at two prices and one large size each. Space has at most about 1,400 cells.
- "Needed" for the price and writing once means needed for a large whole space. It does not show that either one does the holding.
- The full rule's own lead is matched in cells. The match in sites as well is rough.
