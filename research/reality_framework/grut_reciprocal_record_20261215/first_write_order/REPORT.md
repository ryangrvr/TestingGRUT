# The first write gives history its order. A clock gives it extent.

23 December 2026. [Derivation](DERIVATION.md) · First test: [fixed in advance](TEST.md), [result](FIRST_RUN.md), [scores](once.json) · Second test: [fixed in advance](second/TEST.md), [scores](second/twice.json), [longer runs](second/longer.json) · [Check on raw worlds](after.json) · `bash replay.sh scratch`

## Result

**The one-way order is derived.** [The last test](../intrinsic_3d_survival/REPORT.md) had to put it in by hand. In the smallest slot that can hold a record, a second write erases the first. So if every piece of a cell carries one such record, each piece is written once. From that and cells alone it follows that:

- every wall has one cell before it and one after,
- space never splits, merges or grows a handle,
- a closed world is a sphere, so its overall shape does not have to be supplied,
- there are only exponentially many such worlds, so they cannot dissolve the way GRUT's free swaps did.

**Order is not enough.** In simulation, with three-dimensional cells, it takes the first write and a clock together to give a world any extent:

| | No clock | With a clock |
|---|---|---|
| **Pieces may be rewritten** | Crumples or becomes a tree ([last test](../intrinsic_3d_survival/REPORT.md)) | Everything happens at once. Duration stays at 2.13 from 2,000 to 8,000 cells |
| **Every piece written once** | Time winds through all of space like a thread. Its longest chain grows as N^0.85 | One body, with the round profile of an expanding and contracting universe |

**Its growth law is not shown.** Six of nine gates passed in the second test. The three that failed are the ones that say duration grows as N^(1/3) and space as N^(2/3). By the rule fixed in advance, that part of the claim is withdrawn.

Nothing here tests three dimensions of space. The B/C verdict stands, with zero confirmed novel predictions.

## The two tests

The first test failed five of nine gates. One was the solved two-dimensional case, so by its own rule nothing in it counted. The engine was too slow. It gave only 3 to 5 independent readings in the largest worlds.

The second test used a faster engine with the same weights, larger worlds, and an exact target for the solved case.

| Gate | Second test |
|---|---|
| 1. Engine against brute-force counts | Passed, 14 of 14 |
| 2. Solved case | Passed. Duration grows as N^0.50, exactly 0.54 at these sizes. Space 0.49, exactly 0.47 |
| 3. First write alone: longest chain faster than N^0.6 | Passed. 0.85 and 0.86 |
| 4. Clock alone: duration slower than N^0.1 | Passed. 0.00 |
| 5. Both: duration as N^(1/3), within 0.05 | **Failed.** 0.43 and 0.39 |
| 6. Both: space as N^(2/3), within 0.05 | **Failed.** 0.58 and 0.61 |
| 7. Fat and long starts agree within 15% | **Failed** at 16,000 cells: 35 against 48, and 33 against 42 |
| 8. Round-world profile, cos², within 6% | Passed. 2.4% to 5.7% |
| 9. Busiest site loses its share | Passed |

As predicted, the middle distance grows too slowly for three dimensions (0.27 and 0.24), as in the last test and in [published work](https://arxiv.org/abs/2208.12718). At a = 4 the world thins to a thread.

**Why gates 5 to 7 failed.** The long starts were still shrinking. We then let the worlds of 8,000 cells run four times longer. This was after the score and does not change it. The long starts came down from 60 and 49 and met the fat ones at about 30 and 28. So these worlds do have a definite size. With settled values from 2,000 to 8,000 cells, duration grows as N^0.40 and N^0.38. That is close to one third and has not been shown to be one third. Whether it gets there in larger worlds is open.

## Checked on raw worlds

A separate program read finished worlds and checked them at 39 stages each.

| | Written once (three worlds) | Clock alone |
|---|---|---|
| Pieces written exactly once | All | 46% |
| Most times one piece was written | 1 | 33 |
| Stages at which space is one closed sphere | 39 of 39 | 0 of 39 |

In four-dimensional cells, space was checked to be closed, in one piece, and with the right Euler number.

## What this means for GRUT

- **A rule has been traded for a premise.** The one-way rule goes. In its place stands the premise that every piece of a cell carries one smallest record, and that a cell writes every piece it does not receive. That is closer to what GRUT already says, but it is still a premise.
- **The first write has no arrow.** Read backwards, every such history is again one that the rule allows, with the same number of cells and sites. So the first write says that history has an order. It does not say which way it runs. GRUT needs another source for that.
- **Pace is a separate ingredient.** Nothing in the first write makes the parts of space advance together. We supplied it with a clock. It adds no new number, because the cost of an open record only sets the unit of time. *Corrected later the same day:* an earlier version called this clock shared by the whole world. [It compares only cells that touch](../inside_clock/DERIVATION.md), and it is the same as a fair lottery with no times.
- **Cells and their dimension are still supplied.**

## Limits

- **Three dimensions of space are untested.** They need four-dimensional cells. Those worlds do not settle even with the new engine. At 16,000 cells two starts sit at durations of 21 and 39.
- Three-dimensional cells give two dimensions of space plus time.
- An extended world without fixed moments is [known](https://arxiv.org/abs/1307.5469) in 2 + 1 dimensions, by a different local rule. With a clock, our model is close to a continuous-time form of the same family. The new part is where the rule comes from, and the separation of order from pace.
- The weights are chosen: one number for sites and one for cells. The histories are summed over. They are not grown step by step.
- No wave has been looked for.
