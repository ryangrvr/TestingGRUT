# With many things remembered, does space become ordinary? Fixed in advance

26 December 2026. Written, committed and pushed before any distance was read. About 25 minutes.

**It finishes the question that [the last test](SPACE.md#4-the-test) could not decide.** The question and the rule are the same. New is a [sampler](many.cpp) that computes the number of trees from the links, so that no link is ever blocked. It matches the exact counts.

## Design

448, 963 and 2,010 cells, with 80, 160 and 320 sites. 0, 4, 6, 8 and 16 things. Eight runs each, and four at the largest size, half from the smallest space and half from ordinary ones. During the run the number of sites is capped at 5% above the target, or 8 sites. That does not change what is read, because only spaces with exactly the target counts are.

## The rule

As [before](TEST.md#the-rule): **keeps up**, **falls behind**, **runs ahead** or **unclear**, from the share of the ordinary gain between the smallest and the largest size, and in the last doubling.

**Each number of things is judged by itself.** It counts only if

- the sampler matches the exact counts within five errors,
- typical space comes out as before within 1 point,
- the two kinds of start end within 3 points of each other,
- and the later half of the reading is within 3 points of the earlier half.

The last two limits are wider than before, 3 and not 2, because these spaces wander more.

**Changed after the run and before any distance was read.** Two of the 20 runs with 16 things (963 and 448 cells) never had exactly the counts asked for. They are run once more, with other seeds and ten times the patience. If one fails again, 16 things are "not decided".

## What I have seen, and what I expect

In the pilot I had only gaps and drifts printed. With 4 things the two starts met. With 8 and 16 things, spaces that began as ordinary ones drifted *up*, by 24 and 35 points at 2,010 cells. So I expect: 4 things fall behind, and 8 and 16 run ahead. That would be spaces stretched out like trees or tubes. If so, there is no number of things at which space becomes ordinary by itself. There would only be a change from one wrong kind to the other.

## Decision

- **Some number keeps up, and its neighbours do too:** many things remembered can make space ordinary at these sizes.
- **It goes from falling behind to running ahead:** counting ways to pass things on does not make space ordinary, whatever the number. If one number in between happens to fit, that is a crossing and not a success.
- B/C stands in every case, and no line leaves the [ledger](../no_outside_mirror/LEDGER.md).
