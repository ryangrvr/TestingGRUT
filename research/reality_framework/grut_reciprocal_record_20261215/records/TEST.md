# Can what is remembered hold space in shape? The test, fixed in advance

26 December 2026. Written, committed and pushed before any distance was looked at. The run takes minutes.

## The idea

In the first write the source stays recoverable. So let each record keep **where it came from**: a site that holds something knows from which neighbour it had it. Then a thing that was passed on through space is a tree on its sites, with the first holder at the root.

Let every step be possible in both directions and equally likely. Then two rules follow, and neither is added:

- A new link carries nothing, so **only a link that carries nothing can go.**
- A new site is told by a neighbour, so **only a site that has told nobody can go.**

And every space counts **once for each way the things could have been passed on through it.** That is its number of spanning trees, once for each thing. Unlike a count of places, this depends on the whole shape.

## Why this can do what earlier ideas could not

[Counting pieces gives typical space](../on_paper/DISTANCE.md), with no lead at all. On saved spaces with equal counts, ordinary space has *more* ways to pass a thing on than typical space, by factors of e¹⁸, e⁵² and e¹³³ at 448, 963 and 2,010 cells. The four kinds of space line up in the order of their distances: typical, one half of a history, whole histories, ordinary. This is what made me look.

## The four conditions

1. **What it could change.** The distance requirement, which nothing meets yet. A pass takes no line off the [ledger](../no_outside_mirror/LEDGER.md). It would name a source for what is missing.
2. **What I expect.** One thing alone falls behind. Others [put a pair of trees on such spaces](https://arxiv.org/abs/2507.01604) and still found the crumpled and the branched kind. But a tree count belongs to a field without a lowest frequency, and such a field pulls alike at every width. So each further thing should help: the gap to the ordinary power should shrink about like 1 over the number of things.
3. **That it can answer.** The sampler matches the exact counts. In a pilot, runs from both sides agreed within the noise after seconds. I had only the gaps printed, and no distance.
4. **What the outcomes mean** is below. It takes about a quarter of an hour.

## Design

Spaces at fixed counts: 448, 963, 2,010, 4,144 and 8,412 cells, with 80, 160, 320, 640 and 1,280 sites, as in ordinary space. The number of things is 0, 1, 2, 4 or 8. Eight runs each, half started from the smallest space and half from ordinary ones.

**No world is grown.** This asks what the weight does to space at one moment, and nothing about time.

## The rule

Shares are points gained on typical space between two sizes, as a share of what ordinary space gains. A point is close to one percent of distance.

| Answer, for each number of things | When |
|---|---|
| **Keeps up** | The share over all sizes and that of the last doubling are both within 0.1 of 1, or within two errors, with errors of at most 0.05 and 0.15 |
| **Falls behind** | Both are below 1 by three errors, and it does not keep up |
| **Runs ahead** | Both are above 1 by three errors, and it does not keep up |
| **Unclear** | Anything else |

**Do more things help?** Yes, if the gap to the ordinary power over the last two doublings shrinks by three errors at each step from 1 to 2 to 4 to 8 things.

**Checks.** The sampler matches the exact counts. The two kinds of start end within 2 points. The later half of the reading is within 2 points of the earlier half. With nothing passed on, typical space comes out as before within 1 point. If one fails, nothing is decided.

**Changed after the run and before any distance was read.** Three of the 200 runs failed, all with 8 things. They never had exactly the number of sites asked for, because with 8 trees a site can hardly ever be taken out. They are run once more, with other seeds and ten times the patience. If one fails again, 8 things are left out and marked "not decided", and "do more things help" is asked from 1 to 2 to 4.

## Decision

- **If some number of things keeps up,** memory of where things came from is a candidate for what holds space in shape. Then it has to be asked what the number of things is, and whether growth works too.
- **If more things help but none keeps up,** it is the right kind of pull and too weak at these numbers.
- **If more things do not help,** the idea is ruled out.
- In every case B/C stands, and no line leaves the ledger.
