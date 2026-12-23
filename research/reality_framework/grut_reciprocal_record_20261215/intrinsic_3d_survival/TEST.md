# Can a network keep its dimension when distance is only the number of links?

23 December 2026. Written, committed and pushed before the scored run. This is the first of the three gates in the [ledger](../no_outside_mirror/LEDGER.md#next).

## Question

[The last test](../no_outside_mirror/REPORT.md) traced gravity's mass to links that stay fixed while a separate space is sheared around them. The repair is to drop the separate space and read distance from the links. That only works if the network keeps its shape while the links change. What does it take?

## What is already known

This is well-studied ground, and a pass here would not be a discovery.

- Networks of cells with no order, called Euclidean dynamical triangulations, crumple or grow into trees. The two are separated by a discontinuous transition in [three](https://arxiv.org/abs/hep-lat/9910003) and in [four](https://arxiv.org/abs/1503.03706) dimensions.
- Networks of cells laid in causal order, [causal dynamical triangulations](https://arxiv.org/abs/hep-th/0505154) (Ambjørn, Jurkiewicz and Loll), form an extended universe. With 181,000 four-dimensional cells the walk dimension is 4.02 ± 0.1 and the dimension from size is 3.8 ± 0.25. A single moment reads about 3 by distance and 1.56 ± 0.1 by walking.
- In two dimensions of space plus time, [no preferred slicing into moments is needed](https://arxiv.org/abs/1307.5469).

What the test adds is the comparison GRUT needs: the same cells, moves and readings, with one part of the order added at a time, next to GRUT's own free swaps. It also fixes what has to be entered in the ledger.

## What is supplied

A cell is D + 1 sites, all linked to each other. Each side of a cell is shared with exactly one other cell. **This puts the dimension in at the smallest scale.** The question is whether it survives at large scales, where nothing protects it. There are no coordinates, distances, frames or directions.

Networks have weight exp(a·sites − b·M − c·cells), where M counts cells with all but one site in a single moment. The weight c is tuned to hold the number of cells. The moves sample whole histories. They are not the motion of a network through time.

| Arm | Rule |
|---|---|
| Free swaps | Links trade ends anywhere, at GRUT's price of 2/7 for each broken square |
| No order | Any local exchange of cells ([Pachner moves](https://en.wikipedia.org/wiki/Pachner_moves)) |
| Birth order | Each site keeps the moment it was made in. Each cell joins two successive moments |
| One-way order | As above, and each wall inside a moment has one cell before it and one after. History cannot fold back |

The last two differ by one rule. It is the network form of GRUT's first write: a moment is written once, with one before and one after.

**Two of space, or three.** If layers are laid down by becoming, the layers are time. So three-dimensional cells give two dimensions of space plus becoming. Three dimensions of space need four-dimensional cells. Both are run. The four-dimensional cells with one-way order use a = 5.8 and b = 0.6, the published setting.

**What can settle.** In development, three-dimensional cells settled in the time available. Four-dimensional cells did not. Two runs of 16,000 cells stayed 8.4 and 12.7 moments thick. So the size of the four-dimensional body is not scored. Only readings that settle locally are.

## Readings

- **Growth:** how the middle distance between cells grows with their number n. In D dimensions it grows as n^(1/D).
- **Walk:** how fast the chance of a random walker being back at its start falls, between 30 and 100 steps. With layers, distances and walks start next to the fullest moment.
- **An arm holds D dimensions** only if both readings are within 20% of D, in both halves of the scored sweeps. For the arms expected to fail, either half holding counts as a failure of the gate.
- **Body:** the unbroken run of moments around the fullest one that stay above 15% of its size. There is one body if it is at least 4 moments thick and holds at least 75% of the content.

## What development changed

- **The readings can be fooled.** Between 2,000 and 8,000 cells, an unordered four-dimensional network at a = 0 read 4.6 by growth and 3.3 by walking, so it passed. [Published work](https://arxiv.org/abs/1503.03706) finds only crumpled and tree-like phases in this family, and its distances were still changing. That setting, with or without birth order, is run and reported but not scored.
- **A network that is still settling can drift through three.** So the unordered arms run at 4,000 and 16,000 cells, long enough to settle, and each half is read separately.
- **A hub test was tried and dropped.** The share of cells at the busiest site shrinks with size in every arm, so it separates nothing.
- **Walks started in the thin thread mislead.** They read too low, so walks start next to the fullest moment, as in the published work.

## Gates

1. The engine matches exact counts of the smallest closed networks within 2%. On flat grids the readings are within 7% of the truth.
2. Free swaps lose three dimensions (growth reading above 5 between 1,728 and 32,768 sites).
3. No order: none of eight scored settings holds its dimension. They are a = 0, 2, 3, 4 and 5 in three dimensions, and 2, 3 and 5 in four.
4. Birth order alone: none of the same eight settings holds its dimension.
5. One-way order, three-dimensional cells: one body at every size, from both starts, at a = 0, 1 and 2.
6. Narrow and wide starts agree in thickness within 20%.
7. At a = 1, from 8,000 to 32,000 cells, the network holds three dimensions. Thickness and the size of a moment also give 3 ± 0.6.
8. At a = 0 and 2 it holds three dimensions.
9. One-way order, four-dimensional cells: one body from both starts, at 16,000 and 64,000 cells.
10. A single moment of that body is 3 ± 0.6 dimensional by distance.
11. The walk dimension of the whole climbs with the length of the walk, and exceeds 2.4 between 100 and 300 steps at 64,000 cells.

**Predicted to fail.** These are recorded whatever they show.

- One-way order at a = 6 keeps one body. In development it broke into separate moments.
- A single moment is smooth space. In development its walk dimension was near 1.5, as published.
- The whole reads 4 ± 0.8 with 64,000 four-dimensional cells. In development it read 2.5 and was still climbing.

## Decision

- **Gate 3, 4 or 5 to 8 fails:** the claim about what the order does is wrong and is withdrawn.
- **Gates 5 to 11 pass:** the first gate in the ledger is passed for a network of cells with one-way order. The ledger gains two rules, cells and one-way order. It does not lose the separate space until light, records and growth have been moved onto such a network.
- **Either way:** this does not derive the number three, show a gravitational wave, or predict anything new. The B/C verdict stands.

Seeds are new, from 27123101. Settings and gates came from development runs with other seeds. `space.py` holds the code for every run and gate.
