# What holds a world together: writing once, a clock, or both?

23 December 2026. Written, committed and pushed before the scored run.

## Question

[The derivation](DERIVATION.md) shows that GRUT's first write, applied to every piece of every cell, gives history a one-way order and space a fixed topology. It does not say whether such a world has an extended shape, or whether it needs anything else. This test asks that, with no moments, no starting space and no coordinates.

## The four combinations

A world runs from one first cell to one last cell. Its weight is exp(a·sites − c·cells). The weight c is tuned to hold the number of cells.

| | No clock | With a clock |
|---|---|---|
| **Pieces may be rewritten** | The unordered arm of [the last test](../intrinsic_3d_survival/REPORT.md). It crumples or becomes a tree | *Clock alone.* Tested here |
| **Every piece written once** | *First write alone.* Every history counts once. Tested here | *Both.* Tested here |

With a clock, each cell has a time, and every open wall, written and not yet read, costs the same per unit of time. The clock is shared by the whole world. That is a real assumption, and it is a preferred time.

## What is already known

- [Jordan and Loll](https://arxiv.org/abs/1307.5469) found an extended universe in 2 + 1 dimensions without fixed moments, using local rules for light cones. A pass here would be close to their result and to [causal dynamical triangulations](https://arxiv.org/abs/hep-th/0505154) in general. It would not be a discovery about gravity.
- In two dimensions both ends are known. With every history counted once, the world is [a rough random surface](https://arxiv.org/abs/1511.04068). With a clock the model is a continuous-time form of the solved causal model, whose duration and space both grow as N^(1/2).

What is new for GRUT is that the order comes from the first write, and that the test separates the order from the pace.

## Readings

- **Duration and space.** With S the number of open walls at time t: duration = (∫S)²/∫S², and space = ∫S²/∫S. In a world of D dimensions they grow as N^(1/D) and N^(1−1/D), with N the number of cells.
- **Longest chain.** The longest run of cells in which each reads from the one before. It needs no clock.
- **Distance, walk and hub.** As in the last test.
- **Fat and long starts.** One grows quickly and is short. The other is first stretched into a thread, then fed to full size.

Three-dimensional cells give two dimensions of space plus time.

## Gates

1. The engine matches brute-force counts of the smallest worlds in all three versions, in 14 ratios.
2. In the solved two-dimensional case, duration and space grow as N^(1/2), within 0.1.
3. First write alone: the longest chain grows faster than N^0.6. It does not behave like time.
4. Clock alone: duration grows more slowly than N^0.1. Everything happens at once.
5. Both: duration grows as N^(1/3), within 0.05.
6. Both: space grows as N^(2/3), within 0.05.
7. Both: fat and long starts agree within 15% in duration at every size.
8. Both: space over time follows cos², a round world, within 6% at 4,000 and 8,000 cells.
9. Both: the busiest site loses its share of cells at every step up in size.

Gates 3 to 9 use three-dimensional cells at a = −2 and −4. Sizes run from 1,000 to 8,000 cells for *both*, and are 2,000 and 8,000 for the others.

**Predicted to fail.** Recorded whatever they show.

- The middle distance grows as N^(1/3). The last test and [published work](https://arxiv.org/abs/2208.12718) found it grows more slowly, because space is folded.
- At a = 4 there is still a body. In development the world thinned to a thread.
- With four-dimensional cells, fat and long starts agree. In development three starts at one setting gave durations of 12, 15 and 23. So nothing about three dimensions of space is scored.
- A history has a direction. The number of births should equal the number of deaths exactly.

## Decision

- **Gates 1 or 2 fail:** the engine or the readings are not trustworthy, and nothing else counts.
- **Gates 3 and 4 pass, 5 to 9 pass:** the first write and a clock are both needed, and together they hold a world with two dimensions of space. In the ledger the one-way order is then derived from the first write, and cells and the shared clock remain.
- **Any of 5 to 9 fails:** the claim that the two together hold an extended world is withdrawn.
- **Either way:** three dimensions of space, gravity's waves and the number D are untouched, and the B/C verdict stands.

Seeds are new, from 27123501. Settings and gates came from development runs with other seeds. `once.py` holds the code for every run and gate.
