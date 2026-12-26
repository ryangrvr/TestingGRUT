# Pair step plus tree weight: the ticket's gates, frozen

26 December 2026. Branch `claude/pair-tree-20261226`, from `claude/repaired-rule-20261225`. **Frozen before any distance from these runs was read.**

## What is tested

> A weight that counts, for each thing remembered, the number of spanning trees on the sites, after a first pair chosen by 00 ↔ 11, keeps at least 0.8 of the ordinary pace between 448 and 2,010 cells when 16 things are remembered.

**The runs are those of [MANY.md](../records/MANY.md).** They ask the same question at the same sizes, were frozen and pushed first, and were already going when the ticket came. Its gates are added here as a second rule on the same runs. Nothing is run twice for the same question. New are the baseline runs for 1 and 2 things, with the same sampler.

## Gates, as in the ticket

| Gate | Limit |
|---|---|
| Settling | The two kinds of start end within 2 points at every size |
| Pace | Share of the ordinary gain at least 0.8, with an error of at most 0.05, for 16 things |
| Crowd | At most 30 at 2,010 cells |
| **Killed** | The share is below 0.5 by three errors, or the weight does not depend on shape |

If settling fails, it is "not decided". If a control fails, nothing counts.

## Six corrections to the ticket, made before the freeze

1. **The pace gate had no upper limit.** Spaces stretched far beyond ordinary would have passed. In a pilot I saw only drifts, and they suggest just that. So I add a gate: a share of at most 1.2.
2. **The crowd gate could not fail as written.** Mean cells per site is fixed by the counts, at 25.1. I use the crowd an average cell sees, which is 26.6 in ordinary space.
3. **The baseline numbers belong to another range.** 0.073 and 0.192 are for 448 to 8,412 cells. For 448 to 2,010 the same runs gave 0.050 and 0.149. The baseline is compared size by size.
4. **The locality audit fits the law and not the sampler.** The steps of the law read only neighbours. A sampler that computes the number of trees from all links at once does not, and cannot. It gives the same weight, and that is checked on small spaces.
5. **"Copies unchanged, or up by two or one" cannot hold on every step.** Each step has its reverse, so copies also go down by one or two.
6. **A pass would not remove line 1 of the [ledger](../no_outside_mirror/LEDGER.md).** Route 2 says that no cell is written. The rule in the ticket still has five-site cells, and they supply the three dimensions. The number of things is not fixed by anything on the page either.

**Changed after the run and before any distance was read.** Two of the 20 runs with 16 things (963 and 448 cells) never had exactly the counts asked for. They are run once more, with other seeds and ten times the patience. If one fails again, 16 things are "not decided".

## Controls

- **Baseline:** 1 and 2 things give the same distances as [before](../records/passed.json), within three errors or half a point.
- **Exact:** the rule for how a step changes the number of trees agrees with counting them outright, on every space of at most 7 sites, to 1e-10.
- **Wrong parts:** two spaces with equal counts and different distances. If their numbers of trees, summed over which pair was first, differ by 1% or more, the shape matters.

## Limits of what a result would mean

This is a weight on space at one moment. No world is grown. [The combined rule](../records/COMBINED.md) has already shown that one thing, one equation at every place and the pair step leave a single state and a size that runs away. Nothing here changes that.

## Boundary

Score once, commit the raw score, stop. No merge, and no edit to `GRUT_WORKING_THEORY.md`.
