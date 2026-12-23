# A space made only of links needs a one-way order, and even then it is not yet three-dimensional

23 December 2026. [Fixed in advance](TEST.md) · [Scores](space.json) · [Independent check](after.json) · [Larger runs](larger.json) · `bash replay.sh scratch`

## Result

**Two of eleven gates failed, and they are the ones that matter most.** A network whose only distances are its links keeps one extended body if its moments follow a one-way order. Without that order it collapses every time. But distances in the body grow too slowly for three dimensions. By the rule fixed in advance, the claim that one-way order holds three dimensions is withdrawn.

| Arm | What happened |
|---|---|
| Free swaps, GRUT's price | From 1,728 to 32,768 sites the mean distance grows 1.4 times. Three dimensions need 2.67 |
| No order | None of eight scored settings holds its dimension |
| Birth order alone | None of eight scored settings holds its dimension |
| One-way order, three-dimensional cells | One body at every size from 8,000 to 32,000 cells, from narrow and wide starts, at a = 0, 1 and 2. **By distance it reads 4.7, 4.4 and 4.5, not 3** |
| One-way order, four-dimensional cells | One body from both starts. A single moment reads 2.7 dimensions by distance |

Three things were predicted to fail, and did. At a = 6 one-way order breaks into separate moments. A single moment is not smooth space: its walk dimension is 1.47. The whole body of 64,000 four-dimensional cells reads 2.4 by walks of 30 to 100 steps, still climbing with the length of the walk.

Most of this was known. [Causal dynamical triangulations](https://arxiv.org/abs/hep-th/0505154) is a research program built on this kind of order. What is new for GRUT is the comparison, and what it says about GRUT's own rules.

## What the one-way rule does

Give every site the moment it was made in, and let each cell join two successive moments. That is birth order. It is not enough. In the four networks checked from raw data, 79 to 91% of the walls inside a moment have both neighbours on the same side of time. History folds back and forth and does not move on. At low a the network crumples, mostly between two moments. At high a it grows into a tree.

Now add one rule: each wall has one cell before it and one after. No wall is folded, and one body forms. In three dimensions its moments swell and shrink as cos², within about 2% at 32,000 cells. That is the profile of a round universe, [as published](https://arxiv.org/abs/2208.12718). Nothing in the rules asks for it.

The rule reads like GRUT's first write, in which a moment is written once, with one before and one after. **That is a resemblance. It has not been derived.**

## Why the distance gates failed

**My first explanation was wrong.** I suspected a fixed offset added to every distance. The spread of the distances has no offset, and it grows just as slowly. In crumpled networks the spread stays flat, as it should, so the reading works.

**The slow growth is real at these sizes.** Count the cells within r steps of the middle, and compare with 2r. On a flat grid the exponent levels off just under 3. In the one-way network its peak is 3.2, 3.4, 3.6 and 3.8 at 8,000, 16,000, 32,000 and 64,000 cells. It has not levelled off.

**Others have seen the source.** A single moment of three-dimensional cells is a surface. At sizes well beyond ours, [Brunekreef and Loll](https://arxiv.org/abs/2208.12718) find that such surfaces grow with distance like something of 2.9 to 3.1 dimensions, and show no consistent scaling with size. So space there is folded more tightly than its pieces. That is the likely reason the whole reads above three. It was not tested here.

**The readings disagree with each other.** At a = 1 long walks read 3.04. Thickness read 3.1, but that is weaker than it looks. At 64,000 cells the thickness ran from 15 to 26 depending on the start, so it had not settled.

The four runs at 64,000 cells and the counts above were made after the scored run. They explore the failure and do not change the score.

## What this means for GRUT

- **The first gate in the ledger is not passed.** It asked for a network that stays three-dimensional with no space or direction supplied. This one supplies the dimension in its cells and an order in its moments, and still does not read three.
- **The route is not closed either.** Three-dimensional space needs four-dimensional cells. There, a published run with 181,000 cells gives 4.02 ± 0.1 by walking. A series of runs with up to 160,000 cells of one type, 362,000 in all, gives 3.8 ± 0.25 by size. A single moment reads about 3 by distance. Ours were too small and too slow to settle to check that.
- **GRUT's present growth cannot supply this.** Free swaps destroy distance. Birth order, which GRUT has, is not enough. The one-way rule would be new.
- **A price in the ledger.** Adopting this network would add two rules, cells and one-way order. It would remove the separate space only once light, records and growth had been moved onto it.
- **A single moment is rough.** It reads near 3 by distance and near 1.5 by walking. If this is GRUT's space, space is smooth only over a stretch of becoming, and not at an instant.

## A limit that does not carry over

[An earlier result](../live_graph_survival/REPORT.md) capped any wave made of link swaps at a strength falling as N^(−1/2). That came from sharing one fixed rate among all possible links. Local moves escape it. Let each move act at a fixed rate γ and change at most r links, and let each link take part in at most z available moves. For a pattern X = Σ f_e n_e with Σ f_e² = 1, one move shifts X by an amount whose square is at most r Σ f_e² over the links it touches. Summed over moves, the same double commutator is at most of order γ r z, with no N in it.

So the earlier wall does not forbid a wave in the wiring here. It does not show that there is one. The founders of the causal program wrote of gravitons as [something still to be tested](https://arxiv.org/abs/hep-th/0505154), and a brief search found no report of one. *Added later the same day:* a [2026 study](https://arxiv.org/abs/2504.11047) of curvature correlations at up to 320,000 cells of one type finds them falling off exponentially, as for something with mass. Its authors call this at most a hint.

## Checks and limits

- The engine matches exact counts of the smallest closed networks within 2%, the frozen tolerance. In development, two versions with different moves agreed within half a standard error in every reading compared.
- Ten raw networks were read by a separate program. Each side of a cell is shared by exactly two cells. In the two one-way networks each cell joins successive moments, no wall is folded, and each moment is one closed piece.
- Before the freeze, my definition of holding a dimension was fooled by a crumpled network of 8,000 cells. That setting is reported but not scored. At the final sizes it does not hold either.
- The moves sample whole histories. They are not a network growing step by step.
- The settings scored are samples. A narrow window between them was not excluded here. [Published work](https://arxiv.org/abs/hep-lat/9910003) on the plain unordered model finds a sudden jump there.

**The B/C verdict stands, with zero confirmed novel predictions.** Nothing here derives the number three.

## Corrections, 23 December 2026

- An earlier version said that the size dimension of 3.8 ± 0.25 came from runs with 181,000 cells. It comes from the series described above. The walk dimension does come from 181,000 cells.
- The one-way order that this test supplied by hand has since been [derived from the first write](../first_write_order/DERIVATION.md), given cells.
