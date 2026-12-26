# Step 1 of the route: the bench says yes when it should

26 December 2026. A control, and not a search. No world was grown, and no line is added. [Run it, half a minute](control.py) · [The route](../ROUTE.md)

## Outcome: passed

**The bench says yes to a law that is known to work, at both sizes. It says no to every spoiled version of it at the second size.** So a later "no" is not just a fault of the test.

It also showed that **my pass mark for step 2 was too weak.** See [below](#what-this-changes-in-step-2).

## The law

One dimension less: cells of four sites, and space is a closed surface of triangles. Each link carries 0 or 1, and no triangle has exactly one 1. A writing puts one cell on one, two or three triangles, under the same bans as in our rule. The state of a space is then the sum over what the new links carry, of the weight of the cell times the state of the new space.

This is the smallest [Turaev–Viro state sum](https://arxiv.org/abs/hep-th/9311155) that is not trivial. All its weights follow from the golden ratio, and there is no number to choose.

## What was asked

Is there a state that is one at the first cell and obeys the law at every place of every space? First with spaces of up to 7 sites, then with 8. The arithmetic is exact.

| Law | Up to 7 sites | Up to 8 | States left on small spaces, at the second size |
|---|---|---|---|
| **Known law, at every writing by itself** | **Yes** | **Yes** | **1** |
| The same, starting from the weight of one cell | Yes | Yes | 1 |
| The same, starting from twice that weight | No | No | |
| **Known law, at every wall** | **Yes** | **Yes** | **1** |
| **Known law, at every site** | **Yes** | **Yes** | 2 |
| Weight of a cell with six ones changed | Yes | **No** | |
| Weight of a cell with four ones changed | Yes | **No** | |
| Weight of a link changed | No | **No** | |
| Weight of a site changed | Yes | **No** | |
| Links carry nothing, one equation at every wall | Yes | **No** | |
| Today's kind of law, one equation for all of space | Yes | Yes | 3 of 4 |

Small spaces are those with at least two sites fewer than the largest.

- **The first size is lenient.** Three of the four spoiled laws passed it. Only the second size counts, as the route says.
- **It found the right state.** At the first cell the state has to be the weight of one cell. Twice that is refused.
- **Carrying something matters.** With nothing on the links, the same kind of law fails here too, as it did for [five-site cells](../PLACES.md). That was tried with one set of weights here.

## What this changes in step 2

**Under the known law only one state is left. So nothing can happen in it: there are no waves.** In one dimension less that is right, because gravity has none there. But laws of this kind are [known for five-site cells too](https://arxiv.org/abs/hep-th/9301062), and nothing travels in those either. Such a law would pass "a world can begin", and it would be useless to us.

So step 2 needs a third mark: **more than one state must be left on small spaces, and more of them as spaces grow.** The bench now counts this. And my sentence that nobody has done step 2 was too broad. Exact laws are known. One in which something travels is not, as far as I know.

## Limits

- The bench for five-site cells does not let links carry anything yet. That version needs its own control first, and the known law for five-site cells can serve.
- Counting the states that are left is a needed sign of waves, and not a proof of them.
- B/C stands, with zero confirmed novel predictions.
