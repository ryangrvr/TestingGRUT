# Why does space at one instant grow shortcuts?

24 December 2026. A new charter. Written, committed and pushed before the scored run.

## Question

In [worlds with three dimensions of space](../price_range/REPORT.md), space at one instant looks ordinary up to about 300 cells. Beyond that each doubling adds about the same distance, where ordinary space adds more each time. That is how a network with shortcuts behaves.

**Where do the shortcuts come from? From chance, or from the rule?**

## The idea

Take every way of joining a given number of cells and sites into one closed space, and count each once. Pick one at random. Call that a **typical** space. Nothing holds its shape.

Typical three-dimensional spaces are known to have [a crumpled phase](https://arxiv.org/html/2507.01604v1), in which a few sites touch much of the space and everything is close to everything. That is the signature we saw. And in a related model with one dimension less, space at one instant was [found to behave like a typical space](https://arxiv.org/abs/2208.12718).

So the test is a comparison. Take our space at its widest moment. Build typical spaces with exactly as many cells and exactly as many sites. Then ask which of these is true:

| Answer | Ours against typical | What it would mean |
|---|---|---|
| **Typical** | As far across, and its busiest site is as busy | The shortcuts come from chance. The rule sets how many cells and sites space has, and nothing holds its shape |
| **Held** | Farther across | The rule holds the shape of space, but not well enough |
| **Squeezed** | Less far across | The rule itself makes shortcuts, beyond what chance does |

Ordinary spaces are read in the same way, as a control.

## Can this comparison tell them apart?

Yes, by [a trial on spaces that are not ours](trial.json). Ordinary and typical spaces with the same counts read the same at 120 cells. At about 1,000 cells the typical one is 14% less far across, and its busiest site touches 2.5 times as many cells.

The number of sites matters a great deal. At 1,000 cells a typical space is 7.5 across with 100 sites and 10.0 with 250. So both counts are matched exactly.

How often the rule would give each verdict ([numbers](power.json)):

| If our distance, against typical, were truly | Typical | Held | Squeezed | Mixed or unclear |
|---|---|---|---|---|
| the same | 100% | 0% | 0% | 0% |
| 1.5% more | 100% | 0% | 0% | 0% |
| 3% more | 13% | 0% | 0% | 87% |
| 4.5% more | 0% | 46% | 0% | 54% |
| 6% more | 0% | 100% | 0% | 0% |
| 6% less | 0% | 0% | 100% | 0% |

These assume an error of 0.4% on each comparison and the same truth at all three prices.

## Design

- **Prices −8, −6.5 and −5.5.** They are the ones that have settled at every size. No new price is tried, and −4.5 is not run again.
- **Sizes** 2,000, 4,000, 8,000 and 16,000 cells, two independent worlds each.
- **The world engine is the last charter's.** One thing is added: it prints space at its widest moment. The rest of its output is identical to the last digit.
- **Typical spaces** come from a [new generator](typical.cpp). It starts once from one of our own spaces and once from an ordinary one, so that a poor shuffle would show.
- **One [measuring tool](measure.cpp)** reads all three kinds of space. It stops if any space is not closed and whole.

## Gates

1. The generator matches [an exact list](count.py) of every space with at most 7 sites, in 7 counts, each within 2%.
2. Every world lasts as long as it was found to before, within 10%.
3. **The shortcuts are there again.** At the largest size space is at least 5% less far across than ordinary space, by more than three standard errors, at every price.
4. **The comparison can be trusted.** Typical spaces from the two starts agree within 2% everywhere. At the largest size ordinary space is at least 8% farther across than typical.

If any of these fails, the verdict is "not decided".

## The rule

At the largest size, for each price:

- **Typical:** distance within 3% of typical, and the busiest site's share of cells within 15%.
- **Held:** more than 3% farther across, by more than three standard errors.
- **Squeezed:** more than 3% less far across, by more than three standard errors.
- **Unclear:** anything else, or an error above 1%.

The verdict is the shared answer if all three prices give the same one. Otherwise it is "mixed or unclear".

**Recorded and not scored,** at every size: the distance added by each doubling, the dimension by distance, the busiest site's share, how the number of sites grows with the number of cells, and how much longer the ways through space become when the busiest sites are closed. The last was meant to be a second test. In the trial, closing the busiest sites of a typical space mattered hardly more than closing random ones, so it cannot carry a verdict.

## A fault of the last charter, not repeated

I had not worked out how often a settled price would miss the settling gate by chance. Here it is worked out first, from the swings really seen. The chance that any of the twelve misses gate 2 is about 0.5%.

## What I have already seen

- Everything in the last two charters. At about 1,100 cells our spaces were 8.8 to 8.9 across, and an ordinary one 9.8.
- Typical spaces with the counts of ordinary ones, and with chosen counts, from the trial.
- **I have not seen how many sites our spaces have.** The engine never printed it. Since that number moves the typical distance from 7.5 to 10.0, all three answers are open.
- A dry run of the whole pipeline at a price outside this test. It printed no result, only that the parts work.

## Decision

- **Typical:** the shortcuts are what chance makes when nothing holds the shape of space. That is a result about the rule at these sizes. Then the price of sites can only choose among typical spaces.
- **Held:** the rule does something for the shape of space, and it is not enough. The gap at each size says whether it is gaining or losing.
- **Squeezed:** the shortcuts are made by the rule. A later charter could then ask which part of it, writing once or the lottery.
- **Mixed, unclear or not decided:** nothing is claimed.
- **None of these is a reason to go back to the price scan.** None of them enters the first gate of the [ledger](../no_outside_mirror/LEDGER.md) or removes a line from it.
- Nothing about the arrow of time is part of this test.
- The B/C verdict stands, with zero confirmed novel predictions.

This is a test of space at one instant and not of the whole world. Seeds are new, from 27124950 and 27125000.
