# A range of prices: not decided, because one price did not settle

24 December 2026. [Charter, fixed in advance](TEST.md) · [Scores](prices.json) · [Further reading of the runs](after.json) · `bash replay.sh scratch`

## Result

**The verdict is "not decided: some price did not settle".** The charter's rule for that case is: the range does not exist yet, and no verdict on growth is given, at any price.

All three prices had to settle at all four sizes. Eleven of the twelve cases did. The twelfth was a price of −4.5 at 8,000 cells, where the two starts ended 0.102 apart against a limit of 0.100.

| Gate | Result |
|---|---|
| 1. Engine against brute-force counts | Passed, 4 of 4 |
| 2. All three prices settle | **Failed**, at −4.5 with 8,000 cells |
| 3. All three are one extended body | Passed |
| 4. Volume ordinary at all three | **Failed** |
| 5. Middle distance ordinary, and not still falling, at all three | **Failed** |

All 24 runs finished, and every start was reached. The first gate in the [ledger](../no_outside_mirror/LEDGER.md) is **not entered**.

## How close the miss was, and what it cost

**It was a very near miss.** The frozen code compares the two starts by the logarithm of their ratio, 0.1017. Said another way, the long start ended 10.7% above the short one, or the short one 9.7% below the long. The charter's words, "within 10%", do not say which is meant. The code was frozen with them, and it does. The gate failed.

**The miss did not cost a pass.** For the verdict "a range", every price had to be ordinary in volume and in distance. −6.5 and −5.5 did settle, and under the same frozen rule neither passed. So measuring −4.5 again could have changed the verdict to "no range" or to "a point". It could not have changed it to "a range". That is a remark about the rule. It is not the verdict "no range", which this run did not earn.

## What was recorded

These are readings, not a verdict. At −4.5 they come from worlds that had not all settled.

| Price | Starts ended apart, at 2,000 / 4,000 / 8,000 / 16,000 cells | Duration (ordinary 0.25) | Space (ordinary 0.75) | Middle distance (ordinary 0.25) |
|---|---|---|---|---|
| −6.5 | 0.7% / 0.1% / 2.5% / 5.1% | 0.291 ± 0.019 | 0.710 ± 0.019 | 0.199 ± 0.005 |
| −5.5 | 0.6% / 1.6% / 3.7% / 0.6% | 0.295 ± 0.012 | 0.706 ± 0.012 | 0.208 ± 0.004 |
| −4.5 | 7.9% / 1.6% / **10.2%** / 2.5% | 0.323 ± 0.011 | 0.676 ± 0.010 | 0.229 ± 0.005 |

The powers are taken over the last two doublings.

**Reported next to the middle distance, as the charter requires**, from 2,000 to 16,000 cells:

| Price | Middle distance, each doubling | Share of sites the busiest one is linked to | Space at one instant, by distance | The same, by walking |
|---|---|---|---|---|
| −6.5 | 0.232, 0.192, 0.205 | 70% → 37% | 3.0 → 4.6 dimensions | 2.0 → 2.8 |
| −5.5 | 0.236, 0.210, 0.205 | 67% → 33% | 2.9 → 4.2 | 2.0 → 2.7 |
| −4.5 | 0.246, 0.261, 0.198 | 62% → 29% | 2.9 → 3.8 | 2.0 → 2.5 |

The busiest site loses its hold slowly. In a space where every site has a fixed number of neighbours its share would halve with each doubling. Here it falls by about a fifth. By walking, space at one instant moves toward three dimensions. **By distance it moves past three and away from it.**

## Read after the score

Nothing here was fixed in advance. It changes no gate.

**The unsettled price was swinging, not remembering.** At −4.5 and 8,000 cells the long start came down from 32 rounds to 17, level with the short one. It then climbed back to 19 or 20 while the short one drifted down to 16. So the worlds had probably forgotten how they began, and the runs were too short to average over slow swings. That is my reading, and not a pass.

**Two faults in how I planned it.** The swings at this price were about twice what I had allowed for: 6.8% between fifths of a run, against a planned 3.4%. And I worked out how often each verdict would come up for worlds that settle, but not how often a settled price would miss the settling gate by chance. Done now, with the swings really seen, it is about 2% for this case, and more if the swings last longer than a fifth of a run. So bad luck is possible and is not shown.

**Is the distance reading fair? Yes, at these sizes.** The charter named a weakness: an ordinary world with a fixed offset on its distances would be turned down. So I gave the same reading to spaces known to be ordinary.

| Middle distance, four dimensions, about 2,000 to 16,000 cells | Power between sizes |
|---|---|
| Ordinary: a round sphere, from random points | 0.251, 0.249, 0.238 |
| Ordinary: a flat space, regular | 0.258, 0.255 |
| Ours, −6.5 | 0.232, 0.192, 0.205 |
| Ours, −5.5 | 0.236, 0.210, 0.205 |

Both ordinary spaces read as ordinary. So the short distances in our worlds are not made by the way they are measured.

**What space at one instant is doing.** In ordinary space, each doubling adds more distance than the last. In ours, each doubling adds about the same.

| Space at one instant, from about 100 to 1,100 cells | Distance added by each doubling |
|---|---|
| Ordinary: a round sphere | 1.2, 1.4, 1.7, 2.0 |
| Ordinary: a flat space | 1.4, 1.6, 2.1 |
| Ours, −6.5 | 1.3, 1.3, 1.4, 1.2, 1.3, 1.4 |
| Ours, −5.5 | 1.2, 1.2, 1.3, 1.4, 1.4, 1.3, 1.3 |
| Ours, −4.5 | 1.3, 1.2, 1.4, 1.4, 1.5, 1.4 |

(Our sizes are closer together than a doubling, so there are more steps.) The same amount per doubling is growth like a logarithm, the mark of a tangled network with shortcuts. Up to about 300 cells our space looks three-dimensional. Beyond that it does not spread as space should. This is a lead, not a result.

## What this means for GRUT

- **Nothing is claimed and no line is removed.** The dimension is still supplied by the cells, and the clock stays on the ledger.
- **I will not rerun −4.5 or try other prices.** The charter rules out the scan. A rerun could not produce a range.
- The stage is still open. This program has no rule yet that makes worlds with three dimensions of space whose distances are ordinary.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits

- 16,000 cells at most. Published work with [up to 362,000 cells and one more number to choose](https://arxiv.org/abs/hep-th/0505154) finds growth close to ordinary. Nothing here says what our rule does at that size.
- The errors at −4.5 are probably too small, because the swings are slow.
- The ordinary spaces used for comparison are two examples, and both are smooth. A rough space could be ordinary at large size and still read differently here.
