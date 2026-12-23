# Four-dimensional cells: worlds with three dimensions of space settle at one price, but their distances are not ordinary

23 December 2026. [Charter, fixed in advance](TEST.md) · [Scores](four.json) · [Further reading of the runs](after.json) · `bash replay.sh scratch`

## Result

**For the first time here, worlds with three dimensions of space settled.** At a price of sites of −8, worlds that began short and worlds that began long ended up the same at all four sizes, within 1.3%. What they became passes the coarse test for one extended body.

**At a price of −3 they did not settle** at 16,000 cells. After 150,000 sweeps the two starts were still 24% apart. So the condition for claiming anything in general, both prices, is not met. The first gate in the [ledger](../no_outside_mirror/LEDGER.md) is not entered.

**And the world that settled is not ordinary.** Its volume grows almost as ordinary spacetime does. Its distances do not.

| Gate | Result |
|---|---|
| 1. Engine against brute-force counts | Passed, 4 of 4 |
| 2. a = −3 settles | **Failed**, at 16,000 cells |
| 3. a = −8 settles | **Passed**, at all four sizes |
| 4. a = −3 is one extended body | Not counted, because it did not settle |
| 5. a = −8 is one extended body | **Passed** |

## The world that settled, a = −8

| Cells | Short start | Long start | Both ended at | Space | Middle distance | Busiest site's share of cells |
|---|---|---|---|---|---|---|
| 2,000 | 8.6 rounds | 14.7 | 9.0 and 9.1 | 221 | 8.21 | 12.4% |
| 4,000 | 10.4 | 16.5 | 10.6 and 10.7 | 375 | 9.50 | 8.5% |
| 8,000 | 8.8 | 14.2 | 13.1 and 13.0 | 615 | 10.93 | 5.7% |
| 16,000 | 10.5 | 20.4 | 16.0 and 16.1 | 998 | 12.44 | 3.9% |

## Volume and distance, side by side

These were recorded and not scored.

| Grows as a power of the number of cells | Ordinary | a = −8 | a = −3, not settled |
|---|---|---|---|
| Duration | 0.25 | 0.278 ± 0.003 | 0.36 ± 0.03 |
| Space | 0.75 | 0.721 ± 0.003 | 0.64 ± 0.03 |
| **Middle distance** | **0.25** | **0.203 ± 0.002** | 0.264 ± 0.011 |

**The volume looks nearly right at a = −8.** The size of space over time follows cos³, the shape of a round world of four dimensions, within 1.0 to 2.9%. A cos² shape fits about as well at these sizes.

**The distances do not.** Their power falls with each doubling: 0.211, 0.201, 0.187. That is away from one quarter. With two free numbers each, a logarithm fits the four distances slightly better than N^(1/4) does, and neither fits well. Distances that grow like a logarithm are the mark of a tangled network, in which everything is near everything else. Two other readings point the same way. At 16,000 cells the busiest site is still linked to 43% of all sites, though that share is falling. And space at one instant reads 3.7 dimensions by distance, more than the three it is built from. By walking it reads 2.8.

This is the trap named in the charter. A volume that looks right while distances do not is still a failure to be ordinary.

**The two prices err in opposite directions.** At −3 distances and space at one instant are close to ordinary (0.264, and 2.99 dimensions by distance), but duration is too long and the world has not settled. At −8 duration is nearly right and distances are too short. That is an observation and not a claim. Looking for a price between them where everything comes out right would be tuning, unless it is done under a charter that says so.

## What was needed to settle

- A direct list of the places where three cells can be swapped for three. That move used to starve.
- Long runs. At 16,000 cells the long start at a = −8 came down from 22 rounds to 16 over about 130,000 sweeps.

At a = −3 the short start swung up to 35 rounds and back to 27, while the long one came down from 43 to 36. Both were still moving. "Not settled in 150,000 sweeps" is the result there.

## What this means for GRUT

- Worlds with three dimensions of space can be built and settled from a rule that supplies no space, no direction and no shared clock. That had not been possible here before.
- **It is not yet space as we know it.** The dimension is supplied by the cells, one price of two settled, and distances are too short.
- The clock stays on the ledger, and no line is removed.
- The B/C verdict stands, with zero confirmed novel predictions.

## Limits

- Published work on causal triangulations in four dimensions finds [growth close to ordinary](https://arxiv.org/abs/hep-th/0505154) with up to 362,000 cells and with one more number to choose than we have. Ours have 16,000. The distance reading could change in larger worlds. Nothing here shows that it does.
- The gates for a body are coarse, and were meant to be.
