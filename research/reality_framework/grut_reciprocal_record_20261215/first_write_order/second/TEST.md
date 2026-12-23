# What holds a world together? Second test

23 December 2026. Written, committed and pushed before its scored run. [The first run](../REPORT.md) failed five of nine gates, and by its own rule counted for nothing. That result stands.

## Why a second test

The first run failed its solved case, so something was wrong with the measurement. Development since then found what.

- **The engine was too slow.** Sites and links can be removed only when they are in the fewest possible cells. The old engine found such a site by luck in 0.3% of tries. So the largest worlds gave only 3 to 5 independent readings, and long starts were still shrinking when the runs ended.
- **The solved case can be solved better.** At any finite size, and not only for large N, the length of space in the two-dimensional model makes a plain random walk. At 4,000 cells the exact duration is 102. The first run read 63.

The new engine keeps lists of the sites and links that can be removed, and draws times that fit a legal order. It samples the same weights. It is checked against the same brute-force counts.

## What is the same, and what has changed

The question, the arms, the readings, the settings and the predictions are those of [the first test](../TEST.md). Gates 3 to 7 and 9 have the same wording and limits.

| | First test | This test |
|---|---|---|
| Sizes for *both*, three-dimensional cells | 1,000 to 8,000 | 2,000 to 16,000 |
| Gate 2 | Growth within 0.1 of N^(1/2) | Growth within 0.1 of the exact solution at the same sizes |
| Gate 8 | Each start alone, at 4,000 and 8,000 cells | The two starts averaged, at 8,000 and 16,000 cells |
| Four-dimensional cells | Recorded | Left out. In development they still do not settle: at 16,000 cells the two starts sit at durations of 21 and 39 |

I have seen development runs with the new engine at these sizes, with other seeds. They read durations of 17 to 18 at 2,000 cells and 31 to 38 at 16,000, and 28.5 to 99.5 in the solved case. So the limits were not chosen blind. The seeds are new, from 27123801.

## Gates

1. The engine matches brute-force counts of the smallest worlds in all three versions, in 14 ratios.
2. In the solved two-dimensional case, the growth of duration and of space is within 0.1 of the exact solution at the same sizes.
3. First write alone: the longest chain grows faster than N^0.6.
4. Clock alone: duration grows more slowly than N^0.1.
5. Both: duration grows as N^(1/3), within 0.05.
6. Both: space grows as N^(2/3), within 0.05.
7. Both: fat and long starts agree within 15% in duration at every size.
8. Both: space over time follows cos², a round world, within 6%.
9. Both: the busiest site loses its share of cells at every step up in size.

**Predicted to fail,** as before: the middle distance grows as N^(1/3); a body survives at a = 4; a history has a direction.

## Decision

- **Gate 1 or 2 fails:** nothing else counts, again.
- **All pass:** with cells supplied, the first write and a shared clock hold a world with two dimensions of space. The one-way order is derived and does not have to be added to the ledger. Cells and the shared clock remain.
- **Any of 3 to 9 fails:** the part of the claim it tests is withdrawn.
- **Either way:** three dimensions of space are not tested here. The B/C verdict stands.
