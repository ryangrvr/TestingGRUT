# First write and a clock: first scored run

23 December 2026. [Fixed in advance](TEST.md) · [Scores](once.json) · [Derivation](DERIVATION.md) · [Independent check of the derivation](after.json)

**Five of nine gates failed, among them the solved two-dimensional case. By the rule fixed in advance, nothing in this run counts for or against the claim that the first write and a clock together hold an extended world.**

| Gate | Result |
|---|---|
| 1. Engine against brute-force counts | Passed, 14 of 14 |
| 2. Solved case: duration and space as N^(1/2), within 0.1 | **Failed.** 0.38 and 0.61 |
| 3. First write alone: longest chain faster than N^0.6 | Passed. 0.85 |
| 4. Clock alone: duration slower than N^0.1 | Passed. 0.00 |
| 5. Both: duration as N^(1/3), within 0.05 | **Failed.** 0.40 and 0.43 |
| 6. Both: space as N^(2/3), within 0.05 | **Failed.** 0.60 and 0.59 |
| 7. Fat and long starts agree within 15% | **Failed.** At 8,000 cells, 28.8 against 34.2 and 25.4 against 34.4 |
| 8. Round-world profile within 6% | **Failed.** 6.1% and 8.8% from the long starts at 8,000 cells |
| 9. Busiest site loses its share | Passed |

The four things predicted to fail did fail.

At 8,000 cells the long starts were still shrinking when the runs ended. Whether that is the whole reason for the failures has to be shown by a second test, fixed before it runs.
