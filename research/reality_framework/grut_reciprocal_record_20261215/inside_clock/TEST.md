# Does a world keep pace without a clock?

23 December 2026. Written, committed and pushed before the scored run.

## Question

[A world written once](../first_write_order/REPORT.md) needs a pace, or its time winds through space like a thread. I had supplied the pace with a clock and called it shared by the whole world. [The derivation](DERIVATION.md) shows that this clock only ever compared cells that touch, and that it is the same as a fair lottery, which is forced if parts that do not touch are to be independent. This test measures three rules with a yardstick that contains no clock.

| Rule | What it says | Numbers on cells |
|---|---|---|
| **No pace** | Every history counts once | None |
| **Fair lot** | Every order of writing counts, and every open wall is equally likely to be next | None in the rule. The engine gives each cell its own time, compared only across walls, which is equal to it |
| **Link clock** | Every history counts once, but the two sides of a link may never differ by more than one tick | None |

All use three-dimensional cells, which give two dimensions of space plus time, at a = −4.

## Changed from the proposal for this test

- The proposal had a shared clock as one arm and a clock on each cell, compared with its neighbours, as another. By the derivation these are the same thing. So the new arm is the link clock, which has no counters at all.
- The proposal measured pace by how much local clocks spread, relative to the whole duration. In development this spread shrank with size without any pace as well (0.058 to 0.043), so it separates nothing. It is recorded and not scored.

## Readings

They use only who writes and who reads.

- **Inside time.** A cell's time is halfway between its earliest and its latest place, counted along chains of writing. Duration and space follow from it as in the last test.
- **Steps to renew space.** Longest chain × size of space ÷ number of cells. If all of space moves together, this stays nearly the same however large space is. If one patch works while the rest waits, it grows with space.
- **Fat and long starts,** as before.

## Gates

1. The engine matches brute-force counts for all three rules, in 14 ratios. For the fair lot, the engine uses each cell's own time, and the count uses orders and no times. So this also checks that the two are equal.
2. No pace: the steps needed to renew space grow faster than N^0.3.
3. Fair lot: they grow more slowly than N^0.15, from both starts.
4. Link clock: the same.
5. Fair lot: duration grows as N^(1/3) and space as N^(2/3), each within 0.1, from both starts.
6. Fair lot: fat and long starts agree within 15% in duration at every size.
7. Link clock: neither a thread nor all at once. Duration and space both grow with a power between 0.25 and 0.75, from both starts.
8. Fair lot and link clock: the busiest site has lost at least a quarter of its share by 8,000 cells.

Sizes are 1,000, 2,000, 4,000 and 8,000 cells.

**What I have already seen.** In development, with other seeds, the steps to renew space were 7.3 to 8.4 for the fair lot, 34 to 95 with no pace, and about 5 to 7 for the link clock. Duration grew as N^0.38 for the fair lot and about N^0.57 for the link clock. The limit of 0.1 in gate 5 is wider than the 0.05 that [the last test](../first_write_order/second/TEST.md) failed. A pass here would not reverse that failure.

**Predicted to fail.** The link clock grows as the fair lot does, within 0.1. Its two starts agree within 15% at every size. Its worlds change very slowly.

## Decision

- **Gate 1 fails:** nothing else counts.
- **Gates 2, 3, 5 and 6 pass:** a world written once keeps pace without a clock. The clock leaves the list of what such a network needs. The premise that every order of writing counts takes its place.
- **Gates 4 and 7 pass:** a second local rule, with no numbers, also keeps pace. If its growth differs from the fair lot, its shape stays open.
- **Any gate fails:** the part of the claim it tests is withdrawn.
- **Either way:** three dimensions of space, an arrow of time and gravity's waves are not tested. The B/C verdict stands.

Seeds are new, from 27124101.
