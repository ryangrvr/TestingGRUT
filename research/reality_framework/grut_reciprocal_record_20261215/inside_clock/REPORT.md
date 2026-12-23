# Pace without a shared clock

23 December 2026. [Derivation](DERIVATION.md) · [Fixed in advance](TEST.md) · [Scores](inside.json) · [Other lots, solved](lot.json) · [Separate checks](after.json) · `bash replay.sh scratch`

## Result

**A world written once keeps pace without any clock shared by the whole world.** Seven of eight gates passed. The one that failed says that such a world grows like an ordinary one of three dimensions. By the rule fixed in advance, that claim is withdrawn, and the clock is not struck from the [ledger](../no_outside_mirror/LEDGER.md).

- **I had described the old clock wrongly.** It was never shared by the world. Each cell had its own time and compared it only with the cells it touches.
- **The pace is a fair lottery.** The same weight comes from having no times at all and letting every open wall be equally likely to be next.
- **The lottery has to be fair.** It is the only one that keeps parts of space that do not touch independent. So the pace has no number to choose. A lottery 5% away from fair gives a thread or puts everything at once, in the case that can be solved exactly.
- **Time can be counted from inside.** One unit of time is one round, in which each open wall has had one turn on average.

## Scores

Steps to renew space is the main reading. If all of space moves together it stays nearly the same as space grows.

| Rule | Steps to renew space, 1,000 to 8,000 cells | Duration grows as | Space grows as |
|---|---|---|---|
| No pace | 33 to 97 | N^0.85 | N^0.69 |
| Fair lot | 7.2 to 8.3 | N^0.43 and N^0.46 | N^0.62 and N^0.59 |
| Link clock | 5.1 to 6.4 | N^0.63 and N^0.59 | N^0.42 and N^0.45 |

Where two powers are given, they are from fat and long starts.

| Gate | Result |
|---|---|
| 1. Engine against brute-force counts, all three rules | Passed, 14 of 14 |
| 2. No pace: steps to renew space grow faster than N^0.3 | Passed. 0.53 |
| 3. Fair lot: slower than N^0.15 | Passed. 0.07 and 0.06 |
| 4. Link clock: slower than N^0.15 | Passed. 0.07 and 0.04 |
| 5. Fair lot: duration N^(1/3), space N^(2/3), within 0.1 | **Failed.** Duration 0.434 and 0.464. The limit was 0.433 |
| 6. Fair lot: starts agree within 15% | Passed. Within 7% |
| 7. Link clock: neither a thread nor all at once | Passed |
| 8. Busiest site loses a quarter of its share | Passed |

Both things predicted to fail did. The link clock does not grow as the fair lot does. Its two starts differ by up to 20%.

## What the failure means

In the last test, long starts were still shrinking, and that was a reason to doubt the growth law. **That excuse is gone.** Here the two starts agree, so these worlds have settled. Their duration grows faster than the one third that ordinary three-dimensional space and time would give. The power shows no clear fall between 1,000 and 8,000 cells.

Part of it is the yardstick. Duration is counted here in steps of writing, and the steps in a round grow slowly with size. Counted in rounds, the last test gave 0.40 and 0.38, which is still above one third. Either much larger worlds are needed, or this world is not three-dimensional in that sense. This test cannot tell which.

## The link clock

This rule has no numbers and no lottery. Each link compares how often its two sides have been written, and they may never differ by more than one tick. It keeps pace as well as the fair lot does. But its worlds are longer and thinner, and distances in them grow as N^0.47, about what two dimensions would give. So **pace alone does not fix the shape of a world.** They also change very slowly, so their shape is not settled.

## Checks

- **Two ways to the same weight.** For eight small finished worlds, the sum over orders and the average over each cell's own time agree within about one standard error. The first uses no times. The second uses no orders.
- **Independence.** For 200 random pairs of regions, the fair lot keeps them independent to rounding error. Lots with p = 0.9 and 1.1 are off by up to 107% and 51%.
- An earlier version of the first check walked through the same orders twice and proved nothing. It was replaced before this report.

## What this means for GRUT

- **Pace is no longer a separate ingredient, given one premise.** The premise is that every order in which a world can be written counts. If each history counts only once, there is no pace. For a world that comes about one writing at a time it is a natural premise, but it is a premise.
- **The mirror did the work.** Asking that parts of space that do not touch cannot affect each other is what forces the fair lot.
- **No arrow.** The sum over orders reads the same backwards.
- **Still supplied:** cells and their dimension, one record for each piece, and a price for cells and for sites.

## Limits

- Three-dimensional cells give two dimensions of space plus time. Three dimensions of space are not tested.
- That independent waiting at equal rates is the same as a fair lottery is standard mathematics. What is new here is only its use.
- The link clock needs one check that is not purely local. A move must not make anything read before it is written. That ruled out fewer than 1 try in 15,000.
- One setting was used, a = −4.
- The B/C verdict stands, with zero confirmed novel predictions.
