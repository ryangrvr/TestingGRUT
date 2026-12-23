# Do worlds of four-dimensional cells settle into one extended body?

23 December 2026. A new charter. Written, committed and pushed before the scored run.

**This is the first test here with three dimensions of space in it.** Four-dimensional cells give three dimensions of space plus time. It does not continue [the last charter](../growth_law/TEST.md), whose cells give two.

## Question

A world written once, with a fair lottery, is run with four-dimensional cells from controlled starts. **Do worlds that begin short and worlds that begin long end up the same, and is what they become one extended body?**

Growth is recorded and not scored. If settling is shown, growth needs its own charter.

## Why these worlds never settled before

Earlier runs with four-dimensional cells sat at different durations for as long as we ran them. Development found two reasons.

- **One move was starving.** The move that swaps three cells for three reshapes space without changing its size. It found a usable place in 6% of its tries. The engine now keeps a direct list of such places. It is checked against the same brute-force counts and samples the same weights.
- **The runs were too short.** With the new engine, opposite starts at 8,000 cells met after 60,000 to 80,000 sweeps. Earlier runs used at most 30,000.

## Design

- **Prices:** a = −3 and a = −8, chosen from four-dimensional development only, by one rule. I ran two starts at 4,000 cells at nine prices from −12 to 0.5. These are the two at which the starts met within 5%. At −0.5 and above the world was thinning to a thread.
- **Sizes:** 2,000, 4,000, 8,000 and 16,000 cells.
- **Starts:** one short and one long at every size. A smaller world is stretched until it lasts a chosen number of rounds, and is then fed to full size. Where each really began is recorded. A run that never reaches its start fails.
- **Length:** from 30,000 sweeps to settle at 2,000 cells to 150,000 at 16,000. Then 40,000 to 60,000 are scored.
- **Equal size.** Before any comparison, every reading is carried from the number of cells the world really held to the target number.

## Gates

1. The engine matches brute-force counts, in 4 ratios.
2. **a = −3 settles.** At all four sizes the starts begin at least 25% apart in duration and end within 10%.
3. **a = −8 settles.** The same.
4. **a = −3 is one extended body.** From 2,000 to 16,000 cells:
   - space at least doubles, so it is not a thread,
   - duration grows by at least 15%, so it does not happen all at once,
   - the busiest site loses at least a third of its share of cells, so it is not crumpled around a hub.
5. **a = −8 is one extended body.** The same.

The limits in gates 4 and 5 are coarse on purpose. They ask whether there is a body, not how it grows. Worlds that have not settled can pass them too, as a dry run showed, and that is why they do not count unless settling passes.

**Recorded from the first run and not scored:**

- The powers of duration, space and middle distance. Ordinary spacetime with three dimensions of space has N^(1/4), N^(3/4) and N^(1/4).
- Space at one instant: its dimension by distance and by walking.
- How many of all sites the busiest one is linked to.

The middle distance is reported next to any statement about growth. Volume can look right while distances do not.

## What I have already seen

Development runs with other seeds, up to 8,000 cells. At a = −3 both starts ended near 19.7 rounds at 4,000 cells and near 26 at 8,000. At a = −8 they ended near 12 and near 14. **No settled world of 16,000 cells has been seen with this engine.** I looked only at where 16,000-cell starts begin. An older engine gave 21 and 39 rounds at that size and a = −6, still apart.

So gates 2 and 3 are most in doubt at 16,000 cells.

## Decision

- **Gate 1 fails:** nothing else counts.
- **A settling gate fails:** the body gate at that price is not counted, for or against. "Not settled in this many sweeps" is reported as the result. It is not a reason to return to the two-dimensional charter.
- **Settled and a body, at both prices:** worlds with three dimensions of space, from a rule with no space, direction or clock supplied, settle into one extended body. The first gate in the [ledger](../no_outside_mirror/LEDGER.md) is then *entered* and not passed. It also asks that the world stays three-dimensional, and that needs growth and distances.
- **Settled and not a body:** the rule does not give an extended world with three dimensions of space at that price.
- **The two prices disagree:** both are reported and nothing is claimed.
- **Either way:** the dimension is still supplied by the cells, the clock stays on the ledger, and the B/C verdict stands.

Seeds are new, from 27124601.
