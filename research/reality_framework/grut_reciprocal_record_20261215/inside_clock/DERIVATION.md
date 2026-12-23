# Pace without a clock

23 December 2026. [The last test](../first_write_order/REPORT.md) found that a world written once needs a pace as well as an order. The pace came from a clock that I described as shared by the whole world. **That description was wrong.** This note shows what the clock really was, and that it does not have to be assumed.

## 1. The old clock compares only cells that touch

In the last test each cell had a time, and every open wall cost the same per unit of time.

**Identity.** Take one history. Add up, over every order in which its cells can be written, the product over stages of 1/S, where S is the number of open walls at that stage. This equals the sum over all times, one for each cell and each later than the cells it reads from, of exp(−Σ (time read − time written)), with one term for each wall.

*Proof.* Put the times in order. Between two writings, S walls are open, and a gap of length g costs exp(−S g). Integrating over g gives 1/S. ∎

The right side has one term for each wall, and each term involves only the two cells that share it. So each cell carries its own time and compares it only with the cells it touches. Nothing is shared by the world.

The left side has no times at all. It is a lottery: **at each stage every open wall is equally likely to be next.**

## 2. Why the lottery has to be fair

Suppose that every order in which a world can be written counts, and that a stage has a weight f(S) that depends only on the number of open walls.

**Claim.** If parts of space that do not touch are to be independent, then f(S) = 1/(λS), with λ a constant.

*Proof.* Take two regions that do not touch, with x and y open walls, each to be closed by one more cell. Alone, their weights are f(x) and f(y). Together either may close first, which gives f(x+y) f(y) + f(x+y) f(x). Independence asks for this to equal f(x) f(y). So 1/f(x+y) = 1/f(x) + 1/f(y) for all x and y, and 1/f(S) is proportional to S. The identity above shows that this choice does keep regions independent, in every history. ∎

The constant λ only changes the price of a cell. So the pace has no number to choose.

**Nothing else works.** Let a stage weigh S^(−p). In two dimensions space is a ring of links, and this can be [solved exactly](lot.py). From 500 to 4,000 cells:

| p | Space grows as | Duration grows as | |
|---|---|---|---|
| 0.95 | N^0.96 | N^0.15 | Everything at once |
| **1** | **N^0.46** | **N^0.58** | **An extended world** |
| 1.05 | N^0.02 | N^0.98 | A thread |

The reason is general. Away from p = 1 the weight of a history changes by a factor S^(1−p) at each of N stages. That is a pull of size N ln S, and nothing else in the weight grows so fast.

## 3. What time is here

A stage with S open walls takes 1/S of a unit, on average. So one unit of time is one **round**: the time in which each open wall has had one turn. The world can count rounds for itself, from its own writings and its own open walls. That is a clock read from inside.

## 4. What is still assumed

- **Each order counts.** If each history counts once, however many ways there are to write it, there is no pace, and time winds like a thread. Counting orders is natural for a world that comes about one writing at a time, but it is a premise.
- **A stage is weighed only by its number of open walls.**
- **Independence of parts that do not touch.**
- Cells, one record for each piece, a price for cells and one for sites, as before.

There is still no arrow. The sum over orders reads the same backwards.

## 5. A second inside clock, with no numbers and no lottery

Go round a link. The cells that contain it form a ring with one first cell and one last. So the ring has two sides, each a chain of writings. Let the link tick once on a side for each wall written there, and ask that **the two sides never differ by more than one tick.** No cell carries a time. Each link reads the pace of one part of space against another.

This does not follow from the premises above. It is a different rule, tested to see whether any local comparison will do. One thing in it is not purely local: a move must not make anything read before it is written, and checking that can mean following a chain of cells. In development this ruled out fewer than 1 try in 10,000.
