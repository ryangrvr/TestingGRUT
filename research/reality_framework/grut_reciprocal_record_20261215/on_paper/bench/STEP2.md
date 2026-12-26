# Step 2 of the route: no law found, and the exact route is closed

26 December 2026. No world was grown. [Run it, half a minute](step2.py) · [Shapes only](bench.py) · [Step 1](STEP1.md) · [The route](../ROUTE.md)

## Outcome: not passed

**No law of this kind both lets a world begin and leaves room for something to happen.** Three kinds of content for the links have been tried or are settled by others: nothing, one of two values, and lengths. That meets the stop the route set. **So the links-only route to an exact law at every place is closed.**

What is closed is a law that holds *exactly* at every place and has a short reach. A law that holds only for wide patches is not ruled out. See [below](#what-is-left).

## 1. A small theorem

**If a law holds at every writing by itself, nothing can travel under it, whatever the links carry.** Say a link can carry only finitely many values. Then the number of independent states is at most the number of ways one cell can be filled, however large space is.

*Proof.* The law gives the state of a space as a fixed sum over the state after one writing. Allowed writings lead from any space back to the first cell. So the state everywhere is a fixed sum over its values there. ∎ A wave needs more freedom in a larger space, and here there is none.

So only laws that hold for *several writings together*, at a wall or at a site, could leave room.

## 2. What the bench says about those

Links carry nothing, or one of two values with an even number of ones on each triangle. The known law of the second kind is the control. All arithmetic is exact. "Left" is the number of independent states on small spaces, once everything on larger ones is taken out.

| Law | Can a world begin? | Left, at the second size |
|---|---|---|
| **Control:** the known law, at writings, walls or sites | Yes | **1** of 100 |
| The control with one weight spoiled, two ways | No | |
| Shapes only, a wall or site costs the same, [seven kinds](bench.py) | No | |
| Shapes only, each place costs the weight of its writings, at walls or sites | Yes | **1** of 47 |
| Two values, like and unlike sites weigh differently, four laws | No | |
| The known law, or shapes only, **without reconnecting** | Yes | **64** of 100, and **32** of 47 |

**So there are three cases, and none is what we need.**

- **It fails.** No world can begin.
- **It passes and is rigid.** One state is left. Nothing can happen.
- **It leaves room, and nothing reconnects.** Then the shape of space cannot change, except by adding sites and sealing them again.

**One law looked like an exception.** Shared by the triangle, it left 12 of 47. I added the equations of 1,886 spaces of the next size, and the 12 became 1. It was a size effect.

## 3. Lengths on the links

This is what gravity itself would put there. I did not test it. It is settled for the simplest case by others: [no local weight makes gravity in four dimensions exact in this sense](https://arxiv.org/abs/1404.5288), in the linearised theory. Their word for what it would take is non-locality.

## 4. How far this reaches

- The theorem is general. The bench covers the laws in the table, with weights that have no pattern in them. Special weights could behave differently.
- "One state left" is measured on spaces of up to 7 or 8 sites.
- The result on lengths is for the linearised theory, and it is theirs.

## What is left

| | Way on | What speaks for it | What speaks against it |
|---|---|---|---|
| **A** | A law that holds at every place only for wide patches | Not ruled out | It is what other programs have worked on for decades. It needs large worlds, and we have no number to predict first |
| **B** | **Another line of the ledger: the rule for chances,** part of line 12 | The [first write](../../live_closure/FOUNDATION.md) needs at least three states. The known theorem that fixes the rule for chances, Gleason's, needs at least three dimensions. That may be more than a coincidence | It would shorten a line and not remove it, and it predicts nothing new |
| **C** | Write up what stands, for outside review | It has to happen anyway | It does not move the theory |

**I recommend B, and then C.** B is one sitting on paper, and it uses the one theorem that is GRUT's own.

*Later the same day:* [B was tried, and line 12 stays](../CHANCES.md). It was also less new than this page says. That leaves C.

The B/C verdict stands, with zero confirmed novel predictions.
