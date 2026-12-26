# When does a world remember, although its places are sealed?

26 December 2026. Half a page on paper. No world was grown. [Checks, under a second](sealing.py) · [What makes a record stay](RECORDS.md)

## Outcome: more than one copy in a lifetime

Now places do not last. Each is sealed sooner or later, whatever it holds, and a blank one takes its place. So the last copy can go.

Let **R** be how often a place would pass on what it holds before it is sealed, if all its neighbours stayed blank.

> **Below R = 1 every world forgets. Above it, a world whose places are well in contact remembers for a time that grows exponentially with its size.**

## Below the line, exact for any network

Copies are added at a rate of at most R for each copy there is, and are lost at a rate of at least one. So their mean number falls at least as fast as exp(−(1 − R)t), in lifetimes of a place. A world of n places forgets after about ln n/(1 − R) lifetimes. ∎

## Above the line, exact when everything is in contact

Mean time until the last copy is gone, in lifetimes of a place:

| Places | 50 | 100 | 200 | 400 |
|---|---|---|---|---|
| R = 0.5 | 5 | 6 | 8 | 9 |
| R = 1 | 9 | 13 | 19 | 27 |
| R = 1.5 | 25 | 101 | 1,800 | 990,000 |
| R = 2 | 120 | 5,600 | 2 × 10⁷ | 3 × 10¹⁴ |
| R = 4 | 80,000 | 9 × 10⁹ | 2 × 10²⁰ | 10⁴¹ |

One new copy takes hold with a chance of about 1 − 1/R. Where places touch only a few others the line lies higher. On rings of nine, R = 2 does little.

## What it means

- **A memory can outlive everything it is written in.** It is how life does it, and how an epidemic lasts. The mathematics is that of epidemics, and is known.
- **In our grown worlds this would not ask for much.** [A site there always has at least four neighbours](../on_paper/CROWD.md). If each contact were used once in a site's life, R would be four or more. But those sites hold nothing yet.
- **It would add something to the [ledger](../no_outside_mirror/LEDGER.md),** and not take anything off: that a place can hold something, and how fast it is copied. The second drops out if a copy is made whenever a cell is written, because the world then sets R by itself.
- It gives no direction of time, and no new prediction. The B/C verdict stands.

## The next step

**Let what is held change what is written.** So far space carries the memory, and the memory does nothing to space. A responsive world needs the other half. The simplest form: a place that holds something is written on, or sealed, at a different rate from a blank one. Then what is remembered shapes the space it lives in. On the ledger that costs one number, unless the first write fixes it.

There is a reason to look exactly here. [Growth](../on_paper/GROWTH.md) needs something that steers the size of space, and [distance](../on_paper/DISTANCE.md) needs something that holds back the crowds. The bare rule has neither. **What is held could be that something.** That is a question, and not a claim.

*Looked at the same day:* [what memory does to space](SPACE.md). It turns out there that a law whose steps can all be undone never seals a place that holds something. So such a world is always above the line.
