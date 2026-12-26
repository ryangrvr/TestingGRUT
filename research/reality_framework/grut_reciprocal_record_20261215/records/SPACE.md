# What does memory do to the space it lives in?

26 December 2026. [Charter of the test](TEST.md) · [Scores](passed.json) · [Exact checks](space_check.py) · [What makes a record stay](RECORDS.md)

## Outcome

1. **Memory protects itself in a space that is rewritten.** This is exact. If a new place starts blank and every step can be undone, only a blank place can be sealed. So the last copy cannot go, even though space changes under it.
2. **Plain copying cannot shape space.** This is exact too. It only counts places.
3. **Keeping the source can.** Then a space counts once for each way things could have been passed on through it, and that depends on its whole shape.
4. **The test of whether that is enough was not decided.** With one or two things it plainly is not. With more it gets closer, but those runs did not settle.

## 1. Memory survives rewriting

[SEALING.md](SEALING.md) let places be sealed whatever they hold. A law whose steps can all be undone does not allow that. If places are written blank, then read backwards only blank places are sealed. So a place that holds something has to be cleared first, and that takes another copy. Checked on all 197 states of spaces of at most 7 sites.

## 2. Why plain copying does nothing to the shape

If every step can be undone and is as likely as its reverse, all states are equally common in the long run. So **a space counts once for each way something can be held in it.** For copying that is 2^V − 1 for V sites. It says how many sites there are, and nothing about their arrangement. And [counts give typical space](../on_paper/DISTANCE.md).

In quantum theory the push is an energy. On small spaces it is −1.299 for each link, which is a count again, and a part that does depend on evenness. That part has the right sign, and is thousands of times too small.

## 3. Keeping the source

The first write leaves the source recoverable. If each record keeps where it came from, a thing passed on through space is a tree. The number of trees tells spaces apart. The two spaces of 12 cells and 7 sites have 8,232 and 8,575.

## 4. The test

| Number of things | 0 | 1 | 2 | 4 | 8 | Ordinary |
|---|---|---|---|---|---|---|
| Lead at 448 cells, in points | 0 | 0.9 | 1.5 | 4.1 | 13.4 * | 6.4 |
| At 2,010 | 0 | 1.8 | 4.0 | 11.2 | 34 * | 23.3 |
| At 8,412 | 0 | 3.8 | 9.0 | 25 * | 40 * | 45.8 |
| **Share of the ordinary gain** | 0 | **0.073 ± 0.007** | **0.192 ± 0.006** | 0.52 * | 0.68 * | 1 |
| Cells at a site, from 448 to 8,412 cells | 38 to 99 | 36 to 83 | 35 to 68 | 33 to 49 | 29 to 37 * | 24 to 28 |

\* These runs did not settle. The two kinds of start ended up to 17 points apart, or were still drifting.

**The verdict is "not decided".** One check passed and three failed, all because of the runs with 4 and 8 things. The rule says that then nothing is decided.

**What can be read from the runs that settled:**

- **One thing passed on is a weak pull,** weaker than counting the ways to build a space, which kept 0.27. I had expected better. The big factors in favour of ordinary space that made me look are real, and there are far more typical spaces than that.
- **Each further thing helps.** The share goes from 0.07 to 0.19 for two things, and to about a half for four, if that reading holds.
- **The crowds do level off with four things.** From 4,144 to 8,412 cells they grow by 2, against 20 with none and 0.5 in ordinary space. Holding back the crowds was the [first part of what distances need](../on_paper/DISTANCE.md).

**Why the runs stuck.** With eight trees nearly every link is carried by one of them, and a link that is carried cannot go. So space can hardly move. That is a fault of the sampler. It may also be true of such a world: the more it remembers, the stiffer it gets.

**Changed after the run, before any distance was read:** three runs with 8 things had failed, and were run again. The charter says so.

## What it means

- **There is now a pull that depends on shape, grows with what is remembered, and comes from the first write.** Whether many things together make space ordinary is open.
- The number of things is not free to choose. It would be how much the world remembers. But nothing here says what it is.
- Nothing here is about growth in time. No world was grown.
- No line leaves the [ledger](../no_outside_mirror/LEDGER.md). The B/C verdict stands, with zero confirmed novel predictions.

## The next step

**A sampler that does not get stuck.** The trees need not be carried along one by one. Their number can be computed directly from the links, and then no link is ever blocked. That should settle 4, 8 and 16 things in minutes. The question stays the same: with many things remembered, does space become ordinary?
