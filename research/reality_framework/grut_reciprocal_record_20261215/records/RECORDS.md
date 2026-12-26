# What makes a record stay?

26 December 2026. One page on paper. No world was grown. [Checks, under a second](check.py) · [The first write](../live_closure/FOUNDATION.md)

## Outcome

1. **The last copy cannot be erased.** This follows from the first write itself, if a record can serve as the source for the next one. It is exact, it costs nothing, and there is no number to choose.
2. **The price:** what cannot be lost this way cannot be made this way either. The first difference has to be given.
3. **What can be made can also be lost, but it lasts.** The mean life of a record doubles with every place it has room to spread into.

**No single copy holds on. What is written holds on, by being written again.**

## What was already known here

| Earlier result | Where |
|---|---|
| What a law can write it can also erase. Perfect protection means that nothing is ever written | [Closed-whole review](../../grut_closed_whole_theory_20261019/results/verification/attack_round2/steelman.md) |
| In a finite world a record that is not tied to something conserved fades on average | The same |
| Spending fuel to guard a record did not pay, in the model tried | [Persistence test](../../grut_i2_persistence_20261125/REPORT.md) |
| Under the rule for our grown worlds an old record is no safer than a new one | [Arrow draft](https://github.com/ryangrvr/TestingGRUT/blob/faf7cf0fd95d77418b278283d5626d50e8676d5b/research/reality_framework/grut_reciprocal_record_20261215/arrow/DRAFT.md) |

The page has to live with all four, and it does.

## The law

Take places in contact. Each is blank or holds something. **A place that holds c can write c into a blank neighbour, and can clear c from a neighbour that holds it.** Nothing else happens.

That is the first write between neighbours, and nothing is added to it. In the smallest slot the record changes only when the source is there: (1, blank) and (1, written) trade places, and (0, blank) stays put. So **clearing needs the source as much as writing does.** The one thing assumed is that every place can play both parts, source and record.

## The last copy

**What is held somewhere in the world never changes.** *Proof.* The only step that removes a copy of c needs a neighbour that holds c. So there were at least two copies, and at least one is left. ∎

- It holds for any network, any rates, and in quantum theory as well. "c is held somewhere" commutes with the law.
- Every single copy comes and goes, and every step can be undone.
- The blank world stands alone. Nothing leads out of it, and nothing leads into it.

So this *is* something conserved, as the second row above demands. It sits in no place. It is spread over all the copies there are.

**The price is the first row.** Under this law nothing new can be made. *Later the same day:* that is a gap and not only a price, and [there is exactly one step that fills it](FIRST_STEP.md) without risking the last copy.

## Records that can be made

Let something else be able to make c at one place, and to unmake it there, once in a time τ on average. Now c can be written, and it can be lost. With n places in contact, the mean life from the first copy to the loss of the last is **exactly**

> **(2ⁿ − 1) τ**

It does not depend on the network or on how fast copying goes. *Proof.* Every state has a step back, at the same rate. So over a long time all 2ⁿ states are equally common. Of these, one is blank, and it is left once in τ. The two kinds of stretch take turns, so the written ones are 2ⁿ − 1 times as long on average. ∎

| Places | 1 | 2 | 3 | 8 | 40 |
|---|---|---|---|---|---|
| Mean life, in makings | 1 | 3 | 7 | 255 | 10¹² |

**Written in one making, and lost after a million million.** Nobody guards it and nothing is spent. There are just far more ways to have it written somewhere than nowhere.

- **Not every record takes.** On small rings, with making as fast as copying, 33 to 44% of new ones are lost before they have spread. Those that spread carry the long life.
- **Many things need more room.** With K different things the life is Kτ((1 + 1/K)ⁿ − 1). To keep each of 100 things for 10¹² makings takes about 2,300 places.
- **In a world that keeps growing the loss may never come.** If the places in contact grow faster than the logarithm of time, and the copies keep up, the chances of loss add up to a finite number. That is an argument and not a proof.

## What it uses up

Not fuel, but **blank room**. Copies fill half the places in the end, and then the spreading stops.

## What this gives to the open questions

| | Now | Still missing |
|---|---|---|
| **The arrow** | The ledger said that an arrow needs a record that is never sealed. What is held here is never lost, though each copy is. And two worlds that hold different things never become alike | The direction. The law reads the same both ways. It comes from the start: few copies and much blank room. That is the [input the arrow note names](../../../../ARROW_OF_TIME.md) |
| **Chances** | What is held keeps its weight for ever, so its chance would stay what it was | That it comes out one way in the first place |
| **Something that refuses to let go** | It is what is written, and not where it is written | A reason why anything new is written |

## Limits

- **The places themselves last here.** In our grown worlds a site is sealed whether or not it holds the last copy. Then the last copy can go.
- Only *what* is held is kept, and not where, when or next to what.
- The mathematics is known. Laws in which a place can change only next to an active one are [well studied](https://arxiv.org/abs/cond-mat/0210382), and there too the empty state stands alone. What is new here is that GRUT's first write is such a law.
- It predicts nothing new. The B/C verdict stands, with zero confirmed novel predictions. No line leaves the [ledger](../no_outside_mirror/LEDGER.md).

## The next step

**Does what is held survive when space itself is rewritten?** Let places be sealed and new ones written, as in a growing world. Then copying has to outrun sealing. There should be a sharp line between a world that forgets and a world that remembers, and it can be worked out on paper and on small cases first.

*Answered the same day:* [there is such a line](SEALING.md). A world remembers if each place passes on what it holds more than once before it is sealed, and its places are well in contact.
