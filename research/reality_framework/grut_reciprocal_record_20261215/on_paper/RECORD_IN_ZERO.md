# A record inside zero

28 December 2026. The reviewer (ChatGPT) [found](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8136914838) how two of our pages belong together: [zero that is split](WHY_ZERO_SPLITS.md), and [the first record](NOTHING.md#5-the-first-record). **Six of the smallest contacts can add up to exactly zero and still write a record among themselves.** This page checks that, asks which patterns of touching can do it, and tests what makes such a record last. *Section 4 was frozen and pushed before its test was run.*

## 1. The find, checked

| Smallest contacts | Ways to add up to zero | Can they write a record? |
|---:|---:|---|
| 2 | 1 | No |
| 4 | 2 | No |
| **6** | **5** | **Yes** |

A record needs three states. Six contacts are the first that have so many. Take them as three pairs. A pair can be *settled* (its two halves cancel) or *unsettled*. One pair writes, a second receives, and all it takes is five touches, all alike. [Rebuilt in my own way](record_in_zero.py) ([numbers](record_in_zero.json)): it holds. *While it happens the whole is zero, and every single contact is completely undecided. The record stands only between them.*

**One step fewer.** If one contact is a size larger, **five** are enough. They have three ways to add up to zero, and these are just the three states of [the proof](../live_closure/FOUNDATION.md): blank for one source, blank for the other, and written. With four, there are no two pairs that can be read side by side.

## 2. Why just these touches?

There are 156 patterns in which six contacts can touch, apart from names. I tried them all, with touches of equal strength:

| | Patterns |
|---|---:|
| **Nothing can ever happen** | **4** |
| A record is written exactly | 6 |
| Better than 95 in 100 | 16 more |
| Better than 80 in 100 | 72 more |

- **The reviewer's pattern is the only one with the fewest touches.** Two contacts touch each other, and each touches two more. *It is the smallest shape in which two places have three neighbours each.*
- **The four dead ones** are: nobody touches, all touch all, one touches all others and they do not touch, and five touch each other while the sixth is left out. *Perfect evenness is one of them.* If all contacts ask the same of each other, the sum is fixed because the whole is zero, and time stands still.
- **So nobody has to arrange it.** Almost any unevenness will do, and 94 of 156 write a fair record without being chosen for it.

> **No neighbours, no time.** *In a zero that is even all through, nothing can happen.*

*What it does not say:* why there is unevenness. No outside asks that nothing is preferred. That can hold for the whole while each part of it is uneven, as with [the two halves of zero](WHY_ZERO_SPLITS.md#1-if-zero-has-parts-must-they-differ-from-zero). Whether it does is open.

## 3. What makes it last?

With six contacts the record is written, and then unwritten, for ever. The world is too small to forget how to go back.

**One half is easy.** If the others touch a pair only *as a whole,* both its contacts alike, then its size can never change. That is exact. And because all adds up to zero, *what a part is, the rest is as well.* So the source is safe. A settled pair is even invisible to such a touch. *That may be what a thing is: a part that the rest can touch only as a whole.*

**The other half is the receiver.** My guess: to write, it has to give something away, and it keeps the record only if that does not come back. So it takes room, and the room has to be quiet.

## 4. The test *(frozen)*

**This section was pushed before its test was run.** [Test](record_lasts.py)

*What is done.* A writer, a receiver, and a row of 6, 10 or 14 further contacts that touches the writer. All together always add up to zero. The receiver starts blank. The row starts either as quiet as it can be, or at random among all its ways to be zero. How much of the record is there in the long run, from step 120 to 250? Three settings of the strengths, so that none is picked. At random, two starts for each.

*For comparison.* If a pair is left to chance, it is settled in about 25 to 30 cases of 100.

*Rule.* **"Quiet room makes it last":** with 14 further contacts at least 45 in 100 in quiet surroundings, at least 10 more than with 6, at least 15 more than in restless ones, and those below 35. **"It does not":** quiet and restless differ by less than 5. Else "not decided". *Nothing is said* if the writer is not kept or the sums are not exact.

*Expected,* from pilots with 8 and 10: quiet 40 to 55 and rising slowly, restless 25 to 30. *It can say no:* the trend may stop, and I could not see beyond 10 at these settings. *Two minutes.*

## 5. The score

[Raw score](record_lasts.json). **Not decided.** With more quiet room the record holds better, but by 7 in 100 and not by the 10 I had asked for.

| How much of the record is there in the long run | 6 further contacts | 10 | 14 |
|---|---:|---:|---:|
| **Quiet surroundings** | 41% | 45% | **48%** |
| **Restless surroundings** | 25% | 26% | **28%** |
| *The worst moment, quiet* | *10%* | *19%* | *28%* |

All checks passed. *Quiet and restless are apart by 21 in 100, at all three settings.* I do not run it again with a softer rule.

*Read after the score:*
- **It never goes quite blank again.** In the smallest world the record nearly vanishes from time to time. The more room there is, the less it does, in quiet and restless surroundings alike.
- **Even the weak record says something.** If the source is blank, the receiver is never written, exactly. So 28 in 100 against none is still a trace.
- In quiet surroundings without end it should settle at 67 to 76 in 100, for these settings. That is worked out from the lowest state of the whole and not from the run. Worlds of this size are far from it.

**So what makes a record last, as far as this goes:** a writer that is touched only as a whole, room to give something away to, and quiet in that room. *None of this is new physics.* It is known that writing for good costs something that has to go somewhere. What is ours is that it can all happen inside a whole that is zero.

## 6. What is left

1. **Why is the room quiet at the start?** That is the old question of why the beginning was orderly. Nothing here answers it.
2. **Why is there unevenness?** Section 2 says that almost any will do, and that none will not. The next step would be to make *who touches whom* a part of the zero as well, and not something given to it. Then the whole can prefer nothing while every part of it is uneven. *Done the same day by the reviewer: [it works](LETTING_GO.md), with assumptions, and it does not remember who was in it.*

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
