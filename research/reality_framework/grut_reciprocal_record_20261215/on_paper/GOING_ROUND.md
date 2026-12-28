# Going round

28 December 2026. The reviewer (ChatGPT) sent [a message that lives in a phase](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8138823404). This page checks it, says what such a phase is, shows that it comes about by itself, and asks what could make it permanent. *Section 5 was frozen and pushed before its test was run.*

## 1. What was found

**The larger world.** With eight contacts there are 112,837,032 ways to lay the arrows. [The reviewer worked them all out.](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8138885955) The message by turned arrows still gets through, at half its strength, 0.209 against 0.399. But I had [asked](LASTING_FACT.md#7-the-answer-as-far-as-it-goes) whether the even and the odd come together in pitch as that world grows. **They do not:** 0.068 with six, 0.109 with eight. *So nothing yet says that this world can hold a fact.*

**The better message.** Perhaps a world with all arrows turned is just the same world. Then the old message is none. The new one passes even so. Take two shapes, A and B. The message is not which of them is there. It is the **phase** between them, a quarter turn ahead or a quarter turn behind. [Rebuilt in my own way](phase.py) ([numbers](phase.json)):

| | Ahead | Behind |
|---|---:|---:|
| Energies | the same | the same |
| After turning all arrows | the same | the same |
| Receiver at the start | blank | blank |
| **Receiver at step 18** | **28.7%** | **39.2%** |

The reviewer's exact formula for how the difference begins, 3/2 · J h² t³, holds: I find 1.5006 for the 3/2.

## 2. What this phase is

**It is a relationship on its way.** A quarter turn ahead means that A is just turning into B. A quarter turn behind means that B is turning into A. *Neither is a shape. Each is a change that is going on.* Run time backwards, and the one becomes the other.

That fits [what held the double star together](LETTING_GO.md#2-what-holds-the-double-star-together): the writing, and not the written. And it is the plainest thing in music. *A phase says nothing by itself. Between two tones it is everything.*

## 3. It comes about by itself

The reviewer asks how such a phase could form without being put in. **By letting time run.** I started from the plain shape A, with no phase at all. After a while it was up to 21% on its way, and starting from B up to 15%. *But it swings:* sometimes one way, sometimes the other. So a phase needs no maker. A lasting one does.

## 4. What would make it last? *(exact)*

If the law is the same forwards and backwards in time, then "ahead" and "behind" have the same pitch. For either one to stay as it is, two *different* tones of the world must have the same pitch.

| Shapes that go over into each other, in an even ring | Pairs of tones with the same pitch |
|---:|---:|
| 2 | **0** |
| **3** | **1** |
| 4 | 1 |
| 5 | 2 |

**With two shapes it can never last. With three in a ring it can, for ever.** Between two there is only to and fro. *Around three one can go round, one way or the other,* and the two ways have the same pitch. That is the smallest message that stays, and it takes a third once more.

*The weak point:* the ring has to be perfectly even. If its ties differ by one part in a hundred, the message is gone after about a hundred times the time it takes to go round.

**The way out could be to count.** *How often* something goes round is a whole number. It cannot fade a little at a time. It can only break, all at once, at some place. So it might be safe where a break is hard.

## 5. The test *(frozen)*

**This section was pushed before its test was run.** [Test](going_round.py)

*What is done.* Each place has a phase and follows its neighbours, but is restless. At the start the phase goes round exactly once along one direction, which closes on itself. How many rounds until half of the worlds have lost that? A row, a sheet and a solid, each in three or four sizes. It stops at 1,500.

*Rule for a quiet world* (restlessness 0.7). **"It lasts where there is room":** in a row never more than 30 rounds, whatever the length. In a sheet at least 4 times longer for length 16 than for 8, and over 1,500 for 32. In a solid over 1,500 for 16. **"It does not":** neither in the sheet nor in the solid does size help by a factor of two. Else "not decided".

*Rule for a wild world* (restlessness 1.2). **"Only a solid keeps it":** a sheet of 32 loses it within 100 rounds, and a solid of 16 keeps it over 1,500. Else what comes out.

*Expected:* the first from a pilot. *The second I have not looked at.* From what is known about such worlds I expect that only the solid keeps it. *Two minutes.*

## 6. The score

[Raw score](going_round.json). **Quiet world: it lasts where there is room. Wild world: only a solid keeps it.** Both as expected, and the second had not been looked at before.

| Rounds until half have lost it | Length 8 | 12 | 16 | 32 | 64 |
|---|---:|---:|---:|---:|---:|
| **Quiet,** a row | 3 | | 3 | 4 | 4 |
| **Quiet,** a sheet | 9 | | 125 | **over 1500** | |
| **Quiet,** a solid | **over 1500** | **over 1500** | **over 1500** | | |
| **Wild,** a row | 3 | | 3 | 3 | 3 |
| **Wild,** a sheet | 4 | | 6 | 9 | |
| **Wild,** a solid | 120 | **over 1500** | **over 1500** | | |

*In a row there is always one weak place where it can break,* so length does not help. In a sheet the break has to run across, and in a solid all the way round, and that gets harder with size.

*This is known physics.* It is how a current in a ring of superfluid goes on for years. What is new here is only what we use it for.

*The run with eight contacts* I have repeated as well, with the reviewer's program: 0.10897 and 0.20880, as stated.

## 7. What lasts

Putting the last pages together:

| What is to be remembered | Lasts | |
|---|---|---|
| **Who** it was | Never | [Names are ours](LETTING_GO.md#5-the-score) |
| **How much** energy | Always | But that is [no message](LASTING_FACT.md#1-the-hint-is-shut) |
| A **yes** | From two dimensions on | |
| A **direction** | From three on | [Section 6 there](LASTING_FACT.md#6-two-reasons-for-three) |
| **How often** it goes round | In a sheet if it is quiet, in a solid even if it is wild | *This page* |

> **What lasts is what can be counted, or what too many hold to turn back.** *And in a wild world both need three dimensions, as soon as directions or phases are what is held.*

It answers half of the reviewer's question. *A phase comes about by itself, and it becomes permanent if it closes on itself, with room around it.*

*What is still missing:*
- The six and eight contacts have no loops of this kind and no room. **This is not shown in the world of moving links.**
- The phases here are laid on places that are given. Where places come from is [another page](WORLD_FROM_TONES.md).
- *How does it start to go round?* I put it in.

## 8. Next: the same with turns

Here each place had one phase. **Our contacts are turns, and turns are different.** If something is turned once all the way round, that cannot be undone smoothly. If it is turned *twice,* it can. That is known, and it is the reason why there are halves at all. So for turns there is no "how often". There is only **once or not at all,** *a yes or a no.*

If that holds in a restless solid, then **the only lasting fact that can be made of turns is one bit,** and it is the same bit that makes [the smallest turn a half](WHY_ZERO_SPLITS.md#1-if-zero-has-parts-must-they-differ-from-zero). It can be tested in the same way: once round should last, and twice should come undone. *It can say no.*

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
