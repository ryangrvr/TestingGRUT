# What is passed on

29 December 2026. *The four sentences were [too weak](THE_CHAIN.md#7-the-verdict), and a fifth one was missing.* The owner has given it:

> **A relation carries a comparison that can be passed on. Matter is where a change in those relations ends, and its physical cost comes from the changes themselves.**

The reviewer has put it [into a form that can fail](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8189907569): what a round of matter counts is the sum over all changes of the walls that end there, *and no step of matter has a price of its own.* Sections 1 to 4 are argument. **Section 5 was frozen and pushed before the sums were made.**

## 1. A mistake of mine

I had written that [a cut has to weigh nothing](THE_CHAIN.md#4-fourth-link-how-strong-is-a-force), that sizes alone weigh 0.092, and that by our own first sentence geometry is therefore not complete. *The last step is wrong.* The reviewer has an exact example: a wall can be split and joined again without any change that could be noticed, and its two ends still give 0.092. **So "a cut cannot be noticed" does not say that this number has to be one.** That follows only if one also asks that a horizon holds as much as its surface says, contact by contact. That is a further assumption, and not our first sentence.

*What falls with it:* that geometry is proven to be incomplete, and that a factor of 10.83 is missing. The strengths of forces that I had worked out from it belong to that further assumption. They still come out wrong.

## 2. What a relation can pass on

A wall with an even number of halves is as before after one full turn. One with an odd number is not. It needs two. *That is a comparison, and it is the only thing in our states that is [no shape](THE_CHAIN.md#2-second-link-is-there-room-for-a-force).* Around each piece the odd walls have to go on. So they form **sheets** that cannot simply stop. **Where a sheet does stop, there is a loose end.** In four directions the edge of a sheet is a line, the history of a piece of matter. *So the fifth sentence is not only a picture. In our law it is true:* a history of matter is the edge of a change of the walls.

**It settles one of the [six open things](THE_CHAIN.md#7-the-verdict).** How much a step of matter counts was free. Now it is not: nothing but the sheets counts.

## 3. What a sign can do from afar

*Known, and it holds whatever our cells do.* A sign has two values and nothing between them. So there is no small ripple of it that could run to far away. For theories of this kind there are [two cases](https://arxiv.org/abs/1212.2875):

- **Sheets are cheap.** Then they are everywhere, and one more does not matter. Two pieces of matter do not feel each other, except when they are very near.
- **Sheets are dear.** Then matter is held together by the sheet between its ends, with the same force at every distance. No end is ever alone.

*Neither is like a force we know from afar.* For large walls one half more or less changes hardly anything, and there it has to be the first case. For the smallest ones it has to be worked out.

## 4. The smallest closed world

Six cells, fifteen pieces, twenty walls. Matter goes round in two separate rounds of three cells each, or in one long round of six. **With two sizes of wall there are 1,024 histories for each case, and all of them are summed.** [Program](passed_on.py) *Nothing is fitted, and nothing is left to chance.* In a simpler case I have checked it against an integral over all turns, which knows nothing of cells: 0.1568 against 0.154 ± 0.003 for two rounds, 1.0646 against 1.064 ± 0.002 without any.

**What is asked:** is the sum with both rounds more than one would expect from each round alone?

> together = (both · none) / (first · second) − 1

*A price for each step, or for each round, drops out of this.* If the two do not notice each other, it is nought.

**Two controls.**
- **Counting alone.** If walls count only by the number of their ways, and shapes are forgotten, one gets 0.000401. That is the reviewer's number, and I get it to all digits.
- **Shared geometry.** The same with an end that carries a whole and not a half. It changes the shapes just as much, but no sheet ends on it. *What it shows as well is no doing of the sheets.*

## 5. The sums *(frozen)*

**This section was pushed before the sums were made.** Two pairs of sizes: one half and one, and one and one and a half. Each wall counts as often as it has ways. The law is ours as pinned in [the chain](THE_CHAIN.md#0-what-is-held-fixed): every wall is zero, and in each cell what is kept is the least disagreement that the glued state can see. *What had to be added for a piece with an end:* the shares of its edges are worked out from its four walls by the same rule, although these no longer close. For comparison the gluing rule alone.

| Question, for the smallest walls | Yes | No |
|---|---|---|
| **Is it more than counting?** | at least 10 times 0.0004 | within a factor of 2 of it |
| **Is it more than shared geometry?** | at least 3 times what an end with a whole gives | at most 1.5 times |
| **Does it fade with larger walls?** | a third or less for the next pair | not smaller |

*If the two rounds do not come out alike, nothing is said.* I expect yes for the first. For the second I do not know. By section 3 I expect yes for the third.

## 6. What if the comparison can be counted? *(frozen)*

**Written and pushed before the sums of section 5 were read, and before this test was run.**

A sign says only odd or even. That is all that space's own turns can pass on. *But the fifth sentence speaks of a comparison, and not of a sign.* The next richer one is in our record already, as the law of [give and receive](GIVE.md): between two neighbours one gives and the other receives, and every place gives as much as it receives. There a place out of balance is a charge. **Read once more, that is the fifth sentence:** matter is where the giving ends, and what it costs comes from the lines alone.

Then it was tried in space only, and light [needed a number that nothing set](ONE_PICTURE.md#how-well-each-part-stands). **In spacetime none is needed.** Each wall of a net in four dimensions gives one or receives one. Every piece has four walls and gives as much as it receives. *All histories count the same.* That is the whole law.

**Two questions.**
1. **Is there light from afar?** If the lines ripple as freely at long waves as at short ones, there is. If not, the ripples die away with size, and charges are tied together.
2. **How strong is the force between two charges?** The law has no number, so this *is* a number: 1 / (π · how much a long ripple trembles), for the smallest charge, a piece that gives three times and receives once.

**The test.** [Program](counted.py), [sampler](counted.cpp). Nets by chance with 200, 800 and 2,400 places, four of each, all new, and beside them nets in rows. The trembling is taken against that of a field without steps on the same net, so that the net's own shape drops out.

| Question | Yes | No |
|---|---|---|
| **Does it reach afar?** From the smallest to the largest size it keeps | more than 0.8 | less than 0.5 |
| **Is it as strong as in our world?** At the size of a cell the electric force between electrons has 1/105 | within a factor of 2 | otherwise |

*What I have seen already.* Pilots on one net of 200 and one of 1,200 places and on two in rows: the ripple did not die away, and the strength was about 0.5. **So I expect yes and no.** The sampler agrees with all 120 cases in the smallest closed world.

*What is put in:* that the comparison can be counted, by one and no more. That the net is fixed, which [cannot be the last word](THE_CHAIN.md#3-third-link-does-gravity-still-reach-far-when-matter-is-active). The law itself [is not ours](https://arxiv.org/abs/2310.17607). On a regular grid others have studied it, and in space it is known as the ice rule.
