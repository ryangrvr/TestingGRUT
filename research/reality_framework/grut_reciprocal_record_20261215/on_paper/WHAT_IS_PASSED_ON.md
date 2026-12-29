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

*Everything below was written after the scores.*

## 7. The scores

### The smallest closed world

[Raw score](passed_on.json) · [all sums](passed_on_runs.json)

| Question | Answer |
|---|---|
| Is it more than counting? | **Yes** |
| Is it more than shared geometry? | **No** |
| Does it fade with larger walls? | **No** |

| How much more both rounds count together than apart | End with a half: sheets end on it | End with a whole: no sheet ends | Counting alone |
|---|---:|---:|---:|
| **Our law,** walls of a half and one | 1.9 | 3.7 | 0.0004 |
| **Our law,** walls of one and one and a half | 9,100 | 9,900 | 0.00003 |
| Gluing alone, a half and one | 0.016 | 0.024 | 0.0004 |
| Gluing alone, one and one and a half | 0.014 | 0.029 | 0.00003 |

**So the two rounds notice each other, and it is not the sheets that do it.** An end on which no sheet ends does the same, and more of it. *What is seen is shape that both share.*

**The number 9,100 is not a strong force.** I looked afterwards. Under our law with both rounds in it, 10 of the 1,024 histories make up nine tenths of the sum for the smallest walls. For the next pair a single history makes up 99 percent. The states that our law picks in neighbouring cells hardly ever fit each other when walls are this small. A few very even histories do fit, and they win. *That is a weakness of the law for small walls, and not a sign of attraction.*

**Gluing alone is flat, and there the answer is exact.** If all sizes are allowed, every closed way turns nothing. Then the two rounds do not notice each other at all, and one long round counts half of two short ones, or a third for an end with a whole. With just two sizes I find 0.494 and 0.337. The 1 to 3 percent in the table is what comes from leaving out the other sizes.

*What I changed on the way.* The first program would have taken more than an hour for the larger walls. I replaced two steps by faster ones that must give the same. The first sums came out again to 15 digits.

> **The sign is real, and matter is where it ends. But I see no force that comes from it,** neither here nor, by section 3, from afar.

### A comparison that can be counted

[Raw score](counted.json) · [all runs](counted_runs.json)

| Question | Answer |
|---|---|
| **Does it reach afar?** | **Yes.** From 200 to 2,400 places it keeps 0.98, in rows 1.00 |
| **Is it as strong as in our world?** | **No.** 0.465 ± 0.002, in rows 0.444. In our world it is about 1/105 at the size of a cell |

**This is the first time that a sentence of ours gives a far force and its strength with no number put in.** *And the strength is wrong.* It is 49 times too large at the size of a cell. If the known kinds of matter weaken it on the way to large distances, 1/34 is left. Measured is 1/137.

*It is not new that it comes out large.* In a crystal with the same rule [others found more than ten times our world's value](https://arxiv.org/abs/2009.04499), and they say why: there are few states.

## 8. What decides the strength

**After the score, and no test.** Let a wall give or receive not one only, but up to some largest number. Then it can give more than two different answers. [Program](counted_far.py)

| Answers a relation can give | Strength at the size of a cell |
|---:|---:|
| 2 | 0.46 |
| 3 | 0.201 |
| 4 | 0.115 |
| 6 | 0.050 |
| 8 | 0.029 |
| 12 | 0.0128 |

From four answers on this is 1.7 to 1.8 divided by (answers² − 1).

> **The less a relation can tell apart, the stronger the force it carries.**

*That is a plain rule, and it turns a free strength into a whole number.* For our world it would have to be about 14. **I do not count that as a success:** steps are so close there that some whole number always fits within 7 percent, I looked after the fact, and the size of a cell is a guess.

## 9. What the fifth sentence needs

**1. A comparison that can be counted.** Odd and even is not enough. There is a second reason, and it does not hang on any test: *with a sign only, two equal ends cancel.* Two electrons could then vanish together. That has never been seen. If giving and receiving are told apart, only an end and its opposite can cancel. Space's own turns [cannot supply this](THE_CHAIN.md#2-second-link-is-there-room-for-a-force). **So the comparison is something besides shape,** and that is put in.

**2. Something that makes matter rare.** *"Its cost comes from the changes themselves" cannot be meant to the letter.* If every history of matter counts with no price at all, then every way of the walls is allowed. The walls no longer have to go on around a piece, and each stands for itself. In the reviewer's own count with six cells I went through all 1,048,576 cases:

| Price for each step of matter | Two walls that meet agree more than by chance |
|---|---:|
| no matter at all | 0.048 |
| each step counts a half | 0.015 |
| each step counts nine tenths | 0.002 |
| **no price** | **0 exactly** |

*Corrected the same day:* [this holds if matter may branch.](HOW_MANY_ANSWERS.md#1-the-answers-are-not-the-ways-a-wall-can-point) If it may not, neighbours still know of each other, but [the far force is lost all the same](HOW_MANY_ANSWERS.md#4-the-scores).

**With matter for free there is nothing left that is passed on.** So matter needs a price, or signs that cancel, and the sentence does not say which.

**A wording that would do both,** for the owner to judge:

> *A relation carries a comparison that can be counted and passed on. Matter is where such a line ends. What it costs comes from the lines, and lines end rarely.*

## 10. Where this leaves the chain

| Link | Before | With the fifth sentence, counted |
|---|---|---|
| Which further force | Free | **One, like the electric force.** Charges, their opposites, and a sum of nothing for a closed world |
| How strong | Any number | A whole number of answers. With the least, two, it is **wrong by 49** |
| What a step of matter costs | Free | Still free |
| Other forces, masses, hands | Missing | Still missing |
| A fixed net | Excluded | Still excluded. I used one here |

*What is not ours:* that charge is where lines end is [Gauss's law](ONE_PICTURE.md#how-the-rest-follows). That light and charge can come out of such a rule was [proposed in 2004](https://arxiv.org/abs/cond-mat/0407140). Surfaces whose edges are the histories of matter have been [studied for long](https://arxiv.org/abs/1212.2875).

*The owner has since [revised the sentence](HOW_MANY_ANSWERS.md), and the strength has been confirmed in a second way.*

**The next question is one question:** *what decides how many answers a relation can give?* Our law has one place where such a number stands already. A wall of size *j* can point in 2*j* + 1 ways. If those were the answers, the size of the smallest walls would set the strength of the electric force. There is a catch, since these ways are [already used up for shape](THE_CHAIN.md#2-second-link-is-there-room-for-a-force). That can be looked at on paper first.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. If the owner takes the counted form, one enters: a comparison that can be counted. **B/C stands, with zero confirmed novel predictions.**
