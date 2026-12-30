# How many answers

29 December 2026. *The owner has revised the [fifth sentence](WHAT_IS_PASSED_ON.md):*

> **A relation carries a signed quantity that can be passed on. Where that quantity fails to balance, charge appears. The same law that governs its transfer must determine how matter arises and persists.**

My wording had said "lines end rarely". That is gone, and rightly: *it would have put in what has to be explained.* What is left are two questions. Does the law itself make matter rare? And what decides how much a relation can tell apart? The reviewer has worked on both, [here](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8192463348) and [here](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8192494090). Sections 1 and 2 are on paper. **Section 3 was frozen and pushed before the tests were run.**

## 1. The answers are not the ways a wall can point

I had asked whether the 2*j* + 1 ways in which a wall of size *j* can point are the answers. **The reviewer says no, and is right.** In a world without an outside no direction is special. Then a wall points each way with *exactly* the same chance. If one counts all balanced histories alike, the middle answers come up more often. I have counted again with a program of my own:

| Answers | Balanced ways on 20 walls | How often each comes up at one wall |
|---:|---:|---|
| 2 | 120 | 60, 60 |
| 3 | 4,231 | 1,224, **1,783**, 1,224 |
| 4 | 63,064 | 12,314, 19,218, 19,218, 12,314 |
| 5 | 541,495 | 78,567, 122,208, 139,945, 122,208, 78,567 |

*With two answers one cannot see it.* From three on the two are different things. **So the signed quantity is something besides shape,** as I had suspected and not shown.

A second point goes to the reviewer too. I had written that matter with no price leaves nothing that is passed on. **That holds if matter may branch.** If it may not, and each cell lets at most one line through, then 20,464 ways are left, walls that meet still know of each other, and 32 percent of the pieces hold matter. I find the same numbers.

## 2. What could decide the number? *(on paper)*

**The five sentences do not.** For each number of answers there is a law that keeps them all. So the number cannot be derived from them, and nobody needs to look for that any more.

**Only two choices need no number.**
- **Two answers.** Something is given or received, and that is all. It is the least that a difference can be. The force is then [0.465](WHAT_IS_PASSED_ON.md#7-the-scores), and that is 49 times too strong.
- **Answers without end.** Then a wall is never full, long ripples can be as large as they like, and *there is no force at all.*

Our world lies between them. **So it needs a sixth statement, one about how much a relation can hold.**

**There is one in our record.** The surface of a horizon [holds a definite amount](SIZE_AND_TURN.md#3-the-test-is-our-own-first-sentence), in step with its size. That is not our first sentence, [as I had wrongly said](WHAT_IS_PASSED_ON.md#1-a-mistake-of-mine). *It is an assumption, and it is about just this: how much a contact can hold.* Taken contact by contact, size alone fills 0.0924 of what is there. If every contact has *N* more answers, all alike, then

> *N* = 1 / 0.0924 = **10.8.**

No measured value goes in. By the [rule I found](WHAT_IS_PASSED_ON.md#8-what-decides-the-strength) that is a strength of about 1/64 at the size of a cell. The electric force has about 1/105 there. *I will work it out properly below.* Against it speaks from the start:

- 10.8 is no whole number. So it cannot hold exactly if all contacts have equally many answers.
- I knew which number was wanted. *It is the same assumption as in [the chain](THE_CHAIN.md#4-fourth-link-how-strong-is-a-force),* where I had compared the strong force only. For one angle the table there had said much the same.
- It leaves no room for the other forces.

## 3. Two tests *(frozen)*

### Is the strength the same where flux runs through the world?

The number 0.465 came from how long ripples tremble, in worlds with no flux all the way round. **The reviewer has seen that my sampler never leaves those worlds,** and has turned that into a prediction. If the number is what I say it is, then worlds with one unit of flux once round are rarer by a definite factor, about 0.054. With the strength of the electric force it would be 0.94. *Nothing can be adjusted.*

**The way across.** A sheet is drawn through the world, wall by wall. [Program](sweep.cpp) At first there is no flux, at the end there is one unit. How many histories there are at each step is measured against the step before. I tried another way first, a field that pulls on the walls, and it got stuck.

**What is compared:** the logarithm that is found, over the one foretold for this very net. The foretold one uses the strength as published, and what a field without steps would pay on this net for the same flux. Nets by chance, four with 100 and four with 200 places, all new. Nets in rows with 3 and 4 places a side, two planes each.

| | Yes | No |
|---|---|---|
| **The same strength?** | within a tenth, known to a twentieth | off by a fifth or more, and by three errors |

### Does the far force survive when matter runs free?

Now matter is let in, *with no price at all.* A piece may be out of balance by one step, and lines of matter do not branch. Everything allowed counts the same.

**What is looked at.** A field with a far force has two kinds of long ripples, those that close and those that end on charges, and they tremble differently. If matter shields the force, the two become alike at long waves. So I take the **gap** between them: nought when they are alike, one when there is no matter at all.

**The test.** [Program](balance.cpp) Nets by chance with 200 and with 2,000 places, three of each, all new. Once with no price, and once with matter made rare by hand, each step counting 0.3.

| From the smaller to the larger size | Verdict |
|---|---|
| The gap keeps more than 0.8 | The force reaches afar |
| It keeps less than 0.5 | **The force is lost** |

*What I have seen already.* In pilots on other nets the flux came out near the prediction, within errors of a tenth and more. Without a price the gap fell from 0.41 at 60 places to 0.15 at 1,000, just as it does for a force that is shielded. With steps that count 0.3 it stayed at 0.98. **So I expect yes for the first, and for the second that the force is lost without a price and kept with one.** Both samplers agree with all cases in the smallest closed world.

*What is not in it:* the signs that real matter of this kind carries.

*Everything below was written after the scores.*

## 4. The scores

[Raw score](balance.json) · [all runs](balance_runs.json)

### The same strength: yes

| | Found over foretold | Worlds with one unit of flux are rarer by |
|---|---:|---:|
| Nets by chance, 9 sheets on 8 nets | **1.015 ± 0.013** | 0.042 to 0.058 |
| Nets in rows, 4 sheets | **1.016 ± 0.012** | 0.032 to 0.035 |
| *If the strength were 1/105* | *0.02* | *0.94* |

**The reviewer's prediction holds, with nothing adjusted.** Two ways that have nothing in common give the same number: how long ripples tremble, and how rare a world with flux is. *So 0.465 is a property of this law and not of my way of measuring.* From afar the counted quantity behaves as light does.

That makes the failure firm as well. **With two answers the force is 49 times stronger than the electric one, and there is no way round it.**

### Matter without a price: the force is lost

| | Pieces that hold matter | Gap at 200 places | Gap at 2,000 places | Verdict |
|---|---:|---:|---:|---|
| No price | 32% | 0.28 | 0.095 | **Lost** |
| Each step counts 0.3 | 3% | 0.984 | 0.984 | **Reaches afar** |

Without a price the gap falls as it does for a force that is shielded within 0.4 of the distance between places. *Neighbours still know of each other, as the reviewer had shown. But nothing gets any further.*

> **The rule for passing the quantity on, taken alone, makes far too much matter. Then there is no light.** So the last part of the fifth sentence is a real demand, and this rule by itself does not meet it.

## 5. How rare must matter be? *(no test, looked at afterwards)*

[Program](how_rare.py), [numbers](how_rare.txt). One net with 250 places, started empty and started full. Both starts end in the same place.

| Each step counts | Pieces that hold matter | Gap |
|---:|---:|---:|
| 0.34 | 6% | 0.92 |
| 0.36 | 9% | 0.69 |
| 0.38 | 12% | 0.56 |
| 0.45 | 19% | 0.38 |

*This holds for matter without signs, as in the test.* [For our own kind see here.](TOGETHER.md#9-why-light-lives-not-because-matter-is-rare)

**The change comes at about one piece in fifteen.** *So rarity need not be put into the sentence. In a world of this kind that has a far force, matter is rare. Where it is common, there is no far force.* That is a link between two facts, and not yet a reason for either.

**What does our own law of matter say?** [Loose ends with their hands kept apart](THE_CHAIN.md#the-second-score) carry their own weight. Nothing is chosen, but for one detail of how the hands are kept apart. I have worked out how much a round of matter about one wall counts, against no matter there. [On four small nets](own_price_net.py), [in the smallest world](own_price.py):

| Steps in the round | Our own ends, on nets | Each step counting 0.3 |
|---:|---:|---:|
| 3 | −0.011 ± 0.002 | 0.027 |
| 4 | −0.008 ± 0.002 | 0.008 |
| 5 | −0.006 ± 0.002 | 0.002 |

*Corrected the same evening:* **the next sentence is wrong.** [At the depth used here our ends are not light in a moving field.](TOGETHER.md#9-why-light-lives-not-because-matter-is-rare) Where they are light, their rounds count about five times as much. The force lives all the same. (*30 December:* [that number had copies in it too](TOGETHER.md#9-why-light-lives-not-because-matter-is-rare). What saves the force is open.)

**So our ends are rare by themselves, about as rare as in the test where the force lived.** *That is the first sign that one law might do what the sentence asks.* It is not more than that:

- The numbers are negative. Matter of this kind has signs, and then a weight is no longer a frequency. [With both laws in the smallest world](both_laws.py) the histories with matter add up to less than nothing.
- Longer rounds I could not measure. They matter most for a far force, and per step they seem to count for more.
- In ordinary space, light is known to survive with such matter, as long as the strength stays below about [1.05](https://arxiv.org/abs/hep-th/9811184). That limit depends on the method. Ours is 0.465. *On our nets nobody has shown it.*

## 6. How much can a relation hold?

| Answers | Where the number comes from | Strength at a cell | After the known matter |
|---|---|---:|---:|
| 2 | The least that a difference can be | 0.465 | 1/34 |
| **11** | **A contact holds as much as a horizon says** (10.8) | **1/66** | **1/98** |
| 10.8, but large answers fade out instead of ending | The same | 1/54 | 1/86 |
| *Our world, electrons* | *Measured* | *1/105* | *1/137* |

**With the assumption about horizons the strength comes out within a factor of two, and no measured strength was put in.** *That is much nearer than anything we had. I do not count it as a success,* for these reasons:

1. **I knew the number that was wanted.** The assumption is older than this page, but I went looking for it.
2. **It is an assumption.** The reviewer has shown that it does not follow from our sentences.
3. **It does not come out even.** 10.8 is no whole number.
4. **Quarks break it.** They carry a third of the electron's charge. If that is the unit, our world needs about 42 answers, and a contact has room for 11.
5. **It is already full.** The strong and the weak force would need room too, and there is none.

*Points 4 and 5 do not go away with better numbers.* So as it stands **it is wrong as an account of our world.** It is still the only idea in our record that ties what a relation can hold to its size without choosing a number.

## 7. Where the fifth sentence stands

| Part of it | |
|---|---|
| *A relation carries a signed quantity that can be passed on* | Works. It gives a far force, and its strength is now confirmed in two ways |
| *Where it fails to balance, charge appears* | Works |
| *The same law must determine how matter arises* | **The rule for the quantity alone fails.** Together with our law for ends it might work |
| *... and persists* | Not looked at |
| How much a relation can hold | **Not in the sentence, and it cannot be derived from the five** |

**What I take back.** I had said that matter must be made rare by the sentence. That was the wrong place for it. I had also said that nothing is passed on when matter has no price. That is so only if it may branch.

*Done the same evening:* [light and matter together](TOGETHER.md).

**The next step is one calculation.** Let our own ends feel the counted quantity on a calm net, and ask for the answer to a long, weak wave. It gives two things at once: whether light stays light with our own matter in the world, and how much this matter weakens the force. *No number is chosen, and it can fail.* It can also be done without the signs getting in the way, since only the answer to a weak wave is needed.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. **B/C stands, with zero confirmed novel predictions.**
