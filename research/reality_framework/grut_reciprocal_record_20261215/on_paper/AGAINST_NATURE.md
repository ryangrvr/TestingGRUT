# One relation against nature

30 December 2026. *The owner asks for one thing: a consequence of GRUT that nature can prove wrong.* And the [reviewer](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8204168633) asks to say first what in the theory is meant to be what in the world. **This page does both. Section 4, the rule for the answer, was pushed before the program existed that works out the number.**

## 1. Two things the reviewer found

**A mistake in my scoring.** In [the last page](TOGETHER.md#5-the-first-scores) I threw away three draws in which a weight was nought. They must be kept, as noughts. I have checked at full precision that they really are. *Then "light stays light" on nets by chance falls from 0.995 to 0.749 ± 0.18 of the gap kept, and that is **not decided.*** What stands is light on nets in rows, and matter on both.

**An exact statement about our count that no smooth field can copy.** With two answers, let two opposite charges sit at the two sides of one wall, and call *W*₁ how much rarer such histories are, and *W*₂ the same for double charges. Then on every closed net

> *W*₂ = *W*₁ − ½, and three charges are impossible.

A smooth field gives *W*₂ = *W*₁⁴ instead. I have gone through all cases in the smallest world: 0.55 and 0.05, against 0.09. The proof is short and right. *It belongs to our count alone.* But it speaks of single cells, and nobody can look there.

## 2. What is out already

**A charged thing without any mass.** If our loose end were the electron, and really had no mass, the electric force would not fall quite with the square of the distance. The exponent would be off by 0.0015. It has been [measured since 1971](https://doi.org/10.1103/PhysRevLett.26.721) that it is off by less than about 0.0000000000000006. I get the reviewer's numbers. **So "our charged matter stays light for ever" cannot be the aim. It is excluded by a factor of a million million.**

So a mass has to come from somewhere. The question is whether *our* law gives one, and which.

## 3. Our law does give one *(on paper)*

I had said that hands kept apart give [no mass at all](THE_CHAIN.md#5-fifth-link-a-mass). **That is only so in a quiet world.** The field moves, and in some of its shapes the numbers of light states with a left and with a right hand are not the same. *Those are the very draws with weight nought that I had thrown away.* (*Not so, see [section 10](#10-corrected-after-an-audit).*) In such a field an end that comes in with one hand goes out with the other. **That is what a mass does.** It is known from the strong force, and [others have argued](https://arxiv.org/abs/1808.01796) for something like it with electricity and gravity together.

It holds for exactly *one* kind of charged end. With more kinds alike, all of them have to change hands at once, and no mass comes of it.

**How large is it?** Such a field costs something, and it is the rarer the weaker the force is. If the cheapest one costs *c* divided by the strength α₀ at the size of a cell, then

> mass = (about one) · (the pitch of a cell) · e^(−*c*/α₀).

*That is how a very small mass can come out of a law without small numbers.* And the pitch of a cell is given by gravity.

**The second equation.** Matter weakens the force on the way to large distances, down to its own mass. For one kind this is known:

> 1/α = 1/α₀ + (2/3π) · ln(pitch of a cell / mass).

**Put together, α₀ drops out,** and with it the number of answers that I could not fix:

> **1/α = (1/*c* + 2/3π) · ln(pitch of a cell / mass of the electron)**

On the right stand gravity and the mass of the electron, on the left the electric charge. **That is the relation that was asked for.** The logarithm is 51.5 for Planck's mass, so the electric force follows from the mass of the electron as soon as *c* is known. *And c can be worked out.* It does not depend on the number of answers.

## 4. The rule *(pushed before the program was written)*

**What is what.** Our charged loose end is the electron, and there is no other kind. Its force is electricity. The size of a cell is set by gravity.

**What is worked out:** *c*, the least cost, times α₀, of a field in which left and right no longer match. The field is the smooth stand-in with the period that angles have. On nets in rows with 16 and with 81 places, and on three nets by chance. *At two depths each, at which our matter is light:* 4 and 6 in rows, 6 and 9 by chance.

**First question: does the law fix the number?**

| All values of *c*, over their mean | |
|---|---|
| within a tenth | **Yes** |
| spread by more than a quarter | **No.** It hangs on the net or on the depth, and those are choices |
| between | Not decided |

**Second question: is it right?** The electric force is measured, 1/α = 137.036. I allow that the "about one" is anything from 1/30 to 30, and that a cell is up to ten times larger than Planck's length. So the logarithm is taken from 46 to 55.

| | |
|---|---|
| 137 lies in the range that follows, for the values of *c* found | **It survives** |
| 137 lies outside by more than a fifth, for each of them | **This version of GRUT is out** |
| otherwise | Not decided |

**A second way to the same thing, as a check only:** for four strengths the mass itself is measured, in units of a cell, from how often left and right fail to match. It should fall as e^(−*c*/α₀).

*What I expect.* From how rare the three draws were I guess that *c* is about 3. Then 1/α would come out near 28, and this version would be out.

*What this does not test.* The counted field itself at small strength, where the largest answer is a sharp edge and not a smooth one. The reviewer's exact statement shows that the two differ at the size of a cell, and that is where such fields live.

*Everything below was written after the first score.*

## 5. The first run is worth nothing

[Raw score](least_cost.json) · [all runs](least_cost_runs.json). My program says "this version is out". **That does not count.** The search got stuck. The cheapest field that it found costs 61. I know a field that costs 3.4, one unit of flux through each of two planes. *So what it found is not the cheapest,* and nothing follows. On nets in rows at the depth 4 it found no such field at all in rough worlds.

**Asked again, by cooling** *(pushed before the run)*. Fields are drawn by their own chances, but only among those in which left and right do not match, and the strength is lowered step by step. The rule of section 4 stays as it is, for nets with 12, 14 and 16 places. A value counts only if the two best of five coolings agree within a quarter, and if it is not above the field that I know. If fewer than four of the eight count, nothing is said.

*What I have seen already.* On one net the cost at the depth 9 fell to about nought, and at the depth 6 it did not. And in a *calm* world by chance the state nearest to nought comes down steadily as the depth grows, and gets there between 9 and 10. **So I expect that the law does not fix the number.** The check by the mass itself is dropped. It was too slow, and I have not looked at what it had.

## 6. The second run

[Raw score](least_cost_cool.json) · [all runs](least_cost_cool_runs.json). **By its rule: nothing is said.** Only three of the eight values count. Mostly the coolings do not agree with each other. So I do not know *c* at the depth 6.

**But one thing needs no search.** What a run finds is always at least as dear as the cheapest. At the depth 9 the runs found mismatched fields that cost 0.00000003 on the nets with 12 and with 14 places. *A cost cannot be less than nought. So there c is nought.* At the depth 4 it is not, because there every state of a calm world stays clear of nought, in all 40 draws that I looked at, and a cheap field cannot move it far. [In a calm world](least_cost_calm.json) the nearest state comes down steadily in between:

| Depth, nets by chance | 2 | 4 | 6 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| 12 places | 1.13 | 0.47 | 0.25 | 0.13 | 0.06 | 0.01 |
| 14 places | 1.34 | 0.98 | 0.49 | 0.10 | 0.00 | 0.00 |
| 16 places | 1.27 | 0.85 | 0.51 | 0.17 | 0.07 | 0.01 |

*Corrected after an audit, see [section 10](#10-corrected-after-an-audit):* **the next conclusion is wrong.** The cost falls because copies of the particle come in.

> **So c can be set to nought, and to values above it, by choosing the depth. And the depth is a number that I put in. The law does not fix the mass of the electron.**

With the number of answers for the strength and the depth for the mass there are two numbers for two measured things. **Nothing is predicted.**

## 7. There is a muon

I had written the relation down for exactly one kind of charged end. **Nature has three:** electron, muon and tau, all with the same charge. That decides the matter, *whatever c is.*

- If there are several kinds alike, the hands of each can be turned by themselves, and nothing notices. A mismatched field changes the hands of *all of them at once*. So it gives none of them a mass of its own.
- The force itself does not join their hands either. [At the greatest strength that our law has](TOGETHER.md#8-the-third-score-and-the-result) light matter stays light. *That is tested in small worlds only.*
- So all three would have no mass. **That is excluded by a factor of a million million,** by section 2.

> **A world in which hands are kept exactly apart, and this force is the only one, cannot hold an electron, a muon and a tau. This branch of GRUT is out.** *No number of answers, no depth and no net can save it.*

*What would be needed:* something that joins the two hands, and does so with a different strength for each kind. In known physics that is the Higgs field, with one measured number for each kind. We have nothing that does it.

## 8. Every version against nature

| Version | What it says | What is measured | |
|---|---|---|---|
| Any fixed net | [Light of 10 TeV is lost within minutes](TONES_NOT_CELLS.md#7-the-scores) | It arrives | **Out** |
| Charged matter without mass | The electric force is off the square by 0.0015 | Less than 0.0000000000000006 | **Out** |
| Several kinds alike, hands apart | All without mass | Three with mass | **Out** |
| One kind, mass from mismatched fields | One charged particle | Three, and more | **Out** |
| Two answers, electron alone | Electric strength 1/13 | 1/137 | **Out** |
| Two answers, all known matter | 1/34 | 1/137 | **Out** |
| Eleven answers, from the horizon | 1/98 | 1/137 | **Out** |
| About fourteen answers | 1/137 | 1/137 | *Put in, and so no prediction* |
| In real time sizes are boosts | Nothing new | – | *No difference to Einstein* |
| In real time sizes come in whole steps | Black holes swallow only certain notes. *And: a particle 268 times heavier by its speed is like one at rest* | It is not | **Out,** [added the same day](WHOLE_STEPS.md) |

**So the asked-for relation between mass, gravity and charge does not exist in the present law.** I have written down the only one that I could find in it, and it fails twice: it leaves a number free, and it holds for one kind only.

## 9. What is alive

*Added the same day:* **this has failed.** [Taken at its word](WHOLE_STEPS.md) the version with whole steps also says something about fast particles, and that is wrong. And its first note would have been twice as high. *Nothing in the table of section 8 is alive now.*

One line of the table has a number, has no free choice in the number, and has not been refuted. *It has nothing to do with matter.*

> **A black hole that does not spin swallows no ripple of gravity below 4,039 Hz divided by its mass in suns.** For 30 suns that is 134.6 Hz, for a million suns 0.0040 Hz.

It follows from one step: the smallest wall has the size of half a turn, which is 4π Planck areas, and a horizon grows by whole walls. [Others](https://arxiv.org/abs/2007.13761) have worked out what such steps would do, and with other numbers for the step. *Only the number is ours.*

**It is a choice, and I have to say so.** The sentences do not say whether sizes come in steps in real time or are boosts. My notes [lean to boosts](REAL_TIME.md#1-in-real-time-there-are-two-kinds-of-contact), and then there is no difference to Einstein at all. And with steps a horizon holds less than is commonly believed, 0.092 where it should be 1. *That has never been measured.*

**What I would do:** commit GRUT to whole steps, write the prediction down with its number, its spin and its range before anyone measures it, and let nature decide. *If it is wrong, GRUT in this form is wrong.* That is what was asked for.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. **B/C stands, with zero confirmed novel predictions.**

## 10. Corrected after an audit

A second session [found](https://github.com/ryangrvr/TestingGRUT/blob/86edda8a5fb2f006109bd1960ec39dadd6bc4615/research/overlooked_audit_20261230/REPORT.md) that the depth has a window, about 2.75 to 3.75. Above it there are [copies of the particle](TOGETHER.md#11-the-tests-above-had-copies-in-them-30-december). **All depths in the rule of section 4 lie above it.** I have checked this, and it changes three things on this page.

**1. The three draws are no sign of a mass.** They belong to the depth 6. Inside the window such mismatched fields hardly occur. In the model's own field I found none in 180 draws at the depth 3 and none in 180 at 3.5. In a rougher field, of strength 0.7, there were none and one.

**2. The depth does not set the mass.** Section 6 said that *c* can be chosen by the depth. *What I had seen was copies coming in.* Inside the window there is no such freedom that I can see. For a smooth field it is known that *c* cannot be less than π, and one unit of flux through each of two planes comes close to it: 3.1 to 3.4 on my nets by chance, 3.06 to 3.18 on those of the other session. Then

> **1/α is between 24 and 30. Measured is 137. By the rule of section 4 this version is out.**

*So the relation did make a prediction after all, with no number left free, and it is wrong.* To be exact: *c* = π is known for smooth fields, and I have not shown that no rough one is cheaper.

**3. Even that mass is not a real one.** The field with *c* near π runs round the whole world. In a large world it is one among countless many, and gives no mass to a particle in it. A mass needs a field that sits in one place, and none was found inside the window. *Then a single charged kind stays without mass as well, and is excluded by section 2.*

**What stands:** the argument with the muon and the table of versions. (*The line in it that was alive [has failed](WHOLE_STEPS.md) since.*) *In the table the line "one kind" is out for a better reason than I gave.*
