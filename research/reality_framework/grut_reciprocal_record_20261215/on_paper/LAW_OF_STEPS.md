# The law of the steps

27 December 2026. [The page before](COME_AND_GO.md#5-the-same-questions-for-the-turn-in-space) ended with one missing piece: with what strength does space go from one shape to another? This page names a law, says what forces it and what was known, and tests it on spacetimes without any order. [Program](steps.py)

## 1. The law

> **In each step, every contact turns. The strength of the step is the size of each contact times the angle by which it turns, added over all its contacts.**

One step puts one four-cell onto space. A four-cell has five cells for its sides and ten contacts between them. Some of the five were there before, the others are there after. That is how one cell becomes four, two become three, and back. In signs: amplitude = exp(i·Σ size × turn), over ten contacts.

## 2. What forces it

1. **A contact is a turn.** That is [statement 2](FROM_THE_BETWEEN.md#3-what-it-would-be-made-of). Turning something of size *j* by an angle multiplies its amplitude by a phase of *j* times the angle. That is what the size of a turn means.
2. **There is no outside.** How we cut an empty flat world into cells is our doing. So such a world has to be at rest however it is cut.
3. **Then the weight of each contact has to be its size, its area.** *Checked on 200 single steps, exact:* of all ways to give ten weights to ten contacts, one alone lets every small change of shape cost nothing, and it is the ten areas, to fifteen digits. In mathematics this is Schläfli's identity. That it singles out this law was shown for a regular grid [this month](https://arxiv.org/abs/2612.04409).

So the law is not chosen from a list. It has **no number in it.** One unit of size sets what a length is, and that is all. A second number, for empty space itself, is allowed and not needed.

**It is Einstein's law, in the form Regge gave it in 1961.** I did not find a new law of nature. What is ours is the way here: from contacts, turns and no outside.

## 3. What each step does

| Step | Ripples of shape |
|---|---|
| One cell to four, and back | None. As [found before](COME_AND_GO.md#5-the-same-questions-for-the-turn-in-space), the outside cannot tell |
| Two to three | **Makes one** |
| Three to two | **Takes one away,** and this alone says how ripples move |

That was [worked out in 2014](https://arxiv.org/abs/1411.5672). A space has as many ripples of shape as it has links, less four for each place, plus ten. It is never less than none, and it is none only for spaces put together like a tree. **So a world held in trees has no gravity.** It fits what we saw. Our own spaces have about 3.5 for each place, whichever way they were made.

*Checked on an ordered space of 128 places:* the slowest ripples are 12, then 24, as gravity must have, two for each wave, and none grows.

**What it says about our older worlds.** Their cells were all equal. Then sizes and turns are fixed, nothing is left of this law but counting cells and places, and it has a price in it. Shape had no room.

## 4. How much do two sides have to agree on?

A contact between two cells is a triangle. Do both sides have to see the same *shape,* or only the same *size?* Under a law of turns only the size stands on the contact. So this matters:

- **Links.** Lengths are given, so both sides see the same shape.
- **Size only.** Sizes are given. Each cell works out its own shape from them, and two sides may see different triangles of the same size.

On regular grids both [come out as gravity](https://arxiv.org/abs/2203.02409) for long waves. That was a surprise when it was found. On a spacetime without order I have found it published for neither.

## 5. The test

**Sections 1 to 5 were frozen and pushed before the test was run.**

*Spacetimes.* Places thrown at random into a flat four-dimensional box whose sides are joined, and cut into cells. No order at all. All four directions are alike, and time is one of them.

*The push.* Matter pushes on spacetime in waves of three lengths. Five kinds of push would make ripples of shape. Three are masses at rest. Spacetime answers by the law of section 1, solved exactly. From the three lengths I read what holds for a very long push, always by the same formula. **Einstein's law is 1** for each.

*Three arms.* Links, 6 spacetimes of 896 places. Size only, 4 of 243 and 2 of 324 places. And a control that has to fail: 4 spacetimes in which some steps count for more than others.

*The rule, for each arm by itself.*

| | |
|---|---|
| **Einstein's law** | The mean over the pushes is within 3% of 1, for ripples and for masses, on every spacetime |
| **Not Einstein's law** | It misses 1 by more than 10% on average |
| Not decided | Between |
| Nothing is said | The control misses by less than 10%, or a box is not filled, or an equation is not solved to one in a million |

*Expected,* from the pilots: 1.00 for links and 1.00 for size only, within 1%. The pilots had 5 spacetimes for links and one for size only. *It can say no:* in two pilots with uneven steps the answers ran from −0.8 to 12. It takes about ten minutes.

*What it would mean.* The law of the steps gives gravity, with masses that attract and ripples that run at the speed of light, on a spacetime with no order in it. No number is put in, and two sides of a contact need only agree on its size.

*What it would not mean.* This is a quiet world: small ripples on flat spacetime, and one way of cutting it. It does not say what happens when all shapes and all ways of cutting are possible at once. **That sum is the quantum law, and it stays open.** It predicts nothing that Einstein's theory does not.

*Everything below was written after the score.*

## 6. The score

[Raw score](steps.json). **Nothing is said: a check failed.** One of the four boxes of the control was not filled. My program had looked a little too short a way around it for neighbours. The rule voids the test for that, so it is void.

| Very long pushes, Einstein's law is 1 | Ripples of shape | Masses at rest |
|---|---:|---:|
| Links, 6 spacetimes | 1.000 to 1.002 | 1.000 to 1.017 |
| Size only, 6 spacetimes | 1.000 to 1.008 | 0.999 to **1.040** |
| Uneven steps, the control | −1.5 to 0.9 | −3.0 to 1.6 |

The 1.040 lies outside the 3% as well. Size only would not have passed, even with full boxes. It came from one of the shortest boxes, where a very long push has to be read from pushes that are not long at all.

## 7. A second test

**This section was frozen and pushed before its test was run.** [Test](steps_again.py)

*What is changed.* The boxes are longer: 16 for size only, 18 and 24 for links. The program looks further around. That all 20 boxes are full was checked before the freeze, without reading any answer. The spacetimes are fresh. *What is not changed:* the law, the pushes, the formula and the rule of section 5.

*Three arms.* Links, 10 spacetimes of 648 to 1,152 places. Size only, 6 of 432. Uneven steps, 4 of 432.

*Expected:* within 1% of 1 for both. *It can say no.* If it cannot be read, or one arm is not decided, that stays so, and there is no third try. About six minutes.
