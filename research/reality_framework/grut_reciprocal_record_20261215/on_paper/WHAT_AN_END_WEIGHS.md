# What does a loose end weigh?

27 December 2026. [Lumps](LUMPS.md) of contacts that do not add up can weigh anything, and naturally far too much. That left the other way to be matter: a **loose end,** a place where what the contacts of a cell carry does not add up. It carries spin. The owner's idea is that its mass is the cost of staying itself: it has to carry its orientation on through everything around it. The reviewer proposes a decision in [issue 36](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8124830062): measure the mass in three ways, at rest, by its inertia, and by its answer to the clock, and see whether they agree with no number to adjust. [Test](loose_end.py)

## 1. How an end moves

Two rules. The first is the simplest there is. The second is the owner's idea taken at its word.

1. **An end goes through a wall in step with the size of the wall.**
2. **It goes through only if it points that way.** So it has to carry its direction on, from cell to cell. For the smallest turn this needs two hands, a left one and a right one. The turn of an end at rest can be of either kind.

And one thing that may or may not happen: a left hand turns into a right one, at a rate μ for each unit of its own time.

## 2. What follows without any test

> **As long as every place balances, carrying a direction on costs nothing. A loose end whose hands do not turn weighs exactly nothing.**

*Proof.* Take the end spread evenly over all cells, with one spin. What a cell passes on is half the size of all its walls. What it gets from its neighbours is also that, and a remainder: half the sum of its walls, each with its direction. That sum is the balance of the cell, and it is nothing. ∎ *It holds for cells of any shape.*

**And it moves with light.** The walls across any cut of a closed box add up to the true cross-section, because of the same balance. That fixes the speed for long waves.

So the cost of carrying a direction on is not where mass comes from. *It would be, without balance,* and the test shows how much.

**What is left is μ.** If hands turn at the rate μ, an end at rest is a state that goes from left to right and back, and its energy is that rate. This is how mass works in the [known theory](https://en.wikipedia.org/wiki/Dirac_equation). The three masses should then all be μ. On cells without order that need not be so.

## 3. The danger

On cells, ends of one hand are known to come with **companions** that nobody asked for. That is an old problem on [regular lattices](https://en.wikipedia.org/wiki/Fermion_doubling), and people [disagree](https://arxiv.org/abs/1506.08794) about whether a [space of loops](https://arxiv.org/abs/1507.01232) has it too. Rule 2 is meant to keep them away. In particle physics that is a known remedy, and its price is that the two hands cannot be had apart.

## 4. The test

**Sections 1 to 4 were frozen and pushed before the test was run.**

*8 fresh spacetimes* of 16 to 19 places, about 550 four-cells, no order. *8 fresh spaces* of 125 places, about 830 cells, for one hand alone. There an end goes through a contact by the turn of the contact, which is the rule of [loop quantum gravity](https://arxiv.org/abs/gr-qc/9401011). *Control:* walls let through more or less than their size, by a factor between 0.5 and 1.5. Then places do not balance.

| Question | Yes | No |
|---|---|---|
| **Weighs nothing and moves with light,** if hands do not turn | Costs less than 10⁻¹⁰, speed within 0.1% at momentum 0.05 | Costs more than 10⁻⁶, or 1% off |
| **One hand alone is clean** | 2 states below half the first step, as wanted | A crowd: more than 10 on every space |
| **Both hands, pointing: no companions** | 4 states there, as wanted, on every spacetime | More than 4 on every one |
| **The three masses agree for light ends** | All within 3% of μ at μ = 0.025, and all errors fall by 1.7 or more when μ is halved | One is off by more than 10% |

Between yes and no it is not decided. *Nothing is said* about weight if the control weighs less than 0.05. The unit is the Planck mass, up to a factor near one, if places are a Planck length apart.

*Expected,* from pilots: nothing and light; a crowd; no companions; 0.99, 0.99 and 0.98 of μ. The control weighs 0.2. *It can say no* in each line. Two minutes.

*What it would not mean.* μ is put in by hand, so no particle's mass is explained. The space is quiet and flat, with nothing but the end in it.

*Everything below was written after the score.*

## 5. The score

[Raw score](loose_end.json). **As expected in all four lines,** on every spacetime and every space.

| | |
|---|---|
| Hands not turned | **Weighs nothing,** to 15 digits, **and moves with light,** within 0.01% |
| One hand alone | **A crowd of companions.** 80 states or more where 2 are wanted. I had asked for no more than 80 |
| Both hands, pointing | **No companions.** 4 states, as wanted |
| The three masses, hands turned at the rate μ | **Agree for light ends.** At rest 0.994 of μ, by inertia 0.992 to 0.994, by the clock 0.984 to 0.986. All errors halve with μ |

Without balance an end weighs 0.21. **So it is the balance of every place that keeps a loose end light.** Lumps have no such reason, and this is an answer to [the question left open there](LUMPS.md#7-what-this-says-and-what-it-does-not): ends can be light by themselves.

*The bad news in it.* One hand alone does not work on our cells. In nature the weak force acts on left hands only.

## 6. The weak spot: a space that is not quiet

[Checked after the score](loose_end_after.py) ([numbers](loose_end_after.json)). Turn every cell a little against its neighbours, at random, as gravity does. Then what is left of the direction at the next cell is a little less than what was sent, and the balance no longer covers it. **An end then weighs something with no μ put in:** about 11 times the square of the turn, in each of the 8 spacetimes. To keep an electron as light as it is, neighbouring cells may not be turned by more than about 2 × 10⁻¹² of a radian.

That is a threat to the first result. **It is also the owner's idea come true:** here the mass *is* the cost of carrying an orientation on through surroundings that do not quite fit.

## 7. Is that cost a mass?

Only if the three ways to measure it agree. On paper two cases differ:

- **Scrambled per wall.** Each wall turns what goes through by the same amount on average. Then the cost counts the walls passed. Stretch the clock of a region, and an end that lives longer there has passed no more walls. The clock should read **three quarters** of the mass at rest. That would not be a mass.
- **Scrambled per distance.** The square of the turn grows with the distance gone, as in a random walk. The walls of a cell, each times its distance, always add up to four times its volume, however the world is cut. So the cost is the same for every cutting, and all three should agree. If the square of the turn grows at a rate *c* for each unit of length and each of the six directions, the mass should be **3c.**

The reviewer asks which requirement fixes the answer to the clock. **It is this: how the world is cut is our doing.** What makes a mass has to count own time, and not walls.

## 8. A second test

**This section and section 7 were frozen and pushed before the test was run.** [Test](scrambled.py)

8 fresh spacetimes, both kinds of scrambling at the same strength, *c* = 0.02 and 0.01. **No mass is put in.** The steady twist that is left by chance in so small a box is taken out.

| | |
|---|---|
| **By distance: the three masses agree** | At *c* = 0.01, inertia and clock within 5% of the mass at rest, and that within 15% of 3c, on every spacetime |
| **They do not** | Inertia or clock off by more than 10% |
| **By walls: the clock reads three quarters** | Between 0.70 and 0.80 on every spacetime |
| Not decided | Else. *Nothing is said* if the clock is right by walls too |

*Expected,* from four pilots: inertia 0.99 to 1.00, clock 0.98 to 1.00, at rest 0.93 to 1.00 of 3c, because the turns are drawn at random. By walls 0.72 to 0.76. One minute.

## 9. The score of the second test

[Raw score](scrambled.json). **By distance: the three masses agree. By walls: the clock reads three quarters.** On all 8 spacetimes.

| At *c* = 0.01 | Scrambled per distance | Scrambled per wall |
|---|---:|---:|
| At rest, over 3c | 0.95 to 0.97 | 0.94 to 0.97 |
| By inertia, over at rest | 0.996 to 1.007 | 0.997 to 1.007 |
| **By the clock, over at rest** | **0.972 to 0.999** | **0.720 to 0.748** |

## 10. What this says

1. **The owner's idea holds, under one condition.** If staying itself means carrying an orientation on through surroundings that do not quite fit, then the cost of that is a mass, in all three ways of measuring it. *The condition is that the misfit builds up with the distance gone.* Per wall it is no mass.
2. **In a quiet space the cost is nothing,** because places balance. So here mass is not a property of the end. It says how unquiet the space around it is.
3. **It is also a length.** The orientation is lost after about 1/(3c). For an electron that has to be 4 × 10⁻¹³ metres, its [Compton length](https://en.wikipedia.org/wiki/Compton_wavelength) divided by 2π. That is the same statement in other words, and no check.

**What it does not do.**

- **It predicts no mass.** The rate *c* is put in, in place of a mass. What is not put in is that the three agree.
- **Every end would weigh the same.** In nature they do not.
- **The turns are drawn by hand and stand still.** Nothing here says that gravity scrambles in this way. If it does so at the Planck length with full strength, an end weighs about a Planck mass, and this road is closed.
- **It leans on both hands going together** (section 3). That is a remedy known from particle physics, and there the same effect is known too: forces give such particles an unwanted mass, which has to be taken away by hand. I have not seen it used to say where mass comes from, or read against the clock. I have searched only briefly.

**The next question can close this road.** The law of the steps has ripples of its own that never rest. How strongly do they scramble a direction? That gives *c* with nothing put in. *I expect far too much:* a Planck mass, not an electron. Then ends can only stay light if the two hands are kept apart, and for that the crowd of section 5 has to be got rid of in another way. *[A rough estimate](MUSIC.md#7-the-hum-of-space-itself), the same day: about 8 Planck masses for cells of Planck size.* **Calculated on 29 December:** [far too much, as expected. And with the hands kept apart exactly nothing.](DOES_IT_STAY_LIGHT.md)

## 11. The review

I replayed the study of [issue 36](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8124830062) in full. **Its numbers hold:** 78 of 120 tubes let weight change while the turning moment is fixed, the weight of a line of spin alone is below 4.7 × 10⁻¹⁴, its turning moment is one half to 14 digits, and the miss of 19.84% is there. It shows for a line of spin put into gravity from outside what section 2 shows for an end that moves: **spin by itself weighs nothing.** The reviewer also notes that lumps have more to them than weight at closer range, such as a turning moment. That is right, and is now said [there](LUMPS.md#6-the-score-of-the-second-test).

*Added on 28 December:* there is [another kind of matter](WHAT_OTHERS_FOUND.md#3-matter-on-the-parts-of-space-themselves), on the places, contacts, walls and cells themselves. The hum of space cannot give it a mass. It [weighs as light does](REAL_TIME.md#6-the-scores).

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
