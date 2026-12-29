# Elsewhere

29 December 2026. This page follows a change of course. *Fewer mechanisms, fewer separate successes, and one question with a decisive answer:*

> **A mass is put somewhere. Its pull is measured elsewhere. Does the microscopic law give gravity, whichever way the space between is divided?**

Sections 1 to 4 are argument and calculation. **Section 5 was frozen and pushed before its test was run.**

## 1. What is held fixed

Four sentences, and nothing is added to them:

1. The world is a closed system of relations.
2. Every physical difference is a relation to something else.
3. Changes in relations make geometry.
4. Geometry and matter are two sides of one law.

*The law that is tested here:* every wall is zero, every piece is zero, the five pieces of a cell disagree as little as they can, and size times turn counts once. Nothing in it is tuned.

## 2. Three findings of the reviewer, for the record

- **My program lost a family of states.** For cells in which some walls have an odd number of halves it [gave zero](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8173211883). *Corrected.* The 16 cells of the [last page](NO_BODY_GIVEN.md) had even walls only and are not affected.
- **The seven places are a special case.** There the first restoring force on the inner edge [cancels exactly](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8173245400). I had solved for that edge as if it were an ordinary one.
- **Each of its eight cells has more than one body** [for the same ten sizes](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8173280870). *Confirmed.* A search by chance finds two to four bodies for each, the right one among them.

**The last one can be made stronger.** The reviewer had fixed the outer edges, and then the outside decides, and not the neighbours. So I have given nothing but sizes, and no edge at all. [Program](whole_from_parts.py) Of all the ways to choose one of the bodies found in each cell, *only one fits together:* one of 12 for two cells, one of 256 for four, one of 2048 for four with the outer two. *The parts are undecided, and together they are decided.*

## 3. Exactly independent of the division, and with ripples: that cannot be

*Corrected on the same night: this is an argument and not a proof, and the road is not closed. [What is missing.](ITS_OWN_VOLUME.md#1-what-i-take-back)*

Our fourth input was *nothing depends on how we cut.* **Taken exactly it is wrong for our world.** This is why.

Take a closed space. The smallest way to divide it is into five pieces with ten walls. Suppose the law gave exactly the same for every division, also for every division of the space itself. Then each state of a finely divided space can be carried over to the space of five pieces and back again, and nothing is lost. *So the whole world would have as many ways to be as five pieces have.* These are ten sizes and five shapes: **fifteen numbers for the whole world.** But ripples of space can run in every direction and with every length, each by itself. That is far more than fifteen.

*What I assume:* that a cell has the same few numbers wherever it is, that the sums exist, and that every division is allowed.

It fits what is known. The gluing rule alone *is* [exactly independent of the division](https://arxiv.org/abs/hep-th/9205090), and it has no ripples. And for gravity others have shown that exact independence [asks for a law that is not local](https://arxiv.org/abs/1404.5288).

**So one entire approach is closed:** to look for a rule for small cells that is exact for every cut. I had been on that road since [the one model](THE_ONE_MODEL.md). *What may be asked is less:* that the division cannot be noticed **from afar.**

## 4. Why it can be so from afar

Let two divisions of the same space answer a wave. If both are right for long waves, their difference is smooth in the wave number. *And a smooth difference stays where the mass is* (corrected: it can have a tail that fades). Only a part that grows without end for long waves reaches far. So what decides is one number for each division, the strength of that part. It has to be the same, and it has to be the one of gravity. **I do not assume it. It is measured.**

## 5. The test *(frozen)*

**This section was pushed before its test was run.** [Program](elsewhere.py)

*What is done.* Eight new worlds of 12 or 14 places by chance, repeated without end, time like space. Each is divided twice: once by empty spheres, and once with a height by chance for every place, so that at least four of ten cells are others. A mass at rest is put in, as a cloud with the width of one step, and a second mass feels it at distances from 2 to 16 steps. Averaged over where the first one sits and over directions.

*The question from 6 steps on:*

| | Yes | No |
|---|---|---|
| It is gravity elsewhere | off by at most 1% in every world, division and distance | 5% or more |
| It does not depend on the division | the two differ by at most 1% | 5% or more |

*A law that has to fail:* the same, but size times turn counts more in some cells than in others, by chance. If it is not off by at least 20 percent, nothing is said.

*Expected* from one pilot: yes and yes. *At 2 steps I expect a clear difference between the divisions.*

## 6. The first score: nothing is said

[Raw score](elsewhere.json) The program has a check of its own, and that has stopped it. In one of the 16 divisions a place had been lifted out by its height. The cells filled the space without it, but the equations still had it in them. There the pull was off by 16 percent. *Without the empty place in the equations it is right again,* in the one direction that I have checked. In the other 15 divisions the pull was off by at most 0.03 percent from 6 steps on.

**That is not a verdict.** So it is asked again.

## 7. Asked again *(frozen)*

**This section was pushed before its test was run.** Eight other worlds. For each the first other division is taken in which every place takes part. *The rule of section 5 stays word for word.*

## 8. The score

**It is gravity elsewhere: yes. It does not depend on the division elsewhere: yes.** [Raw score](elsewhere_again.json)

| Distance, in steps between places | Off gravity, at most | Two divisions differ, at most |
|---:|---:|---:|
| 2 | 32% | 35% |
| 3 | 13% | 14% |
| 4 | 3.2% | 3.5% |
| **6** | **0.04%** | **0.05%** |
| **8 to 16** | **0.02%** | **0.02%** |

*1 percent was allowed from 6 on.* The two divisions had between 17 and 52 percent of their cells in common. The law that had to fail was off by 88 percent or more.

**So a mass is felt elsewhere as gravity says, and nobody there can tell how the space between was divided.** Close to the mass it can be told.

## 9. What this does not mean

*It is a check that had to be passed. It is not a sign that GRUT is right.* By section 4 every law passes it that has Einstein's law for long waves with the right strength. The version with sizes only should pass as well; I have not run it here. These things were put in and not found:

1. **The calm world.** Large, flat, with places by chance. *The law has not been asked whether it makes such a world by itself.* That is the largest gap.
2. **Good cells.** That size times turn is counted, and that shapes agree within their spread, was seen for [single cells with large walls](NO_BODY_GIVEN.md). Here it is used for all cells, with the spread of single pieces in place of the full entangled state.
3. **Matter.** The mass was put in from outside the law. (*Added on 29 December:* [with active matter gravity ends after a few steps on a fixed net.](THE_CHAIN.md#3-third-link-does-gravity-still-reach-far-when-matter-is-active))
4. Time like space, and weak pulls.

*Therefore "from the microscopic law alone" is not fulfilled.* From the law and a calm world, it is.

## 10. What a world without an outside requires

*Corrected on the same night: the sign below holds for one stripped-down model and not for our four sentences. [Here is what the law itself says.](ITS_OWN_VOLUME.md#9-the-answer)*

This is the question that GRUT began with. I have gone through what we have on it.

| What "no outside" requires | Is it ours? | Where it stands |
|---|---|---|
| All turns together are zero, no charge is left over | No. Einstein's theory says it too, for a closed world | |
| Space is closed, so its curvature number is below zero | No | [Can hurt us](REALITY.md#2-is-space-closed) |
| The whole has one state | No. [A debate since 2025](FIELDS.md#4-a-closed-world-has-one-state-and-that-is-expected) | See below |
| **What everything shares cannot act** | The reason is ours, the equation is not | **It gives a sign, and the sign is wrong** |

**The copies inside.** I had asked whether many copies of a record inside can do the work of the one copy that others put outside. *A short answer:* not in their calculation. If the whole world is one number, then every comparison of two states is a product of two such numbers, however the inside is arranged. More copies inside change nothing in that. And [a newer paper](https://arxiv.org/abs/2602.05939) says that no rule has to be changed for those inside. *So I see no opening for us there.*

**The energy that everything shares.** Our [ledger](../no_outside_mirror/LEDGER.md) says: *nothing inside should respond to a change that everything shares.* The energy of empty space is shared by every place at every time. So it should not act. The equation for this is [known since 2013](https://arxiv.org/abs/1309.6562): from the energy at each place one takes away the average over the whole history of the world. *It works only if the world is finite in space and in time.* There that was an assumption. From our first sentence it would follow.

**And it says something that can be wrong.** Nothing is left free in the simplest version. What acts like dark energy is then minus a quarter of the mean density of matter over the whole history.

> *Matter has a trace of −ρ. Taking away a quarter of its mean leaves +¼ of the mean density in all directions, and an energy ρ_Λ of space enters as −ρ_Λ. So ρ_Λ = −¼ of the mean of ρ.*

**That is below zero, and it pulls together. The universe is seen to be driven apart.** So the simplest world without an outside does not have the expansion that is observed. The authors knew that something else has to drive it now, and they expect a collapse in the end.

*This is the first place where GRUT's first sentence, and not its cells, meets a measured fact. It fails there in its simplest form.*

## 11. The next question

One, and not several: **what drives the expansion in a world without an outside?** Shared energy cannot. What is left over must be something that is *not* shared, and changes with time. Then dark energy cannot be constant, and that is measured now. (*Withdrawn on the same night. [That does not follow.](ITS_OWN_VOLUME.md#1-what-i-take-back)*) *Either the four sentences give its size and its change, or this road is closed as well.* It can be begun on paper, with one closed world and no cells.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
