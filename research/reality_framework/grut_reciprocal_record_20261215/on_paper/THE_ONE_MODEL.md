# The one model

28 December 2026. The task was to stop adding pages and say **what the theory is:** one set of states, one law, everything put in on the table, and what follows for space, motion, memory, matter and gravity. The reviewer [set out what it must do](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8163278735). Sections 1 to 5 are exact or collect what has been tested. **Section 6 was frozen and pushed before its test was run.**

## 1. What I had been reading wrongly

In the last pages a place had a giving side and a receiving side, each made of halves. *I took it for a point in space.* So the sphere of all turns became the space, and it was put in. Three signs spoke against it, and I had written down each of them:

- *"All together is zero" [was not used any more.](BOTH_IN_ONE.md#6-what-it-means)* The first sentence of the theory had dropped out.
- The space came with the halves and [was not made by the world.](MOVING_NEIGHBOURS.md#9-what-it-means)
- Such a world has no gravity. That can be seen from [its wave.](IS_THERE_A_SPEED.md#2-what-one-should-find) Since all patterns have the same speed, a resting push leaves a trace just where it is, and nothing farther off. *It pulls on nobody.*

> **Something with two sides is a wall.** It stands between two pieces of space, and gives to one and receives from the other. **And a piece of space is where the sides of its walls together are zero.**

With that every page falls into its place.

## 2. The model

**What there is.** Pieces of space. Each has walls, and each wall has two sides, one for each piece it parts. A side is made of halves, all alike, and their number is the **size** of the wall. *In each piece all sides together are zero.* Pieces and walls have no names.

**What can happen.** A piece can be zero in several ways. A contact between two sides changes the way. A step of the world is a body whose sides are pieces: some were there before, the others are there after.

**The law.** The strength of a step is *the overlap of the ways to be zero before and after.* A history is a product of such overlaps, summed over every size that is not seen from outside.

**What can be read from inside.** The sizes of walls, the turns between them, the volume of a piece, and whether the turns round an edge close.

**What is put in:**
1. Halves. *The smallest thing that can be turned and undone.*
2. Giving and receiving are different.
3. In every piece all together is zero.
4. **Nothing depends on how we cut.** (*29 December:* [taken exactly this is wrong for our world.](ELSEWHERE.md#3-exactly-independent-of-the-division-and-with-ripples-that-cannot-be) What can hold is that the cut is not noticed from afar.)
5. One unit of size.
6. *Added on the same night:* **both sides of a wall see the same shape,** for our world. [The seven places](WHICH_CUT.md#1-seven-places) showed that size alone is not enough. *29 December:* [the gluing rule does not give it by itself.](DO_SHAPES_AGREE.md) [It does for one cell, if the pieces also disagree as little as they can.](DOES_IT_TURN.md)

*That is all for a world with two directions of space and time. For ours a sixth is needed, and it is missing. See section 8.*

## 3. What follows, exactly

[All of it can be recalculated in seconds.](one_model.py)

**A piece of space comes out of zero.** Four arrows that add up to nothing are the walls of just one body. That is a [theorem of Minkowski](https://arxiv.org/abs/1009.3402) from 1897. *An arrow of a half has three directions, and so has the body.* The [smallest zero that can be otherwise](ONE_TWO_THREE.md#11-the-contacts-do) has four halves. It is the smallest piece of space, with four walls of one half each. Its two ways differ in the sign of the volume: one is the mirror image of the other.

**The third direction is the volume.** I had found that the difference between "first this contact, then that" and the other order stands at right angles to both, and did not know what it was. *It is the volume of the piece,* to 16 digits. **Before and after make room.**

**The law of the steps is no longer put in.** Four sides that are zero can be paired in two ways. The overlap of the two is, for large sides,

> cos( sum of size × turn + π/4 ) / √(12π V),

where the turns are those of the body with these edges, and V is its volume. *Size times turn is [our law of the steps](LAW_OF_STEPS.md), and Einstein's.* I had guessed it from "an empty world must be at rest". Here it is the overlap of two ways to be zero. The miss is 1.3 percent for sides of 20 halves and 0.1 percent for 320. This was found by [Ponzano and Regge in 1968 and proven in 1999](https://arxiv.org/abs/math-ph/9812013).

**The weights are forced.** How much does each size count in the sum? *If nothing depends on how we cut, there is one answer and no other.* A sum over a cut must give back what was cut. Solved as an equation for the weights, with nothing assumed, it gives 3, 5, 7, 9, 11, 13, 15 for sides of 2, 4, 6 … halves: **each size as often as it has ways to be told.** And two bodies on a wall are the same as three bodies round an edge, to 12 digits. *If one kind counts half, they are not.* So the sentence that I had carried along since [the sound of zero](SOUND_OF_ZERO.md) is a consequence. *That the weights follow from gluing is [known](https://arxiv.org/abs/1005.0764).*

**Matter is a turn that does not close.** Let the turn round an edge fail to close by some angle. That enters by the turn it makes, size times angle, and by nothing else. If the edge is prepared at a certain length, the sum answers at certain gaps. *They are those that ordinary bodies with these edges leave,* within 0.03 of a radian for sides of 160 halves, for three, four and five bodies. **So matter bends space by the same law, and there is no second number for it.** *Where bodies are laid backwards, as mirror images, they answer too. The law does not tell a body from its mirror image.*

## 4. Where every earlier result belongs

| Earlier | In the model |
|---|---|
| [Zero splits](WHY_ZERO_SPLITS.md), four halves | The smallest piece of space |
| [The first record](RECORD_IN_ZERO.md), six halves | A piece with six walls has five ways to be zero. *Memory is in the shape of a piece* |
| [A network of links is a zero, contacts exchange partners](WHAT_A_LINK_IS.md) | Pieces joined by walls, and steps |
| [No law without names can move halves alone](WHAT_A_LINK_IS.md#5-which-halves-touch) | Why there must be pieces and two kinds of sides |
| [Before and after needs a third direction](ONE_TWO_THREE.md#4-before-and-after) | The volume |
| [The list of all turns](SOUND_OF_ZERO.md) | The weights |
| [Handing over halves compares two turns](MOVING_NEIGHBOURS.md#3-what-hands-halves-over) | Two walls are glued if they hold the same turn |
| [Worlds of places on the sphere](NO_TWO_ALIKE.md), their neighbours and [their wave](IS_THERE_A_SPEED.md) | *The pieces before they are glued.* A gas of walls, in which nothing is zero. True as calculated, and not our world |
| [The law of the steps in real time](REAL_TIME.md) | The model seen from far away, in four dimensions |
| [Three families](WHERE_WE_STOP.md) | From "nothing depends on where we stop", the same as sentence 4 |

## 5. Gravity

*In two directions of space and time the model is finished.* The sums over a cut can be done and the weights are fixed (*corrected:* for whole worlds [the sums need care](https://arxiv.org/abs/0803.3319) and do not always exist), matter bends space, and there is no gravity over a distance and no ripple, as Einstein's law has it there too.

*In our world,* with three directions of space, I have the law for large sizes: size times turn, and contacts that agree only on their size. (*Corrected on the same night:* [that version is out.](WHICH_CUT.md#2-what-the-sentence-asks-for) It gives Einstein's law for long waves, but it depends on how one cuts. Contacts have to agree on their shape. That version had passed the test in real time as well, except that its speed was not decided.) [Tested in real time](REAL_TIME.md#6-the-scores) on spacetimes without order it gives Einstein's answer to every kind of push, within 0.14 percent at worst, and ripples with the speed of light within 0.05 percent.

## 6. Write, send, read *(frozen)*

**This section was pushed before its test was run.** [Program](end_to_end.py)

The reviewer asks if one and the same law lets someone inside write a difference, send it, and read from the answer how far things are and what matter does. *Here is that test, for the law at large sizes.*

*What is done.* A resting body breaks in two, and the parts fly apart at 0.2 to 0.8 of the speed of light, in a direction chosen by chance. **That is written.** A ripple carries it through a spacetime without order. Far away three things are read:

1. **How fast it came.**
2. **How a resting mass pulls.** This says how heavy masses are.
3. **The mark that stays.** Einstein's law says that a ripple leaves distances changed for ever. *That is a memory in space itself,* and its size follows from the masses and speeds.

*There is no factor to adjust.* The pull is used to weigh, and then the mark has to come out right.

*Rule.* 12 fresh spacetimes, three ways to break in each, read just below and just above the speed of light.
- **"The mark is as the pull foretells":** at least 95 of 100 readings are within 1 percent, none is off by 10, and the part of the mark that should not be there is below 1 percent in the usual case. *"No":* more than half are off by 10 percent.
- **"The ripple comes with light":** the worst is within 0.1 percent. *"No":* half are off by 1 percent.
- *Nothing is said* if more than two worlds fail the checks.

*Expected* from two pilots: yes twice. The mark was within 0.5 percent, and the speed within 0.03. *Two minutes.*

## 7. The score

[Raw score](end_to_end.json). **Yes, twice.** All 12 spacetimes passed the checks.

| 72 readings | Usually off by | At worst |
|---|---:|---:|
| **The mark that stays, against what the pull foretells** | **0.004%** | **0.3%** |
| A part of the mark that should not be there | 0.006% | 0.2% |
| The ripple's speed against that of light | 0.0004% | 0.02% |
| The pull of a resting mass against Newton's | 0.0007% | 0.004% |

*Corrected on the same night.* The reviewer [found two gaps](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8166432467) in this test. It compares sizes without their sign, so that a mark the wrong way round would have passed. And at the pitches where it was read the law does not say what is cause and what effect. The numbers stand for what they are, the answer of the law to these pushes. *What follows here is shown only by [the new test](WHICH_CUT.md#8-the-scores).*

**So one law writes, sends and remembers.** Space without order, cut at random, carries the news of a body that broke, and keeps a mark of it for ever. From the pull of a mass at rest one can say beforehand how large that mark will be. *Nothing was adjusted.*

*What it does not say.* This is Einstein's law, and that it keeps such marks has been known since 1974. The test shows that **our** law has it, at large sizes and for weak ripples. The reader is not itself made of halves. It is a push in the calculation.

## 8. The missing equation

In two directions of space and time, sentence 4 fixes everything. *In three it does not.* There ripples run, and what happens in one body depends on what happens far off. Whoever cuts a body into smaller ones cuts through ripples as well. Then [one can show](https://arxiv.org/abs/1404.5288) that **no weight that stands on each body by itself makes the cut invisible,** not even for weak ripples.

> **The missing equation is the weight of the parts in three directions of space.** It has to give size times turn for large sizes. It has to make every cut invisible. *And it cannot belong to the single parts.* It must belong to what is between them.

*This is where everybody stands who goes this way.* [Reviews](https://arxiv.org/abs/2211.09578) call it the open question of the field. We have come to it from our own sentences and have no answer. **I could have written down a weight and called it the solution. It would have failed at the next cut.**

*One thing it settles.* The reviewer asked what forces the kinds of turns to count alike. It is sentence 4: a comparison made in two steps must be the same as one made at once. That leaves only "counts fully" or "does not count". *It holds if all sizes are allowed in between.* If the number of halves is kept fixed, as in the worlds on the sphere, it does not hold any more. That is one more reason why those were not the world.

## 9. Is it ours?

**The road is ours, the place is not.** A piece of space as four sides that are zero, overlaps as steps, weights from gluing: that is the theory of *spin networks and spin foams,* which goes back to Penrose, Ponzano and Regge and is being worked on by many. [Oriti's form of it](https://arxiv.org/abs/1110.5606) also treats the pieces as things without names. *I did not steer towards it.* I came there because each thing I had put in by hand turned out to be a part of it. That speaks for the sentences. **It does not make GRUT a new theory of gravity.**

*What is added* is that sentence 4 is taken at its word for matter as well. **Nothing may depend on where we stop listening,** and so [matter and forces have to balance](WHERE_WE_STOP.md): 48 ends for 12 forces, three families. (*Withdrawn on the same night as a consequence of the model, see [here](WHICH_CUT.md#9-what-i-take-back). What stays is a balance of numbers.*) I have not found this put together with the pieces of space elsewhere. *The two uses of the sentence have not been derived from one another.* In the model an end is a side that nobody closes. Why there are 16 kinds of them, and just those forces, it does not say.

## 10. How it can be refuted

The balance of section 9 is a count to first order, with gravity's own ripples left out. **If it holds, each of these findings would end it:** *(Corrected on the same night. The line on axions is wrong, and the others that rest on the count are weaker than I thought. [Why.](WHICH_CUT.md#9-what-i-take-back))*

| Finding | Why | Who is looking |
|---|---|---|
| ~~An axion~~ | *Withdrawn.* An axion can be the phase of a field that holds on to the bend of space with just 1/6. Then it does not upset the count | |
| A field that drove a swift growth at the beginning | The same, unless it holds on with just 1/6 | The search for ripples from the beginning. *If gravity alone can drive it, this does not count* |
| A light neutrino without a weak charge, beyond three | 49 for 12 | Neutrino experiments |
| A fourth family, a further force, the simplest superpartners | [The table](WHERE_WE_STOP.md#5-what-must-not-be-found) | Colliders |
| Ripples of gravity with another speed, or with more than two shapes | The law itself | Detectors, now. *Nothing found* |
| A lasting mark that is not what the masses foretell | The law itself | About 2,000 mergers are needed |

*And one number is on the edge.* The [rule for masses](DOORS.md#4-door-c-mass) gave 59 or 104 thousandths of an electronvolt for the three neutrinos together. The newest limits from the sky are [53](https://www.osti.gov/servlets/purl/2572646) to [64](https://arxiv.org/abs/2612.25042). **So 104 is shut, and 59 hangs by a thread.** Below 58 the measured differences themselves would be in trouble, so this would not be a verdict on us alone.

**There is no finding that only this theory foretells.** Each line above is shared with others, or is a finding that must *not* be made. The reviewer asked for a number that sets the model apart. *I do not have one, and I will not make one up.* It would have to come out of the missing equation.

## 11. The weakest point

*Sentence 4 carries everything, and in our world I can only show that it is not yet fulfilled.* The model is finished in a world with two directions of space. In ours it is right for large sizes, and open for small ones.

**The strongest result:** space, its volume, the law of its steps, the weights and the pull of matter come out of one sentence, *all together is zero,* and a second, *nothing depends on how we cut.* Four things that I had put in by hand are now worked out from these: the law of the steps, the weights, the third direction of a contact, and how matter enters.

## 12. The smallest cut that goes wrong

*I did not want to leave this as a next step.* Put one new place inside a body, so that it falls into parts. In a finished theory nobody could tell. How the law answers to that can be [worked out exactly](smallest_cut.py). Of the new edges only one combination is not a mere shift of the new place. *Its stiffness is*

| Directions of space and time | Stiffness | Holds for |
|---|---|---|
| **Three,** where all is finished | the whole / (24 × the product of the parts) | 400 bodies by chance, to 10 digits |
| **Four,** ours | the whole² × **depth** / (192 × the product of the parts) | 400 bodies by chance, to 10 digits |

*"The whole" and "the parts" are volumes.* In three directions there is nothing else, and weights that stand on each body take it away. **In four there is one thing more:** the *depth* of the new place in the sphere through the five old ones, radius² − distance². It is zero if all six places lie on one sphere.

> **All that separates the finished theory from ours is, in this smallest case, one question: do six places lie on one sphere?**

No part can answer that. A part has only five corners, and five places always lie on a sphere. *It is a matter between the parts.* That there is a factor of this kind, and that no weight of single parts can take it away, was [shown in 2014](https://arxiv.org/abs/1404.5288). I found the form above by guessing and then checking, and I have not seen it written so plainly. *It may well have been.*

**What it suggests.** Our spacetimes [were always cut so](REAL_TIME.md) that no place lies inside the sphere of a body it does not belong to. Then the depth has one sign everywhere, and for given places there is only one cut. *So "nothing depends on how we cut" becomes "nothing depends on where we put the places",* and the weight that is missing is one for each place, made of its depths. **Whether such a weight exists for all places at once is the missing equation in a smaller form.** That is what I work on next. *[Done in part on the same night.](WHICH_CUT.md#4-one-formula-for-all-of-them)*

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves for our world. B/C stands, with zero confirmed novel predictions.
