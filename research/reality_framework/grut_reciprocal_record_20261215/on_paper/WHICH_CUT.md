# Which cut?

28 December 2026. The [one model](THE_ONE_MODEL.md) stands on the sentence *nothing depends on how we cut.* The reviewer has [put it to the test](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8166578189) with a world of seven places, and it failed. They have also shown that [my test of the lasting mark](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8166432467) would have passed a wrong answer, and that [my reason against axions](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8166596810) does not hold. *They are right in all three.* Sections 1 to 4 are exact. **Sections 5 and 7 were frozen and pushed before their tests were run.**

## 1. Seven places

Six places lie on one sphere. The room between them can be cut into two bodies or into four. A seventh place is joined to both in the same way. *What does the outside notice?* I have [rebuilt it](seven_places.py) with my own program:

| How the outside answers, one entry | First cut | Second cut |
|---|---:|---:|
| Contacts agree on their **size** only | 1.1925620666 | 10.8664856503 |
| The same in real time | 4.7140099136 | 2.1962761631 |
| Contacts agree on their **shape** | **−1.0787771570** | **−1.0787771570** |
| The same in real time | **2.0101209594** | **2.0101209594** |

*The first two lines are the reviewer's numbers, to all ten digits.* So the law as I had written it down for our world, with contacts that agree only on their size, **is out.** It gave Einstein's law for long waves, and that was not enough.

## 2. What the sentence asks for

If both sides of a contact see the same shape, and not only the same size, the two cuts are the same to 14 digits. *And it is the sentence itself that decides.* I had carried two versions of the law along since [the law of the steps](LAW_OF_STEPS.md#4-how-much-do-two-sides-have-to-agree-on), and did not know which. Now one of them is gone.

**This costs something.** In the one model a wall has a size, the number of its halves, and pieces that are zero. *Nothing in it makes the two pieces at a wall see the same shape.* That is known from the theory it belongs to, where [the pieces do not fit](https://arxiv.org/abs/1001.2748) in just this way. So there is a sixth thing to put in, and it has now a name: **both sides of a wall must see the same shape.** What it is for halves, I do not know.

## 3. The other cuts

With this version two of the three ways to change a cut are harmless: putting a place into a body, and two bodies against four. [The third is not.](https://arxiv.org/abs/1404.5288) Three bodies can be exchanged for three others, and then the outside notices, if there is curvature.

## 4. One formula for all of them

Take any six places. The six bodies that leave out one place each fall into two groups that fill the same room. Let a be the volumes of the bodies, with signs, and D the number that is zero if all six lie on one sphere. Then what the two groups cost differs by

> **D / (4608 · product of the six volumes) × (Σ over pairs of a·a'·change of their distance²)²**

and by nothing else. *I guessed this from [the smallest cut](THE_ONE_MODEL.md#12-the-smallest-cut-that-goes-wrong).* [Found](flips.py) in 3000 cases by chance, for all three ways to cut and in both kinds of time: the ratio is 1.000000 in all of them, up to a sign that is the same for each way.

**Two things follow at once.**

- *The bracket is a curvature.* It is zero for every shift of places in a flat world. So a cut matters only as much as **curvature squared.** For long ripples it does not matter at all, whichever cut one takes. *That is why Einstein's law and the ripples stay as they are.*
- *It is zero if the six lie on one sphere.*

## 5. No jump *(frozen)*

**This section was pushed before its test was run.** [Program](no_jump.py)

A cut by **empty spheres** is one in which no place lies inside the sphere of a body. For given places there is just one, except where six lie on one empty sphere. *And just there the two cuts cost the same.* So if the places move, the cut changes over, and the outside should not notice.

*What is done.* 60 worlds of 12 places. Six of them lie on one empty sphere, and six others are around it at random. One is moved by a millionth, outwards or inwards. The cuts are then different, and each is solved with all that is around, in all directions of the outside.

*Rule.* **"No jump if shapes agree":** the answers of the outside differ by at most a thousandth in 95 of 100 worlds, and by at most a hundredth in all. *"No":* by more than a hundredth in half of them. *Nothing is said* if there are fewer than ten worlds of either kind of change, or if with size only half of the worlds jump by less than a hundredth.

*Expected* from 12 pilots: yes.

**In real time it does not hold,** and that I say beforehand. There "on one sphere" has another meaning in the formula, since time counts the other way, and the cut is made by common spheres. So the exchange of three for three will jump. *The program reports it.*

## 6. Turning time at the end

*So let the law live where time is a direction like the others, and turn it at the end.* That is how most of physics is calculated on a grid. A wave with pitch w enters with i·w for its fourth number. Then the cut by empty spheres is the right one, and there is only one.

*What has to be put in for it:* that this turning is allowed for worlds without order. I take it over.

## 7. Cause first *(frozen)*

**This section was pushed before its test was run.** [Program](cause.py)

*What was wrong before.* I had compared sizes and not signs, so a mark with the wrong sign would have passed. And I had read the law at pitches where it does not say what is cause and what is effect.

*What is done now.* A sheet of matter is stretched across for a short time. In sheets at 30, 45 and 60 steps from it, grains fall freely, and I ask how far apart they are, across, at every moment. That does not depend on how places are named or shifted. *The only thing used to weigh is the pull of a resting mass.* 12 fresh worlds.

*Rule.* A world is good if at all three distances
- there is **quiet** before: at most 0.01 until 20 steps of time before the news can arrive,
- half of the change has come **at the time light needs,** within 1,
- the change **stays:** 0.5 within 0.01, from 25 to 45 steps after, and does not drift by more than 0.01. *The sign counts.*

**"Yes":** at least 11 of 12 are good. *"No":* more than half of the marks have the wrong sign or are off by a fifth.
*Controls that must fail:* all 12 with the sign turned round, and three worlds in which effect comes before cause. If one of them passes, nothing is said.

*What is put in:* which way cause goes. That is one sign, and the law does not choose it. *The sheet is flat, and so the mark does not get weaker with distance. A small source has not been tried.*

*Expected* from one pilot: yes.

## 8. The scores

**No jump if shapes agree: yes.** [Raw score](no_jump.json), 60 worlds.

| How far the answers of the outside differ | Two for four, 28 worlds | Three for three, 32 worlds |
|---|---:|---:|
| **Shapes agree** | 0.000001, at most 0.0006 | 0.0000008, at most 0.00005 |
| Only sizes agree | 0.08, at most 7 | 0.10, at most 9 |
| *Shapes agree, real time* | 0.000005, at most 0.0006 | **0.002, at most 0.10** |

*The first number is the middle one.* What is left with shapes is of the size of the push, a millionth. The last line is what I had said beforehand: in real time the exchange of three for three jumps.

**Cause first: yes.** [Raw score](cause.json).

| 12 worlds, distances 30, 45 and 60 | Wanted | Found |
|---|---:|---:|
| The mark that stays, with its sign | +0.5 | **+0.4998 to +0.5002** |
| Before the news can arrive | 0 | at most 0.005 |
| Half of the change, off the time of light | 0 | at most 0.03 |
| Drift afterwards | 0 | at most 0.001 |
| Controls that pass, of 15 | 0 | **0** |

11 of 12 worlds were good. In the twelfth the mark was right as well, but it has *a note of its own* at short waves, with a swing of about ten steps, where the two shapes of a ripple mix. Einstein's law has no such note. It is a small world of 16 places. *What such notes mean I do not know.* (*Corrected on 29 December:* [it is no note but a soft spot.](BY_ITSELF.md#2-two-corrections-to-the-last-page))

**So the mark is there, with the right sign, after its cause and not before, and it stays.** That repairs what was missing in [the first test](THE_ONE_MODEL.md#7-the-score). It is still weak ripples, a flat source, and a chosen direction of cause.

## 9. What I take back

1. **Contacts that agree only on their size.** That version is out, by the reviewer's seven places.
2. **Axions.** I had written that finding one would end the theory. The reviewer has a counterexample: an axion can be the phase of an ordinary field. That field can hold on to the bend of space with just the strength that does not upset the count.
3. **Three families as a consequence.** I had derived them from *nothing depends on where we stop listening.* That step was taken at its word for one number only:

| With 48 ends, 12 forces and one Higgs | Sum | |
|---|---:|---|
| The strength of gravity | **0** | *I had used this one* |
| The energy of empty space | −68 | I had named it, and gone round it |
| The square of the bend of space | **+292** | *I had not looked* |

*Corrected on 30 December:* **the next two sentences are wrong.** [One kind of field counts with the other sign.](THE_EXTRA_FIELD.md) What stays is that no matter at all makes all the sums vanish together.

*In the last line every kind of matter counts with the same sign.* So it can never be zero, whatever matter there is. **Taken at its word the sentence would forbid all matter.** Then one has to say why it should hold for the strength of gravity alone, and I cannot. *48 ends for 12 forces stays as a balance that is found, and is not explained.* With it all that rested on it is no longer foretold: no fourth family, no further force, no fourth light neutrino. The reviewer adds that putting parts together says nothing about how many kinds there are, since any number of copies goes together as well as one.

**That leaves the theory without matter content.** It says how matter enters, as a turn that does not close, and not which.

## 10. Where this leaves the one model

*Stronger:*
- There is one law for our world, and no longer two versions. It is the one with shapes.
- It is known exactly what a cut can change: curvature squared, times one number. Where time is like space, there is one cut for given places, and it changes over without a jump.
- News travels with light, in the right order, and leaves its mark.

*Weaker:*
- One more thing has to be put in: that both sides see the same shape.
- The families are no longer explained.

*Open:*
- **In real time there is no cut without a jump.** Turning time at the end goes round this, and does not solve it.
- **More places.** The outside no longer notices which cut is used, but it does notice how many places there are, by curvature squared. *"Nothing depends on how we cut" is fulfilled for the cut, and not for the places.*
- I had hoped that the cut by empty spheres is also the one that costs least. *With 7 and 8 places it always was so, with 9 often not.* So the law does not choose it by itself.
- The weights for small sizes.

## 11. What comes next

*The one thing that was put in tonight should be the next to go.* **What does it mean for halves that two pieces see the same shape at a wall?** A wall between two pieces has three edges, and a shape is two numbers more than a size. In a piece made of halves these two numbers cannot both be known at once, since [the order of two contacts matters](ONE_TWO_THREE.md#4-before-and-after). So the two sides cannot agree exactly, but only as well as that allows. (*Corrected on 29 December: [two entangled sides can agree exactly.](DO_SHAPES_AGREE.md#1-a-correction-of-mine) It is the agreement with several neighbours at once that has a limit. And this limit gives no smallest curvature.*) *That may say how large the smallest curvature is.* It can be calculated for small pieces.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
