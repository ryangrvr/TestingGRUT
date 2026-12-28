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
