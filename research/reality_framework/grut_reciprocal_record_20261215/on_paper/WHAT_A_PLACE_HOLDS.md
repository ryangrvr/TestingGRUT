# What a place holds

28 December 2026. After [One film](ONE_FILM.md) two questions were left. *Does what the places remember shape the space?* And *where does the music come from?* It turned out that they are nearly one question. Sections 1 to 3 are the way there, with what did not work. **Section 4 was frozen and pushed before its tests were run.**

## 1. Let the links feel the memory

*If all places remember the same, the links have nothing to feel.* One link is as good as another. **Only a difference can shape a space.** So the world must start with two memories, a yes and a no, five places each.

In the pilots the links then joined like with like, as far as they could. *And the space did not change.* 4.72 steps from place to place against 4.71. The reason is plain once one sees it: **the music already says what the space is.** Whatever the places remember can only be laid out in it. It has no say in its shape.

*So whoever wants memory to shape space must ask what makes the music.*

## 2. The music is a list of turns

In [Reality](REALITY.md) stands a sentence I had not taken seriously enough: *a three-sphere is what every one of our spaces has been. We put that in by hand.* **The three-sphere is the set of all turns.** A turn takes four numbers whose squares add up to one, and so does a point on that sphere.

It has its own music, and nobody has to choose it: the pitches go as k(k+2), and each comes (k+1)² times, for k = 0, 1, 2 and so on. *That is known mathematics: every kind of turn, as often as it has ways to be told.* Set beside the music we had given to our worlds so far, taken from real solids, it agrees within 15 percent, and nothing was fitted. The music of sheets is off by up to 70.

**This idea has an owner.** Carl Friedrich von Weizsäcker proposed from the 1950s on that space is three-dimensional because it is the set of turns of a yes-or-no ([a review by Lyre](https://arxiv.org/abs/quant-ph/0309183)). *I did not find it put into a world of links that move and grow.* That is what is done here.

**A first road that did not hold.** Give each place a turn, join like with like by the sum over all turns up to a last one, and allow no two alike. [In the first rounds](two_roads_pilot.py) this made a space, 0.6 to 0.8 of the way. Left alone for longer, from two opposite starts, it slid down to 0.1 to 0.25 at 140 places. *A sum that breaks off sharply falls off slowly with distance, and so there are always some long links.* These are shortcuts, and in the end they win.

## 3. Nobody has to give the places a turn

The better road is simpler. **The only music is the list of all turns.** Nothing is taken from real spaces any more. *And only ratios of pitches count,* since nothing outside could say what one unit of pitch is.

The lowest pitch in that list comes **four** times. Look at how loud these four tones are at one place, with their signs. That is four numbers. *If every place hears them equally loud together, their squares add up to the same everywhere.* **Then every place holds a turn,** without anyone having given it one. For the list of all directions the lowest pitch comes three times, and every place holds a direction.

So the two questions meet. What a place holds is made by the links. The links are held by the music. And the music is the list of what a place can hold.

## 4. The tests *(frozen)*

**This section was pushed before its tests were run.**

**A. Does an ordinary memory shape the space?** [Program](two_memories.py). The world of One film, six with links that feel and six with links that do not, for solids and for sheets, up to 160 places, started with a yes and a no. *"It does not":* the steps between places differ by no more than 2 percent and the lowest pitch by no more than 12, for both kinds. *"It does":* a difference of at least 5 or 25 percent in one of them. Else "not decided". *Expected: it does not.*

**B. Does the list of turns make the space, and do places keep what they hold?** [Program](holds_a_turn.py). Worlds grow from 10 to 140 places. Four hear the list of all turns, four that of all directions, and four have the rule that all hear alike, but no list. Afterwards the links go on being exchanged until each has changed hands twice on average.

- *"The list makes the space":* with turns and with directions the dimension, from 50 to 140 places, is within 0.35 of that of real solids and real sheets. The way from a network to a real space is at least 0.35 with turns and 0.6 with directions, and less than 0.15 without a list. *"It does not":* both are off by more than 0.8, or both less than 0.2 of the way.
- *"Places keep what they hold only in a space":* how alike any two places are, compared before and after the exchange, agrees by at least 0.5 with either list, and by at least 0.3 more than without. 1 is all, 0 is nothing. *"No":* one of them is less than 0.1 above.

*Expected* from two pilots of each: yes and yes. Turns 0.41 and 0.44 of the way, directions 0.85 and 0.80, no list −0.09. Kept: 0.74 and 0.61, 0.96 and 0.97, against 0.03 and 0.09. *Turns are the weak side of it, and it could fail there. Two minutes.*
