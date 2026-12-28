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

## 5. The scores

**A. [An ordinary memory does not shape the space.](two_memories.json)** The steps differ by 0.3 and 0.7 percent, the lowest pitch by 5 percent, in worlds of 160 places. The links did feel it: they joined like with like more often. *It made no difference to the shape.*

**B. [The list makes the space: yes. Places keep what they hold only in a space: yes.](holds_a_turn.json)**

| At 140 places, four worlds each | All turns | All directions | No list |
|---|---:|---:|---:|
| Dimension, from 50 places on | **2.8** | **2.2** | 3.7 |
| *The same for real solids and sheets* | *2.6* | *2.1* | |
| How far from a network to a real space | **0.47** | **0.79** | −0.06 |
| **What places hold of each other, after every link was exchanged twice** | **0.64** | **0.96** | **0.05** |

*[Looked at after the score](holds_a_turn_after.py):*

- **Was it fair?** Without a list a few more links had changed for good. So the same again, stopped when exactly as many of the first links were left, 45 percent ([numbers](holds_a_turn_fair.json)). Kept with turns 0.66 to 0.73, with directions 0.70 to 0.90, without a list 0.08 to 0.14. *It was fair.*
- **Does it last as the world grows?** Four worlds of turns up to 204 places ([numbers](holds_a_turn_bigger.json)). They are 0.48 to 0.58 of the way, more than at 140, and keep 0.80 to 0.83.

## 6. What it means

**Memory does need the space, if what is remembered is where one stands to the others.** That was missing in One film, where a plain network remembered just as well. There all places held *the same.* Here every place holds something of its own, and it means something only towards the others. In a network this is gone when the links are gone. **In a space the links can be exchanged again and again, and most of it is still there.** *So a space is what a web of relationships must be if they are to outlast the single links that carry them.*

**The music is no longer a list we took from somewhere.** It is one sentence: *all turns, each as often as it has ways to be told.* The three dimensions are in it. The set of turns has three, since a turn takes three numbers to say, and so the world has three. With directions in place of turns it has two.

**Why turns and not directions?** *Here zero comes back.* If a whole is to add up to nothing, then what the places hold must be such that it can be added and undone. Among all spheres just three can do that. *This is [known since the 1940s](https://arxiv.org/abs/1612.06373):*

| What is held | It is | Dimensions |
|---|---|---:|
| Yes or no | Two points | 0 |
| How far round | A circle | 1 |
| **A turn** | **The three-sphere** | **3** |

Directions are not among them. One cannot add two directions and get a third. *There is no 2, and nothing above 3.* So zero, then a going-round, then a space of three dimensions, and it ends there. **That is the order in which the idea was first told here, from nothing to one dimension to a world.** It is a third argument for three, besides [the two we had](LASTING_FACT.md#6-two-reasons-for-three), and it needs neither of them.

## 7. What it does not say

1. **An ordinary memory does not shape the space.** That was the question asked, and the answer is no. Only what *makes* the music shapes it. *A fact, once written, lies in the world like a stone.* Matter that bends space is not in this world at all.
2. **Turns are the weak side.** 0.47 and then about 0.5 of the way is half a space. The four lowest tones are not clearly apart from the next ones, as they are in a real solid. And how evenly the places hear them is hardly better than without a list, 0.18 against 0.23, where a real solid has 0.09. *That every place holds a turn is roughly true for turns. It is nearly true for directions.* **Corrected the same day:** for turns it was too much said. The reviewer asked whether the products of the four tones [are what they are among turns](SOUND_OF_ZERO.md#5-what-else-i-had-wrong-they-do-not-hold-a-turn-yet), and they hardly are.
3. **One sentence is still put in:** that the music of the world is the list of all turns. It is shorter than a list, and von Weizsäcker's thought. It is not derived.
4. **"A sphere" is put in as well,** by asking that every place hears one set of lowest tones equally loud. There are other things that can be added and undone, a torus for instance, or the turns of the strong force. The table says something about spheres only.
5. **It is a closed world,** a three-sphere. [Data lean slightly the other way](REALITY.md). If space turns out to be open, this falls.
6. It is not a quantum world, and it has no matter and no light.

## 8. Where that leaves us

The [five things that are put in](THE_WHOLE.md#9-what-has-to-be-put-in-all-of-it) become *four and a sentence.* The third was a list of pitches. The first says that there are turns, and the list now follows from it, if the sentence holds.

**The next question is then very clear:**

> *Why should a world hear all turns, each as often as it can be told?*

There is a hint. This is what one hears of a thing about which **nothing is known:** each way as likely as any other. *Zero that prefers nothing.* If the list of all turns is only the sound of having no preference, the sentence is not put in any more. **It would be the same sentence with which everything began.** That is to be shown and not to be hoped. *[Looked into the same day](SOUND_OF_ZERO.md#2-what-i-had-wrong-no-preference-is-not-enough): no preference alone is not enough. It takes "and nothing jumps" as well.*

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
