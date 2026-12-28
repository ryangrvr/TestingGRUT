# Moving neighbours

28 December 2026. [Giving and receiving](GIVING_AND_RECEIVING.md#10-the-next-question) ended with places that may have as many halves as they like. *Do they spread out, and do they have neighbours that can change?* The reviewer [found two things on paper](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8160592081) that had to be settled first. Sections 1 to 5 are exact. **Section 6 was frozen and pushed before its tests were run.**

## 1. A correction: the law does feel shapes

I had written that the simplest law sees no shapes. *That was too much.* All networks of links have the same **mean** cost. But the reviewer shows that they differ in how much the cost **fluctuates:**

> Var H = 3/16 · Σ over pairs of places (2b/n − α m)², where m is the number of links between the two.

[Checked](stock.py) for all networks without self-links among four places and five laws, to 15 digits. For α = b = 1 a ring has 0.28 and two separate pairs have 1.03. *And it can be seen.* After a time of 1 the ring is found again with a chance of 0.75, the two pairs with 0.42.

**So the law tells shapes apart. It does not make them.** That second part stands, by [the proof](GIVING_AND_RECEIVING.md#2-what-no-law-without-names-can-do).

## 2. Who pays for halves?

The law asked how unsettled each place is within itself. For a place with k halves on each side this can be written in two ways that are the same as long as k is 1:

- *The old way* also contains −¼ k(k+2). Then many halves in one place are a gain that grows with the square. [Exact for two places](stock.py) that share 12 halves on each side: one of them has all of them with a chance of 0.999. **The world falls into one place.** The reviewer is right.
- *Only what is unsettled is paid for.* Then the halves are shared evenly, and the chance is 0.015.

**What is the term that makes the difference?** On the sphere of all turns k(k+2) is *the energy of motion.* A place with many halves is one that turns fast. In the old law it had the wrong sign, and so everything ran away.

> **Halves are motion.** A place that is to be at a sharp spot needs many of them, and so it cannot be at rest.

*That is Heisenberg's rule, here for turns.* With the right sign halves cost something, and nobody has to forbid that there are too many. **The price is the energy of motion.** One number goes with it, a mass. *Noted and not used:* if instead every half cost the same, all places would move at one and the same speed, whatever they hold, as light does.

## 3. What hands halves over?

Let one giving and one receiving half go from one place to another. [Exact:](stock.py) **this is the comparison of the two turns.** It is the part of "how alike are x and y" that leaves the number of all halves as it is.

*And the sign can be seen.* A turn and the same with a full turn added differ by a sign, which one place alone does not show. If two places share a fixed number of halves, the comparison takes negative and positive values: ±0.25 for one half on each side, up to ±0.59 for four, and nearly ±1 for many.

*So no rule for nearness has to be added.* What moves halves also measures how near two places are. **But one half at a time measures it bluntly.** It only knows if two turns are more alike or less, over the whole sphere. A sharp comparison takes many halves at once.

## 4. Three worlds

A place is at a turn x, and it moves. *Nothing tells it who is near.* The law has two parts, and neither knows a name: the energy of motion, and a cost if two places are alike.

| World | What a place may have | What the cost compares |
|---|---|---|
| **Rich** | So many halves that it could hold as many different things as there are places | The whole spot |
| **Poor** | At most 2 on each side, however large the world | The whole spot |
| **Blunt** | As many as in the rich one | One half at a time |

*In all three every place pays the same on average.*

**The poor world cannot have neighbours if it is large.** That is a matter of counting. If a place can hold only 14 different things and there are 1400 places, about 100 share each of them. Nothing in the law tells these apart. *So whatever one of them gets from a push, the others get as well.*

## 5. What was assumed

1. The two parts of the law. *That two places cost something if they are alike* is new here and not derived. With the opposite sign they fall together on one spot.
2. **The sphere of all turns.** It comes with the halves, but it is the space. It is not made by the world.
3. The limit in which halves are many, so that a place has a definite spot and a definite motion. *These are not quantum worlds.*
4. In the rich world the halves of a place grow with the size of the world, as the third root of three times the number of places.
5. A mass, and how restless the world is.

## 6. The tests *(frozen)*

**This section was pushed before its tests were run.** [Program](moving_neighbours.py). I have looked at 14, 30 and 55 places. *The tests are at 140 and 385,* six worlds of each kind and size, with new seeds.

*Who is a partner is not read from the spots.* In a copy of the world one place is pushed a very little, and a short time later one looks who has felt it. The four who felt it most are its partners. Time is counted in crossings, that is, in how long it takes to cross the room of one spot.

- **"A few partners, however large the world":** in the rich world four partners have at least 0.7 of what all others together have felt, at both sizes, and at 385 at least 0.9 times as much as at 140. *And in the poor and in the blunt world at most 0.3 at 385.* *"No":* at most 0.3 in the rich world at 385.
- **"They last a while and change":** in the rich world at least 0.3 of the partners are the same after half a crossing, and at most 0.1 after eight. *"No":* at least half are the same after eight, or fewer than 0.1 after half a crossing.
- **"New partners take over":** after two crossings one looks who has come among the four most alike and who has left. *A little later, and with a fresh push,* a new one feels at least 5 times as much as an old one and as some other place, at both sizes. *"No":* at most twice as much.

*Expected:* three times yes. *A few minutes.*
