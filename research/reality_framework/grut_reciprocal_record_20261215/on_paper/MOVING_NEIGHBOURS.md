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

## 7. The scores

[Raw score](moving_neighbours.json). **Three times yes.**

| What four partners have felt, of all that was felt | 14 places | 55 | **140** | **385** |
|---|---:|---:|---:|---:|
| **Rich world** | *0.84* | *0.87* | **0.89** | **0.89** |
| Poor world | *0.84* | *0.45* | 0.26 | 0.13 |
| Blunt world | | | 0.04 | 0.01 |
| By chance | 0.31 | 0.07 | 0.03 | 0.01 |

*In italics: the pilots.*

| Rich world | 140 | 385 |
|---|---:|---:|
| Same partners after half a crossing | 0.37 | 0.37 |
| after two | 0.13 | 0.13 |
| after eight | 0.03 | 0.02 |
| A **new** partner feels | **0.134** | **0.117** |
| An old one | 0.008 | 0.014 |
| Some other place | 0.003 | 0.000 |

**So a world with a law that knows no names can have neighbours, and they change.** Each place has a few, as many in a large world as in a small one. They come and go, and who has come near is the one who answers. Nobody keeps a list.

**It takes two things, and each alone is not enough.** Places must be rich enough to hold where they are, *and* the comparison must be sharp. In the poor world the neighbours dissolve as the world grows. In the blunt one there never were any.

## 8. Is it fair to speak of a spot and a motion?

The tests treat every place as if it had a definite spot. [For two places](two_places_exactly.py) one can solve the same law as a quantum thing, exactly, and compare. They come towards each other from 69 degrees, turn round and go apart:

| Halves on each side, on average | Nearest | Spread there | *With a definite spot* |
|---:|---:|---:|---:|
| 2 | 44° | 26° | *20°* |
| 9 | 31° | 14° | *20°* |
| 29 | 24° | 7° | *20°* |
| 94 | 21° | 4° | *20°* |

**With about thirty halves or more it is fair.** With nine the places are blurred as widely as they are apart. *That is more than the tests assumed.* There a place in the world of 140 has up to six on each side in what the cost compares. To move as it did there it would have to have several times as many. *So the rich world must be richer still, or it is a quantum world, and that has not been solved.*

## 9. What it means

**1. Nearness is likeness.** Two places are neighbours if they hold nearly the same turn. That answers the question of the last page: *relationships that are marks on names are frozen, and those that are held can move.*

**2. A large world needs rich places.** Each must hold more, the more places there are, as the third root of their number. *In a world of finite pieces with a fixed number of halves in each, space cannot grow without end. At some size the neighbours dissolve.*

**3. Holding a spot means moving.** Halves are motion. So a world with sharp places is never at rest.

**What it does not say:**

- **Space does not come out of nothing here.** The reviewer asked if this is a derivation, or space put in under another name. *It is the second as to the stage, and the first as to the neighbourhoods.* The sphere of all turns comes with the halves, with its three dimensions, and I put the halves in. Who is near to whom, that there are few of them and that they change, was not put in.
- *That two places cost something if they are alike* was put in, and so was that the comparison is sharp. Section 3 gives a reason for a blunt one only.
- *Nothing is remembered here yet.* These worlds have neighbours. Whether a record lasts among neighbours that come and go is open.
- It is a closed world, a three-sphere, as in [Reality](REALITY.md).

## 10. The next question

Two things were put in by hand: that alike places cost something, and that places are rich. *Both might be one.*

A law without names cannot change what happens if two places exchange their names. For places that are all of one kind there are just two simple cases: nothing happens, **or the sign turns round.** In the second case *no two places can be alike at all.* That is the rule by which matter does not fall together. Then the places fill up the list of all turns from below, one after the other, and [each has to be as rich as the world is large](stock.py): 644 halves on each side for 140 places, and 2640 for 385. Nobody has to set it.

> **If exchanging two places turns the sign round, do richness and distance come by themselves?** And is there a reason in our story for the sign? A place with one half more on one side than on the other would have it.

**[Answered in part the same day](NO_TWO_ALIKE.md#9-what-has-been-replaced-and-what-has-not).** *If yes, two of the assumptions of section 5 fall away.* If the neighbours are lost, since places that only avoid each other do not push each other, a cost is still needed, and we would know what it is for.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
