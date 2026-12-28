# No two alike

28 December 2026. [Moving neighbours](MOVING_NEIGHBOURS.md#10-the-next-question) needed two things that were put in by hand: that places are rich, and that it costs something if two are alike. *Can one rule replace both?* The reviewer [worked out what it does](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8162116661). Sections 1 to 5 are exact. **Section 7 was frozen and pushed before its tests were run.**

## 1. The rule, and what it gives for nothing

> **If two places exchange their names, the sign turns round.**

*This is one of the two simplest ways in which a law without names can treat names.* The other is that nothing happens. Whichever it is stays for ever, by [the proof of the page before the last](GIVING_AND_RECEIVING.md#2-what-no-law-without-names-can-do). With the sign no two places can be the same. It is the rule by which matter does not fall together, and it is known as Pauli's.

Let the places be all of one kind, and let them have as few halves as the rule allows. Then they fill the list of all turns from below. With m full shells there are 5, 14, 30, 55, 91, 140 places and so on. **Two things follow that I had put in by hand:**

- **Each place is as rich as the world is large.** For 140 places it takes 644 halves on each side in all, and for 385 it takes 2640.
- **They keep apart, and in just the way I had chosen.** The chance to find two places at x and at y is that of independent ones, times 1 − F. *And F is to the last digit the cost of being alike that I had written down for the rich world.* That is the reviewer's find. [Checked](no_two_alike.py) for up to 385 places.

*I had taken F from how alike two spots are, without thinking of this rule.* So the distance between places no longer needs a cost.

**But F is here a chance and not a push.** Places that keep apart need not feel each other.

## 2. With the least stock nothing can move

*The filled world is one single state.* There is no second way to have so many places, all different, with so few halves. So whatever law one has, if it knows no names and keeps the number of halves, **nothing can ever happen there.** That is the reviewer's second find, and it is like [our first line for halves](WHAT_A_LINK_IS.md#5-which-halves-touch): *perfect order stands still.*

**To move, a world must have more than the least.** Then a place can leave a gap and stand outside. *Who gives the more, is not known.* In what follows it is there from the start.

## 3. Handing over one half reaches all

From here on the law has two parts. *Motion,* k(k+2)/2 for each place. And *handing over* one half of each side from one place to another, which [is the comparison of two turns](MOVING_NEIGHBOURS.md#3-what-hands-halves-over).

The reviewer writes the second part, summed over all pairs, as a product of **sums over all places,** one for each of the four numbers of a turn. *So there are just four ways for something to go from one place to another, and each of them belongs to the whole.* They predict that with one unit more than the least exactly four states part from all others, by (m+1)(m+2)/8. [Found:](no_two_alike.py)

| Places | States | That part from the rest | Predicted | Found |
|---:|---:|---:|---:|---:|
| 5 | 36 | 4 | 0.75 | **0.75** |
| 14 | 144 | 4 | 1.5 | **1.5** |
| 30 | 400 | 4 | 2.5 | **2.5** |

*These four are the whole world swinging to and fro.*

## 4. Who gets what is passed on?

Since all goes through these four, one can say exactly how it is spread. At the spot y, for a push in the direction c, the strength goes as a constant plus a second constant times (c·y)². *It is largest at the giver and just opposite, and there it is 2 to 3 times the mean.* So in a large world the four nearest places get hardly more than any other four. **Everybody hears it, and nobody is a neighbour.**

## 5. If nothing prefers how many

*Why should it be one half at a time?* That prefers a number. Let as many go over at once as the places have, **and let every kind of turn count as often as it has ways to be told.** That is the old sentence of [the sound of zero](SOUND_OF_ZERO.md) once more. Then two places compare by

> D(x, y) = the sum over all kinds of turns up to m, each (k+1) times over,

and there are no longer four ways to pass something on, but **as many as there are places.** D is the root of F. It is sharp, but not as sharp. *Because the sum breaks off, it has long, weak tails,* which I [have met before](WHAT_A_PLACE_HOLDS.md#2-the-music-is-a-list-of-turns).

## 6. What is assumed

1. **The sign.** It is chosen and not derived. A place with as many giving as receiving halves would by itself not have it, and one with an extra half would have other shells. *That gap is open.*
2. All places are of one kind, and the shells are filled.
3. The stock beyond the least, and that it is kept.
4. In the second test below places have definite spots, as [before](MOVING_NEIGHBOURS.md#8-is-it-fair-to-speak-of-a-spot-and-a-motion), and the rule about the sign is not in it.

## 7. The tests *(frozen)*

**This section was pushed before its tests were run.**

**A. Can one place set another in motion?** [Program](no_two_alike.py), exact. 30 and 55 places that are all different have two units more than the least. At first one place has both. *"Yes":* with the handing over a second place is found raised with a chance of at least 0.2 at some time up to 12, for both sizes, and never with the motion alone. *"No":* always below 0.05. I have looked at 5 and 14 places. *Expected:* yes.

**B. If nothing prefers how many, are there a few partners again?** [Program](any_number.py). The rich worlds of the last page with the cost D in place of F, at 140 and 385 places, ten of each. I have looked at 14, 30 and 55, where four partners got 0.57, 0.47 and 0.42.
- *"A few partners, however large the world":* at 385 they get at least 0.25, and at least 0.9 times as much as at 140. *"No":* at most 0.6 times as much, or at most 0.1.
- *"They last a while and change":* at least 0.3 the same after half a crossing and at most 0.1 after eight, at both sizes. *"No"* as on the last page.
- *"New partners take over":* a new one feels at least 3 times as much as an old one and as some other place. *"No":* at most 1.5 times.

*Expected:* I do not know. *A few minutes.*

## 8. The scores

**A. One place sets another in motion: yes.** ([Raw score](no_two_alike.json))

| Places | With the handing over, at most | On average later | With the motion alone |
|---:|---:|---:|---:|
| 30 | **0.48** | 0.19 | 0 |
| 55 | **0.28** | 0.12 | 0 |

*It becomes less with size,* at the same strength of the law. And it goes to all alike: the strength at the giver is 2 + 2/(m+1) times the mean and no more. At 385 places the four nearest get at most 0.02 of it.

**B. If nothing prefers how many go over at once: three times yes.** ([Raw score](any_number.json))

| Four partners' share of all that is felt | 14 | 30 | 55 | **140** | **385** |
|---|---:|---:|---:|---:|---:|
| **Any number of halves, none preferred** | *0.57* | *0.47* | *0.42* | **0.40** | **0.38** |
| One half at a time | | | | 0.04 | 0.01 |
| The cost F, put in by hand | *0.84* | *0.86* | *0.87* | 0.89 | 0.89 |
| By chance | 0.31 | 0.14 | 0.07 | 0.03 | 0.01 |

*In italics: the pilots. The second and third line are from the last page.*

The share falls at first and then stays. Partners are the same in 0.32 of cases after half a crossing and in 0.01 to 0.03 after eight. A new partner feels 0.065, an old one 0.007 to 0.010, some other place 0.002 to 0.005.

*The neighbourhood is softer than with F.* A few partners get two fifths, and the rest goes far, in small parts.

## 9. What has been replaced, and what has not

| Put in by hand on the last page | Now |
|---|---|
| Places are rich | **Follows,** if no two can be alike |
| They keep apart | **Follows,** in just the same way |
| The comparison is sharp | **Follows,** if no number of halves is preferred, though it is less sharp |
| Being alike costs something, so that places feel each other | *Still put in.* It is now the handing over of halves, with a strength that is free |
| The sphere of all turns | *Still put in,* with the halves |
| Definite spots | *Still put in,* in test B |

**In their place stand three things:** the sign, more halves than the least, and once again *nothing is preferred.*

**What this does not show:**

1. *The two tests have not been joined.* A has the sign and only the blunt handing over. B has the sharp one and not the sign. **Whether neighbours are found in one world that has both is open.** The sign keeps places apart, and just where they are near the handing over works most. *They could get in each other's way.*
2. The sign has no reason yet in our story. A place with as many giving as receiving halves would not have it.
3. In the filled world nothing happens. *Who gives the first more?* That is the old question of the quiet beginning, in a sharper form.
4. Nothing is remembered yet.

## 10. The next question

> **One world with both:** no two alike, and halves handed over with no number preferred. Does the place that is set in motion lie near the one that moved it?

*It can be calculated exactly for 14 and 30 places.* **[Done the same day: yes, though not sharply.](BOTH_IN_ONE.md#5-the-score)** If yes, a world of halves with neighbours stands on four sentences: *all together is zero, nothing is preferred, no two are alike, and there is more than the least.* If no, exclusion and nearness do not go together in this way, and the cost has to be something else.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
