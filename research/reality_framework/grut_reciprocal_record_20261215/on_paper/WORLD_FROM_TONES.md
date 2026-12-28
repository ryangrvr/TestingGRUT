# The theory so far, in one place

27 December 2026. The owner asked to go as far as possible and work it all out. This page puts the pieces of this month together as one theory, says what it does and does not explain, and tests the two joints that carry the most. [Growing](grow_up.py) · [gravity heard](hear_gravity.py)

## 1. The theory in five sentences

1. **There is no outside.** Nothing may depend on how one looks, counts, cuts or names.
2. **What there is are contacts, and each is a turn.** The smallest thing that can be turned has two states.
3. **A world is tones that agree.** If the order of combining them does not matter there are [places](MUSIC.md). If no chance is negative the places have neighbours. If every place [hears the same music](HEAR_ALIKE.md) they have distances.
4. **A change counts as a phase,** and the phase is [size times turn](LAW_OF_STEPS.md). That is gravity.
5. **Matter is where it does not add up.** Around a contact it is a [misfit](LUMPS.md), and that has weight. At a cell it is a [loose end](WHAT_AN_END_WEIGHS.md), and that has a direction to carry. Its mass is the rate at which the direction is lost.

## 2. Two things that were put in, and may not have to be

**Three dimensions.** *Added on 28 December: there is [a shorter argument](DOORS.md#2-door-a-why-three), and it gives exactly three.* Until now the pitches had to say how many dimensions there are. An argument from sentence 2:

- *Not more than three.* A loose end that carries the smallest turn has two states. For something with two states there are exactly **three** directions in which it can point so that none is a mixture of the others. That is a fact about such things and not about space: there are three independent turns, and there is no fourth. So in a space of four dimensions there would be a direction in which the smallest end cannot point, and it could not go there.
- *Not less than three.* In a flat sheet the ends of lines [hold on to each other](GIVE.md#5-the-score). They are free only from three dimensions on.

**So three, if the smallest loose ends can point wherever they can go and are able to part.** It is an argument, and it was known in parts. It leans on ends being of the smallest kind.

**Gravity and the number of tones.** Sentence 3 needs a list of pitches, and sentence 4 a law for change. *They are the same thing.* **Corrected the same day:** [they have the same form](SIZE_AND_TURN.md#7-the-rest-of-the-review), and that they are one thing is an assumption. It is known from mathematics that the number of tones below a pitch says two things about a space. First how large it is. And second the bend at every joint. **The second is size times turn,** the law of the steps. So whoever counts the tones of a world has already written down its gravity. This has been used by others as a [principle for all forces](https://arxiv.org/abs/hep-th/9606001). For spaces glued from cells it takes this form: a joint of length ℓ with the angle β around it adds ℓ·(2π/β − β/2π)/12. For small bends that is ℓ times the bend over 12π.

*If this holds, sentences 3 and 4 divide the work:* the harmony says what a world is, and the number of its tones says how it changes. Then nothing has to "die out". A set of tones with discord, with negative chances or with special places is simply not a world for anyone inside. *That is a reading and not a result.*

## 3. Test one: is gravity heard?

**Sections 1 to 4 were frozen and pushed before the tests were run.**

10 spaces of 12 to 23 equal cells, glued at random by the steps one to four and two to three. I work out their tones, count them, take away what the volume adds, and read off what grows with the joints. *Nothing is fitted to the prediction.*

| | |
|---|---|
| **Gravity is heard** | All 10 within 8% of size times turn, correlation above 0.97 |
| **It is not** | Off by more than 25% on average, or a correlation below 0.7 |
| Not decided | Between |

*Expected,* from two pilots: 2 to 4% low, because the small cells that carry the tones are not small enough. The predictions reach from 1.0 to 1.7. *The mathematics is known. What is checked is that it works for our cells and that I have the law right.* Two minutes.

## 4. Test two: does it hold as a world grows?

This was the [open sore](HEAR_ALIKE.md#6-what-does-not-hold-up-yet). Larger worlds scored less, and I could not say whether the rule fades or the program was too slow. Since then:

- **The program was too slow.** With a better way down, 180 places reach what 90 did.
- **The ruler was too crude.** It went only along the four strongest contacts. Now every contact counts, and is as long as one over the root of its strength.
- **Large worlds that start from chaos freeze into a glass with shortcuts.** So now a world *grows.* It begins with 60 places at random. Then every place becomes two, again and again, and the world settles each time under the same two rules.

*Two solids up to 960 places, two sheets up to 480.* How far are places from each other, compared with real spaces of the same size, and with networks at random?

| | |
|---|---|
| **Stays a space** | At the largest size within 0.75 to 1.4 of a real one, nearer to it than to a network, and with a dimension from the last two doublings within 0.7 of the right one. For both worlds |
| **Becomes a network** | Nearer to a network, for both |
| Not decided | Else |

*Expected,* from pilots up to 480: solids 1.1 to 1.2 times as far as in a real space, and a dimension of 2.8 to 3.4. For sheets I have no pilot with the new ruler. Up to an hour.

*Everything below was written after the scores.*

## 5. The scores

**Test one: gravity is heard.** [Raw score](hear_gravity.json). All 10 spaces are within 3.8% of size times turn, always 2 to 4% low as expected, with a correlation of 0.9999. If turns are taken as small the prediction is 22 to 30% off, so it is the exact form that is heard. *Volume alone goes along with it to 0.94, because larger spaces have more joints. The agreement to 4% is what counts.*

**Test two: not decided, for both.** [Raw score](grow_up.json).

| | Distance over that of a real space | Dimension from two doublings | For real ones | For networks |
|---|---:|---:|---:|---:|
| **Solids,** 960 places | **1.09, 1.10** | 3.71, 3.72 | 2.95 | 5.4 |
| **Sheets,** 480 places | **1.20, 1.21** | 2.76, 2.49 | 2.11 | 4.7 |

The distances are those of a space, and at this size a network would be at 0.60 and 0.46. But they grow a little too slowly. My limits for the dimension were 3.7 and 2.7. *Three of the four worlds lie just outside, so the line stays open.* On the way the ratio went 1.12, 1.23, 1.20, 1.17, 1.09 for the first solid. **That is a slow drift, and I cannot rule out that it goes on.**

## 6. Drift, or impatience?

[Checked after the score](grow_up_after.py): the first solid again, from the same beginning, with far more patience from 480 places on.

| Steps of settling | | | | | | |
|---|---:|---:|---:|---:|---:|---:|
| 480 places, distance over that of a real space | 1.17 | 1.21 | 1.21 | 1.22 | 1.22 | |
| 960 places | 1.03 | 1.11 | 1.14 | 1.17 | 1.18 | 1.19 |

**At 480 it stops at 1.22, and at 960 it was still rising toward the same.** It ended at 1.20. The sizes before had 1.23 and 1.20. So the drift was my impatience. With these values the dimension from 240 to 960 places is 3.0. *That was read after the score. The verdict of section 5 stays.*

## 7. A second test, with patience

**This section was frozen and pushed before its test was run.** [Test](grow_up_again.py)

Fresh worlds: one solid up to 960 places and two sheets up to 480. Each size is given time until distances grow by less than 1% in 1,500 steps, or eight times that. *The rule, the limits and the ruler are those of section 4.* With one solid only, the line for solids rests on one world. *Expected:* solids 1.15 to 1.25 times as far as real ones, with a dimension of 2.8 to 3.4. Sheets 1.2 to 1.4, with 1.9 to 2.6. *There is no third try.* About an hour.

## 8. The score of the second test

[Raw score](grow_up_again.json). **Solids stay a space. Sheets stay a space.**

| | Distance over that of a real space, as the world grows | Dimension | For real ones | For networks |
|---|---|---:|---:|---:|
| **Solid,** 60 to 960 places | 1.13, 1.21, 1.22, 1.21, **1.20** | **3.10** | 2.99 | 5.5 |
| **Sheet,** 60 to 480 | 1.41, 1.34, 1.45, **1.31** | **2.23** | 2.11 | 4.7 |
| **Another sheet** | 1.33, 1.36, 1.40, **1.31** | **2.23** | 2.11 | 4.7 |

**So the open sore of the page before is closed, for worlds that grow.** From tones that belong to no space, with two rules that say nothing of distance or dimension, comes a world in which distances grow with size as they should. The two kinds have the same number of neighbours, and only the tones differ. One becomes a solid and the other a sheet.

*What to keep in mind.*

- The line for solids rests on one world. The [patience check](grow_up_after.py) of another one ended at 1.20 as well.
- The grown worlds are a fifth to a third longer than real ones, at every size. I take that for a different length of the yardstick, since their contacts differ in strength. I have not shown it. *Added the same day: it is now [proved](SIZE_AND_TURN.md#7-the-rest-of-the-review) that they cannot get the shortcuts of a network, if some conditions hold for all sizes. That they do not get too long is not proved.*
- **It holds for worlds that grow, and not for large ones that start from chaos.** Those freeze with shortcuts in them.
- *An exact case, looked at on the way:* give only the music of an empty ring of 20 places, and from chaos comes that ring, every contact exact. With larger or higher-dimensional empty worlds the program gets stuck before it finds them.
- With the music of an empty world the pitches follow from the dimension alone. With solids and sheets without order they were averages over real ones.

## 9. What is put in now

| | In September | Now |
|---|---|---|
| Pieces, and who touches whom | Put in | **Follows** from tones that agree, for growing worlds |
| How many dimensions | Put in | *An argument for three,* from the smallest turn and ends that can part |
| The law of gravity | Put in | **Follows** twice: as size times turn, and as what is heard in the number of tones |
| What matter does to space | Put in | **Follows:** misfits pull by their weight |
| What fixes mass | Put in | *Half.* What a mass is follows. How large it is does not |
| Turns, and change that is gradual and even | Put in | **Put in** |
| Which pitches a world without order has | Not seen as an input | **Put in** |
| Which ends there are, and the other forces | Put in | **Put in** |
| What happens when all worlds count at once | Put in | **Open** |

*In the "follows" lines the results are for a quiet world, and most of what follows is known physics.*

*Added on 28 December: [the theory as it stands now](TONES_NOT_CELLS.md#9-the-theory-now), with tones alone and without cells.*

## 10. Where it can break

1. **The strength of gravity.** If gravity is what the tones add up to, its strength is the sum over all kinds of tones. In October we worked that sum out [for the particles that are known](../../../../GRUT_III/05_ROAD_TO_COMPLETION.md), and it came out tiny or negative. *So either there are more kinds, or the sum is cut off in another way, or the link is wrong.* This is the hardest objection I know. *Added the same day: [there is a harder one](SIZE_AND_TURN.md). The smallest contact would have to hold 4.5 bits.*
2. **One hand alone.** Loose ends come with [a crowd of companions](WHAT_AN_END_WEIGHS.md#5-the-score) unless left and right go together. The weak force tells them apart.
3. **Mass.** The hum of space gives every end the [same mass, and far too much](MUSIC.md#7-the-hum-of-space-itself).
4. **The quantum law.** Everything here takes one world at a time.

**Is it a working theory?** It hangs together, it has few inputs, and where it can be checked it gives the known answer. *It has not predicted anything that is not known.* That is what is missing, and points 1 and 3 are where it would have to come from, because there it gives numbers. Today these numbers are wrong or not there.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
