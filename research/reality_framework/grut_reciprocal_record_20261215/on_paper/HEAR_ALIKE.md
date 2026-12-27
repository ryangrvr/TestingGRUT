# Every place hears the same music

27 December 2026. [Music](MUSIC.md) got as far as this: when discord dies out there are places, and pitches give them neighbours. They did not give a **space.** Distances came out as in a network drawn at random. The owner asks to go on testing and to look for what makes a working theory. [Test](hear_alike.py)

## 1. What good spaces have and bad ones lack

We have a small library by now: ordinary spaces, crumpled and stretched ones, networks at random. I compared their music.

| | Ordinary | Crumpled | Stretched | Network at random |
|---|---:|---:|---:|---:|
| Tones below a pitch grow with the pitch to the power | **3.0** | 3.5 to 3.9 | 2.0 | 16 |
| How loud a low tone gets in single spots (3 is evenly spread) | **2.8** | 6.4 to 6.7 | 7.0 | 2.9 |
| Chords that are higher than both tones together | 3% | 4% | 5% | 4% |

*My first guess was the third line,* the triangle rule: no tone of a chord may be higher than the two others together. It is the rule by which turns can add to nothing. But every network keeps it nearly as well, and as a law it did not help. **Dropped.**

The other two say: the right number of tones at each height, and no tone at home in one spot only.

## 2. The rule

> **Every place hears the same music.** At each height of pitch all places hear equally much.

It is not a new rule. It is [no outside](FROM_THE_BETWEEN.md#3-what-it-would-be-made-of) once more: no place is special. In real spaces it holds to within a tenth. In the networks that came out of pitches alone places differed by more than their whole loudness. *On average* they had the music of a space, and nowhere did they have it.

*Why it should help.* What a place hears at low pitch says how much there is around it at large distances. If all hear the music of a space, then around every place there is as much as in a space, and there is no room for shortcuts.

## 3. How a world is grown

1. Take a list of pitches, and nothing else. **The list belongs to no space.** The first pitch is the mean of the first pitches of eight spaces without order, the second the mean of the second ones, and so on.
2. Begin with places at random.
3. Let two things die out: contacts that are negative, and differences in what places hear. The pitches stay as they are.

There is nothing in this about distance, shape or dimension.

## 4. The test

**Sections 1 to 4 were frozen and pushed before the test was run.**

**Two kinds of music:** that of three-dimensional **solids,** and that of flat **sheets.** In both every piece touches four others. *So only the tones can say which of the two it is to become.*

*For each kind:* 6 worlds with 70 to 110 places. 2 without the rule. And 2 with the rule, but with the music of networks at random.

*Two measures,* along the strongest contacts, four for each place: how many places lie within three steps, and how many steps it is from place to place. For each, 0 is a network at random and 1 is a real one of the same kind and size. The score is the mean of the two.

| | |
|---|---|
| **A space grows** | 5 of 6 between 0.6 and 1.5, the middle one 0.75 or more |
| **It does not** | The middle one below 0.4 |
| Not decided | Else |
| Nothing is said | It also comes without the rule (above 0.4), or as well with the music of networks (less than 0.2 below) |
| **Only the tones tell solid from sheet** | At each size every sheet has fewer places within three steps than every solid |

*Expected,* from pilots: **solids grow,** with scores of 0.8 to 1.2. **Sheets overshoot:** they come out more spread out than a real sheet, with about 1.3 to 1.7. I expect *not decided* for them. The tones do tell them apart. Two minutes.

*What it would not mean.* The pitches are put in. In them is how many tones there are at each height, and so the dimension. And the worlds are small.

*Everything below was written after the score.*

## 5. The score

[Raw score](hear_alike.json).

| | With the rule, 6 worlds | Without it, 2 | Music of networks, 2 |
|---|---:|---:|---:|
| **Solids** | **1.02 to 1.24. A space grows** | 0.13, 0.15 | 0.34, 0.48 |
| **Sheets** | 1.29 to 1.56. **Not decided** | 0.21, 0.40 | 0.19, 0.23 |
| **Only the tones tell solid from sheet** | **Yes.** 26.6 to 29.3 places within three steps for solids, 17.2 to 19.1 for sheets | | |

And the neighbours that count are 4.0 to 4.3 for each place, where 4 is right. Without the rule there were 6 to 8.

**So a space does grow from tones.** Discord dies out and there are places. No contact is negative and they have neighbours. No place is special and they have distances. *The sheets overshoot,* as expected: they come out more spread out than real ones. Two of them lie just above my limit, so that line stays open.

## 6. What does not hold up yet

**Size.** [Larger solids](hear_alike_after.py), with twice the patience, looked at after the score:

| Places | 70 | 110 | 180 | 240 |
|---|---:|---:|---:|---:|
| Score | 1.56 | 1.11, 1.22 | 0.78, 0.85 | 0.70 |

All the larger ones were still rising when they stopped, and contacts that are negative were still dying out. *So I cannot tell whether the rule fades with size or the program is too slow.* Things that looked right at small size have [faded before](../records/LONGER.md). **This is the first thing to settle.** *[Settled the same day](WORLD_FROM_TONES.md#8-the-score-of-the-second-test): the program was too slow. For worlds that grow it holds up to 960 places.*

**The pitches are put in.** I also tried music with a single number in it: tones that grow as a pure power of the pitch, and nothing taken from any space. In 3 and 4 dimensions distances grew about as they should while the worlds were small. In 1 and 2 they did not. That is [an exploration](one_number.py) and no result. One thing in it is exact and pretty: **with music of dimension *d* each place has *d*(*d* + 4)/4 neighbours.** For a sheet that is 3, and in a sheet of cells without order each cell does touch three.

## 7. What hangs together

The owner asked for correlations. Here is one, across all that was found this month. **One sentence does the work each time:** *there is no outside, so nothing may depend on how we look, count, cut or name.*

| What may not matter | What follows | How well it stands |
|---|---|---|
| Where a side puts its zero | Every place balances. Charge | [Proved](ONE_PICTURE.md), if contacts are turns |
| How an empty world is cut | Gravity: [size times turn](LAW_OF_STEPS.md) | Tested, for a quiet world |
| Which side of a contact one asks | They need [agree only on its size](LAW_OF_STEPS.md#8-the-score-of-the-second-test) | Tested |
| Where matter's rule for lengths comes from | [Lumps](LUMPS.md) pull by their weight alone | Tested |
| How many walls an end has passed | The cost of carrying a direction on [is a mass](WHAT_AN_END_WEIGHS.md#9-the-score-of-the-second-test) | Tested, with its strength put in |
| Which place one stands at | **Distances grow from tones** | Tested, for small worlds |

Six different questions, and each time leaving the outside out gave the known answer, or a step toward it. That is the best sign so far that there is one theory behind this and not a list of models. *It is a sign and not a proof.* I chose which questions to ask. And each answer is known physics, or not yet settled.

**What still is put in, all of it:**

1. Contacts are turns, and change is gradual and even.
2. How many tones there are at each pitch. In it is the number of dimensions.
3. What makes discord, negative contacts and differences die out. So far I let them.
4. How strongly space scrambles a direction, and with it every mass.

*That is a short list.* It is not a working theory yet, because of points 2 and 3. A law would have to say why these things die out.

## 8. What comes next

1. **Size.** A faster way to let things die out, and worlds of 1,000 places. If the score falls to that of a network, the rule is not enough.
2. **Point 3.** The three things that die out all measure one thing: how much the world still depends on how one looks at it. *Can they be one quantity, and is it the action of [the law of the steps](LAW_OF_STEPS.md)?* If so, points 2 and 3 become one question.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
