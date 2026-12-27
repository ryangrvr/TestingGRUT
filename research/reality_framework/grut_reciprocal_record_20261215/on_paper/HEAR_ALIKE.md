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
