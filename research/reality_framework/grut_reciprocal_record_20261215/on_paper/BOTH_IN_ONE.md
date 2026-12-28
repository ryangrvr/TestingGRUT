# Both in one world

28 December 2026. [No two alike](NO_TWO_ALIKE.md#10-the-next-question) had two results that did not touch. With the sign, one place can set another in motion, but it reached everybody. With halves handed over in any number there were neighbours, but the sign was not in it. *Now both are in one world, and it is calculated exactly.* The reviewer [found first what would have misled me](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8163100946). **Section 4 was frozen and pushed before its test was run.**

## 1. The world

- **No two places are alike.** All shells up to m are filled, and there are q halves on each side more than the least.
- **The law:** motion, k(k+2)/2 for each place, and *handing over.* For each pair of places all kinds of turns up to m count, each as often as it has ways to be told, as far as the number of all halves stays the same. *The part with one half has the same strength as on the page before,* so that the new law is the old one and more.
- **At first** one place has all of the more, given by a push at one spot.

It agrees with the page before to six digits where that applies. And it agrees with [the same law written out pair by pair](both_in_one_brute.py), with all waves integrated by numbers, to 15 digits.

## 2. What would have misled me

With two units more than the least, two raised places are always in the same shell. *In one shell a spot and the one just opposite differ by a sign that is the same for all.* So a second place that is near and one that is opposite look exactly alike, **whatever the law is.** I have [checked it:](both_in_one.py) for three laws the difference is zero to all digits. However sharp the handing over, I would have found "near or opposite" and might have read "near".

**With three units it can be told.** Then the two may be in different shells, and the two ends differ if both ways round, *this one here and that one there,* are added before one looks.

## 3. How it is read

*No place is named.* One asks how often a second place has been raised, and if so, how large the turn is between the two raised ones. "Near" is the room that four places take up, and "opposite" is a room just as large on the other side. Both are compared with what one would find **blindly,** if the two were spread evenly over their shells and only not alike. *That is not even.* The sign alone drives them apart, and in different shells it drives them to the opposite side.

**A caution, and why it does not bite.** Both could be near the spot of the push without being near to each other. But as long as the number of halves is fixed, one place alone shows no difference between a spot and its opposite. So *a difference between near and opposite belongs to the pair.*

*Two things the reading cannot do.* It does not say which of the two moved the other. And it only speaks of raised places, not of the filled ones.

## 4. The test *(frozen)*

**This section was pushed before its test was run.** [Program](both_in_one.py). I have looked at 14 places. There, with any number of halves, the second was near in 0.34 of cases, opposite in 0.21, and blindly it would be near in 0.27. With one half at a time it was 0.30, 0.23 and 0.27.

*What is done.* 30 places, three units more than the least, 19,908 ways. The mean is taken from time 4 to 12, and each moment counts by how often there is a second raised place.

- **"A second place is set in motion":** in at least 0.1 of cases on average. *"No":* at most 0.02.
- **"It is near the first":** near at least 1.25 times as often as blindly, *and* at least 1.25 times as often as opposite. *"No":* not more often than blindly, or not more often than opposite.
- **"It takes the free number":** the difference between near and opposite is at least 1.5 times that with one half at a time. *"No":* at most 1.1 times.

These are for the sign of the law under which it costs something to be alike. *The other sign is reported and has no verdict.*

*Expected:* yes to the first. The others I hope for and do not know. *Two minutes.*

## 5. The score

[Raw score](both_in_one.json). **Three times yes.**

| 30 places, three units more | Any number of halves | One half at a time |
|---|---:|---:|
| A second place is raised, on average | **0.31** | 0.31 |
| **Near the first,** if so | **0.184** | 0.149 |
| Blindly it would be | 0.125 | 0.126 |
| On the opposite side | **0.103** | 0.099 |
| Near, against blind | **1.47** | 1.19 |
| Near, against opposite | **1.78** | 1.51 |

The third yes is narrow: the difference between near and opposite is 1.60 times as large as with one half at a time, and 1.5 were needed.

*Looked at after the score* ([numbers](both_in_one_after.json)): four strengths of the law from a quarter to twice, and four spans of time.

- **Near against blind** lies between 1.27 and 1.64 with any number, and between 0.99 and 1.25 with one half. *That holds everywhere I looked.*
- **Near against opposite** is not as clear. At twice the strength it is 1.15 to 1.42 with any number and 1.48 to 1.62 with one half. *There the order is turned round, and the third yes would have been a no.* At half the strength and at the one that was fixed, any number is ahead at all times. At a quarter the two are about even.
- With the other sign of the law near is still more frequent than blindly, 1.25 times, but hardly more than opposite.

## 6. What it means

**Exclusion and nearness go together.** That was the doubt: the sign keeps places apart just where handing over works best. *It weakens nearness and does not undo it.* The sign alone would push the second place to the other side. The handing over brings it back, and further.

**So there is one world, calculated exactly and without a definite spot for anything, in which being near counts.** What goes into it:

> *Nothing is preferred. No two are alike. There is more than the least.* And halves that give and receive.

*All together is zero* has not been used here. The push that starts it gives the whole a direction.

**How much is it?** Not a sharp neighbourhood. In 18 of 100 cases the second place is in the room of four around the first, where 12 or 13 would come by chance. *In 82 of 100 it is somewhere else.* In the large worlds with definite spots four partners had 40 percent. Whether 30 places are too few for more, or the sign takes it away, I do not know.

## 7. What it does not show

1. One size. At 14 places near against blind was 1.27, and here it is 1.47. *Two sizes are not a trend.*
2. That a particular place has moved another. The reading cannot say who was first.
3. That neighbours *stay* for a while and are then exchanged. That has been shown only for worlds with definite spots.
4. A reason for the sign, and where the more than the least comes from.
5. *The sphere of all turns is still the stage,* and it came with the halves.

## 8. The next question

In a space a cause does not reach everything at once. It goes from neighbour to neighbour, and that takes time. *That would be more than nearness.* It would make a distance out of a time.

**[Answered](IS_THERE_A_SPEED.md#7-the-second-score): there is.**

> **Is there a speed?** If one place is pushed, does it take longer until those far away feel it, and in step with how far they are? Is the speed the same in a small world and in a large one, when it is counted in rooms?

*This can be tried in the rich worlds, where it takes minutes.* The weak long tails of the handing over go to everybody at once. So it can fail.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
