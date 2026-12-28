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
