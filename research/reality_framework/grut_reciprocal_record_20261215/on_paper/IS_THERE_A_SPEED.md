# Is there a speed?

28 December 2026. In a space a cause does not reach everything at once. [Both in one world](BOTH_IN_ONE.md#8-the-next-question) asked if that is so among our places. The reviewer [found on paper](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8164434305) how one can be fooled, and what one should find. **Section 4 was frozen and pushed before its test was run.**

## 1. How one can be fooled

In [the worlds with halves handed over in any number](NO_TWO_ALIKE.md#5-if-nothing-prefers-how-many) every place acts on every other at once, though weakly if they are far apart. Ask "when has it felt more than so and so much?", and it takes longer the farther away it is. *That looks like a speed, and nothing has travelled.* It gives itself away: with a bar 16 times higher the delay is twice as long. The reviewer gives the exact strength of what goes over at once. [Checked:](is_there_a_speed.py) it holds for short times, to 10 percent at a time of 0.1 and to 2.5 percent at 0.05.

**So a bar is no good.** One has to look for something that arrives *at a certain time,* whatever the bar, and that is not there without the places in between.

## 2. What one should find

If the world is cold and smooth, a crowding spreads as a wave, and each pattern of kind l swings with

> ω² = l(l + 2).

*That is the reviewer's result.* **It is the plain law of a wave on the sphere of turns, with one speed for all patterns.** Usually waves in a crowd have a speed that depends on their length. Here it does not, up to the finest pattern there is. And one can see why: *every kind of turn counts alike in the comparison.* If the third kind counted half, only the third pattern would be slower.

> **One speed for all is the same as no kind being preferred.**

## 3. A sign that cannot be faked

The sphere is closed. A pulse that starts at one spot runs over it in all directions and must **gather on the opposite side,** after a time of about π. *Whatever goes over at once is weakest there.*

## 4. The test *(frozen)*

**This section was pushed before its test was run.** [Program](is_there_a_speed.py). I have looked at 55 and 140 places. *The test is at 285 and 650,* with new seeds. The worlds are cold, at a tenth of the restlessness of before. Everything is the difference between a world and a copy that was pushed a very little, so there is no noise from the world's own motion.

- **"The wave":** the pitches of the first four patterns are within 10% of √(l(l+2)), at both sizes. *"No":* at least four of the eight are off by more than 20%.
- **"A pulse travels":** all places near one spot are pushed away from it, and a hollow runs over the sphere. It is deepest at 60, 90, 120, 150 and 180 degrees within 12% of the time that the cold wave gives, and at both sizes at the same time within 6%. *"No":* off by more than 30% somewhere.
- **"It is handed on":** a copy is made in which the push may go over *once* and no further. There the hollow on the opposite side is at most a third as deep. *"No":* at least two thirds.
- **"One speed only if all kinds count alike":** the speeds of the four patterns differ by at most 12%. If the third kind counts half, only the third changes, as it should. With [the cost put in by hand](MOVING_NEIGHBOURS.md), where the kinds count differently, they differ by at least 20%. *"No":* there too they differ by at most 12%.

*Expected:* four times yes. *Some minutes.*

## 5. The score

[Raw score](is_there_a_speed.json). **Not decided, no, no, not decided.**

*The verdicts stand.* What went wrong can be seen in [the single worlds](is_there_a_speed_runs.json). Up to a time of about 2.8 all eight follow the wave that the reviewer foretold, one like the other, and the copies in which the push goes over only once show nothing of the kind. **After that small differences run away.** A push of one part in a hundred thousand has become tens of thousands of times as large at time 4. *That is the butterfly of chaos, and it is in every crowd of this kind.* I had read just there, from 2.4 to 3.6, and for the slowest pattern up to 4.

*The three faster patterns were read before that.* Their speeds were 0.94 to 0.98 in all worlds, and with the third kind counting half only the third had changed.

## 6. The test again *(frozen)*

**This section was pushed before its test was run.** [Program](a_speed_again.py). *It is a second try, and to be read as one.* New seeds, at 285 places and at 506, a size I have not looked at. All is read before a time of 2.4.

- *The pitch* is taken from the time after which the world is back for the first time, which is half a swing.
- *The pulse* is taken from the hollow at 60 and 90 degrees and from the crest that runs before it at 150 and 180.
- **The limits are the same as in section 4.** Only for the cost put in by hand I ask that the speeds differ by at least 12%, and not 20. In section 5 they had differed by 6 to 13%, less than in the pilot.

*Expected:* yes three times, and for the last I am not sure.
