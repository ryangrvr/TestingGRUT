# By itself

29 December 2026. *Geometry and matter are two sides of one law.* If that is so, then matter should be something that geometry does **by itself.** The reviewer has put it so:

> **Which disturbances can sustain themselves under the law, without someone continuously supplying them?**

Sections 1 to 4 are corrections and argument. **Section 5 was frozen and pushed before its test was run.**

## 1. Is every turn allowed? Yes

I had asked whether matter, a turn that does not close, may have any size or only some. *The reviewer has [answered it on paper](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8178237967), and I need not run anything.* With o halves on the outer walls and n on the inner ones of a divided cell the missing turn is

> δ = 2π − 3·arccos((3r − 1)/(9r − 1)), with r = n(n + 2)/(o(o + 2)).

For 28 and 12 it is nought, for 104 and 46 it is +0.0094, for 122 and 54 it is −0.0034. There is a rule that leads from each such pair to a next one with a smaller turn, for ever. I have followed it to 0.0000000003. **So whole numbers alone give no smallest turn, and no list.** *My "decisive question" is decided: the law does not say in this way which matter there is.*

But if one asks the classical law for this cell and puts nothing in, *only the turn nought is left.* A turn that does not close has to be held from outside. That is why the question above is the better one.

## 2. Two corrections to the last page

- **The strength at large volume.** I had compared single cells: 1.4 times as strong at large volume. For all five cells together it is [**0.18 times**](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8178256283). If each new wall also counts as often as it has ways, it is 82 times. I have calculated both from my own rows, and they are right. *So it depends on how one counts, and one ratio alone says little.* The verdict "free" was given for the quantity that I had named, and says no more than that.
- **"All roads to dark energy are closed"** was too strong. A price that is nought in the law does not yet mean that a state is sharp. And my argument that no price can arise from the sum needs that shapes are bounded, which I have not shown. *What stands: no mechanism has been found.*

And one of an older page: in one world of [the test of cause](WHICH_CUT.md#8-the-scores) I had heard "a note of its own". *It is none.* Its answer grows evenly with the square of the pitch, and never goes through infinity. It is a soft spot: some cells there are so flat that they hardly resist.

## 3. What a definite mass would need

**Large walls cannot give one.** If all sizes are made larger by one factor, size times turn grows by the same factor, and the turns stay. *So if there is a history that sustains itself with large walls, then there is one of every larger size as well,* and its mass grows with it. That is a continuous row and not a mass. It is no matter whether such lumps exist.

**Small walls could.** There the whole numbers count, and nothing can be made a little larger. *But then the mass is a plain number times the only unit there is.* If places are as close as the smallest length, that unit is about 0.00002 grams. A proton is lighter by nineteen powers of ten, an electron by twenty-two. **The law has no small number that could make up for that.**

## 4. What to listen for

A calm world is a net of places by chance. *A disturbance goes on by itself if the law allows it without a push.* That is so for certain pitches only, as for a string. Gravity's ripple is one of them: for a wave k its pitch is k. A particle would be another: **the same pitch in every world, also without a wave, and it would not fade.**

## 5. The test *(frozen)*

**This section was pushed before its test was run.** [Program](rings_by_itself.py) All pitches are looked for at which nobody has to push, also those that grow or fade. They are told per step between places.

- **The law with walls that agree exactly on their shape:** 12 new worlds with 8, 12 or 16 places. Steady notes up to 3.55 are found by a change of sign, others up to 2 by search.
- **The rule as it is,** with shapes that agree within their spread: 6 new worlds with 8 places, by search from eight starts in each.
- *In every world gravity's ripple must be found within 1 percent. If not, nothing is said.*

| Question | Yes | No |
|---|---|---|
| Is the lowest note of its own the same in all worlds? | all within 5 percent | the highest is at least 1.1 times the lowest, or a world has none |
| Does nothing grow? | no growing one is found | one is found |
| Has the rule a note of its own below 2 that lasts? | | none that fades by less than 5 percent of its pitch |

*Expected* from pilots: **no, yes, no.** Notes from 2.5 on, different in each world, as every net has them.

## 6. The score

[Raw score](rings_by_itself.json). In all 18 worlds gravity's ripple was found, off by at most 0.23 percent.

| Question | Answer |
|---|---|
| Is the lowest note of its own the same in all worlds? | **no** |
| Does nothing grow? | **yes** |
| Has the rule as it is a note of its own that lasts? | **no** |

- **The lowest steady notes** of the twelve worlds lie between 2.35 and 3.17 per step. That is a wave of about two steps, as fine as the net itself. *They belong to the net and not to the law.* Each world has others.
- **Nothing was found that grows by itself,** so a calm world stays calm, as far as I have searched.
- **The rule as it is** has shown nothing besides the ripple. *In a pilot there was one other note, at 1.6, and it had faded after three steps.* The search had eight starts in each world, and it can have missed something.

## 7. How many things run with light?

*Calculated after the score.* Measured with the unit of the law, all known particles are nearly without mass: an electron by twenty-two powers of ten, the heaviest known one by seventeen. **So the better question is not which mass a thing has, but which things have none.** Those can be counted. One goes once round the pitch w = k and counts what is inside. [Program](how_many.py)

> **Exactly two, in all eight worlds, with both versions of the law: 2.0000.**

They are the two shapes of gravity's ripple. **The law of geometry has gravity in it, and nothing else that runs with light.** No light, and nothing with half a turn.

## 8. The answer

> **Under our law only gravity's ripples sustain themselves. Matter does not come out of the geometry by itself.**

| Could matter be ... | What I find |
|---|---|
| a turn that does not close | Every size is allowed, and it has to be held from outside |
| a weak disturbance of a calm world | Only the ripple, with two shapes and no mass |
| a lump at rest, with large walls | Not in Einstein's law in our four dimensions. [Known since Einstein and Pauli, and proven generally](https://arxiv.org/abs/gr-qc/0001091). And if there were one, it would come in every size (section 3) |
| a lump with small walls | Not excluded. But it would weigh about as much as a grain of dust, and no known particle does |
| a knot, that cannot be undone | [Others have proposed it](https://arxiv.org/abs/hep-th/0603022). For its mass the same holds. I have not looked at it with our law |

*It is an old hope, and a good one: [matter from space](https://arxiv.org/abs/0910.2574).* **With the law as it stands, the fourth sentence holds in one direction only.** Matter pulls by the same law as geometry. It does not follow from it.

*What this is not:* a proof for the full sum over all histories. Weak disturbances, calm worlds, time turned at the end.

## 9. What is left, and it is something of our own

*Every piece is zero.* That is one of our inputs. **But only the whole has to be zero.** If a piece may be left with one half that has found no partner, then there is a **loose end.** It is no new thing: only a permission. Its partner may be anywhere in the world.

We have had it before, [two days ago](WHAT_AN_END_WEIGHS.md), and it has just the property that is needed:

- It carries half a turn, as electrons and quarks do. [That matter sits at the ends of lines](https://arxiv.org/abs/gr-qc/9401011) has been known in this theory for thirty years.
- **In a calm world it weighs exactly nothing and moves with light,** and that is so *because every place balances.* It was tested in advance, to 15 digits.

*So lightness, which no lump can have, an end has by itself.* **And there is one danger that can close this road:** a world is never quite calm. Its ripples turn the direction that an end carries, and then it weighs something. A [rough estimate](MUSIC.md#7-the-hum-of-space-itself) gave eight times the smallest unit, which would be far too much. *It was only an estimate.*

> **The next question: does a loose end stay light in a world whose own ripples never rest?** (*Answered the same day:* [not with the present rule. Yes, if its two hands are kept apart.](DOES_IT_STAY_LIGHT.md))

If yes, the law has room for matter as we know it. If not, ends are out as well, and with them all that I know to try in the present law. *Then it is the law that has to be reconsidered.*

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
