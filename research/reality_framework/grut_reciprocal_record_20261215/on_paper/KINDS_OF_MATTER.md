# Do different kinds of matter feel the same gravity?

27 December 2026. This answers [the second round of issue 36](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8114402686). [The first round](TWELVE.md) is on its own page. The reviewer's program is kept as posted: [joint48.py](joint48.py).

## 1. The question

When contacts carry only a size, matter needs a rule to read lengths from sizes, and there is more than one. A rule does two things. It says how the matter **pushes** on space, and how it **reads** the answer. The reviewer compared one rule with Einstein's law on 24 disordered spacetimes in two directions. 43 of 48 were within 3%, and 5 were not. The reviewer then saw that with one rule for the push and another for the reading the worst of the 48 is 0.149%. *Would two kinds of matter disagree about gravity?*

## 2. The replay

I ran the program. **43 of 48,** and the table of scores is the same to the last byte. I rebuilt the comparison around it, and both new findings hold. [Audit](joint_audit.py) ([numbers](joint_audit.json))

| Push and read, at wave number 0.025 | Worst of 48 | Within 3% |
|---|---:|---:|
| Joint rule, joint rule (the reviewer's) | 12.12% | 43 |
| Each cell for itself, the same | 6.32% | 46 |
| **Push by the first, read by the second** | **0.149%** | 48 |
| Lengths given, no rule needed | 1.87% | 48 |

## 3. Each miss is one flat cell

The comment asks to keep three things apart. For the five misses:

- **A flat cell. This is it, every time.** I let each cell in turn go over to its own reading and left all others alone. [One cell](joint_which.py) is enough in each case ([numbers](joint_which.json)). In 13105 it is the flattest of 716, and the miss goes from 12.12% to 1.96%. In 9704 it is the flattest of 570, from 3.78% to 0.46%. In 11502 changing the flattest does nothing. There it is the third flattest of 470, and the miss goes from 3.17% to 0.22%.
- **A bad inversion from sizes to lengths. No.** The worst one of 13105 can be changed and nothing happens.
- **A soft shape of the whole. Not alone.** With sizes there are shapes that give way much more easily than any with lengths. But the largest single one adds about 1 of the 12 points in 13105. How soft a shape is depends on the unit for sizes, so I make no more of it.

## 4. All of the difference is at the source

> **Halve the wave number, and every error falls by four. For very long waves nothing is left of any of the 48, under any of the four rows: the worst is 0.014%.**

An answer that far away goes as one over the wave number squared, with an error that is the same at every wave number: that is matter touching itself where it sits. It is not something that travels. So the five misses are real for the question that was asked, and they stay misses. They do not speak against Einstein's law at a distance.

That also explains the second finding. Two rules differ by small pieces, each in one cell, and each reads nothing on true shapes. A piece in a flat cell is large. When the same rule pushes and reads, it meets itself. When two rules are used, it meets only the other rule, which does not have it.

*What a kind of matter may and may not do.* For one kind the push and the reading have to be the same rule. Otherwise what A does to B would not be what B does to A. So 0.149% is not a better theory. It is what is left when self-contact is left out.

## 5. A test: a ripple from far away

**Sections 1 to 5 were frozen and pushed before the test was run.** [Test](free_ripple.py)

If the difference sits only at the source, then all kinds of matter have to read a ripple alike that comes from far away. Such a ripple belongs to no source. It exists only at one speed, and that speed was [not tested yet](LAW_OF_STEPS.md#8-the-score-of-the-second-test). So this time one direction is **time.** A push moves at less than the speed of light, and the answer grows without limit as it gets close to the speed of a free ripple. That gives two numbers: the speed, and how strongly this matter reads the ripple. **Einstein's law is 1 for both.**

*Spacetimes.* 12 fresh ones, 10 to 21 places without order, repeated. Directions of space and time at random. Two ripples each, at wave numbers 0.2, 0.1 and 0.05. *Four rows,* as in section 2. *Control:* steps that do not all count alike.

| | |
|---|---|
| **The speed of light** | Off by less than 0.1% at 0.05 in all four rows, on every spacetime, and falling by more than 3 when the wave number is halved |
| **They read it alike** | The same for the strength, with 1% |
| Not | Off by more than 1% (speed) or 5% (strength) |
| Not decided | Between |
| Nothing is said | The control is off by less than 1% in speed, or an equation is not solved |

*Expected,* from three pilots: speed off by less than 0.01%, strength by less than 0.1%, both falling by four. The control was off by 6 to 25%. *It can say no.* A flat cell could spoil the strength. One minute.

*Everything below was written after the score.*

## 6. The score

[Raw score](free_ripple.json). **The speed of light. And they read it alike.** All four rows, all 12 spacetimes, and the control fails by 21%.

| At wave number 0.05, off from Einstein's 1 | Speed: middle | worst of 12 | Strength: middle | worst of 12 |
|---|---:|---:|---:|---:|
| Joint rule | 0.003% | 0.094% | 0.03% | 0.72% |
| Each cell for itself | 0.003% | 0.094% | 0.01% | 0.44% |
| Push by the first, read by the second | 0.003% | 0.094% | 0.02% | 0.62% |
| Lengths given | 0.001% | 0.003% | 0.006% | 0.02% |

Every one of these falls by 3.6 to 4 when the wave number is halved. So very long ripples run at the speed of light, there are two of them, and every matter tried here reads them with the full strength.

**It was closer than I expected.** I had said below 0.01% and 0.1%. The middle spacetime is well inside that. The worst one is ten times outside, and it came close to the limits of 0.1% and 1%. With other spacetimes the test could have ended as not decided.

*Two things to keep in mind.* The ripple also grows or fades a little on its way, by up to 0.09% in the worst case, because a random cut is not the same when time is turned round. That falls in the same way. And ripples in a world of sizes are up to thirty times further off than with lengths. So short ripples feel that the shapes on two sides of a contact need not agree.

## 7. What this says

1. **Two kinds of matter agree about gravity at a distance.** They differ only in how each touches itself. That is what Einstein's principle of equivalence asks for, here for two rules and for long waves.
2. **One uncertain point of [the law of the steps](LAW_OF_STEPS.md) is closed.** There I had only argued that ripples run at the speed of light.
3. **The rule for matter is still put in.** What is left of it is what happens inside a cell or two around a source.
4. **It may be the wrong question to ask for the right rule.** Here matter is something with a rule for reading lengths. In [our picture](FROM_THE_BETWEEN.md) it is a place where contacts do not balance. Such a place pushes on contacts by itself, and no rule for lengths has to be chosen. What it does under this law is not worked out yet, and that is what I would do next. *[Done the same day](LUMPS.md): it pulls as a mass does, with no rule for lengths.*

It is Einstein's gravity again and predicts nothing new. No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
