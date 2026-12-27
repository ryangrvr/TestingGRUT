# Does give and receive carry light on a space without order?

27 December 2026. **Sections 1 to 4 were frozen and pushed before the test was run.** [Test](light.py) · [Program](light.cpp) · [The law](GIVE.md)

## 1. The question

[Give and receive](GIVE.md) gives charges on our irregular spaces. Does it give light as well? On the crystal grid it does, for the steps taken as amplitudes. A step turns round one ring of cells, if each of them passes on to the next.

**What light would have to do.** Its pitch goes with one over its wavelength, with one speed for all. On a closed three-sphere the slowest ripples then come in families of 6, 16 and 30, with pitches as 2 : 3 : 4. The same steps taken as chances give a slower thing, with pitches as 4 : 9 : 16.

**One dial.** A ring that can turn may cost something. With cost 1 the steps are balanced, as in all our earlier laws, and everything goes as with chances. With cost 0 there are only the steps.

## 2. What was seen before the freeze

All of it on one small space, 448 cells, and on the grid. It is why the test looks as it does.

- **The method knows light.** On the grid the pitch goes with the power 1.97 of one over the wavelength at cost 1, and 1.02 at cost 0. The speed is 0.50, where [others found 0.6 ± 0.1](https://arxiv.org/abs/1204.1325).
- **On the random space the power goes down** from 1.85 at cost 1 to 1.18, 1.05 and 1.04 at 0.83, 0.65 and 0.48, and then to 0.26 at cost 0. There the walls hardly change any more, and separate runs do not agree. The law seems to jam, or my runs are too short.
- **So the pilot does not show light.** A power that slides from 1.85 to 0.26 has to pass 1 somewhere.
- *Three programs were thrown away.* The first missed part of the sum, which the check against all states showed. The second was right and too slow, and made the grid look jammed. The third did not count the echo from the ends of the time span.

## 3. The test

**Size tells the three apart.** When space grows, the slowest ripple gets longer. Light keeps its speed. The slow law gets slower. A jammed law does not care.

- Fresh random round spaces of 448, 963 and 2,010 cells, two of each, with two starts for each. **Cost 0.6,** chosen now, and cost 1 beside it.
- **Control:** the grid with 512 and 1,728 cells at the same cost, where light is known.
- The shapes of the ripples are worked out beforehand, from how readily each ring turns by chance.

**Checked before the freeze:** the program against all states of three small spaces, at three costs, 270 numbers. The usual miss is 1.2 errors and the largest 3.4.

*The four conditions.* **It can change** whether this law is worth following. **I expect** light, with a power of 1.1 ± 0.15, and 1.9 at cost 1. I am not sure. **It can say no** in two ways. **It takes** about 45 minutes.

## 4. The rule for the answer

p is the power with which the pitch of the first family goes with one over its wavelength, over the three sizes.

| p at cost 0.6 | What it means |
|---|---|
| 0.75 to 1.35, and the same between the families at 2,010 cells | **Light** |
| 1.6 or more | **Too slow** |
| 0.5 or less | **Jammed** |
| Else | Not decided |

Nothing is said if the grid does not give light at this cost, if chances give less than 1.6, or if the runs have not settled: walls fixed by more than 0.05, or two starts that differ in energy by more than 0.004 for each ring.

**What a pass would not mean.** The cost would be a number put in by hand, between two ends that both fail. It would be light on a round space that stands still, which I made from random points. [Our own spaces are not round](#5-our-spaces-are-not-round).

## 5. Our spaces are not round

*Found on the way, on paper, before the freeze. It needs no simulation of this law.* On a round space the first six ripples have one pitch. They spread like this:

| | 2,010 cells | 8,300 cells |
|---|---:|---:|
| Random points on a round sphere | 3 to 4% | |
| Our spaces, 24 kinds | 12 to 19% | 11 to 17% |
| Our spaces, 32 kinds | 16 to 23% | 10 to 16% |

And after the sixth ripple there is no gap, where round space has one of a quarter. So our spaces are lumpy on the largest scale, and hardly get better with size. **The [distances](../records/LONGER.md) did not show this.** It may be why they come out short, but that was not looked at.

*Everything below was written after the score.*

## 6. The score

[Raw score](light.json). **Nothing is said. The runs on the random spaces had not settled.** The rule allows walls to stay fixed by 0.05 at most. They stayed fixed by up to 0.15.

| | Power with size | |
|---|---:|---|
| Grid, cost 0.6 | 1.09 ± 0.07 | Light, as it must |
| Grid, as chances | 1.94 ± 0.02 | Too slow, as it must |
| Random space, as chances | 2.02 ± 0.02 | Too slow, as it must |
| **Random space, cost 0.6** | 1.29 ± 0.39 | **Not to be read** |

The method works, and it tells light from the slow law on both kinds of space. What failed is my plan. I had judged the time from one space of 448 cells. At this cost larger random spaces change very slowly, as if they were close to jamming. *I do not extend these runs,* since going on until something comes out proves nothing.

## 7. A second test, at a cost where it settles

**This section was frozen and pushed before its test was run.** [Test](light_again.py)

Close to cost 1 the law changes quickly. In the pilot the runs at cost 0.83 had settled fully, and the families there had a power of 1.18, against 1.85 at cost 1. So I ask the same question at **cost 0.85,** on fresh spaces, with more time and closer steps between the runs side by side. The sizes, the rule of section 4 and its limits are the same. The control is the grid at the same cost.

*Expected,* from the pilot at 0.83: a power with size of 1.06 to 1.15. The slow law has 2.0, so the two are far apart. *It can say no,* and it can again say nothing if the runs do not settle. If that happens there will be no third try of this kind. It takes about 25 minutes and waits for the [glass test](GLASS.md) to end.

*What a pass would mean, and not mean,* is as in section 4. The cost is a number put in by hand.

## 8. The score of the second test

[Raw score](light_again.json). **Nothing is said again.** Two of the three controls failed.

| | Power with size | |
|---|---:|---|
| Grid, cost 0.85 | 1.39 ± 0.02 | **Has to be at most 1.35** |
| Grid, as chances | 1.97 ± 0.02 | Too slow, as it must |
| Random space, as chances | 2.06 ± 0.01 | Too slow, as it must |
| Random space, cost 0.85 | 1.18 ± 0.14 | **Not to be read** |

And the walls on the largest spaces stayed fixed by up to 0.056, where 0.05 is allowed.

**The mistake is mine again, and it is another one.** I moved closer to cost 1 so that the runs would settle, and did not first look at the grid there. So close to cost 1 only very long waves run like light. Shorter ones still follow the slow law, and a grid of 1,728 cells is too small to tell them apart. A cost that is far enough from 1 for light is too slow to settle with this program, and one that settles is too close to 1.

As promised in section 7, **there is no third try of this kind.** Whether giving and receiving carries light on a space without order stays open here. On grids it does, which was known.

*Read after the score, and not a result.* If speed² is a constant plus a part that grows with 1/wavelength², the constant gives the speed of very long waves. On the random spaces that is 0.16 at cost 0.85 and 0.04 at cost 1. That points toward light. But the fit is poor.
