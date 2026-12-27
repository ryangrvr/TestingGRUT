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
