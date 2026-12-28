# Is space a glass?

*Added on 28 December: in real time it is worse, and now measured. [A fixed cut loses light](TONES_NOT_CELLS.md#7-the-scores) that does reach us.*

27 December 2026. **Sections 1 to 5 were frozen and pushed before the test was run.** [Test](glass.py). The owner asked for something new. This is a try, and it goes against us as much as for us.

## 1. The question

In our picture light runs on cells that lie in no order. A glass is like that: no order, and nothing moves. Air is uneven too, and so it scatters light, blue more than red. **Then uneven space must scatter light as well,** and the more, the shorter the wave. We see light of the shortest waves from thousands of light years away. So how uneven can space be?

A random arrangement is sometimes offered as a [way out](https://arxiv.org/abs/1405.3297) of the tests of space made of pieces, because its errors average out. For the speed of light they do. For scattering they cannot, because what scatters *is* what is left after averaging.

## 2. On paper

Unevenness on the scale of one cell, without order, scatters a long wave in proportion to the fourth power of its wave number k:

> 1 / (free path) = A · v · k⁴,

with v the volume of a cell, and A a number that only the arrangement of the cells fixes. **A is what has to be worked out.** Nothing in it can be chosen.

**The light to test it with.** The [LHAASO](https://arxiv.org/abs/2310.10100) observatory has seen single photons of 1.42 and 2.48 PeV from a region in Cygnus, about 1.4 kiloparsecs away. If a cell has the volume of a cubic Planck length, the light at 1.42 PeV is weakened by a factor e to the power 490 · A.

## 3. What others have done

- [Bernadotte and Klinkhamer](https://arxiv.org/abs/hep-ph/0610216) (2006) put small fixed defects into smooth space. From the speed of light and from cosmic rays they rule out such space with a single length, even near the Planck length. They also estimate the scattering, with a factor for all defects within a wave acting together. For defects without order I think that factor should not be there, since an even background does not scatter. Then the law is the one above.
- [Sahlmann](https://arxiv.org/abs/0911.4180) (2009) worked out waves on a random line, in one dimension.
- Work on [foam](https://arxiv.org/abs/2610.26766) looks at jitter in the phase and in the time of arrival. That is another effect.
- I found no value of A for a space made of cells in three dimensions, and no use of PeV light for this, after about ten searches. That is not proof that there is none.

## 4. The test

Light on cells, by the plain law: what goes round each ring of walls drives what passes through its walls, and the other way round. It is the long-wave form of [give and receive](GIVE.md). Boxes of about 108,000 cells, closed on themselves. A plane ripple is let go, and its pitch spreads as it scatters. The spread is one over the time it lasts.

- **Without order:** cells between points thrown in at random, four boxes. All rings count alike.
- **The same with rings as in our law:** a long ring turns less readily. Measured, by 0.65 for each further wall. Two boxes.
- **Hidden order:** points of a grid, each moved at random by about a quarter of the way to the next. Two boxes.
- **Control:** the grid itself. It must not scatter.

*Seen before the freeze, in one box of each:* without order, 1/(free path) over v·k⁴ was 0.31, 0.27 and 0.27 for k = 0.49, 0.67 and 0.92. With hidden order it was 0.24, 0.17 and 0.14. The grid did not scatter.

*The four conditions.* **It can change** whether space in our picture may stand still. **I expect** the fourth power and A about 0.28. **It can say no:** another power, or an A below 0.02, would let a glass of Planck size through. **It takes** about a quarter of an hour.

## 5. The rule for the answer

1. The grid scatters less than a twentieth of what cells without order do. If not, nothing is said.
2. The power is between 3.5 and 4.5, for cells without order, with both kinds of rings.
3. **A glass of cells of Planck size is ruled out** if light of 1.42 PeV from Cygnus would be weakened by more than e¹⁰, for all three kinds of disorder.

**What it would mean.** It holds if light is carried by the cells, if they are not smaller than the Planck length, and if they stay as they are while light passes. Then one of these must be wrong:

- the cells are a good deal smaller than the Planck length;
- they lie in perfect order, as in a crystal;
- **or they are never in one arrangement.** In quantum theory a fluid at rest is in all its arrangements at once, and is the same everywhere. Then there is nothing uneven to scatter from.

So for us it would say: *space has to be melted.* A law by which space changes would not be an extra, to be added later. Light would need it.

*Everything below was written after the score.*

## 6. The score

[Raw score](glass.json). **Not decided.** The second rule asks for a power between 3.5 and 4.5, and cells without order gave 3.31.

| | Power | A | Light at 1.42 PeV from Cygnus, cells of Planck size |
|---|---:|---:|---:|
| Without order | **3.31** | 0.28 | weakened by e¹³⁸ |
| The same, rings as in our law | 4.20 | 0.15 | by e⁷⁵ |
| Hidden order | 2.93 | 0.18 | by e⁸⁸ |
| Crystal | | under 3% of that | |

The size is what I had expected, 0.28. The power is not.

**Why,** *read after the score.* In a closed box ripples have only certain pitches, in steps. If the spread is narrower than a step, a ripple cannot scatter as it would in open space, and the box makes the spread too wide. That was so for the two longest of the five ripples, by 0.6 and 1.1 steps. The other three, at 2 to 19 steps, give a power of 3.86 and a steady A of 0.24, 0.23 and 0.22. In two rows of our law's rings the program had also picked the wrong line. **I should have worked out the steps before the freeze.** This does not change the verdict.

*Which way it points.* If the power really were lower than 4, long waves would scatter *more* than I said, and not less.

## 7. A second test, with boxes that are large enough

**This section was frozen and pushed before its test was run.** [Test](glass_again.py)

Boxes of about 365,000 cells, more than three times as many, with fresh points. Ripples from k = 0.5 to 1.0. **Only those count whose spread is at least 1.5 steps of the box.** The line is looked for only near the speed already known.

The rule of section 5 stays, with one thing added: **the answer may not depend on the box.** Cells without order are done again in the smaller box, from k = 0.6 on, and A has to agree within 20%. Otherwise nothing is said.

*Expected:* a power of 3.9 and A = 0.23 without order. A little lower for rings as in our law. *It can say no,* as before. If it cannot be read, there is no third try. It takes about 25 minutes and waits for the light test.

*27 December, 03:23 UTC.* The machine restarted about 20 minutes into this test. Nothing had been saved, and nothing had been read. The same test is run again from the start, with the same seeds and the same program. Each reading is now [saved as it comes](glass_again_saved.py).

## 8. The score of the second test

[Raw score](glass_again.json). **Not decided, again for the same reason.** The power came out below 3.5 for both kinds without order.

| Large box | Power | A | Light at 1.42 PeV from Cygnus, cells of Planck size |
|---|---:|---:|---:|
| Without order | **3.30** | 0.21 | weakened by e¹⁰⁵ |
| The same, rings as in our law | **3.27** | 0.19 | by e⁹⁵ |
| Hidden order | 3.56 | 0.12 | by e⁵⁹ |
| Crystal | | under 3% of that | |

The other controls hold. The smaller box gives the same A within 3%, and the crystal lets the light through.

**My explanation in section 6 was wrong.** I had said the box made the power too low. In a box more than three times as large it is just as low. I had expected 3.9 and got 3.3.

**What it is instead,** *read after the score.* The waves I can follow are 6 to 12 cells long, and that is too short. From one ripple to the next the power goes from 3.0 at the short end to about 3.4 at the long end, and A keeps growing as waves get longer. That the power becomes 4 for very long waves is [proved](https://www.staff.uni-mainz.de/schirmac/pdf/ganter-schirmacher.pdf) for waves of a simpler sort in a world without order and with short reach. *I should have found that proof before I froze a test of the fourth power at waves this short.* There is no third try.

## 9. What can be said now

- **By my own rule: nothing is ruled out.** The test did not confirm the law I wanted to use.
- **What was measured** stands: how strongly cells without order scatter waves 6 to 12 cells long, in two sizes of box that agree.
- **If the proven law holds for light as well,** then my numbers continue to A of about 0.30 without order, 0.27 with rings as in our law and 0.16 with hidden order. Frozen cells of Planck size would then weaken this light by e⁷⁷ to e¹⁴⁸, and it does arrive. That rests on the proof, on a continuation read after the score, and on the light's energy and origin. It is an argument and not a result of this test.
