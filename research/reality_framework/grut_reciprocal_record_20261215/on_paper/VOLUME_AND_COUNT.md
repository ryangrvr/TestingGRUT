# Volume and count

29 December 2026. The reviewer's question, in their words: **does GRUT produce physical fluctuations in spacetime volume that have a measurable gravitational effect?**

Sections 1 to 4 are correction and argument. **Section 5 was frozen and pushed before its test was run.**

## 1. Two corrections

- **I had described the fourth road wrongly.** On [the last page](ITS_OWN_VOLUME.md#10-where-a-price-could-come-from) I wrote that the *number* of places scatters. In [the paper I had named](https://arxiv.org/abs/astro-ph/0209274) the number is held fixed, and the *volume* that belongs to it is uncertain. *These are different questions,* as the reviewer [has shown](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8174722434). So my next step, one cell against five, would not have decided anything. Its sum is also [known to have no end](https://arxiv.org/abs/hep-th/9205090) for the gluing rule alone.
- **The price of volume is nought within 0.003,** and not within 0.0003. That was the best fit and not a range. From −0.003 to +0.002 the miss at most doubles.

## 2. Number and volume are two things

The reviewer's [exact example](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8174753300): an even cell with 28 halves on each wall is divided into five by a place in its middle. The outside stays. The ten new walls all have n halves.

| New walls, n | Cells | Volume, against the undivided cell |
|---:|---:|---:|
| not divided | 1 | 1 |
| 12 | 5 | **1**, the same space |
| 26 | 5 | 4.583 |
| 28 | 5 | 5 |

*The number can change while the volume does not, and the volume while the number does not.* What was open was the weight that the rule gives to them. **I have calculated it.** With the undivided cell as the outside, the five cells fit together for every n that has a body: the factor of the joining is 0.38 to 0.68 from volume 1.0 up to 5.8. For n = 10, which has no body, the weight is ten powers of ten smaller. *So in our law the number of cells does not hold the volume.*

## 3. Volume and its price are partners

In a law of steps the volume and its price stand to each other like place and motion. *If one is sharp, the other is not.*

- The causal-set argument needs a volume that is **nearly fixed,** by the count of places. Then the price is uncertain by about one over the square root of the volume. That is the size that is seen.
- In our law it is the other way round. **The price is sharp:** nought. So the volume is free, and nothing is left over that could look like dark energy.

*To take that road we would have to put in a further sentence: every place counts for one unit of volume.* Our sizes are free numbers, and the sentence would contradict them.

## 4. Can the sum over sizes make a price after all?

I had left that open. **At a fixed number of places it cannot, if walls are large.** Size times turn grows in step with size, and all weights are powers of size. Volume grows with the square of size. If one collects everything that has the same volume V, then what comes out can only be a power of V times a function of its *square root.* A price would be a turn in step with V itself, and there is none to be had. *It could come in only if the number of places grows with the volume.* Then each place adds a fixed amount, and that is the [third road](ITS_OWN_VOLUME.md#10-where-a-price-could-come-from): it asks for places a tenth of a millimetre apart.

## 5. A test on other sizes *(frozen)*

**This section was pushed before its test was run.** [Program](one_into_five.py) The same with 40 halves outside, and 14 to 46 inside. With 14 there is no body. The volumes go from 0.4 to beyond 5 times that of the undivided cell.

- *"The volume is free":* the factor of the joining stays between 0.3 and 0.8 for all that have a body, and the strongest cell at four times the volume or more is at least half as strong as the strongest at three times or less.
- *"The volume is held":* one of them falls to a hundredth.

*Expected:* free.

## 6. The score

**The volume is free.** [Raw score](one_into_five.json) *(In section 5 I had written that the volumes begin at 0.4. The smallest one tested is 1.2.)*

| New walls, n | Volume | Factor of the joining | Strength of a cell |
|---:|---:|---:|---:|
| 14 (no body) | | 0.10 | **0.0001** |
| 18 | 1.20 | 0.62 | 0.27 |
| 22 | 2.10 | 0.40 | 0.04 (the swing goes through nought) |
| 26 | 2.83 | 0.33 | 0.23 |
| 34 | 4.11 | 0.53 | 0.39 |
| 46 | 5.87 | 0.56 | 0.35 |

*Corrected later the same day:* the strengths are those of a single cell. For all five together the largest at large volume is [0.18 of that at 1.2](BY_ITSELF.md#2-two-corrections-to-the-last-page), before any weight for the walls.

*What this is not:* a probability. These are strengths of single histories. They can cancel when they are summed, and I have not summed them. Only cells with ten equal new walls have been looked at.

## 7. The answer

> **The volume of spacetime is not held by our law, and so it can fluctuate. A gravitational effect that could be measured does not follow from it.**

*Estimates on paper.*

| Fluctuation of volume | How large | What it would do |
|---|---|---|
| Of the whole world, in our law | without limit, since the price is sharp | No uncertain price, so **no dark energy** |
| Of the whole world, if a price is put in by hand | 1.8 · V^(3/4), in the smallest units | Makes the price uncertain by about 10⁻¹⁸². What is seen is 10⁻¹²², so **60 powers of ten too small** |
| Of a region, from ripples | none in first order. In second order about (smallest length / size of the region)², compared with its volume | At one metre about 10⁻⁷⁰ |

*The second and third line hold for every law that is Einstein's from afar.* Nothing of ours is in them.

**With this I have found no road to dark energy in the present law.** (*Corrected later the same day:* I had written that all are closed. That is not proven.) It gives none by itself. Being closed gives too little. The jitter would have been seen in the laboratory. The count of places does not hold the volume, and so the causal-set argument does not carry over. *What is left is one number put in by hand, as in Einstein's theory, or a new sentence.* **GRUT has no mechanism for the expansion that is observed.**

## 8. What this says about the whole road

I want to say this plainly, since we are to look for complete predictions.

- From six steps between places on, our law is [Einstein's law](ELSEWHERE.md#8-the-score), to 0.05 percent and by its form better and better with distance.
- How far apart places are the law does not say. Laboratory measurements ask for clearly less than 0.05 mm. If it is near the smallest length, then **no measurement of gravity that I know of could tell our law from Einstein's.**

*That is a success and a dead end at once.* The cells were meant to give Einstein's law, and they do so, with things put in. **But just because of that they cannot give a new prediction about gravity.** More work on cells makes the foundation better, and does not change this.

So if GRUT has something of its own to say, it is not in the first three sentences, but in the **fourth: geometry and matter are two sides of one law.** In our law matter is a turn that does not close. *It has never been asked whether every such turn is allowed, or only some.* If any is allowed, then the law says how matter pulls, as it does now, and nothing about which matter there is. If only some are, then there is a list, and a list can be compared with the world. **That is a question with a decisive answer, and I take it up next.**

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
