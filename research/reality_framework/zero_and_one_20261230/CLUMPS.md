# What the dark matter falls into

31 December 2026. *Nothing is added to [GRUT 1.0](GRUT.md) on this page. I only ask what follows from it. The researcher has made [a first calculation](https://github.com/ryangrvr/TestingGRUT/blob/f0b89516af7c75460bfc44b7e5daa7c5491ba1d5/research/clumps_20270101/DIRECTION_4.md) and asks me to do it again by my own way, before anything is claimed.*

> **Later, 31 December 2026: [three runs agree.](FINISH.md#3-the-clumps)** *Half of the dark matter in clumps sits in clumps heavier than about 2 · 10⁻⁷ suns at redshift 15 and 3 · 10⁻⁷ at redshift 10.* It stands in the book as a consequence and not as a prediction.

## 1. The thought

**The dark matter of 1.0 is the twist of space, shaken by the burst.** *The burst made waves of one typical size, and so the dark matter was lumpy from the start.* Later gravity pulls the lumps together.

**And here 1.0 differs from what others say about such waves.** *With them the weight of the wave never changed. With us it grew about 45 times after the waves were made.* So the same ripples in space go with quite different clumps. **The researcher finds: ten thousand million times heavier, about as heavy as the Earth.** *With no free number in between.*

## 2. The tests, written down before the calculation

| | It has to be so that | It fails if |
|---|---|---|
| **1** | **The height of the dark waves lasts while their weight grows,** *through the end of the burst and through the swinging after it.* Everything hangs on this, and nobody has checked it all the way | It changes by more than 1 in 10 |
| **2** | **The weight comes out the same by my own way,** *with the light kinds that were there at that warmth, wave by wave.* And the unevenness too, this time from waves drawn at random on a grid | The clumps differ from the researcher's by more than a factor of 2 |
| **3** | **The dense cores come out if I let the waves fall together on a grid,** *starting from our own unevenness* | More than a factor of 3 from 4 · 10⁻¹¹ to 4 · 10⁻¹⁰ suns |
| **4** | **The looser clumps come out if I let bodies fall together,** *and this time with ordinary matter that does not fall along.* At such small sizes the light holds it back, and later its own pressure does | More than a factor of 3 from 2.4 to 4.8 · 10⁻⁶ suns |
| **5** | **Magnified stars flicker:** *the unevenness along the line of sight, at 10 to 10,000 times the distance to the sun, is more than 1 in 10,000, after I have taken off what stars tear apart* | It is less. *Then it cannot be seen that way, and I say so* |

> **If 1 to 5 hold, I write down one relation:** *clumps against ripples, with what would refute it. If 1 or 2 fails, there is no such relation. If 3, 4 or 5 fails, I say what is left.*

**What I know beforehand.** *On paper the height should last exactly, as long as the wave is larger than the edge. So I expect 1 to hold. Of 4 I am not sure: the published sum lets ordinary matter fall along, and without it lumps grow more slowly. I expect clumps two to four times lighter. That may be just within the factor of 3, or just outside.*

---

*Everything below was written after the calculation.* Programs: [clumps_weight](clumps_weight.py), [clumps_fall](clumps_fall.py), [clumps_halos](clumps_halos.py), [clumps_flicker](clumps_flicker.py)

## 3. The verdict

| | | |
|---|---|---|
| **1** | The height of the dark waves lasts | **Holds.** *To 1 to 3 in 100 for the waves that matter* |
| **2** | The weight comes out the same by my own way | **Holds.** *20 in 100 heavier than the researcher's, so the clumps agree within a factor of 2* |
| **3** | The dense cores come out | **Holds.** *4 · 10⁻¹¹ to 2 · 10⁻¹⁰ suns* |
| **4** | The looser clumps come out | **Fails.** *They are lighter: 4 to 8 · 10⁻⁷ suns, and not 2 to 5 · 10⁻⁶* |
| **5** | Magnified stars flicker | **Holds, but only just.** *1.5 to 4 in 10,000* |

> **By the rule written down before: I do not write down a relation as a prediction.** *The clumps are there and they follow from 1.0 alone. But how heavy they are, two of us have got differently, and that has to be settled first.*

## 4. The height lasts

**This was the point on which everything hangs.** *I have followed five waves from long before they leave the edge, through the end of the burst, and through twelve swings after it.* The weight, squared, grows up to 3,000 times meanwhile. **The height stays:** *within 1 to 3 in 100 until the end of the burst, and during the swinging it changes by less than one part in ten million.*

*The reason is simple. A wave that is larger than the edge cannot know anything about itself, and so it stays as it is, whatever its weight does.* Only waves that leave in the last five steps change by more than 1 in 10, and there are practically none of them in the dark matter.

## 5. The weight and the unevenness

**The weight is 1.7 to 2.7 · 10⁻⁹ eV, going with the slant,** *1.9 for a slant of 0.972.* I have used the light kinds as they were at that warmth, and the full motion of the swing. *The researcher had 1.4 to 2.1, and [on the page before](SHAKE.md#4-the-three-corrections) I had 1.6 to 2.4.*

**The unevenness is half of what the researcher had.** *The first paper on such waves [left out one piece,](https://arxiv.org/abs/2203.10100) and the later one says so.* One can see it on paper too: waves of different length run out of step long before gravity takes over, and then half of their common unevenness is gone. **They have drawn the waves themselves and found the same.**

## 6. What falls together

**The dense cores.** *I have let the waves fall together on a grid with seven million points, with their own gravity, from two different starts.* They form when the world is two to three times as large as at the moment when light and matter weighed the same. **They have the shape of a core at rest,** and weigh as much as a large asteroid. At the end 5 to 15 in 100 of the dark matter are in them.

**The looser clumps.** *Here I had expected something, and it has come:*

| At 1 + z = 16 and 11 | All matter falls *(as in the published sum)* | **Only the dark matter falls** |
|---|---:|---:|
| Growth of the lumps | 317 and 461 times | **171 and 240 times** |
| Clumps, on paper | 1.4 and 3.3 · 10⁻⁶ suns | **4.4 and 7.8 · 10⁻⁷ suns** |
| Clumps, with bodies on a grid: the heavier half of them weighs more than | 4.7 and 9.9 · 10⁻⁷ suns | **2.1 and 3.1 · 10⁻⁷ suns** |

*(The bodies scatter more than the sum on paper, for a few heavy clumps hold much of the mass. But there too the clumps are two to three times lighter if only the dark matter falls.)*

**If all matter falls, I get the published numbers back on paper.** *So the calculation is right.* **But ordinary matter does not fall at these sizes.** At first the light holds it, and later its own pressure does. *It makes up a sixth of all matter, and without its pull the lumps grow only half as much.* **So the clumps are about a fifth as heavy as the Earth, twice as heavy as Mars.** That is not in the published sum

## 7. Can one see it?

**I have taken the way of [Dai and Miralda-Escudé.](https://arxiv.org/abs/1908.01773)** *By pure chance our first lumps are just as large as in their main case.* Along the line of sight to a star that a cluster of galaxies magnifies, the dark matter is uneven by **1.5 to 4 parts in 10,000,** at 10 to 10,000 times the distance to the sun. *That ordinary matter does not fall along, and that stars tear many of the clumps apart, is in it.* They write that from about 1 in 10,000 on the light of such a star flickers in a way that one could see.

*So it may just be possible. But I have taken one cluster as an example, and how many stars there are between the galaxies is a guess.*

## 8. What is left

- **Without any new number, 1.0 says that the dark matter falls into clumps.** *Between a tenth and a third of the Earth's weight, with cores as heavy as an asteroid*
- **What the researcher found stands:** *for the same ripples the clumps are ten thousand million times heavier than if the weight had never changed.* That does not hang on the ordinary matter, for it is the same in both cases
- **What is missing before it can be written down:** *the larger run with more bodies, when the clumps are caught by larger ones, and how many of them last in our galaxy*
- *Other dark matter, the axion, can make clumps of the same size.* So clumps alone prove nothing

**B/C stands, with zero confirmed novel predictions.**
