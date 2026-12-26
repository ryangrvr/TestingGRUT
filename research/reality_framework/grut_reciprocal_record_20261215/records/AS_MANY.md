# As many kinds as possible

26 December 2026. **Sections 1 to 4 were frozen and pushed before the run.** [Test](as_many.py) · [The page before](LONGER.md)

## 1. The question

With 24 kinds of thing held at places and at cells, distances grow as in ordinary space. With 32 they fall slowly behind, and with 16 they run ahead. Nothing sets the number, so it is [put in by hand](LONGER.md#6-can-counting-set-the-number-by-itself). One version has no number in it: as many kinds as possible. Does space then come to rest at something, and is it ordinary?

## 2. On paper

Let f be the number of ways to lay the ties of one kind in a given space. With K kinds that space counts fᴷ.

- **Without end,** only the spaces with the most ways are left. That version is well defined, and it has no number of kinds.
- **On the way there nothing turns round by itself.** The mean of log f can only go up with K, because its slope is the variance of log f. So every further kind pulls towards the same spaces.
- **What this does to distance is not fixed by that.** If the spaces with more ways are the shorter ones, more kinds make space shorter, until the best spaces are reached.

**A rough forecast.** I take the distance below ordinary space to go as a + b/K and fix a and b by 24 and 32 kinds. At 4,144 cells that gives −19.6 points for 48 kinds, −23.5 for 96 and −27 without end. At 2,010 cells it gives −14, −17 and −19. Space would then fall behind the faster the more kinds there are.

## 3. The test

48 and 96 kinds, at 2,010 and 4,144 cells, from a crumpled and from a stretched beginning. The program, the number of sweeps and the readings are those of [the first test](BOTH_HOLD.md). The seeds are new.

*The four conditions.* **It can change** whether this line has any version without a number put in. **I expect** a gap of about 4 points between 48 and 96 kinds at 4,144 cells, with an error of about 1. **It can say no** either way: levelling off would speak against my forecast. **It takes** about half an hour.

*Seen before the freeze:* only how fast the program runs with 48 and 96 kinds. No distance was read.

## 4. The rule for the answer

The two beginnings must meet, within 4 points of distance and 1 of crowd, at both sizes and for both numbers of kinds. If not, "not decided". Then at 4,144 cells, with the two beginnings averaged:

| 96 kinds against 48 | What it means |
|---|---|
| Within 2 points | **It levels off.** Many kinds all give the same space, and the number no longer matters. Then its growth with size is worth a test |
| More than 2 points shorter | **It falls further behind.** There is no version without a number that keeps ordinary distances. This line is then closed as a way to do without an input |
| More than 2 points longer | **It turns back.** The number matters there too. Nothing is claimed |

*Sections 1 to 4 end here and are unchanged.*

## 5. A second forecast, written while the run was going

26 December 2026. **Written and pushed before any distance was read.** The rule in section 4 stays as it is. I read the literature while waiting, and it speaks against my forecast.

- **What we count has a name.** The ways to lay the ties of one kind are the partition function of a [field theory](https://arxiv.org/abs/cond-mat/0403271). Without ends it is the determinant of the Laplacian, which is what a matter field gives. So K kinds are K matter fields living on space, and one of them has been [put on random spaces like ours](https://arxiv.org/abs/hep-lat/0002015) before.
- **In two dimensions the answer for many kinds is known.** One kind has central charge −2. When the charge goes to minus infinity, [the wobble of geometry disappears](https://arxiv.org/abs/1209.6031) and space becomes smooth.
- **In three dimensions the round sphere is a candidate.** It is [a local maximum](https://arxiv.org/abs/math/0103239) of the determinant among smooth spaces. Many kinds favour the largest determinant.

**So the smooth forecast is a round sphere.** How far apart are its cells? I built round spheres [as evenly as I could](even.py). At 4,144 cells they lie 0.6 to 0.9 points above ordinary space, and at 2,010 cells 0.2 to 0.4.

| 96 kinds, points above or below ordinary | 2,010 | 4,144 |
|---|---:|---:|
| My forecast of section 2 | −17 | −23.5 |
| Smooth and round | about 0 | about +1 |

The two are far apart, so the run tells them apart. *What speaks against the smooth one:* 24 and 32 kinds lie 12 and 16 points below, and they moved away from zero and not towards it. The number of places for each cell is held at the value of random spaces, and an evenly built sphere wants more. And that the round sphere is best among smooth spaces does not say that a smooth space is best among all.

## 6. One run did not end, and what I do about it

26 December 2026, **written and pushed before any distance was read.** Seven of the eight runs ended. The eighth, 96 kinds at 4,144 cells from a crumpled beginning, stood still for an hour. I started an exact copy, with the same seed, that writes each reading to disk. It stopped at the same place.

- **Why.** A reading counts only if the number of cells is within 1% of 4,144. In this run it went down slowly, from 4,150 to 4,103, and then below the limit, where it stayed. With 96 kinds space changes so little that the number does not come back soon.
- **What is done.** I take the 29 readings it had made of the 30. Nothing else changes. The missing reading is missing because of a count of cells, and not because of a distance.
- **What it warns of.** With 48 kinds the number of cells goes up and down freely. With 96 it creeps. So 96 kinds may be too stiff to forget how they began. The rule of section 4 asks for that: the two beginnings have to meet.

*Everything below was written after the score.*

## 7. The score

[Raw score](as_many.json). **Not decided. With 96 kinds the two beginnings did not meet.** The limit was 4 points.

| | 2,010 cells | 4,144 cells |
|---|---:|---:|
| 48 kinds, from crumpled and from stretched | 231.1, 231.2 | 249.0, 249.5 |
| 96 kinds, from crumpled and from stretched | 226.2, 239.2 | 243.8, 262.1 |
| **96 kinds, apart** | **12.9** | **18.3** |
| Ordinary space | 247.5 | 270.5 |

96 kinds make space too stiff to forget how it began, in the time given. The averages of 96 mean nothing for that reason, and the gap to 48 in the raw score is not to be read.

## 8. What the 48 kinds say

*Read after the score.* With 48 kinds the two beginnings met within half a point, at both sizes. This is how many points space then lies below ordinary space:

| Kinds | 2,010 cells | 4,144 cells | Lost from the smaller to the larger |
|---|---:|---:|---:|
| 24 | 9.1 | 11.8 | 2.7 |
| 32 | 11.6 | 15.7 | 4.1 |
| **48** | **16.3** | **21.3** | **5.0** |
| 48, my forecast of section 2 | 14 | 19.6 | |

- **Up to 48 kinds, more kinds make space shorter, and by a little more than I had forecast.** Space also falls behind faster with size.
- **Nothing turns towards the smooth, round space of section 5.** If that comes at all, it comes beyond 48. What holds in two dimensions does not show here.
- From 6 to 12 steps the number of cells already grows 8.3 times at 4,144 cells. In flat space it is 8, and in these spaces it still rises with size.

## 9. What this says

1. **By the rule the version without a number is neither found nor closed.** More time would be needed for 96 kinds, and more for more kinds. That has no end, so I do not propose it.
2. **For every number of kinds that settles, the number matters.** From 16 to 48 the distance only goes down. 24 is where it crosses ordinary growth, and not the beginning of a range where the number stops to matter.
3. **I had said that this is the last repair on this line, and it is.** Space from counting ties at places and cells is set aside, with a number put in by hand. It is not closed.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
