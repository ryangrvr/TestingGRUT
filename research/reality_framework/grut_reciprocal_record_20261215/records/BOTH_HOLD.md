# When cells hold as well

26 December 2026. **Sections 1 to 5 were frozen and pushed before the test was run.** [Test](both.py) · [Sampler](cells.cpp) · [The loose-end law](LOOSE_END.md) · [What ordinary distances need](../on_paper/DISTANCE.md)

## 1. The idea

The loose-end law speaks of neighbours. So far only places held something, and their neighbours are the places they share a link with. But space is made of cells too, and a cell has neighbours across its four walls. **The law says nothing that would leave them out.** So let it hold for both:

> A tie between two neighbours can be made or undone, as long as one of the two has no other tie. **Neighbours are places that share a link, and cells that share a wall.**

As before, every space counts once with every way its ties can lie. Several kinds of thing may be held, each with its own ties. I take the same number of kinds at places and at cells.

## 2. Why both

Trees of places and trees of cells are both most numerous in ordinary space. But each alone goes wrong.
- **Places alone** drive out crowded places, and then space [stretches out like a tree](https://github.com/ryangrvr/TestingGRUT/blob/f97ffc771725b36ba83cdcdcbc5837cb21c38f26/research/reality_framework/grut_reciprocal_record_20261215/pair_tree/ticket.json).
- **Cells alone** make links alike and count against thin necks, but they do not feel a crowded place.

## 3. What the pilot showed

All of this was seen before the freeze, and it is why the test looks as it does.
- **Up to 12 kinds** space is crumpled or stretches.
- **With 16** the growth of space matched ordinary space closely at 2,010 cells. **That was a crossing.** At 4,144 cells it had stretched.
- **With 20, 24 and 32** crumpled, stretched and ordinary beginnings all ended at the same distance at 2,010 cells, within 3 points, with crowds of 26 to 28. Ordinary space has 26.6.
- **With 24** at 4,144 cells it was still so. The number of cells within a fixed distance levelled off as in ordinary space.

So there seems to be a state of ordinary space from about 20 kinds on. **The danger** is that the number needed goes up with size, as 16 suggests.

## 4. The test

24 and 32 kinds at places and at cells, at 2,010, 4,144 and 8,300 cells. The last is twice the largest size seen. Two beginnings, the hardest ones: a crumpled space, and a stretched one. Other seeds than in the pilot.

*The four conditions.* **It can change** the finding that nothing held in space gives ordinary distances. **I expect** both numbers to pass, with a mean distance of 16.3 steps at 8,300 cells for 24 kinds. If the danger is real, 24 stretches there and 32 may not. **It can say no:** with nothing held, two of the three checks must fail, and 16 kinds would have failed the first. **It takes** about 40 minutes.

**What is put in by hand:** the number of kinds; that it is the same for both; and the number of places for each cell, held at that of ordinary space, as in every test of this kind before.

**Checked before the freeze:** the share of time spent in every space of at most 7 sites agrees with exact counting to 0.002, for eight choices of kinds, also with the number of places held fixed.

## 5. The rule for the answer

The two beginnings must meet, within 4 points of distance and 1 of crowd, at all three sizes. If not, that number of kinds is "not decided". Then distances are **ordinary** if all three hold:

1. **Distance gains as in three dimensions.** The gain for each step of N^(1/3) from 4,144 to 8,300 cells is that from 2,010 to 4,144, within 15%.
2. **No crowding at a fixed width.** The number of cells within 8 steps grows, at the last doubling, at most 1.5 times as much as in ordinary space.
3. **No crowded place.** The share of cells at the busiest place falls to 0.6 or less at each doubling, and the mean crowd is at most 30.

**It works** if both 24 and 32 give ordinary distances and nothing held does not.

**What a pass would not mean.** By the older measure, the share of the ordinary pace, 24 kinds stood at about 0.8 in the pilot, because space comes out rounder and more even than a random ordinary one. I report it, but it is not part of the rule. And this is space at one moment. It says nothing about how it grows.

---

*Everything below was written after the score. Sections 1 to 5 are unchanged.*

## 6. The score

[Raw score](both.json). **By the frozen rule it does not pass. 24 kinds pass every check. 32 kinds miss one of four.**

| | 24 of each | 32 of each | Nothing held |
|---|---|---|---|
| The two beginnings meet | **Yes**, within 1.4 points | **Yes**, within 1.1 | |
| 1. Distance gains as before, within 15% | **Yes**, +9% | **No**, +22% | Yes, −14% |
| 2. No crowding within 8 steps | **Yes** | **Yes** | No |
| 3. No crowded place | **Yes** | **Yes** | No |

At 8,300 cells the crumpled beginnings stood at 248 to 250 points and the stretched ones at 334. They ended at 280 and 281 for 24 kinds, and at 277 and 278 for 32. Ordinary space is at 292, and crumpled space at 248. So this space is 12 to 15 points more compact than a random ordinary one. *Added 26 December: in section 5 I put this down to its being rounder and more even. [That is wrong](../on_paper/FIELDS.md#3-a-correction-rounder-is-not-shorter). The most even round space is no shorter than a random one.* The mean crowd is 28.1 and 27.3, where ordinary space has 27.9 and crumpled space 97. For 24 kinds I had written down 16.3 steps, and it came out as 16.5.

**Why 32 missed.** Its distances grew *faster* at the last doubling than at the one before. The power is 0.327. Ordinary space has 0.314 there, and three dimensions give 0.333 in the end. So it is not crumpling. It could have been the beginning of stretching.

**[Read after the score](both_after.json): there is no sign of that.** I looked at the spread of distances, as a share of their mean.

| | 2,010 | 4,144 | 8,300 |
|---|---:|---:|---:|
| Ordinary space | 0.335 | 0.333 | 0.333 |
| 24 of each | 0.31 | 0.30 | 0.31 |
| 32 of each | 0.30 | 0.29 | 0.30 |
| Nothing held, crumpled | 0.25 | 0.23 | 0.22 |
| Stretched, as the runs began | 0.47 | 0.44 | 0.37 |

And from 6 to 12 steps the number of cells grows 7.8 and 7.9 times, at 8,300 cells. In flat space of three dimensions it is 8. In crumpled space it is 19, and in ordinary space 6.9.

**By the older measure,** the share of the ordinary pace from 2,010 to 8,300 cells is 0.87 and 0.85. By the older rule, which asked for 1 within 10%, that falls behind.

## 7. What this says

1. **For the first time here, space comes out close to ordinary from nothing but counting.** Crumpled and stretched beginnings end in the same space. It has no crowded place, and it grows about as space of three dimensions does.
2. **It takes both.** Places alone stretch it. Cells alone leave the crowd.
3. **It is a state and not a crossing,** as far as this goes. Kinds from 20 to 32 gave nearly the same space at 2,010 cells. *Added 26 December: at 16,600 cells this [no longer looks right](LONGER.md#5-how-exact-is-that). 24 kinds keep pace with ordinary space, and 32 fall slowly behind.*
4. **It is not settled.** The test as frozen was not passed. The number of kinds that is needed goes up with size at the low end: 16 looked right at 2,010 cells and had stretched at 4,144. 24 and 32 held to 8,300. Whether some number holds for every size is open. One more doubling would test it. *Added 26 December: [it was run](LARGER.md#5-the-score), and it was not decided at first. The two beginnings had not met at 16,600 cells. [With more time they did](LONGER.md#4-the-score): 24 kinds pass every check, and 32 miss one.*

**What is put in by hand** is more than for the law alone: that cells hold as well, that there are about 20 kinds or more, that it is as many at cells as at places, and the number of places for each cell. The four-cornered cells also make space three-dimensional close up. So no line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. And it is space at one moment. How it grows is not touched.

**Earlier work.** One tree on the places and one on the cells of such spaces were [studied in 2025](https://arxiv.org/abs/2507.01604), after a [construction from trees](https://arxiv.org/abs/2203.16105) in 2022. With one of each those authors found crumpled and branched spaces, as we do with few kinds, and a further state when more rules are added. I found no work with many kinds on both, after a short search only.

**A flaw found on the way.** The older samplers took a reading at the moment when the counts asked for were met. That favours spaces that are easy to enter. On tiny spaces it shifts shares by a few per cent. With nothing held, large spaces come out within 0.2 points of the older readings. The sampler here reads once in a sweep and does not have this flaw.

B/C stands, with zero confirmed novel predictions.
