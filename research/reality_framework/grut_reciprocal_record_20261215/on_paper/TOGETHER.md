# Light and matter together

29 December 2026. *The owner keeps five sentences and adds no sixth.* The last part of the [fifth](HOW_MANY_ANSWERS.md) asks that one law makes both the force and the matter. So the question is: **can light and our own light matter live in the same world, under the same law?** Until now each has been looked at with the other switched off, or put in by hand. Sections 1 to 3 are argument and checks. **Section 4 was frozen and pushed before the tests were run.**

## 1. A quiet world is not enough

I had planned to look at how our matter answers a weak wave *in a calm world.* The reviewer [warns](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8194940627) that this can deceive, and has an exact example with six cells. Two laws answer alike in a calm world, both not at all. In the full world, where the field itself moves, one still gives nought and the other −0.702. **I have worked it out again from all cases, and it is right.** [Program](quiet_and_full.py)

So what counts is the full world: the field moves, and all histories of matter are summed with their weights and signs.

**In the smallest world that can be done for our own two laws, signs and all.** What a wave of the field meets there:

| Six cells | Gap |
|---|---:|
| No matter | 1 exactly |
| Our own ends | 1.04 ± 0.02 |
| *Lost would be* | *0* |

*The force is not shielded there. If anything it is a little stronger.* But six cells have no afar.

## 2. A field without signs that can stand in

In larger worlds the signs of the counted quantity drown everything. So I need a field that does the same and has no signs. **There is one: a smooth field with the strength 0.465 and nothing else.** Does it do the same? I had kept a record of [13 walks along a sheet](HOW_MANY_ANSWERS.md#the-same-strength-yes), where two opposite charges stand at the edges, near and far. The smooth field foretells each step of them. [Program](along_the_sheet.py)

| | Found over foretold, whole walk | Largest miss |
|---|---:|---:|
| Nets by chance, 9 walks | 0.99 to 1.06 | 0.3 to 0.9, where the whole is 7 to 11 |
| Nets in rows, 4 walks | 0.96 to 0.98 | 0.3 to 0.4, where the whole is 6 to 8 |

*Nothing was adjusted.* It is least good for the very first wall, where it is off by a fifth. **So the smooth field may stand in for the counted one, except right at the size of a cell.** What follows holds for the stand-in.

## 3. Something I had overlooked

**Our matter need not stay light in a field.** Two things can go wrong, and neither shows in a calm world.

- **The hands are joined by the force itself.** If a force is too strong, light matter turns heavy by its own doing. On regular grids others find this from a strength of about [0.35 to 0.39](https://arxiv.org/abs/hep-lat/9209009) on, depending on [how many kinds there are](https://arxiv.org/abs/hep-lat/9208021). In smooth space the limit is put at [about 1.05](https://arxiv.org/abs/hep-th/9811184). *Ours is 0.465, and so it could go either way.* Yesterday's page named only the second limit.
- **The hands are never apart.** Keeping them apart needs a depth, and I had called that a detail. In a calm world it is. In a moving field a small depth is not enough, and then there is no light matter at all. In pilots that is so at the depth 1, which I had always used, and at 2. At 4 it is not so for nets in rows, and at 6 for nets by chance.

**So a claim of the last page is not good.** There I had said that our ends are [rare by themselves](HOW_MANY_ANSWERS.md#5-how-rare-must-matter-be-no-test-looked-at-afterwards), and had worked that out at the depth 1. *At that depth they are not light in such a field.* I will do it again.

## 4. Two tests *(frozen)*

[Program](coexist.py). The field has the strength of two answers. It moves freely, and what is constant in it is drawn evenly.

### Does matter stay light?

**What is looked at:** the cost of the lightest state, as the world grows. Light matter gets cheaper with the length of the world, so with the places to the power −1/4. If the force has joined the hands, it gets cheaper much faster, with the places to the power −1. If the hands were never apart, it does not get cheaper at all.

| Power | Verdict |
|---|---|
| 0.12 to 0.5 | **Light** |
| above 0.75 | Made heavy by the force |
| below 0.08 | Never light |

Nets in rows with 16, 81 and 256 places, 16, 16 and 12 draws. Nets by chance with 8 and 32 places. *Beside them:* the strength of three answers, no field at all, and the depth 1, which must come out as never light.

### Does light stay light?

**What is looked at:** a weak wave that only matter feels, in the full moving field, with every history of matter in the sum at its own weight. From the answer comes the gap of [the last page](HOW_MANY_ANSWERS.md#does-the-far-force-survive-when-matter-runs-free): one without matter, nought if the force is shielded. Worlds that get longer in one direction, 2, 4 and 6 places, and two lengths by chance.

| From the shortest to the longest wave | Verdict |
|---|---|
| The gap keeps more than 0.8 and is above 0.5 | **Light stays light** |
| It keeps less than 0.5 | Light is lost |

If fewer than a fifth of the draws count, nothing is said.

**What must hold exactly:** a change of names only must change no weight. It changes them by less than 10⁻¹³.

*What I have seen already.* In pilots matter seemed to stay light at these depths, on few draws. For the shortest wave the gap was 1.05. **So I expect yes for both, and I am less sure of the first.**

*Changed before any result was there:* the longest world was to have 8 places. A single weight takes 160 seconds there, so I left it out. The square of the wave still falls ninefold, and a force that is shielded would lose most of its gap.

*What this does not show.* One kind of matter, with one unit of charge. A calm net that does not move. And the stand-in, not the counted field itself.

*Everything below was written after the scores.*

## 5. The first scores

[Raw score](coexist.json) · [all runs](coexist_runs.json)

| Does matter stay light? | Power | Verdict |
|---|---:|---|
| **Two answers, nets in rows** | 0.35 ± 0.03 | **Light** |
| **Two answers, nets by chance** | 0.51 ± 0.06 | **Not decided.** The limit was 0.5 |
| Three answers, nets in rows | 0.32 ± 0.03 | Light |
| No field, nets in rows | 0.26 ± 0.04 | Light, as it must |
| Two answers, but depth 1 | 0.005 ± 0.002 | **Never light,** as feared |

| Does light stay light? | Gap, shortest to longest wave | Verdict |
|---|---|---|
| **Nets by chance** | 0.942 ± 0.003, then 0.937 ± 0.018 | **Light stays light** |
| **Nets in rows** | 1.054, 1.07 ± 0.10, 0.95 ± 0.17 | **Nothing is said.** Only 15 percent of the draws counted, and I had asked for 20 |

*Why two were not decided.* The constant part of the field is drawn anew for each world, and it alone moves the lightest cost up and down by a half. By bad luck it was large in the small worlds by chance and small in the large ones. **It is known for each draw, and can be divided out.** For light, some constant parts make matter very light, and then a single draw weighs little or much. That only needs more draws.

## 6. Asked again *(frozen)*

**Pushed before the new runs.** Only the two that were not decided, with new draws.

- **Matter, nets by chance.** The lightest cost is divided by the one that the same world has with no moving field. If the ends are light, the quotient hardly changes with size. To its power I add the 1/4 that light matter has anyway. *Same limits as before.* 8 places with 48 draws, 32 places with 20.
- **Light, nets in rows.** 2 and 4 places long, 128 and 72 draws. *Same limits for the gap.* In place of the share of draws that count I ask for a number: at least 12 of them, and an error of the gap below 0.12.

*What I have seen already:* the old draws, read in the new way, give 0.38 for matter. **So I expect light for both.**

## 7. The second scores

[Raw score](coexist_again.json) · [all runs](coexist_again_runs.json)

| | Found | Verdict |
|---|---|---|
| **Matter, nets by chance** | Power 0.35 ± 0.02 | **Light** |
| **Light, nets in rows** | Gap 1.055 ± 0.001, then 1.034 ± 0.028 | **Nothing is said, again.** The error is well within my limit, but only 8 draws carry the weight and I had asked for 12 |

**A third time, for the last line only** *(written and pushed before the new draws)*. I add 80 draws for the longer wave and take *all draws ever made for it* together, 24, 72 and 80. The limits stay as they are: 12 draws that count, an error below 0.12, and the gap must keep more than 0.8. *From what I have seen I expect that light stays light.* If it fails again, it stays undecided.
