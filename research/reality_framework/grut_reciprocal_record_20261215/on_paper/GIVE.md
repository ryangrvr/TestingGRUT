# Give and receive

26 December 2026. **Sections 1 to 4 were frozen and pushed before the test was run.** [Test](give.py) · [Program](give.cpp) · [What led here](CHALLENGE.md)

## 1. The law

> **Between two neighbours, one gives and the other receives. Every place gives as much as it receives.**

It has no number in it. The cells of our spaces have four walls, so each cell gives twice and receives twice.

**Why this form.**
- A record in GRUT has a [source and a receiver](../live_closure/FOUNDATION.md). The first half of the law says only that.
- A closed world has no outside from which something could come or to which it could go. The second half says that for every place.
- In the [loose-end law](../records/LOOSE_END.md) ties never close a loop, and it has only trees. Here every line of giving closes. That is the opposite law, and it is a new start and not a repair.

**What it could give.** This is known from others, for regular grids.
- **Light.** Taken as amplitudes, the closed lines have [ripples that move like light](https://arxiv.org/abs/cond-mat/0305401), and small changes of the law do not destroy that. There is [evidence for it in a crystal](https://www.nature.com/articles/s41567-025-02922-9).
- **Charge.** A place that gives three times, or receives three times, is out of balance. Such places come in pairs of opposite sign, and act on each other [like electric charges](https://arxiv.org/abs/1112.3793), through counting alone. In a closed world they add up to nothing.
- **Light and matter from one thing** in this way was [proposed in 2004](https://arxiv.org/abs/cond-mat/0407140).

So the idea is not ours. What is open is whether it works on spaces that are not a grid, such as ours.

## 2. The question

On our irregular spaces, can two places out of balance move apart freely, and do they feel each other as charges do? On a flat sheet the same law holds them back. So this could fail.

## 3. The test

All ways to give and receive count the same. One cell gives three times and one receives three times, and both wander. How often are they r steps apart, for each pair of cells that lies r steps apart?

- **Ordinary space** and **our spaces with 24 kinds,** at 2,010, 4,144, 8,300 and 16,600 cells, four of each.
- **Two controls.** A flat sheet, which must hold them back. The diamond grid, which must let them go.

**Checked before the freeze:** the program agrees with counting all cases on two small spaces, within 0.0002.

*The four conditions.* **It can change** which law I work on. **I expect** both kinds of space to pass, the sheet to keep 0.70 and the others more than 0.9. **It can say no,** as the sheet must. **It takes** a few minutes.

## 4. The rule for the answer

1. **Free or held back.** Take how often they are far apart, at the mean distance or more, against two steps apart. From the smallest to the largest size this keeps more than 0.9: free. Less than 0.8: held back. Otherwise not decided.
2. **Like charges.** The logarithm falls with distance as a field without mass does on the same cells: between 3, 6 and 12 steps, within 20%, at the largest size.

**It works** if ordinary space and ours both pass 1 and 2, the sheet is held back, and the diamond grid passes. If a control fails, nothing is said.

**What a pass would not mean.** It would show charges, and not yet light. For light the steps have to be amplitudes, and that is not tested here. It says nothing about gravity, and it is on spaces that stand still.

*Everything below was written after the score.*
