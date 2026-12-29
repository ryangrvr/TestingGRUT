# Give and receive

26 December 2026. **Sections 1 to 4 were frozen and pushed before the test was run.** [Test](give.py) · [Program](give.cpp) · [What led here](CHALLENGE.md)

## 1. The law

> **Between two neighbours, one gives and the other receives. Every place gives as much as it receives.**

It has no number in it. The cells of our spaces have four walls, so each cell gives twice and receives twice.

**Why this form.**
- A record in GRUT has a [source and a receiver](../live_closure/FOUNDATION.md). The first half of the law says only that.
- A closed world has no outside from which something could come or to which it could go. The second half says that for every place. *Added 27 December: [it follows](ONE_PICTURE.md#how-the-rest-follows) if there is a turn between neighbours and no place knows its own zero.*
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

## 5. The score

[Raw score](give.json). **It works, on ordinary space and on ours.** Both controls came out as they must.

| | Kept from the smallest to the largest size | | Falls as a field without mass does, 3 to 6 to 12 steps |
|---|---:|---|---|
| Ordinary space | 0.98 | **free** | **Yes,** 1.65 ± 0.06, without mass 1.74 |
| Our spaces, 24 kinds | 0.95 | **free** | **Yes,** 1.58 ± 0.08, without mass 1.59 |
| Control: a flat sheet | 0.70 | held back | Yes, 0.97 ± 0.02, without mass 0.99 |
| Control: the diamond grid | 0.98 | free | Yes, 1.77 ± 0.03, without mass 1.90 |

For the sheet I had written down 0.70, and it came out as 0.697.

## 6. What this says

1. **A law with one sentence and no number gives charges, on irregular spaces built from cells.** Places that give too much and places that receive too much move about freely, and pull on each other as opposite charges do. Nothing was tuned, and no end to the force was seen, up to 16,600 cells.
2. **It needs three dimensions.** On a sheet the two are never free of each other. The [loose-end law](../records/LOOSE_END.md) asked for the same.
3. **In a closed world the charges add up to nothing.** That follows from the law. Our universe is neutral, as far as anyone can tell, and ordinary physics gives the same reason for a closed one.
4. **It does not depend much on the space.** Ordinary space and ours, which is shorter by a tenth, behave alike.

**What it is not.**
- *Not new.* On regular grids all this is known, and the law is known there as the ice rule. I found no one who tried it on random spaces of this kind, after a short search only.
- *Not light yet.* Charges are shown, and light is not. There is a catch: if the steps are balanced in the way our other laws are, the ripples are known to move too slowly for long waves, and not like light. On the crystal grid [light appears](https://arxiv.org/abs/1105.4196) when that balancing cost is left out.
- *Not gravity,* and not matter as we know it. These charges have no spin or mass that was looked at.
- *The spaces were given.* They stood still, and ours have 24 kinds put in by hand. Whether this law can shape space or live on a space that changes is open.

## 7. Next

**Light on our spaces.** Take the steps, turning round a closed line of giving, as amplitudes, with no cost put in. Ask whether the ripples move at one speed, the same in every direction, though the cells lie in no order. A grid has special directions, and short waves of light on it know them. A random space has none. If it works, that is something a grid cannot give. It can say no. *[The test](LIGHT.md).*

*Added on 29 December:* [the same law in spacetime](WHAT_IS_PASSED_ON.md#6-what-if-the-comparison-can-be-counted-frozen) needs no number, and it gives the strength of the force. It comes out 49 times too large.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. The law would be a new line, if it is used. B/C stands, with zero confirmed novel predictions.
