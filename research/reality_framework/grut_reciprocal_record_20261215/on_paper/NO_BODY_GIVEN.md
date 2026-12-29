# No body given

29 December 2026. [For one cell there is a rule that gives shapes and turns.](DOES_IT_TURN.md) But for unequal walls I had put the right body into the measure of disagreement. The reviewer has sent [a measure that needs no body](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8171926664), and [two cells that my test could not tell apart](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8171942414). Sections 1 to 5 are calculated. **Section 6 was frozen and pushed before its tests were run.**

## 1. A measure that needs no body

*The rule is the reviewer's.* Each piece knows the products of its own arrows. From them it can tell, for each of its walls, **how the three squared edges of the wall share out.** Both sides of a wall know its size already. So if they agree on the shares, they agree on the whole wall. *Nobody has to say which body it is.* [Program](no_body_given.py)

I have checked what was claimed: the shares add up to one, none is ever zero or less, and for walls of one half it is the old measure divided by nine.

## 2. Two corrections of mine

- **"The state in which they disagree least" was not said exactly.** The lowest state of all can be one that the gluing rule does not contain. For J = 7 and K = 9 it is so. *What I have used is the lowest state that the gluing rule can see,* and that is how the rule has to be read.
- For walls of 6 to 13 halves the new measure does not show the turn. The lowest state is then spread over many shapes, and for some sizes it is nearly flat. *So the reviewer's measure is right for large walls, and needs larger ones than mine.*

## 3. Large walls

Large walls could not be calculated so far. Now they can, in seconds. [Program](valleys.py) Each piece starts from a state by chance and takes in turn the state that agrees best with the others, until nothing changes. *Then I know where they settle,* and calculate the entangled state in the six to eight states of each piece that lie around that place. Against the full calculation of last night the result is off by 1 to 5 percent.

## 4. The two cells

Cells A and B have the same ten sizes. *Which one does the rule find?*

| Walls (J, K) | What is found |
|---|---|
| 10, 16 | The lowest state is a nearly flat cell, with 0.19 of the volume² that A's shared piece has. *It is neither A nor B* |
| 20, 32 | One broad valley around A |
| 30, 48 and 40, 64 | The same. Pieces that start at B slide over to A |

**So the rule does not keep both.** But there is a reason. Between A and B there is a ridge of disagreement, and it is very low: 0.000005. The spread of a shape is higher than that until walls have about **8000 units of spin** (450 in the best proportion, K/J = 1.45). *Below that, A and B are not two geometries but one that is not sharp.* Far above it there would be two, and then a rule that keeps only one state would drop one of them. **For such walls my rule is wrong as it stands,** and would have to keep every place where the pieces can settle.

*The reviewer's numbers for 10 and 16 halves,* all states kept. The share is what a probe with the shape of A or B sees:

| | Share A | Share B | η |
|---|---:|---:|---:|
| Gluing alone | 0.00008 | 0.0006 | 0.27 |
| The rule | 0.0003 | 0.0007 | 0.015 |
| Five sharp pieces, not entangled | 1 | 0.49 | 1 |

*I do not read anything from the small η of the rule,* since both shares are tiny. That was the reviewer's own warning.

## 5. What the pilots show

**Ten walls of different sizes, by chance.** There is no symmetry left, and the rule is told ten numbers and nothing else. In 12 pilots the pieces settled in the right body: the ten squared edges were right to 1 or 2 percent in the middle and to 12 at most. The part of the gluing rule swings as foretold, with height and start *from the last page.*

**Two cells that share a piece.** Its four walls have 24 halves for both, and the other six sizes are by chance. If the two bodies want the same shape for the shared piece, the two states of it are alike, and if not, not. *With the rule* the likeness falls from 0.98 to 0.02. *With the gluing rule alone it stays at 0.93 or more, whatever the other sizes are.*

## 6. Two tests *(frozen)*

**This section was pushed before its tests were run.** No cell below has been calculated.

**Test 1.** 16 cells with ten sizes by chance. Taken are the first that have a body at all, and not flatter than half the volume² of an even one. The third column is what the part should be, with the height 0.380 and the start 2.391 from the last page.

| Ten sizes, in halves | Roundness | Foretold part |
|---|---:|---:|
| 26 28 26 26 28 28 28 30 30 30 | 0.97 | 0.003 |
| 30 30 30 30 26 30 28 28 30 26 | 0.83 | 0.149 |
| 28 26 30 28 28 30 26 26 30 30 | 0.85 | 0.346 |
| 30 28 30 30 28 28 26 28 26 26 | 0.95 | 0.040 |
| 26 30 30 30 26 28 28 28 28 26 | 0.92 | 0.139 |
| 30 26 26 26 28 26 30 30 26 30 | 0.77 | 0.114 |
| 28 30 30 28 26 30 26 28 28 26 | 0.88 | 0.144 |
| 28 26 26 26 30 30 30 28 26 26 | 0.96 | 0.174 |
| 32 38 34 38 34 34 38 38 30 38 | 0.75 | 0.064 |
| 36 34 30 34 36 30 32 32 34 32 | 0.91 | 0.366 |
| 30 32 30 34 36 32 34 32 38 38 | 0.91 | 0.210 |
| 32 38 38 32 30 38 30 30 34 34 | 0.50 | 0.370 |
| 32 30 32 32 34 36 34 38 38 36 | 0.90 | 0.086 |
| 34 36 34 38 38 34 32 36 32 38 | 0.70 | 0.370 |
| 30 32 36 38 30 38 38 38 38 30 | 0.75 | 0.060 |
| 38 36 30 34 32 34 30 38 38 30 | 0.63 | 0.217 |

- *"The rule finds the body":* the 160 squared edges are off by at most 2 percent in the middle, 19 of 20 by at most 10 percent, and an even body would be off at least three times as much. *"No":* off by half as much as an even body, or more.
- *"It turns as foretold":* the parts are off by at most 10 percent of the height in the mean square and none by more than 25, and the best factor for all turns is within 1.5 percent of 1. *"No":* off by 30 percent or more.

**Test 2.** 10 cells that share a piece with four walls of 26 halves, 45 pairs. [Program](neighbours.py) How far the shapes are apart is taken from the true bodies, in units of the spread of a sharp shape.
- *"Neighbours hear the shape":* all pairs that are apart by 2 or more (squared) have a likeness of at most 0.3, and the logarithm of the likeness goes with the distance, with a correlation of at least 0.8. *"No":* 0.7 or more in the middle of those pairs.
- *"Gluing alone is deaf":* for the same pairs its likeness is always at least 0.85. *"No":* 0.5 or less in the middle.

*Expected:* four times yes. *I am least sure of the turn for the flat ones.*

## 7. The scores

| Question | Answer |
|---|---|
| Does the rule find the body? | **yes** |
| Does it turn as foretold? | **yes** |
| Do neighbours hear the shape? | **not decided** |
| Is gluing alone deaf? | **yes** |

**Test 1.** [Raw score](no_body.json)

| | Allowed | Found |
|---|---:|---:|
| Squared edges off, in the middle | 2% | **0.7%** |
| 19 of 20 are off by at most | 10% | **6.4%** |
| *If one took an even body instead* | | 11.4% |
| Parts off in the mean square, of the height | 10% | **7.8%** |
| The worst of the sixteen | 25% | **15.6%** |
| The best factor for all turns | 0.985 to 1.015 | **0.999** |
| *If nothing turned* | | 72% |

| Ten sizes | Roundness | Edges off | Foretold | Found |
|---|---:|---:|---:|---:|
| 26 28 26 26 28 28 28 30 30 30 | 0.97 | 0.5% | 0.003 | **0.035** |
| 30 30 30 30 26 30 28 28 30 26 | 0.83 | 0.9% | 0.149 | **0.166** |
| 28 26 30 28 28 30 26 26 30 30 | 0.85 | 0.8% | 0.346 | **0.367** |
| 30 28 30 30 28 28 26 28 26 26 | 0.95 | 1.2% | 0.040 | **0.003** |
| 26 30 30 30 26 28 28 28 28 26 | 0.92 | 0.7% | 0.139 | **0.108** |
| 30 26 26 26 28 26 30 30 26 30 | 0.77 | 1.1% | 0.114 | **0.129** |
| 28 30 30 28 26 30 26 28 28 26 | 0.88 | 1.9% | 0.144 | **0.126** |
| 28 26 26 26 30 30 30 28 26 26 | 0.96 | 0.3% | 0.174 | **0.139** |
| 32 38 34 38 34 34 38 38 30 38 | 0.75 | 1.0% | 0.064 | **0.052** |
| 36 34 30 34 36 30 32 32 34 32 | 0.91 | 0.5% | 0.366 | **0.386** |
| 30 32 30 34 36 32 34 32 38 38 | 0.91 | 0.4% | 0.210 | **0.242** |
| 32 38 38 32 30 38 30 30 34 34 | 0.50 | 0.5% | 0.370 | **0.429** |
| 32 30 32 32 34 36 34 38 38 36 | 0.90 | 0.4% | 0.086 | **0.087** |
| 34 36 34 38 38 34 32 36 32 38 | 0.70 | 0.3% | 0.370 | **0.408** |
| 30 32 36 38 30 38 38 38 38 30 | 0.75 | 1.6% | 0.060 | **0.090** |
| 38 36 30 34 32 34 30 38 38 30 | 0.63 | 1.2% | 0.217 | **0.246** |

**Test 2.** [Raw score](neighbours.json) *Not decided, by my own limit:* of the ten pairs that are far apart, one has a likeness of 0.34, and I had allowed 0.30.

| Likeness of the shared piece | Shapes nearly the same | Shapes far apart, middle | Far apart, most |
|---|---:|---:|---:|
| **The rule** | 0.73 to 0.99 | **0.11** | 0.34 |
| Gluing alone | | **0.97** | 0.98 |

The logarithm of the likeness goes with the distance, with a correlation of 0.93. *Read after the score:* the rule passes the shape on, and not as sharply as I had expected. That stays a reading.

## 8. What has been reached

**Ten sizes go in, and a body in four dimensions comes out.** Nobody has told the rule which body, and it has no number to choose. It finds the ten edges, and it swings with the turns of that body. *With this the hole of the last page is closed.*

**And the state of least disagreement is needed.** The gluing rule alone does not care what shape a neighbour wants. With it, two cells that want different shapes hardly fit together. *That is what was missing in [the seven places](WHICH_CUT.md#1-seven-places):* agreement on the shape, and not only on the size. There it had been put in by hand.

*What it does not show:*
- **The sizes are given.** Why walls should have these sizes the rule does not say.
- Only cells were taken that have a body at all. For ten sizes without a body the pieces settle too, with somewhat more disagreement, and I do not know what such a cell means.
- Large walls, 26 to 38 halves. For small ones the rule gives flat cells.
- In the calculation all five pieces have the same handedness. For large walls that is the case with least disagreement near an even body, and in between I have assumed it.
- **Two bodies with the same ten sizes** are not kept apart below thousands of units, and above that the rule would drop one.
- That each piece can be asked about the shape of its walls [is known](https://arxiv.org/abs/0802.0864), and the measure used here is the reviewer's.

## 9. What comes next

There were three things to show: *that geometry comes out, that it is passed on, and that gravity stays when the cuts change.* The first is shown for one cell. The second is seen and formally open. **The third has not been touched with this rule.** Since large walls can be calculated now, the seven places are within reach: the same small world, cut in two ways, with this rule in every cell. *I still expect a difference,* since the turns count once and the spread is what it is.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
