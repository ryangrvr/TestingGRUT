# Does it turn?

29 December 2026. [The gluing rule does not make shapes agree](DO_SHAPES_AGREE.md#13-what-this-means), and there is a candidate that does: *the state in which five pieces disagree least.* What it lacked is the turn, and without a turn there is no gravity. Sections 1 to 4 are calculated. **Section 5 was frozen and pushed before its test was run.**

## 1. Alone it does not turn

The disagreement of five pieces is written with real numbers only. So its lowest state is real as well, and it stands still. *It holds a body and its mirror image in equal parts, and nothing in it says how the walls are turned against each other in the fourth direction.* So the candidate alone is not a rule for gravity. **That door is closed.**

## 2. But the gluing rule knows the turn

The gluing rule says: every wall is the zero of its two sides, and every piece is zero. If one looks at it with five sharp pieces, that are set by hand to fit a four-dimensional body, then it is [known since 2009](https://arxiv.org/abs/0912.4907) that one sees *size times turn,* the law of gravity for one cell. *The turn is in the rule, but it is buried under all the pieces whose shapes do not agree.*

So the two belong together. **Take the gluing rule, and keep of it only what is in the state of least disagreement.** Nothing is set by hand, and there is no number to choose:

> *Every wall is zero, every piece is zero, and of all that is left, the five pieces take the state in which they disagree least.*

What is left for given sizes is one number, the part of the gluing rule that lies in this state. *If gravity is in it, this number has to swing like the cosine of the sum of size times turn.*

## 3. What is asked

A body with five corners in four dimensions. The four walls of one piece have K halves, the other six J. [Program](the_turn.py), and in small cases checked against [direct sums over arrows](the_turn.py), to ten digits, for equal and unequal walls.

- The turns are those of the ordinary four-dimensional body with these ten sizes. *For equal walls the turn has the cosine −1/4, and for unequal ones there are two different turns.*
- The part is multiplied by size to the power 9/4. That is how it has to fall if the pieces are sharp.

## 4. What the pilots show

Between 3 and 8 halves there is no order to be seen. From 9 on there is. For equal walls the part almost vanishes near 8 and is largest near 12. *From the height and the start of the swing in ten pilots I can foretell all others.* These ten are off by 4 percent of the height. If nothing turned, they would be off by 44. If all turns are multiplied by one factor, between a half and one and a half, the best factor is 0.993.

*What did not fit:* a body with J = 10 and K = 14. It is flat, and there the neighbouring states hold more of the gluing rule than the lowest one. With differences of four halves it is right in three of five cases. **So I claim it only for bodies that are not far from even.**

## 5. Twelve other bodies *(frozen)*

**This section was pushed before its test was run.** No case below has been calculated. Height 0.380 and start 2.391 are taken from the pilots and are not fitted again.

| J | K | Foretold part |
|---:|---:|---:|
| 12 | 10 | 0.287 |
| 12 | 14 | 0.097 |
| 13 | 11 | 0.196 |
| 13 | 13 | 0.378 |
| 13 | 15 | 0.206 |
| 14 | 12 | 0.086 |
| 14 | 14 | 0.348 |
| 14 | 16 | 0.294 |
| 15 | 13 | 0.031 |
| 15 | 15 | 0.286 |
| 16 | 16 | 0.197 |
| 17 | 17 | 0.089 |

*Rule.* **"Size times turn is there":** all three hold.
- The twelve are off by at most 10 percent of the height in the mean square,
- none by more than 25 percent,
- and if the turns are multiplied by a factor that may be anything from a half to one and a half, with height and start fitted anew, the best is within 1.5 percent of 1.

*"No":* off by 30 percent or more. *Nothing is said* if the twelve values are so alike that no swing can be seen.

*Expected:* yes.
