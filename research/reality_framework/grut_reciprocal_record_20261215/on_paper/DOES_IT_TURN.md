# Does it turn?

29 December 2026. [The gluing rule does not make shapes agree](DO_SHAPES_AGREE.md#13-what-this-means), and there is a candidate that does: *the state in which five pieces disagree least.* What it lacked is the turn, and without a turn there is no gravity. Sections 1 to 4 are calculated. **Section 5 was frozen and pushed before its test was run.**

## 1. Alone it does not turn

The disagreement of five pieces is written with real numbers only. So its lowest state is real as well, and it stands still. *It holds a body and its mirror image in equal parts, and nothing in it says how the walls are turned against each other in the fourth direction.* So the candidate alone is not a rule for gravity. **That door is closed.**

## 2. But the gluing rule knows the turn

The gluing rule says: every wall is the zero of its two sides, and every piece is zero. If one looks at it with five sharp pieces, that are set by hand to fit a four-dimensional body, then it is [known since 2009](https://arxiv.org/abs/0912.4907) that one sees *size times turn,* the law of gravity for one cell. *The turn is in the rule, but it is buried under all the pieces whose shapes do not agree.*

So the two belong together. **Take the gluing rule, and keep of it only what is in the state of least disagreement.** Nothing is set by hand, and there is no number to choose:

> *Every wall is zero, every piece is zero, and of all that is left, the five pieces take the state in which they disagree least.*

(*Made exact later the same day:* the lowest state that the gluing rule can see. [The lowest of all can be another one.](NO_BODY_GIVEN.md#2-two-corrections-of-mine))

What is left for given sizes is one number, the part of the gluing rule that lies in this state. *If gravity is in it, this number has to swing like the cosine of the sum of size times turn.*

## 3. What is asked

A body with five corners in four dimensions. The four walls of one piece have K halves, the other six J. [Program](the_turn.py), and in small cases checked against [direct sums over arrows](the_turn.py), to ten digits, for equal and unequal walls.

- The turns are those of the ordinary four-dimensional body with these ten sizes. *For equal walls the turn has the cosine −1/4, and for unequal ones there are two different turns.*
- The part is multiplied by size to the power 9/4. That is how it has to fall if the pieces are sharp.

## 4. What the pilots show

Between 3 and 8 halves there is no order to be seen. From 9 on there is. For equal walls the part almost vanishes near 8 and is largest near 12. *From the height and the start of the swing in ten pilots I can foretell all others.* These ten are off by 4 percent of the height. If nothing turned, they would be off by 44. If all turns are multiplied by one factor, between a half and one and a half, the best factor is 0.993.

*What did not fit:* a body with J = 10 and K = 14. It is flat, and there the neighbouring states hold more of the gluing rule than the lowest one. With differences of four halves it is right in three of five cases. (*Corrected after the push:* there are four such cases. Two are right within 5 percent of the height, one is off by 21, and this one by 81.) **So I claim it only for bodies that are not far from even.**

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

## 6. The score

**Size times turn is there: yes.** [Raw score](the_turn.json)

| J | K | Foretold | Found |
|---:|---:|---:|---:|
| 12 | 10 | 0.287 | **0.301** |
| 12 | 14 | 0.097 | **0.112** |
| 13 | 11 | 0.196 | **0.204** |
| 13 | 13 | 0.378 | **0.395** |
| 13 | 15 | 0.206 | **0.230** |
| 14 | 12 | 0.086 | **0.083** |
| 14 | 14 | 0.348 | **0.362** |
| 14 | 16 | 0.294 | **0.325** |
| 15 | 13 | 0.031 | **0.044** |
| 15 | 15 | 0.286 | **0.294** |
| 16 | 16 | 0.197 | **0.199** |
| 17 | 17 | 0.089 | **0.085** |

| | Allowed | Found |
|---|---:|---:|
| Off in the mean square, of the height | 10% | **4.0%** |
| The worst of the twelve | 25% | **8.2%** |
| The best factor for all turns | 0.985 to 1.015 | **1.000** |
| *If nothing turned* | | 52% |

*Read after the score:* with height and start fitted to these twelve, they are off by only 0.7 percent. So the size of the swing was not quite settled in the pilots, and the turns were.

## 7. What has been reached

**For one cell there is now a rule that does both.** It gives shapes that agree better and better with size, and it turns as gravity asks. It has no number that could be chosen (but see the first point below). *With the gluing rule alone we had the turn without the shapes. With the state of least disagreement alone we had the shapes without the turn.*

*What is ours in it, and what is not.* That size times turn is inside the gluing rule was [known](https://arxiv.org/abs/0912.4907), for sharp pieces that are set by hand. That one should ask for shapes that agree as well as possible is [known too](https://arxiv.org/abs/2004.07013). *That the state of least disagreement can take the place of the pieces set by hand I have not found anywhere.* I have looked only briefly, and it does not surprise in hindsight: a state that comes close to the right body should see what the right body sees. **It is a repair of our rule and not a new law of nature.**

*What it does not show:*
- **For unequal walls something is still set by hand.** (*Added after the first push of this section.*) There the edges of a piece depend on its two shape numbers in a crooked way, and I have used the straight part of it near the body that fits. So that body is in the measure of disagreement. For equal walls it is not needed, since there all sides are treated alike. *Five of the twelve bodies have equal walls, and they are off by at most 5 percent.* A measure that never asks for the body has still to be written. (*It is written now, by the reviewer, and [the turn is there with it](NO_BODY_GIVEN.md), for larger walls.*)
- **It is one cell.** Whether many of them, joined, still follow Einstein's law has not been calculated with this rule.
- The turns count once, g = 1. Then two ways to cut [still differ by 20 percent](DO_SHAPES_AGREE.md#5-what-the-spread-does-to-gravity) at the smallest scale. *This rule does not cure that.*
- The swing is a cosine and not a turning pointer. The body and its mirror image are both in it, with equal parts. That is usual for rules of this kind, and it is not understood here either.
- Bodies that are nearly even, walls from 9 to 17 halves, and time like space.
- For small walls, below 9 halves, no turn can be seen. *There this rule says something else, and I do not know what.*

## 8. What comes next

**Join the cells.** Two cells share a piece, and there two sides can agree perfectly, as the reviewer has shown. So the first question is the seven places, with this rule in every cell: *do the two cuts still differ by 20 percent, or by less?* The estimate of 20 percent took the sharpest single pieces. In this rule the five pieces of a cell are entangled, and that makes the spread smaller in some directions and larger in others. If the difference stays, something has to give a small g, or the sentence *nothing depends on how we cut* holds for long waves only.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
