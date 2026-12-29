# Do shapes agree?

29 December 2026. Both sides of a wall have to see the same shape. That was [put in by hand](WHICH_CUT.md#10-where-this-leaves-the-one-model) last night, and it should be the next thing to go. The reviewer has [sent two exact results on it](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8169364370). Sections 1 to 5 are calculated. **Sections 6 and 7 were frozen and pushed before their tests were run.**

## 1. A correction of mine

I had written that two sides *cannot agree exactly,* since the two numbers of a shape cannot both be known at once. **That is wrong.** Two pieces can be entangled. Then neither side has a certain shape, and still both always say the same. *What does not go is to agree in this way with several neighbours at once.*

## 2. Five pieces

The smallest world that closes up has five pieces. Each touches all others, so there are ten walls. *How often do the two sides of a wall disagree?* I have rebuilt the reviewer's four numbers with [my own program](shapes_agree.py), for walls of one half:

| State of the five pieces | The reviewer | My program |
|---|---:|---:|
| Not entangled, the best | 37.50% | 37.500000% |
| **The gluing rule** | 35.71% | 35.714286% |
| The best of all | 34.19% | 34.188612% |

*All agree.* The gluing rule is: every wall is the zero of its two sides, and every piece is zero.

## 3. What large walls should do

A half has only two answers. Large walls have a shape in the ordinary sense, and one can ask by how much the two sides differ. I take the mean of the square, where 0 is agreement. *One can say beforehand what must come out:*

- **There is only one body with ten equal walls whose shapes all agree.** It is the even one. (Follow the walls round: each angle has to be equal to three others, and that chain reaches all of them.)
- Near it the two numbers of a shape behave like place and motion. So the five pieces are ten coupled swings, and one can calculate how still they can be. Without entanglement the best is **0.889/j,** where j is half the number of halves. With it **0.770/j.**
- *So agreement gets better in step with size, and what entanglement gains stays:* the ratio goes to √3/2 = 0.866, which is 13.4 percent less.

**For the gluing rule I expect the opposite.** It asks that the arrows on both sides of a wall are opposite, and that the arrows of a piece add up to zero. *That does not ask for equal shapes.* It is [known for just this arrangement](https://arxiv.org/abs/1805.05856). So the disagreement should stay, however large the walls are.

## 4. The rules that are used for gravity

They take two such glued worlds and join them at every wall. For given sizes they still contain all the pieces whose arrows fit and whose shapes do not. The even body is one point among them. *So I expect the same.*

## 5. What the spread does to gravity

*Suppose then that shapes agree as well as their spread allows, and not better.* What does that do to [the seven places](WHICH_CUT.md#1-seven-places)? I compare the shapes on both sides by the overlap of the two sharpest states a piece can have. Let every turn count g times. In the law as we have it, g is 1. [Program](soft.py)

| How far the two cuts differ, against the answer itself | |
|---|---:|
| Only sizes agree | 90 |
| **Shapes agree within their spread, g = 1** | **0.20** |
| The same, walls ten times larger | **0.20** |
| g = 0.1 | 0.020 |
| g = 0.01 | 0.0020 |
| Shapes agree exactly | 0 |

**Larger walls do not help at all.** Shapes agree better there, but the turns count more in the same measure, and the two cancel exactly. *That is the answer to the reviewer's main question:* the disagreement falls just too slowly to remove the difference between the cuts. What helps is a small g. In loop gravity there is such a number, named after Immirzi, and that it has to be small for this reason [is known](https://arxiv.org/abs/2004.07013). *We have nothing that gives it.*

## 6. The larger pieces *(frozen)*

**This section was pushed before its test was run.** [Program](shapes_large.py)

*What is done.* The best state for walls of 6, 8, 10 and 12 halves, the gluing rule for 4 to 20, two rules of the gravity kind for 4 to 10. All exact but for rounding. I had seen the sizes 1 to 4 for the gluing rule and the best state, size 2 for gravity, and the best without entanglement at all sizes.

| Question | Yes | No |
|---|---|---|
| Can shapes agree better with size? | from 6 to 12 the best falls to 0.6 or less | 0.8 or more |
| Does the advantage of entanglement stay? | ratio at 12 within 0.02 of 0.866 | 0.95 or more |
| **Does the gluing rule make them agree?** | from 4 to 20 it falls to 0.6 or less | 0.8 or more |
| **Do the rules of the gravity kind?** | from 4 to 8 both fall to 0.6 or less | both 0.8 or more |

*Expected:* yes, yes, **no, no.**

## 7. Does gravity stay? *(frozen)*

**This section was pushed before its test was run.** [Program](soft_world.py)

*What is done.* 12 closed worlds of 14 or 20 places by chance, time like space, with shapes that agree only within their spread. Six pushes in three directions and four lengths of wave are compared with Einstein's law, for g = 0.1, 1 and 10.

*Rule, for g = 1.* **"Einstein's law stays":** for the longest wave the answer is off by at most 5 percent in every world, and the miss falls with the square of the pitch or nearly so (power at least 1.8). *"No":* off by more than 20 percent in the middle.

*Expected* from two pilots: yes.
