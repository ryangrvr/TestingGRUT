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

## 8. The scores

[Raw score of the pieces](shapes_large.json), [raw score of gravity](soft_world.json).

| Question | Answer |
|---|---|
| Can shapes agree better with size? | **not decided** |
| Does the advantage of entanglement stay? | **yes** |
| Does the gluing rule make them agree? | **no** |
| Do the rules of the gravity kind? | **no** |
| Does Einstein's law stay? | **not decided** |

| How far shapes disagree. Pieces by chance: 0.72 to 0.78 | 4 halves | 8 | 12 | 20 |
|---|---:|---:|---:|---:|
| The best of all | 0.191 | 0.138 | 0.103 | |
| The best without entanglement | 0.211 | 0.166 | 0.119 | |
| **The gluing rule** | 0.567 | 0.588 | 0.601 | **0.615** |
| **Gravity kind, both worlds alike** | 0.666 | 0.838 | | |
| Gravity kind, one to three | 0.634 | 0.780 | | |

**The two rules do not make shapes agree. They get worse with size.** The gravity kind is even worse than chance (0.90 at 10 halves). *I took that for a mistake of mine at first.* But with one of its two worlds empty it gives the gluing rule to 12 digits. The reason is another one: its weight moves to *flat* pieces. The square of their volume falls from 0.35 of the even body to 0.07. That flat pieces win in rules of this kind [has been known since 2002](https://arxiv.org/abs/gr-qc/0208010).

*The two that are not decided:*
- **The best state** fell to 0.68 from 6 to 12 halves, and I had asked for 0.6. *My limit was too narrow.* I could have known that from the numbers without entanglement, which I had.
- **Einstein's law** was off by at most 0.4 percent for the longest wave, but the miss did not fall evenly there. That is rounding: if I shake the last digit of the numbers, the longest wave changes by up to a half, and the others do not change.

*Both answers stay as they are.* I ask again, with other cases and a rule that is fixed beforehand.

## 9. Asked again *(frozen)*

**This section was pushed before its tests were run.**

*The best state.* From the sizes 8 to 12 and the far value 0.770/j one can foretell the next: **0.0911** for 14 halves and **0.0816** for 16. *"Yes":* both within 3 percent. *"No":* 0.095 or more at 16.

*Einstein's law.* 12 other worlds, waves twice as short as before, the longest left out. The rule of section 7 stays word for word.

*Expected:* yes and yes.

## 10. The second scores

**The best state: yes, as foretold.** [Raw score](shapes_more.json)

| Halves | Foretold | Found |
|---|---:|---:|
| 14 | 0.09108 | 0.09116 |
| 16 | 0.08157 | 0.08163 |

*That is within 0.1 percent.* So shapes *can* agree better and better, in step with size.

**Einstein's law: not decided, again.** [Raw score](soft_again.json) At the longest wave it is off by at most 0.85 percent, but in one world of 12 the miss did not fall fast enough.

## 11. A finer ruler *(frozen)*

**This section was pushed before its test was run.** [Program](soft_fine.py)

I did not want to ask until the answer suits me, and so I have looked for the cause. In very flat pieces large numbers have to cancel, and 16 digits are not enough for that. With 18 digits, and an answer that is improved until it stands still, the worlds of the first test that broke the rule keep it: the miss falls by four at each step, 0.0093, 0.0023, 0.00058. *So the ruler was at fault.*

The test is asked a last time with the finer ruler, with 12 new worlds. *The rule of section 7 stays word for word.* If it is not kept now, the answer is that it is not kept.

## 12. The last score

**Einstein's law: not decided.** [Raw score](soft_fine.json) In two of the 12 worlds the longest wave is off by more than the 5 percent that I had allowed, by up to 7.7 and 5.6. *I had said that this is the last time I ask, and so it stays.*

What can be seen in the numbers, *read after the score and not counted as an answer:*

| 36 cases at each g, finer ruler | Middle miss, longest wave | Largest | Power with which it falls |
|---|---:|---:|---:|
| g = 0.1 | 0.4% | 15% | 1.999 to 2.000 |
| **g = 1** | **0.3%** | **7.7%** | **1.999 to 2.000** |
| g = 10 | 0.2% | 8.7% | 1.999 to 2.000 |

- In every case the miss falls with the square of the pitch. If that goes on, it is gone for long waves.
- The law with sizes only is off by up to 16 percent at the same waves. That law had passed [its own test](REAL_TIME.md), at longer ones.
- *I had made the waves twice as short as in the first test and had left the 5 percent as they were.* That made the rule four times as strict. It was my choice, and I made it before.

## 13. What this means

**The reviewer's question has two answers.**

1. **Can shapes come to agree when walls grow? Yes.** The best state does it in step with size, just as foretold, and entanglement makes it better, by 13.4 percent in the end. *But entanglement is not what does it.* Without it the disagreement goes away as well, in the same step.
2. **Does our rule do it? No.** The gluing rule asks for opposite arrows, and that is not enough. The rules of the gravity kind fall into flat pieces.

**So the gluing rule, as it stands, has a basic fault.** The advantage that the reviewer found for walls of one half is real, and it does not lead to ordinary space. For two halves on each wall it is already gone: 0.573 for the rule against 0.485 without entanglement.

*What is not affected.* If one tells the outside of a cell to be a sharp and even body, rules of the gravity kind [do give Einstein's law](https://arxiv.org/abs/0902.1170). They allow the right shape. They only do not choose it.

*What I have assumed in sections 5, 7, 9 and 11:* that every cell is a good body in itself, and that only neighbours differ, by their spread. **The gluing rule does not provide such cells.** So these sections say what a better rule could reach, and not what ours reaches.

*What has not been looked at:* walls of different sizes, sums over sizes, and more than one cell with the rule itself. And no smallest curvature follows from any of this.

## 14. What has to be found

**A rule for one cell that chooses shapes which agree, and still turns.** Two things are now known about it:

- *It cannot be only a matter of size.* The turns grow as fast as the spread shrinks. So either there is a small number g, and then something has to give it, or cuts matter at the level of curvature squared.
- There is a natural candidate, and it is said in our own words: **the state in which the five pieces disagree least.** It exists for all sizes and has nothing to choose. *What it lacks is the turn.* For given sizes it is a state that stands still. Whether it takes up *size times turn* when the sizes change is the question to ask next, and it can be calculated: a turn is what a state gains when a size is changed by one.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
