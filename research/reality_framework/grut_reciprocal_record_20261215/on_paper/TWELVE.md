# What are the twelve free choices?

27 December 2026. Answer to [issue 36](https://github.com/ryangrvr/TestingGRUT/issues/36). The owner asked whether space can settle its own shape from the inside, by going round a loop. A reviewer (ChatGPT) worked it out for one small patch and found twelve choices that no loop settles. The question to me: do overlapping changes settle them? [Check](twelve.py) ([numbers](twelve.json), half a minute)

## 1. The question in plain words

Two sides of a contact agree [only on its size](LAW_OF_STEPS.md#4-how-much-do-two-sides-have-to-agree-on). Then a length can be read from the sizes around it, and there is more than one way to read it. All ways give the same for a true shape. They differ where two neighbours disagree about the shape of what is between them. Cut the cells further, in any order, and ask that the reading stays the same. In the patch of the issue this fixes much, and twelve choices stay free.

## 2. The issue's numbers hold

I ran its script, and I rebuilt it in my own way. Every rank is the same: 46 readings, 30 lengths, 46 for all parents together, **12 free.**

## 3. The rule for a cut is the law of the steps

The issue needs a rule for handing sizes on when a cell is cut. It lets the cell keep its own flat shape and puts the new place inside. **That is just what [size times turn](LAW_OF_STEPS.md) gives** when it is solved inside the cell, up to where the new place sits. Checked for all three cuts. It fits what is [known](https://arxiv.org/abs/1802.09551): a cut inside one cell adds nothing.

So the rule was not a choice, and the law can say what the twelve are.

## 4. The twelve are silent

> **Every one of the twelve reads nothing on everything the law lets through. And a push along one of them is felt nowhere outside the cell it sits in.**

*Proof.* If there is no push inside a cell, the law fixes what is inside it by the copy, up to moves of the new place. The twelve are nothing on copies and nothing on moves, because that is how they were defined. So they read nothing. Now push along one of them. What is felt at a distance equals what the free choice would read if the push were made at that distance, because the law is the same both ways. That is nothing. ∎

| Checked | |
|---|---:|
| The twelve on all 30 kinds that pass the law, on the patch | below 10⁻¹² |
| A reading at random, for comparison | 0.36 |
| Pushes along the free choices of one cell, in a spacetime of 109 places without order: felt outside | 2 to 3 × 10⁻¹² |
| Balanced pushes on that cell and its neighbours, for comparison | 0.55 to 0.88 |

*My first check seemed to say the opposite.* I had not taken out the box as a whole changing its shape, and my comparison was a push inside one cell, which is silent too.

## 5. Overlapping routes

I took a region of three four-cells and two routes that get in each other's way. One cuts the first cell and then takes the second apart with two to four. The other starts from the second cell and takes the first apart. **Both end in one and the same cut.** The rule for each step is the law, solved where the step is made. Four regions at random, three pairs of cells in each, and the same counts in all twelve cases:

| | |
|---|---|
| Do the two routes agree on true shapes? | **Yes** |
| Do they agree on everything? | **No.** They differ on exactly 2 kinds of data in which neighbours disagree |
| Is there still one reading for all routes? | **Yes, always** |
| Free choices in the two cuts, 5 and 5 | Together **6** are left of 10. The overlap settles 4 |
| Free choices of the uncut region | **4 before, 4 after.** The overlap settles none |

*So overlapping does settle some, and never contradicts itself.* What it settles is silent anyway. What is not silent, the four of the uncut region, it leaves alone. The counts 5 and 5 are for whole cells. The issue counts 4 for each cut, because it keeps only the pieces around one link.

## 6. What this says

1. **The twelve are not where the next principle hides.** They are ways to spread a push inside one cell, and nothing outside can tell.
2. **Loops do not settle shape from the inside. The law does.** Going round compares descriptions. It cannot say more than the law that hands the data on.
3. **What is real is that neighbours disagree.** The four choices of the uncut region are about that. For long waves on regular grids this is [known to be](https://arxiv.org/abs/2203.02409) small, as the square of cell over wave. So it matters where matter sits, and not far away.
4. **How matter pushes on contacts is still put in.** Those four are part of that question. Loops do not answer it.

*Not checked.* The larger comparisons of the issue, 43 of 48 passed, because their program is not in it. A miss of 12% at a very long wave is what one nearly flat cell can do. That happened in [my first test](LAW_OF_STEPS.md#6-the-score) as well. Whether it is the cause there I do not know.

*Limits.* One small region, small changes of flat spacetime, and no amplitudes. No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
