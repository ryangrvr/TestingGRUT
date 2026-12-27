# Can contacts come and go?

27 December 2026. The question that [the page before](FROM_THE_BETWEEN.md#5-what-has-to-be-done-and-in-which-order) calls the one that decides whether there is a theory. Exact for the first half, an estimate for the second. [Checks](come_and_go.py) ([numbers](come_and_go.json), two seconds) · [which spaces](which_spaces.py)

## 1. The question

In [give and receive](GIVE.md) it was given who touches whom. If contacts are what there is, they have to be able to come and go by the same law, and **at no moment may a place be out of balance**. Is there such a step? And does a world of that kind keep its shape?

## 2. Yes, they can

Space changes by two kinds of step and their reverse. One cell becomes four, with a new place inside. Two cells that share a wall become three, around a new link. The walls on the outside stay, with what is given and received through them. The walls inside are made new, and have to be set so that every new cell balances. In how many ways can that be done?

| Step | Contacts | Ways, in every case there is |
|---|---|---|
| One cell to four | 6 made | **always 4** |
| Four to one | 6 undone | **always 1** |
| Two to three | 3 made, 1 undone | **always 1 or 2** |
| Three to two | 1 made, 3 undone | 1, in 24 of 28 cases. In 4 it cannot be done |

**So a contact can always be made, and nearly always undone, with every place in balance throughout.** On a space of 1,988 cells 237 of the 282 places where three could become two allowed it. Nothing in the balance makes space stand still.

*Why it always works for two to three:* what goes out of the two old cells through their outer walls adds up to nothing. Shared out over three new cells, each is short by two, over by two or even, and as many are short as over. The ring of three new walls can always carry the difference.

**So who touches whom can be part of the state.** That was the great gap in the list of what is put in. It does not close it, because of the next section.

## 3. But balance alone does not hold space in shape

If every way counts once, spaces with more ways are more common. Which are those? On paper: about 1.5 for each cell, and a little more for every short ring, by a factor 1 + 3⁻ᴸ for a ring of L walls. *Checked against exact counts on 62 small spaces: the two go together, with a correlation of 0.93. The true effect is 1.6 times as large.*

| Spaces of about 4,140 cells | Rings of three, for each cell | More ways, for each cell |
|---|---:|---:|
| Ordinary | 0.14 | 1.0% |
| **Crumpled** | **0.34** | **1.7%** |
| Stretched | 0.19 | 1.2% |

**The push is small, and it goes the wrong way.** It favours crumpled space over ordinary space, by about one per cent for each cell. So a world that only gives and receives, with its ways counted, would crumple as one that holds nothing does.

## 4. What this says

1. **The first half is good.** Contacts can come and go inside the law. That is needed if light [cannot cross a frozen space](GLASS.md#9-what-can-be-said-now). *That was tested twice and is not decided. There is a good argument for it.*
2. **The second half is a no,** for this law and for counting. Plain giving and receiving carries light and charge, and does not carry shape. That fits the [picture](ONE_PICTURE.md#how-the-rest-follows), where shape was to come from turns *in space*, and not from turns about one axis.
3. **Not looked at:** the steps as amplitudes. Then it is not the number of ways that decides but how freely a space can change. That could favour other spaces, for better or worse.

**So the next step is the turn in space.** Each contact then carries the smallest turn there is, and a cell has [two shapes](ONE_PICTURE.md#how-the-rest-follows) and not six ways. The same two questions: can contacts come and go? And which spaces does it favour?

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.

## 5. The same questions for the turn in space

*Added the same day.* [Checks](turn_in_space.py) ([numbers](turn_in_space.json), under a second). Now each contact carries the smallest turn there is in space, and a cell balances when its four turns add up to nothing. A cell can do that in exactly 2 ways.

**Can contacts come and go? Yes, and more smoothly than before.** What stands on the outer walls stays as it is, and the walls inside are closed.

| Step | How much of what can stand there survives |
|---|---|
| One cell to four, and back | **All of it.** The outside cannot tell which of the two it is |
| Two to three | **All 4 of 4** |
| Three to two | 4 of 5. For the fifth a wall would have to carry more than the smallest turn |

**Which spaces does it favour? None at all, and that is exact.** Every cell has 2 ways to balance, whatever it touches. So a space of N cells has 2ᴺ ways, however it is put together. The ordinary, the crumpled and the stretched all have the same number.

> **So counting is finished as a way to give space its shape.** Equal cells do not do it, kinds do it only with a number put in by hand, balance pushes slightly the wrong way, and turns in space do not push at all.

*What is left is the law of the steps.* It has to say with what amplitude two cells become three. For turns in space one such law is known, in [two dimensions of space](https://www.math.stonybrook.edu/~oleg/math/papers/1992-TuraViro.pdf) and in [three](https://arxiv.org/abs/hep-th/9205090). It lets contacts carry larger turns too. But in that law nothing depends on how space is cut up, so in three dimensions no ripple of shape can run in it. **Gravity needs a law that lies next to this one and is not it.** Loop quantum gravity has worked on that for thirty years, and it is not settled. It is now our open problem too. *[Taken up the same day](LAW_OF_STEPS.md): size times turn gives gravity in a quiet world, even without order.*
