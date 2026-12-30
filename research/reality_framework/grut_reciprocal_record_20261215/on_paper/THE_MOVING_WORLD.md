# The moving world

30 December 2026. *The owner has set the aim: can gravity and matter live together in one universe that changes itself? Everything else waits.* On a net that stands still they [cannot](THE_CHAIN.md#3-third-link-does-gravity-still-reach-far-when-matter-is-active). The [reviewer](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8206418171) has sent two exact results and a test. Sections 1 to 3 are on paper. **Section 4 was frozen and pushed before the tests were run.**

## 1. Mixing old nets does not help

Active matter makes a net resist when space is strained, and so gravity ends after a few steps. The reviewer has shown that no mixture of the ten nets that I had tried can cure this. All twenty numbers have the same sign, and a mixture of numbers below nought is below nought. *I have looked them up again: from −0.031 to −0.112.* **So the net has to be built anew when space changes shape.**

## 2. How to count matter's weight is a choice of physics

The weight of all rounds of matter can be written in two ways that differ by a factor of 16 for each cell. On a fixed net nobody notices. *If nets with different numbers of cells are compared, it decides which of them occurs.* For two of my ten nets the reviewer finds a factor of 3.74 · 10⁵⁰. **That is right, and my programs had used both.**

I fix it now: *a state that takes no part counts one.* Then something surprising comes out. On 24 flat nets with 12 places the weight of one kind of end is almost a plain **price per cell,** 0.124 for each, and what is left over scatters by only 0.65 for a whole net. In the other way of writing it the price would be −2.65.

*That is also why this test had looked hopeless.* The noise had been the counting of cells.

## 3. What has to hold, if places are thrown evenly

**The trial.** Space has some shape. A fixed number of places is thrown into it evenly by volume. The cells are built by empty spheres *in that shape*. Matter is active on them. All such nets are added up.

1. **Nothing in this refers to a drawing.** So the sum depends on the shape of space alone. A flat space that is strained is a flat space. *Therefore it cannot resist.* That is exact.
2. What is left for a large world is an expansion in how much space bends. Its first term is Einstein's. So the pull of gravity stays, and only its strength is changed.
3. **There is no price of volume.** Our matter has no length of its own, and the number of places is fixed. Then each place adds a fixed amount, whatever the volume. *The 120 digits of [the chain](THE_CHAIN.md#3-third-link-does-gravity-still-reach-far-when-matter-is-active) do not come up.* The other session [has seen this too](https://github.com/ryangrvr/TestingGRUT/blob/86edda8a5fb2f006109bd1960ec39dadd6bc4615/research/overlooked_audit_20261230/REPORT.md).

**One thing can go wrong, and it is a real one: space can freeze.** All this needs places that wander freely, like the parts of a liquid. If matter's weight becomes too strong, the places lock into a pattern. *A crystal resists strain. Then we are back at the fixed net, and gravity is lost.*

> **So the question is whether space with matter in it is a liquid.**

*What is not in the trial:* the shape of space is given from outside and is smooth. The law does not yet choose it. I will come back to that.

## 4. The tests *(frozen)*

[Program](moving.py)

**A. Does the moving net give way?** Flat worlds of 12 places, stretched one way and pressed the other, with one kind of our ends on them, hands apart. Once the old net is only drawn in the new shape, once it is built anew. *Gives way:* nothing left within 2.5 errors, and clearly off the old net. *Resists:* off nought by five errors and at least half of the old net's.

**B. What does the price per cell do when space bends?** Closed round worlds of 100 to 6,400 places. How many cells are there for each place, compared with an endless flat world? When the radius doubles, the excess goes to a quarter if it acts like Einstein's gravity, stays if it is a resistance, and goes to a sixteenth if it is a law with four derivatives. *These are the reviewer's three outcomes, here for the size of a round world and not for a wave.* Limits: 0.2 to 0.3, above 0.8, below 0.1.

**C. For which price per cell is space a liquid?** 40 places wander on a round world by their chances. After a long time, how many of the old neighbours are still neighbours, beyond chance? *Liquid:* less than 0.2 in both of two runs. *Frozen:* more than 0.5 in both.

**D. The same with our own ends,** all their weight and not only the price. 20 places, with 1, 4 and 24 kinds. *Nature has 24, if each quark counts once for each colour.* And 24 kinds with an extra price per cell that takes theirs away.

*What I have seen already.* The price of 0.124. For A that single nets scatter much. For C, with 30 places, that space is a liquid for prices between −0.3 and 0.3 and frozen at ±1. **So I expect: A gives way, B a quarter, and for D that one kind leaves space liquid and 24 kinds freeze it.** *That last would be bad news, and it is the reason for the test.*

*Everything below was written after the scores.*

## 5. The scores

[Raw score](moving.json) · [all runs](moving_runs.json). *On the way the run stopped once, since in rare cases the cells of a small box cannot be built. Such nets are left out: 11 of 480. What had been finished was kept unread.*

| | Found | Verdict |
|---|---|---|
| **A. Does the moving net give way?** | Old net −0.067 ± 0.003. Built anew −0.277 ± 0.016 | **Nothing is said.** The error is above my limit |
| **B. The price per cell in a round world** | Excess falls to 0.274 and 0.263 when the radius doubles | **Like Einstein** |
| **C. Space with a price per cell** | Liquid from −0.2 to 0.5. Between at −0.4. Frozen from −0.6 down and from 0.7 up | |
| **D. One kind of our ends** | Old neighbours kept beyond chance: −0.10 and 0.06 | **Liquid** |
| **D. Four kinds** | 0.23 and 0.07 | Between |
| **D. 24 kinds, as in nature** | 0.91 and 0.96 | **Frozen** |
| **D. 24 kinds, their price per cell taken away** | 0.76 and 0.79 | **Frozen** |

**On A.** *The value itself is odd. It is four times that of the old net, where the argument of section 3 says nought.* I have looked for the reason. All of it comes from the number of cells: a box of 12 places has 8.7 cells fewer when it is stretched. That is the box and not the space, since its short side is then hardly longer than one step. With 24 places the change is 0.08 ± 0.04 cells for each place, and with 48 it is −0.03 ± 0.05. *What is left for matter beside the count of cells is 0.014 ± 0.016, against −0.067 for the old net.* **So it looks as it should, but my test was too small to say it.** The argument stands on its own, and it is exact for a large world.

**On B.** Of the reviewer's three outcomes it is the one with a quarter. A price for each cell does not make space resist. It acts like a change of the strength of gravity. *So which of the two ways of writing one takes is not only a matter of taste: it changes how strong gravity is.*

## 6. What it means

> **With one kind of matter, gravity and matter can live together in a world whose net is built anew. With as many kinds as nature has, space freezes, and gravity is lost.**

*The first half is what we have looked for since the chain broke.* It holds on paper, for a liquid space, and with one kind space is a liquid.

*The second half is the answer of nature.* Each kind of matter pushes the places a little towards the nets that it likes. One kind is too weak to hold them. 24 kinds push alike and hold them fast.

**Is there a way out?** I have looked at three, [after the scores](what_freezes.py).

| | |
|---|---|
| A price per cell that takes away matter's | **No.** Tested in D. What is left over is enough to freeze |
| The carriers of force, if they push the other way | **No.** They push slightly the same way. With 12 of them the scatter for a whole net is 28 in place of 25 |
| Another depth | Not tried. The depth that the force needs, about 3, is larger than the 1 used here, and larger depths scatter more |

*To keep in mind.* D has 20 places on a small round world, where space bends strongly. "Frozen" means that places kept their neighbours for as long as I watched. I have not shown that such a world is a crystal, only that it does not flow.

## 7. A choice about what the net is

**Behind this stands a question that I had passed over.** In the trial all kinds of matter stand on *the same* net. Only so can they push together. But our first sentence says that how we cut the world is our doing. **If the net is only a drawing, then nothing obliges two kinds of matter to use the same one.** Each may be averaged over all drawings by itself. Then no net ever feels more than one kind, and one kind leaves space liquid.

| | The net is a thing | The net is only a drawing |
|---|---|---|
| Do all kinds share it? | Yes | No |
| With 24 kinds | **Frozen. Gravity lost** | Liquid, as with one kind |
| What is space made of? | Cells | **Not of cells.** A smooth shape stands behind the drawings |
| Does our law choose that shape? | It would | **No. It is given** |

*The second column saves gravity, and it costs the idea that the world is made of cells.* It is close to [the other version](TONES_NOT_CELLS.md) of the theory. And it is ordinary physics of fields in a bent space, with drawings used for calculating.

**In both columns the shape of space came from outside.** *I have not tested a world that chooses it.* That is the full question of the reviewer, and it is open: a sum over shapes *and* nets, with the law of gravity in it.

## 8. Where this leaves us

- **The rule "one net for all, built anew" is out for our world,** if the small round world tells the truth about the freezing.
- **The rule "each kind its own drawings" passes on paper,** and it makes the net a tool and not a thing.
- *Gravity's own ripples were not in it.* On a fixed net their push was [a thousand times](matter_active.json) that of matter. They may freeze space even without any matter. **That is the next thing to find out,** and it can end this form of GRUT. *(See [section 10](#10-the-score-and-why-i-do-not-trust-it-as-an-ending).)*

## 9. Do gravity's own ripples freeze space? *(frozen)*

**Written and pushed before the test was run.** Gravity's ripples run round in closed ways too, and they push the net as matter does. *A first look:* on 48 nets of 12 places their weight has almost no price per cell, −0.05, but it scatters by 7.6 for a whole net. One kind of matter scatters by 1. **So they push about as hard as eight kinds of matter, and four kinds had brought space to the edge.**

**The test.** [Program](own_ripples_freeze.py) 12 places in a flat closed box, the net built anew at every step. The places wander by their chances, weighted with gravity's own closed rounds and *no matter at all,* in two runs. Beside them: no weight, which must flow. 24 kinds of matter, which must freeze as before. And own ripples together with one kind of matter. *What is looked at:* how far each place has gone at the end from where it was at half time, with the common drift taken off. One means that it is still there, nought that it can be anywhere.

| | |
|---|---|
| Below 0.2 in both runs | **Liquid.** The form lives |
| Above 0.5 in both | **Frozen.** With one net for all, gravity destroys itself |
| Otherwise | Not decided |

*If one of the two controls fails, nothing is said. What is put in:* the calm flat world, the law of size times turn once, and that ripples which would lower the cost without end are counted by the size of their cost and not by its sign. *I do not know what will come out.*

## 10. The score, and why I do not trust it as an ending

[Raw score](own_ripples_freeze.json) · [runs](own_ripples_freeze_runs.json)

| 12 places in a flat box | Still where they were | |
|---|---:|---|
| No weight | −0.05 and −0.04 | Liquid, as it must |
| 24 kinds of matter | 1.00 | Frozen, as before |
| **Gravity's own ripples, no matter** | **0.98 and 1.00** | **Frozen** |
| Own ripples and one kind of matter | 0.97 | Frozen |

**By the rule: gravity's own ripples freeze space.** Both controls came out right.

*Then I looked how it happens.* [Program](how_ripples_freeze.py) The push falls and falls, from −20 to −52, and the places run into nets on which some ripples cost almost nothing. My way of counting takes ripples to be weak. Then a ripple that costs nothing counts without end, and it draws all places to it. **In truth such a ripple would grow until it is no longer weak, and then it costs something.** So I have let every ripple cost at least a certain amount:

| Least cost of a ripple | Still where they were |
|---|---:|
| None, as scored | 0.99 and 0.99 |
| 0.1 | 0.98 |
| **1** | **0.00. Liquid** |

*One run each for the last two.* **So the answer hangs on what a very soft ripple counts, and my law does not say.** That is the weight of the lengths themselves, and it is the same open place as in section 2. *The score stands. But it is a score for weak ripples, and it does not end this form of GRUT.*

> **What has been found: whether space flows or freezes is decided by how its softest ripples are counted. That is now the one question on which gravity in a changing world hangs.**
>
> *Added the same day:* [our own sentence does not decide it, and no rule on the cells can fulfil that sentence.](WHERE_THIS_FORM_ENDS.md)

For matter it is not so. The weight of 24 kinds is never without end. *That part of the bad news stays.*

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. Two enter: that places are thrown evenly by volume, and that cells are built by empty spheres in the shape of space. **B/C stands, with zero confirmed novel predictions.**
