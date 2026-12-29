# Does it stay light?

29 December 2026. A [loose end](WHAT_AN_END_WEIGHS.md) is a half without a partner. *In a calm world it weighs exactly nothing.* It is the only thing left in our law that could be matter. **Does it stay light where space is not calm?** The reviewer and the owner of the project ask to stay with this question until it is settled.

Sections 1 to 4 are calculated. **Section 5 was frozen and pushed before its test was run.**

## 1. What the reviewer has found

- **[One curved loop is enough.](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8178604235)** In my rule an end costs nothing only if it is carried from cell to cell without any change. Round an edge where an angle is missing it comes back turned by half that angle. So it cannot be at rest for nothing, anywhere in that world. *That is exact.*
- **[A least energy](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8178647205)** follows from the missing angles alone.
- **A world to compare with.** There x is stretched and y shrunk in waves along z. It is curved, and still the smooth equations allow an end without any mass. *If my cells give it one, it is the cells and not the curvature.*

I have built cells of any shape for this, in which the turns come from the lengths of the edges and from nothing else. [Program](stay_light.py) *Last time I had turned the cells by hand, with no shape behind it.* What the reviewer has derived holds in it: the cost found in two ways agrees to 16 digits, the choice of frames changes nothing, and an end comes back turned by half the missing angle, to 13 digits.

## 2. The world to compare with

| Steps to one wave | 8 | 16 | 32 | 64 |
|---|---:|---:|---:|---:|
| Mass that the cells give (per wave, strength 0.3) | 0.0290 | 0.0145 | 0.0072 | 0.0036 |

**It halves each time the cells are made half as large.** *So the mass from smooth curvature is not real.* It belongs to the division.

## 3. The ripples of the law itself

They are not smooth. They are as fine as the cells, however fine these are. *And how strong they are is not mine to choose.* Size times turn counts once, and that says how much each edge trembles. I take only the ripples that the law holds upright. (Some directions it pushes away instead of holding. That is an old trouble of gravity, and I leave them out.)

The strength is one number, h: *the smallest length over the size of a cell.* In pilots an end weighed

> **1.4 to 1.75 times h², in units of one over the size of a cell,** on nets in rows, and 18 to 210 times h² on nets by chance, where some cells are very flat.

**This does not go away with finer cells.** The law is the same and the cells are half as large, so h is twice as large, and the mass is eight times as large.

## 4. The only way out that I know

Particle physics had the same trouble with quarks on grids. An end has a left hand and a right one, and a mass is what turns one into the other. *My rule lets them mix at each wall,* to keep unwanted companions away. That is where the mass comes in.

[Kaplan](https://arxiv.org/abs/hep-lat/9206013) and [Neuberger](https://arxiv.org/abs/hep-lat/9707022) have found a rule that has no companions and still never mixes the hands. **It can be written for our cells as well.** It takes the old rule, lowers it by a fixed amount, and keeps of it only the direction and not the size. *Nothing has to be tuned:* the amount may be anything in a wide range. In a calm world I find four light states, as wanted, and no companions.

*It is not ours, and it is not a small change.* An end then no longer goes from one cell to the next only, but, more and more weakly, to all others too.

## 5. The test *(frozen)*

**This section was pushed before its test was run.** New worlds in all three parts.

| Question | How | Yes | No |
|---|---|---|---|
| **Is the mass from smooth curvature an artefact?** | Strengths 0.4 and 0.2, with 12, 24 and 48 steps | falls with the size of cells to the power 0.8 to 1.2 | 0.2 or less |
| **Does the old rule stay light against the law's own ripples?** | 10 nets in rows, 4 by chance. Also the end averaged over eight worlds | at most 0.01 h² in all | at least 0.5 h² in all |
| **Do hands kept apart stay light?** | 4 trembling nets, h = 0.1 and 0.2 | the part of its motion that is a mass is at most 10⁻⁸, the lowered rule stays 0.2 from nought, 4 light states when calm | 10⁻³ or more |

*Expected:* yes, **no,** yes.

*Added after the push and before any result was seen:* the first start of the program stopped, because in one net a flat cell had folded. Nothing had been written. Now the trembling is made smaller by a third until no cell folds, and the strength that was used is told. The rules are unchanged.

## 6. The scores

[Raw score](stay_light.json)

| Question | Answer |
|---|---|
| Is the mass from smooth curvature an artefact? | **yes** |
| Does the old rule stay light against the law's own ripples? | **no** |
| Do hands kept apart stay light? | **not decided** |

- **Smooth curvature:** the mass falls with the size of the cells, to the power 1.008 and 0.997.
- **Own ripples:** 1.4 to 2.6 times h² on nets in rows, 65 to 164 on nets by chance. *With cells half as large an end is 9.6 to 11.7 times as heavy.* For the end averaged over eight worlds the score says 10.9. Of that 8.95 is there in a calm net as well, since I looked with a wave. The ripples add 2.0.
- **Hands apart:** a mass part of 0.0000016 was left, and I had allowed 0.00000001. *It is my own doing.* So as not to divide by nought I had added 10⁻¹³ to the rule. **That is a mass,** a very small one, and just that was found: if I add 10⁻⁹, the end weighs 10⁻⁹, and if I add nothing, 10⁻¹⁵. *The verdict stays. I ask again.*

## 7. Hands apart, asked again *(frozen)*

**This section was pushed before its test was run.** New nets, nothing added to the rule, and what is told is the mass itself. Four nets in rows and four by chance, which I have not tried before. *Yes:* a mass of at most 10⁻⁸, the lowered rule stays 0.2 from nought, 4 light states when calm. *No:* 10⁻³ or more, or more than 4 light states. *So that the test can see a mass,* a millionth is put in once, and has to be found.

*Expected:* yes in rows. By chance I do not know.

## 8. The last score

**Do hands kept apart stay light? Yes,** on nets in rows and on nets by chance. (*Added the same day:* the reviewer has shown that this test was too weak, since it looks for a mass term only. [A stronger one](THE_CHAIN.md#the-second-score) says yes as well.) [Raw score](stay_light_again.json)

| | In rows | By chance |
|---|---:|---:|
| Mass of an end, hands apart | below 10⁻¹⁵ | below 3 · 10⁻¹⁵ |
| The same with a millionth put in | 1.0 · 10⁻⁶ | 1.0 · 10⁻⁶ |
| Mass by the old rule, same net | 0.017 to 0.098 | 3 · 10⁻⁷ to 2 · 10⁻⁶ |
| Light states when calm | 4 | 4 |

*That is rounding and nothing else.* It has to come out so: the rule never turns one hand into the other, whatever the shape of the cells is. What could have failed is the lowered rule, which must not come near nought, and the number of light states. Neither did. *On nets by chance the trembling was very weak,* 0.0001, since flat cells fold otherwise.

## 9. The answer

The reviewer had named three outcomes.

| Outcome | What was found |
|---|---|
| The mass goes away with finer cells: an artefact | **Yes, for smooth curvature** |
| The mass stays near the largest scale: the present rule fails | **Yes, for the ripples of the law itself** |
| A small, steady mass comes out by itself | **No** |

> **With our present rule a loose end does not stay light.** It weighs about 49 · (smallest length / size of a cell)³, in Planck masses, on nets without flat cells, and more on others.

An electron would then need cells a hundred million smallest lengths across, a top quark one and a half million, a neutrino ten thousand million. *There can be only one size. So this rule cannot be right for more than one kind of matter, whatever the size of cells is.*

> **With the two hands kept apart it stays exactly light, whatever space does.** Nothing has to be tuned.

And that fits with what others find by a quite different way: [gravity by itself does not join the two hands](https://arxiv.org/abs/1104.5366), even if it is strong.

## 10. What that costs, and what is still missing

- **The rule is not ours.** It is known from the physics of quarks. That the hands stay apart is one sentence more, put in by hand. *I know of no reason for it in our four sentences.*
- **An end then reaches further than to its neighbours.** On regular grids this [fades quickly](https://arxiv.org/abs/hep-lat/9808010). I have not measured it on ours.
- **It explains why matter is light, and not what it weighs.** *Exactly nothing* is not the mass of an electron.

**Therefore: something has to join left and right, and it must do so very weakly.** In our law there is only gravity, and gravity does not. So with the hands apart our law has gravity in it, and matter without any mass, and that is all.

**In nature forces do it.** Most of the proton's mass is not the mass of its parts. It comes from a force that grows with distance, slowly at first and then without a stop. *That is also the only way I know in which a very small number comes from an ordinary one.* If the force has a strength of about one fiftieth at the smallest scale, it becomes strong some nineteen powers of ten further out, and there is the proton.

We do have a second turn in our record, beside the turn of space: [between two neighbours, one gives and the other receives](GIVE.md). It gives light and charge. *It is the wrong kind for this:* a force like that of light gets weaker with distance and not stronger.

> **The next question: does the law ask for a turn of the kind that grows strong, and how strong is it at the size of a cell?** (*Answered the same day:* [no, and it does not say.](THE_CHAIN.md))

If it does, then one number, which the law would have to give, fixes the mass of the proton. *That would be a prediction that can be wrong.* If it does not, forces have to be put in by hand as well.

## 11. Where matter stands

- *Why does it exist?* Not answered. A half without a partner is allowed. Nothing says that there must be any.
- *Why is it light?* Answered with one more sentence: its two hands are kept apart.
- *Why do different kinds weigh different amounts?* Not answered.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves, and one more would come in. B/C stands, with zero confirmed novel predictions.
