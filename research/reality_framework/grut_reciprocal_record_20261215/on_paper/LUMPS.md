# Matter made of contacts that do not add up

27 December 2026. In [our picture](FROM_THE_BETWEEN.md) a thing is a place where contacts do not balance. So far matter still had [a rule for reading lengths](KINDS_OF_MATTER.md#7-what-this-says), chosen by hand. Can it be left out? [Test](lumps.py)

## 1. Two ways not to add up

- **At a cell.** What its contacts carry does not add up to nothing. That is a loose end, as charge is in [give and receive](GIVE.md). For turns in space it is known from loop quantum gravity: a line that ends is a [particle with spin](https://arxiv.org/abs/gr-qc/9401011).
- **Around a contact.** The angles by which the cells around it turn do not add up to nothing. A small wedge of space is missing there, or is too much. I call that a **misfit.** In Einstein's theory it is a piece of [string](https://arxiv.org/abs/1111.6468). 't Hooft has asked whether [all matter](https://arxiv.org/abs/0804.0328) could be made of such pieces.

**Only the second kind can weigh anything here.** Spin alone changes gravity by something that cancels in the sum over the whole thing. *That is an argument from the known theory of gravity with spin, and I have not tested it.* And [the law of the steps](LAW_OF_STEPS.md) in its present form has no loose ends in it at all.

## 2. What a misfit does, with no rule for lengths

The law says: around every contact the turns add up to nothing. A misfit says by how much they do not, on this one contact. Nothing more is chosen.

- **It pulls along the plane of its contact,** by half its size. That follows from the law, because that is how the size of a contact changes with shape.
- **It cannot be anywhere alone.** The law has an answer only if every place stays at rest. So misfits come in groups that hold each other.

> **What such a group weighs is then no choice either:** its misfits, each times half the size of its contact, and the part of that which lies along time.

*What has to follow for a lump at rest.* If the group stays within a finite piece of space, and every place in it is at rest, then all pull along space cancels. Only the weight is left. That is a [known argument](https://en.wikipedia.org/wiki/Virial_theorem), and here it can be checked digit by digit.

**And one consequence that is not comfortable.** Every contact, whichever way it lies, pulls along space as well. For that to cancel, some misfits have to be of the wrong sign. *At least a third of them, by size.* (A contact pulls along space with a strength between one and two times its misfit. So the wrong ones, at two each at the most, have to make up for the right ones, at one each at the least.) 't Hooft met the same need.

## 3. The test

**Sections 1 to 3 were frozen and pushed before the test was run.**

*Spacetimes.* 12 fresh ones, 30 to 41 places without order, repeated in all directions. All four directions are alike, and one of them is called time.

*Lumps.* In each I take two tubes that run along time, as far from each other as can be, 0.95 wide on each side when places are 1 apart. On the contacts that lie wholly inside I look for all misfits that leave every place at rest. Of these I take three for each tube, each scaled to weigh 1: the smallest there is, and two with much else mixed in at random.

*The question.* How strongly do the two lumps act on each other over long distances? **Einstein's law is 1.** Without the part of his law that makes it Einstein's and not another, it would be 2. Nine pairs, wave numbers 0.2, 0.1 and 0.05, and from the last two what holds for very long ones. Both with [size only and with links](LAW_OF_STEPS.md#4-how-much-do-two-sides-have-to-agree-on). *Control:* steps that do not all count alike.

| | |
|---|---|
| **Misfits alone can weigh something** | In both tubes, on at least 10 of 12 spacetimes. *No:* on 2 or fewer |
| **Nothing but the weight is felt** | Everything else that pulls is below 10⁻⁹ |
| **Einstein's law** | All nine pairs within 1% for very long waves, on every spacetime |
| **Not Einstein's law** | One off by more than 5% |
| Not decided | Between |
| Nothing is said | The control is off by less than 0.3, two lumps share a contact, or an equation is not solved |

*Expected,* from four pilots: yes; below 10⁻¹⁴; within 0.1%. *It can say no:* there may be no such lumps, or a flat cell may spoil them. About two minutes.

*What it would not mean.* The misfits are put in by hand. It does not say why there are any, why a lump holds together in time, how heavy one is, or why weight is positive. Turn all signs round and it weighs −1.

*Everything below was written after the score.*

## 4. The score

[Raw score](lumps.json).

| | |
|---|---|
| Can misfits alone weigh something? | **Not decided.** In both tubes on only 6 of 12 spacetimes. I had asked for 10 |
| Is anything but the weight felt far away? | **No.** All else is below 2 × 10⁻¹⁴ |
| Two lumps on each other, size only | **Einstein's law.** Worst of 54 pairs 0.19% off, middle 0.01% |
| The same, with links | **Einstein's law.** Worst 0.004% off |

The control is off by 135%.

*Why the first is not decided.* A lump needs room, and I had not looked at how much. [The same 12 spacetimes](lumps_after.py) with tubes of other widths, only searched for lumps: at 0.95 wide 18 of 24 tubes hold a lump that weighs, at 1.05 wide 22, at 1.1 and 1.15 wide **all 24.** The smallest lump has 21 contacts among 6 places. *Read after the score.*

## 5. A second test

**This section was frozen and pushed before its test was run.** [Test](lumps_again.py)

Tubes 1.1 wide, in 12 fresh and somewhat larger spacetimes of 42 to 53 places. The questions, the rule and its limits are those of section 3. *Expected:* lumps that weigh in both tubes on all 12, and Einstein's law within 0.3%. *There is no third try.* A minute.

## 6. The score of the second test

[Raw score](lumps_again.json). **All four pass.**

| | |
|---|---|
| Can misfits alone weigh something? | **Yes.** In both tubes, on 12 of 12 spacetimes |
| Is anything but the weight felt far away? | **No.** All else is below 2 × 10⁻¹⁵ |
| Two lumps on each other, size only | **Einstein's law.** Worst of 108 pairs 0.021% off, middle 0.001% |
| The same, with links | **Einstein's law.** Worst 0.003% off |

The control is off by 135% again. Of the misfits in these lumps 40 to 48% are of the wrong sign, counted by size.

**So matter needs no rule for lengths.** A lump of contacts that do not add up pulls on others as a mass at rest does, and nobody has told it how. What it weighs follows from its misfits. Whatever else is in it, from far away it is one number. *Added the same day, after a [review](WHAT_AN_END_WEIGHS.md#11-the-review): that holds for the leading part. Closer in, a lump can also turn space around it, as a spinning body does.*

## 7. What this says, and what it does not

1. **One input goes.** [The rule for matter](KINDS_OF_MATTER.md#7-what-this-says) was put in by hand. In its place there are now misfits. They are put in too, but they belong to the law: they are what it says nothing has.
2. **It is Einstein's gravity again.** That a source at rest pulls by its weight alone follows from the law and from every place being at rest. The test shows that this holds on a spacetime without order, and when only sizes are shared. I have not seen that published, and have searched only briefly.
3. **Weight can have either sign.** Nothing here makes it positive. In nature it always is. That is missing.
4. **It says nothing about which lumps there are.** An estimate, for a lump one Planck length across: an electron would need misfits that leave 10⁻²¹ of a radian, a proton 2 × 10⁻¹⁸. They would have to be that small, or cancel that well. *If sizes come in whole steps, as turns do, small misfits are not natural.* So ordinary particles are not explained by this. They look more like loose ends that weigh almost nothing than like lumps of misfits.
5. **The other half was not tested:** contacts that do not add up *at a cell,* with spin. The law in its present form cannot hold them.

**The next question** follows from points 4 and 5. Give the law loose ends. A loose end alone should weigh nothing, by the argument in section 1. What does it weigh when it moves? If that comes out small by itself, there is something to say about particles. If not, this road ends at Planck-sized lumps. *[Answered the same day](WHAT_AN_END_WEIGHS.md): in a quiet space it weighs nothing, because places balance.*

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
