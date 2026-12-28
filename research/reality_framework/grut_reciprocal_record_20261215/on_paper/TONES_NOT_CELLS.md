# Tones, not cells

28 December 2026. [The page before](REAL_TIME.md#8-what-i-found-on-the-way-and-it-is-a-problem) ended with a problem: in real time a world that is cut in one fixed way has short notes of its own, and a long wave can lose itself in them. Here I work out how bad that is, and take out the part of the theory that causes it. *Sections 1 to 4 say what is proposed. Sections 5 and 6 were frozen and pushed before their tests were run.*

## 1. What is wrong

We have two pictures side by side. In one a world is made of **cells that touch.** In the other it is made of [tones that agree](WORLD_FROM_TONES.md). *I had treated the cells as the thing itself, and the tones as a way to describe it.* It has to be the other way round.

**How to cut a world into cells is our doing.** That is the first sentence of the theory. A law written for cells keeps to it for long waves only. For short ones the cut shows. *So the cells break the first sentence, and the tones do not:* nobody chooses how a world sounds.

## 2. The change

> **A world is a list of tones and how they combine. There are finitely many of them. Cells are a drawing we make of it.**

If a space has only finitely many tones, up to some highest pitch, then a set of enough places carries everything there is to know about it, and **any other such set does as well.** In the theory of signals this is the sampling theorem: a piece of music with a highest pitch can be written as numbers at single moments, with nothing lost, and at many choices of moments. [Kempf](https://arxiv.org/abs/1010.4354) proposed in 2010 that space is like that, *continuous and discrete at once.* It also [works in real time](https://arxiv.org/abs/1210.0750) without breaking the rule that all speeds are alike.

**The law is a sum over the tones.** Each tone counts by its pitch, up to the highest, and nothing else enters. Then no name, no place and no cut is in the law. *That is exact, and not only for long waves.* Chamseddine and Connes [proposed it in 1996](https://arxiv.org/abs/hep-th/9606001). It was not on our record.

**Matter is what sounds.** The tones have to be tones *of* something. We have one candidate: [matter on the parts of space](WHAT_OTHERS_FOUND.md#3-matter-on-the-parts-of-space-themselves). So there is one object, call it *D*, the rule by which that matter moves. The law of gravity is a sum over the pitches of *D*. The law of matter is *D* itself.

## 3. What follows from it

| | How |
|---|---|
| **A wave is not lost,** at any pitch | A plain wave is itself a tone. Nothing in the law ties it to another. And for light and ripples the law sees no change with pitch at all, because what it sees of them is zero |
| **The law of the steps** | It is what the sum over tones says about bends, for long waves. So it stays, and all tests of it stay |
| **No sum over cuts** | There are none. All worlds at once is a sum over all *D*. Such sums [have been studied](https://arxiv.org/abs/1510.01377) for small ones |
| **The sign of gravity** | *Tested below.* The October sum counts force carriers against matter and comes out [tiny or negative](SIZE_AND_TURN.md#7-the-rest-of-the-review). Here only matter sounds, and all of it with one sign |
| **The strength of gravity** | One over it is 8/π times the square of the highest pitch, for three families of 16, times a number near one for how the sum ends. So the highest pitch is near 0.6 of the Planck mass. *One number is traded for another, but the size is right* |
| **Forces** | Let names differ from place to place. Then *D* has to be corrected, and the corrections behave as force fields. That is an old result of Connes. For sets of 16 it gives [the forces of Pati and Salam](https://arxiv.org/abs/1304.8050) |

## 4. The price

1. **It is no longer our own.** With this change the theory is, in its main lines, the one of Connes and Chamseddine, with matter on the parts as the thing that sounds. Our way there is different. Their results come with it, *and their failures:* the mass of the Higgs was predicted at 160 to 180 GeV, which is wrong. A further field [repaired it afterwards](https://arxiv.org/abs/1208.1030).
2. **Places are not sharp.** With finitely many tones no place is exactly somewhere, and in the language of places the law reaches far.
3. **Real time is not solved.** In real time the sum over tones has no end. The cut-off works there. What the sum is does not follow from it.
4. **The energy of empty space** comes out enormous, as always. If the *number* of tones is fixed, it drops out of the law and becomes [a constant of the world](https://arxiv.org/abs/1409.2471) that nothing fixes. That is what [we had in October](../../../../GRUT_III/03_PREDICTIONS_AND_FALSIFIERS.md) by another way.
5. **What becomes of contacts?** They belong to the drawing. So the whole steps in time and the count of what a horizon holds are read off a drawing too, and have to be found again from the tones. *I have not done that.*

## 5. First test: how fast is a wave lost in a fixed cut? *(frozen)*

**This section was pushed before its test was run.** [Test](fixed_cut.py)

*What is done.* 24 fresh real spacetimes of 40 places, cut at random. A ripple and a wave of light go through, at the speed of light, at three wavelengths. The law of the cells ties them to everything else that world can do. Where that has notes that cost nothing, the wave goes over into them for good. I count how much, for four choices of how near to nothing counts.

*What it means.* If the loss is *c* times the square of (spacing times *k*), then after a way of 1/(*c a² k³*) two thirds of the energy are gone. Here *a* is the spacing of places and *k* is 2π over the wavelength.

*Rule.* **"It is lost":** *c* is between 0.08 and 0.20, the same within 25% for all wavelengths and within 20% for three smearings. **"It is not":** *c* is below 0.01. Else "not decided". *Control:* 6 worlds with time like space, where nothing can be lost. There *c* must fade by more than 2 as the smearing gets less, or nothing is said.

*Expected,* from pilots: lost, with *c* near 0.12 for both. *It can say no,* and then cells may stay. *Half a minute.*

## 6. Second test: does light hear gravity, and with which sign? *(frozen)*

**This section was pushed before its test was run.** [Test](light_hears.py)

[Plain tones hear gravity](WORLD_FROM_TONES.md#2-two-things-that-were-put-in-and-may-not-have-to-be): their number grows where space is bent inward. *With that sign a sum over tones would make masses push each other away.* Matter on the parts has two kinds of tones. One is plain. The other lives on the contacts and has no source, and it is light. **For light the known mathematics of a sharp joint gives, for each length of joint, twice what a plain tone hears, less the turn itself.** The second is larger, so the sign is the other one.

*What is done.* 12 fresh closed spaces, glued from 8 to 15 equal cells. Their tones of light are worked out on fine meshes and counted, and what grows with the joints is read off. It is compared with the exact number. Nothing is fitted.

*Rule.* **"Light hears gravity, with the sign it needs":** all 12 are within 6%, all are negative, and they go together with the prediction better than 0.97. **"It does not":** off by 25% on average, or together worse than 0.7. Else "not decided".

*Expected:* yes, within 2%. *It can say no:* the joints are sharp, and a field with a direction may hear more at a sharp joint than the formula has. *Half a minute.*

## 7. The scores

[Raw score of the first test](fixed_cut.json). **It is lost,** ripples and light alike. [Raw score of the second](light_hears.json). **Light hears gravity, with the sign it needs.**

| What is lost in a fixed cut | Ripples | Light |
|---|---:|---:|
| *c*, in *c a² k³* | 0.124 ± 0.005 | 0.117 ± 0.005 |
| The same for all wavelengths within | 2% | 3% |
| The same for three smearings within | 8% | 2% |
| Control: fades by | 7.6 | 4.9 |

**What that means for places one Planck length apart.** Green light would not notice, not even across the whole sky. But light of 10 TeV would lose two thirds of its energy in 14 light minutes. *Such light was [seen from a burst](https://arxiv.org/abs/2310.08845) about two billion light years away.* To let it through, places would have to be ten million times closer than a Planck length. **So the world is not cut into cells of Planck size in one fixed way.** That holds if light lives on the cells as here, and if nothing in the law makes up for it. *It is the clearest argument against a picture of our own that we have had.*

| What light hears at the joints, 12 spaces | |
|---|---:|
| Worst miss from the exact number | 1.3% |
| Goes together with it | 0.9996 |
| Louder than plain tones by | 3.0 |

All matter on the parts together, four plain sets and two of light, then hears bends with the sign that makes masses attract. *To keep in mind:* only 7 of the 12 spaces have different sets of joints, because small gluings repeat. And the exact number is known mathematics. What was open is whether light on real glued cells follows it.

## 8. Where it gives a number, and the number is wrong

In this theory gravity and the forces come out of one sum. **So they have to ask for the same highest pitch.** [Worked out](highest_pitch.py) from the measured strengths, with nothing fitted ([numbers](highest_pitch.json)):

| | Highest pitch, in GeV |
|---|---:|
| **Gravity,** if the sum ends in a plain way | 7.7 × 10¹⁸ |
| **The forces,** in the way of Pati and Salam, three choices of further fields | 2 to 6 × 10¹⁵ |
| The same, [as published](https://arxiv.org/abs/1507.08161), up to | 6 × 10¹⁶ |

**Corrected the same day: [the miss is 16 to 410](DOORS.md#5-door-d-the-wrong-number-was-partly-my-mistake).** I had set the height of the sum to one, and the forces fix it. *What I had written:* they miss each other by a factor of 100 to 3,000. With the known particles alone the three forces do not even meet among themselves. My first line agrees with the published one, 2.4 and 2.5 × 10¹⁵, so I trust the sums. One can save it by letting the sum end in a way that counts gravity 10,000 to 10 million times stronger. *That is a number put in by hand to hide a miss, and I do not do it.*

*This is good and bad.* Bad, because as it stands the theory is wrong here. Good, because for the first time it is wrong **by a number** and at a known place. In section 3 I called the strength of gravity "the right size". Taken alone it is. Together with the forces it is not.

## 9. The theory now

*Changed the same day in one point: [the tones leave gravity alone](WHERE_WE_STOP.md). That goes back to our own law, and the miss of section 8 is gone with it.*

1. **There is no outside.** Nothing may depend on how one looks, counts, cuts or names. *Now this holds exactly, and not only for long waves.*
2. **A world is finitely many tones that agree.** Places, neighbours and distances follow. Cells and contacts are a drawing.
3. **The tones are tones of matter,** which lives on all parts of space alike.
4. **The law is a sum over the tones.** For long waves it is size times turn, which is gravity.
5. **Forces are what it takes when names differ from place to place.**

| | Works | Does not, or open |
|---|---|---|
| Space from tones | For worlds that grow, up to 960 places | Which pitches: put in |
| Gravity | Law, sign, light speed, real time for long waves | Its strength does not fit the forces |
| Waves | Not lost at any pitch | |
| Matter | Weight, no mass from the hum, the pattern of one family | What gives mass. One hand alone. Why three families. *[Two of these have an open door now](DOORS.md)* |
| All worlds at once | The question is well put: a sum over all *D* | Not worked out, least of all in real time |
| Horizons | Right in the drawing, for large contacts | To be found again from the tones |

**It is not all working.** The parts now fit one sentence each, and the worst fault of the last page is gone. *Most of what is left is where the approach of Connes and Chamseddine has been stuck for years as well,* so I should not promise it falls quickly.

**What next.** The two highest pitches. In our form matter lives on *all* parts of space, and theirs does not. So the other fields that come along are not the same, and those decide where the forces meet. *Which fields come with matter on the parts can be worked out on paper, with no choice left.* Then the number is what it is.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
