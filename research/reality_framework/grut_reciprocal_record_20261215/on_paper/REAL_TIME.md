# The law in real time

28 December 2026. Until now all tests of [the law of the steps](LAW_OF_STEPS.md) took time to be one more direction of space. [Two pages ago](SIZE_AND_TURN.md#5-what-it-rules-out) that turned out to be the weak spot: with whole turns it makes a horizon hold too little. Here the law goes into real time. *Section 1 to 3 are worked out. Sections 4 and 5 were frozen and pushed before their tests were run.*

## 1. In real time there are two kinds of contact

A contact is a surface between two cells. In real spacetime it can lie in two ways.

| | **It lies in space** | **It reaches through time** |
|---|---|---|
| What stands across it | One direction of space, and time | Two directions of space |
| So what it does there is | **A boost,** a change of speed | **A turn** |
| Does that come back to where it was? | Never | After one round |
| So its size is | **Any size at all** | **In whole steps** |

The law gives a phase of *size times turn*. A thing that comes round after a full circle can only have a size in whole steps. A thing that never comes round can have any size. *So "turn or boost?" was the wrong question. A contact is one or the other by how it lies.* In worlds cut at random about half are of each kind.

**This is known.** Models with [both kinds](https://arxiv.org/abs/gr-qc/0011037) are from 2000. What it does for us:

- **A horizon is cut through contacts that lie in space.** They are boosts.
- **No number is needed.** The number near 0.39 came in because I had counted the sizes of contacts *in space* in whole steps. With size times turn at its word they are not counted at all. *So "there is no number in the law" is right again, in real time only.*
- **The whole steps are in time.** The smallest one that a half can make is 4π Planck areas.

## 2. Why a step in real time is no harder

The law has square roots in it, and in real time these go bad: the size of a contact that lies along a light ray is zero. But for small changes of a flat world the roots cancel. Size times turn becomes a ratio of plain products of the lengths, and one program covers both cases. *Checked against the old program: the same to twelve digits when time is like space.* What stays is that some of these ratios get very large near a light ray. **That is where it can fail.**

## 3. What a cut costs when its contacts are boosts

[Exact sums](what_a_cut_costs.py), [numbers](what_a_cut_costs.json). I use that a boost which keeps before and after apart has *k* sinh(2π*k*) states ([from here](WHAT_OTHERS_FOUND.md#1-a-contact-may-be-a-boost-and-not-a-turn)). *That is taken over and not derived from our law.*

**Cells that touch are no trouble.** The reviewer had shown that for turns [three walls of one cell cost something](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8132821062): three turns can cancel to nothing, and the fourth wall forbids that. **Boosts of this kind never cancel to nothing.** It is a known fact about them: put any number together, and nothing is never among what comes out. So this cost is exactly zero.

**What each contact holds over what it must:**

| Size of the contact | 1 | 3 | 10 | 100 | 1000 |
|---|---:|---:|---:|---:|---:|
| Turns | 0.17 | 0.10 | 0.05 | 0.01 | 0.001 |
| **Boosts** | 0.89 | 1.02 | 1.03 | **1.006** | **1.001** |

**One trouble is left.** *How many contacts are there on the cut?* If any number is allowed and each has a name of its own, a horizon always holds too much, by 1 to 11 percent in the cases I tried, however large it is. If the contacts have no names, the surplus dies out as the horizon grows, 6, 4, 2 and 1 percent for sizes 10 to 10,000. Then there are few contacts, and they get larger with the horizon. *Names are ours, so the second is what "no outside" asks for.* But a contact whose size depends on the whole horizon is odd. **I read it so: what a horizon holds does not say how large its contacts are.** Something else has to. That is open.

## 4. First test: does the law hold in real time? *(frozen)*

**This section was pushed before its test was run.** [Test](real_time.py)

*Worlds.* Places thrown at random into real spacetime, cut into cells. Fresh ones: with links, 8 of 32 places and 4 of 100. With contacts that agree [only on size](LAW_OF_STEPS.md#8-the-score-of-the-second-test), 8 of 16 and 4 of 30.

*What is done.* A push goes through as a long wave, at 0, 0.6, 0.95, 1.05, 1.5 and 20 times the speed of light. The answer is compared with Einstein's, for all six kinds of push at once. Three lengths of wave, each twice the one before. Then the speed of a free ripple is read off, from pushes near the speed of light.

*What is fixed.* One factor, 4. It is taken from the old case, where time is like space.

*Rule.*
- **"Einstein's law":** for the longest wave at least 95 of 100 readings are within 1%, none is off by 10%, and the usual miss falls by more than 3 at each doubling. **"Not Einstein's law":** more than half are off by 10%. Else **"not decided".**
- **"The speed of light":** the worst is within 0.1%. **"Not":** half are off by 1%. Else "not decided".
- *Nothing is said* if more than two worlds of an arm fail the checks (the box is full, an empty world stays at rest, the sums are solved), or if the control is off by less than half. Control: 4 worlds in which some cells count for more than others.

*Expected,* from pilots: Einstein's law for both, 0.01 to 0.1% off for the longest wave, and the speed of light within 0.02%. *It can say no:* one contact in thousands is almost a light ray, and in real time a world may have notes of its own that spoil the answer. I saw such spikes in 3 of some 30 pilots. The program counts them.

*What it could change.* If it fails, the law of the steps is a law of worlds without real time, and the theory loses its fourth sentence. *About two minutes.*

## 5. Second test: does matter on the parts have weight? *(frozen)*

**This section was pushed before its test was run.** [Test](parts_weigh.py)

[Matter that lives on the parts of space](WHAT_OTHERS_FOUND.md#3-matter-on-the-parts-of-space-themselves) has no mass at rest. So it has to weigh **as light does:** it feels slowed clocks *and* stretched rulers, and a mass bends it twice as much as slow clocks alone would.

*What is done.* Spaces without order of 125, 250 and 500 places, four of each. The clock is slowed in a gentle wave, then the rulers are stretched, then both as around a mass. How do the lowest notes answer? This is compared with the exact answer in a space without cells. *Control:* only the marks are moved, and nothing in truth. Then nothing must happen.

*Rule.* **"It weighs as light does":** for 500 places every answer is within 15% of the full one, the control is below 10%, and the usual miss falls by more than 1.8 from 125 to 500. **"It does not":** any is off by 30% on average. Else "not decided".

*Expected:* yes, the worst near 10%, for contacts. *It is less of a test than the first.* That such fields come out right for finer and finer cells is proven in mathematics. It checks that what we use is that field, and how fast it gets there. *Half a minute.*

**What follows without a test.** Slow all clocks alike, and all its notes fall alike. So the weight of this matter, as a clock feels it, *is* its energy, exactly, on any space. And since the pull it exerts is the same number read the other way, that is its energy too.

## 6. The scores

[Raw score of the first test](real_time.json). **The law of the steps gives Einstein's law in real time,** for links and for contacts that agree only on size. [Raw score of the second](parts_weigh.json). **Matter on the parts weighs as light does.**

| First test, longest wave | Links | Size only |
|---|---:|---:|
| Usual miss | 0.01% | 0.01% |
| Worst miss, of 66 readings each | 0.56% | 0.14% |
| Falls at each doubling of the wave by | 4.0, 3.6 | 4.0, 3.1 |
| Speed of a ripple, usual miss | 0.006% | 0.004% |
| Speed of a ripple, worst miss | **0.24%** | 0.05% |
| So the speed is | **not decided** | **that of light** |
| Contact nearest to a light ray, 0 is on it | 0.000009 | 0.00002 |

- The control is off by 100%. One world in each arm failed a check and is not read. Two were allowed.
- **For links the speed is not decided.** My limit was 0.1% and one world was over it. There is no second test. *Looked at [afterwards](real_time_after.py):* in that world the miss falls to 0.01% for waves four times as long. So I think it is light, and the score stays.

| Second test, answer to a mass, 500 places | Measured | Exact |
|---|---:|---:|
| Numbers on places | 1.05 | 1 |
| Numbers on contacts | 0.47 | 0.5 |
| Numbers on walls | 0.99 | 1 |

The worst miss is 8%, and it falls from 31% at 125 places. Slow clocks alone and stretched rulers alone come out right as well. *For contacts it is a half because these fields have a direction, and a turn by a right angle costs them half.* Light is a field of this kind.

## 7. What this settles

1. **The weak spot is closed for a quiet world.** Time need not be a direction of space for the law to hold.
2. **The clash of [the page before last](SIZE_AND_TURN.md) is gone, for large contacts.** The contacts of a horizon lie in space. They are boosts, they hold what they must, and no number is put in. *Two things are taken over from others:* the count of boosts, and that a horizon holds what it does.
3. **Matter on the parts can take the place of the [loose end](WHAT_AN_END_WEIGHS.md).** It has weight, and the hum of space cannot give it a mass. *What gives it one is open.*

## 8. What I found on the way, and it is a problem

In 4 of 24 further worlds the answer had spikes: at some waves it became very large. With time like space there were none in 24. So I counted, on fresh worlds, [how many ways to change a world cost almost nothing](own_notes.py) ([numbers](own_notes.json)):

| 8 worlds of each size | 16 places | 32 | 48 |
|---|---:|---:|---:|
| **Time like space:** ways that lower the sum | 16, always | 32, always | 48, always |
| Ways that cost nearly nothing, beside the six long waves | 0 | 0 | 0 |
| **Real time:** ways that lower the sum | about 133 of 238 | 264 of 478 | 389 of 718 |
| Ways that cost nearly nothing, beside the six long waves | 1.9 | 4.4 | 6.9 |

**With time like space it is exactly one for each place,** in all 24 worlds. That is how much of a place's own size can swell. All else costs something, and there is a gap.

**In real time there is no gap.** The ways that cost nearly nothing grow with the world, so a large one is full of them. *They are short notes of its own, about as short as the cells.* Some may be ordinary short ripples. I cannot tell them apart yet.

*What it means, as I read it.* In a world cut in one fixed way, a long ripple can lose itself in these short notes, and change its pitch, because the cut is without order in time too. But light reaches us from the far end of the sky with its pitch in order. That is the same trouble as [with glass](GLASS.md), and worse. **So a real world cannot be one fixed cut.** Either all cuts count at once, or the cut must not matter exactly, and not only for long waves. For links [others have shown](https://arxiv.org/abs/1404.5288), for small changes, that the law itself passes for some changes of the cut, but that no way of counting with a short reach does. So the first is what I would try. *How strong the effect is I have not worked out.* **[Now I have](TONES_NOT_CELLS.md#7-the-scores):** strong enough to rule out fixed cells of Planck size.

## 9. The theory now

*This was overtaken the same day: [the theory without cells](TONES_NOT_CELLS.md#9-the-theory-now).*

1. **There is no outside.** Nothing may depend on how one looks, counts, cuts or names.
2. **What there is are contacts.** One that lies in space is a boost and has any size. One that reaches through time is a turn and has its size in whole steps.
3. **A world is a set of tones that agree.** That gives places, neighbours and distances.
4. **A change counts as size times turn.** That is gravity, *and now also in real time.*
5. **Matter** is numbers on the parts of space, and places where the turns do not add up.

| Open | Where it stands |
|---|---|
| All cuts at once | **The main question now.** Section 8 says that it cannot be put off |
| How large contacts are | A horizon does not tell |
| What gives mass, one hand alone, three families | Not touched here |
| The pitches | Put in |

**What next.** *Does the answer still depend on the cut if a few cuts of the same piece of spacetime are added up?* For a small piece that can be done exactly, and [the reviewer's way of moving a cut](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8132988383) is the control. If adding up makes it worse, the theory has no quantum law of this kind.

*It is known physics reached from here. It predicts nothing new.* No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
