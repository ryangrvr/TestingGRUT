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
