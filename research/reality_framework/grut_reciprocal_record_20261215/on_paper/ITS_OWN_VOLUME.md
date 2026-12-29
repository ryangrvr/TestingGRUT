# Its own volume

29 December 2026. The question is the reviewer's:

> **Does our law determine the total volume of a closed spacetime, or what it costs to change it?**

The cost of changing the volume is what is called *dark energy* if it is the same everywhere. Sections 1 to 3 are corrections and calculation. **Section 4 was frozen and pushed before its test was run.**

## 1. What I take back

The reviewer has [found three mistakes](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8174021982) on [the last page](ELSEWHERE.md). *They are right in all three.*

1. **"Dark energy cannot be constant" does not follow.** There are [known equations](https://arxiv.org/abs/1306.3021) in which a shared energy does not act, and a constant is left over all the same. *Minus a quarter of the mean density* is right for one stripped-down model: dust, a finite history, nothing left over. Our four sentences do not lead to just that one. A closed system also need not be finite in time.
2. **The fifteen numbers are an argument and not a proof.** Each of them can be as large as one likes, and an unlimited supply of whole numbers can hold any amount. *My argument needs more:* that the fine world has to pass through a coarse one without loss. A law can also be exact for everything that a coarse division shows, and keep more in the fine one. **So that road is not closed.** I had said it was.
3. **"A smooth difference stays where the mass is" is too strong.** It can have a tail that fades. In the test it was not seen from 6 steps on. That is measured, and stands.

## 2. Two universes

The reviewer's [two universes](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8174043095) are closed, with six cells each and no outside. In one all twenty walls have 30 halves, in the other the ten around one place have 26. Their volumes differ by 13.1 percent. *I have calculated the same.*

**It was open whether both occur in our law. They do.** I have joined the six cells with the actual rule, all fifteen pieces shared by two cells and nothing left over. [Program](closed_world.py)

- The cells go together in one way only: neighbours are mirror images of each other. That is how a closed space has to be.
- What comes out is a product: *six swings, one for each cell, times one factor for the joining.*

| Closed universe | Factor of the joining | Its phase |
|---|---:|---:|
| all 30 | 0.58 | 0.00 |
| 30 and 26 | 0.51 (*corrected in section 6:* 0.54) | 0.01 from a half turn |

**So a uniform energy would weigh the two differently, and our law does not forbid it.** In the smallest units one has a volume of 178.9 and the other of 155.4. An energy C everywhere changes their relative weight by 23.5 times C in the exponent. *That what everything shares cannot act is therefore not a consequence of our law. It is a further assumption.* The sentence in the ledger holds for a change that all *histories* share, and energy everywhere is not such a change.

## 3. What the law says about size

*By its form it says nothing.* If all walls are made twice as large, the turns stay and size times turn doubles. The volume becomes four times as large. A price of volume would be a term that grows with the *square* of size. There is none in size times turn. *It could still be hidden in what the rule adds: in the state of the five pieces, in the swing, or in the joining.* That can be measured.

## 4. Measured *(frozen)*

**This section was pushed before its test was run.** The price is told in the smallest units, in which a wall of size j counts j. *In these units a price without a reason to be small would be about 1.*

**In a cell.** Even cells with 20 to 46 halves on every wall. The swing is fitted with height, start, a part that fades with size, and a price of volume.
- *"No price":* the swing fits within 5 percent of its height, the best price is at most 0.005, and a price of 0.02 fits at least twice as badly. *"There is a price":* the best one is 0.02 or more.

**In the joining.** Nine closed universes with 26 to 42 halves.
- *"No price":* the factor stays between 0.4 and 0.8 and does not go with size by more than the power 0.2, and its phase is within 0.1 of nought or a half turn. (Not counted for the phase are even worlds whose j leaves 2 when divided by 3. There the pilots gave a phase of 0.5, at every size alike.) *"There is a price":* power 1 or more, or a phase of 0.5 or more.

*Expected:* no price in either.

## 5. The score

[Raw score](closed_world.json)

**No price of volume in a cell: yes.** The swing of 14 cells fits within 0.5 percent of its height. The best price is **−0.0003.** With a price of 0.02 it would be off by 17 percent.

**No price in the joining: no.** *By my own rule there would be one,* since two of the nine universes had a phase far from nought, 1.23 and 0.53.

## 6. A mistake of mine

Such phases are not possible in an even universe, because there it goes over into its mirror image if one renames its places. So I looked for a mistake, and found one. When the six cells are joined, each shared piece has to be translated from the way one cell looks at it into the way of the other. *For the three pieces that the last three cells share I had left that out.* With it all even universes have the phase nought, to four digits, and also those which I had wanted to leave out of the count.

**So the score of the joining says nothing about the law. It has measured my mistake.** The two factors in section 2 have to be corrected as well. They are 0.58 and **0.54,** and the phases are nought and a half turn exactly.

*And the test was too easy.* In universes that are so regular the phase is nought by symmetry alone, whatever the law says.

## 7. Asked again, without symmetry *(frozen)*

**This section was pushed before its test was run.** Twelve closed universes. Fifteen edges are taken by chance, and from them the twenty sizes, 20 to 46 halves. No two cells are alike. Each has a known volume. *If the joining had a price of volume, the phase would run with it.*

- *"No price":* the phases are within 0.3 of nought or a half turn (mean square), the price that fits best is at most 0.005, a price of 0.02 fits at least twice as badly, and the factor does not go with size by more than the power 0.3.
- *"There is a price":* the best one is 0.02 or more, and it fits within 0.3.

*Expected* from four pilots: no price.

## 8. The last score

**No price of volume in the joining: yes.** [Raw score](closed_uneven.json) In twelve closed universes without symmetry, with volumes from 95 to 348, the phases are off nought by 0.014 in the mean square and by 0.05 at most. The best price is **0.000.** With a price of 0.02 they would be off by 0.88.

## 9. The answer

> **Our law determines neither the volume of a closed spacetime nor what it costs to change it.**

- **The cost is nought,** as far as I can measure it: within 0.003 (*corrected,* I had given the best fit, 0.0003) in units in which 1 would be natural. *That is Einstein's law without a cosmological constant.*
- **The volume is free.** Nothing holds it. If each wall counts as often as it has ways, larger universes weigh more and more, and the sum over sizes does not settle.
- *Nought by its form, and not by a principle.* Nothing in the four sentences forbids a price. The reviewer is right that this would be a further assumption.

**And this has a consequence that can be compared with the sky.** Under Einstein's law without a price of volume, ordinary matter can only slow the expansion. *It is seen to speed up.* **So GRUT's law, as it stands, does not describe the expansion of our universe.** This does not rest on the extra assumption of the last page. It rests on the law itself, and on the step from single cells to a whole world, which has been [put in](ELSEWHERE.md#9-what-this-does-not-mean) and not derived.

## 10. Where a price could come from

*Estimates on paper, no simulation.* What is seen is 2.8 · 10⁻¹²² in the smallest units.

| Origin | What it gives | Against what is measured |
|---|---|---|
| The law itself | 0 | The expansion would slow down |
| The world is closed, so its volume is finite, and volume and price cannot both be sharp | about 10⁻²⁴² | 120 powers of ten too small |
| The jitter of the pieces, one unit of it for each place | as seen, if places are 0.09 mm apart | **Not possible.** Then [the pull would differ](ELSEWHERE.md#8-the-score) by some ten percent at two steps, 0.2 mm. [It was measured down to 0.05 mm](https://arxiv.org/abs/2002.11761) and is right |
| The volume that belongs to a fixed number of places is uncertain by √N (*corrected:* I had written that the number scatters. [And it does not carry over to our law](VOLUME_AND_COUNT.md#3-volume-and-its-price-are-partners)) | about 10⁻¹²¹ | **The right order.** [Known for long](https://arxiv.org/abs/astro-ph/0209274) and not ours. Data [do not decide yet](https://arxiv.org/abs/2307.13743) |
| One number put in by hand | as seen | Fits, and explains nothing |

The second and third road are closed by these estimates, as far as an estimate can close them. *The third one joins two of our own results:* how the pull differs close to the mass, and that no price is in the law.

**The fourth is the only one that has the right size without a number to choose.** There volume is counted in places, and a count by chance is never sharper than its square root. *I have thrown the places by chance in all our worlds, and never asked whether the law does so.*

## 11. The next question

*Withdrawn on the same day. This would not have decided it, and [here is what does](VOLUME_AND_COUNT.md).*

**Does the law leave the number of places free, and if so, how much does it scatter?** If it is fixed, or does not scatter as √N, the fourth road is closed too. Then the only thing left is one number put in by hand, as in Einstein's theory. It can be asked of a closed universe of a few cells, which can now be calculated: *one cell can be divided into five by putting a place into it. What weight does the rule give to the two?*

The ledger gets one line more to think about, and none leaves: *what volume costs.* B/C stands, with zero confirmed novel predictions.
