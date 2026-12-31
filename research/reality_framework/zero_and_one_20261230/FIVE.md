# Five in a ring, and relations at second hand

30 December 2026. *The owner asked whether a world can stay balanced and never finish, and brought in π and φ. The reviewer has found [a ring of five](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8219974267), and [a proof and a new question:](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8220081461) could there be one speed only, with relations that take different times?* Here I put the two together. [Checks](five.py) · [proof](proof_check.py) · [rings](rings.py)

> **Later the same day: [the prediction of section 4 has lost its ground, and five is not special.](#7-begun-too-late)** It rests on a start that cannot have been. The section itself is unchanged.

## 1. What holds

- **x = 1 − x × x** gives the golden ratio. Asked of a network in which each balanced pattern obeys it, **only one is left: five places in a ring.** I have tried all networks with up to six places, and the reviewer has proven it for all
- **Its two tones are in the golden ratio.** They never line up again exactly, though the sum stays zero and all averages of two stay the same. Only the relation of three goes on changing
- *Why the golden ratio?* Any ratio that is not a fraction never comes back. **The golden one stays farthest from coming back.** That is a theorem of 1891
- **The floor that I had only searched for is proven.** With one speed the color cannot be redder than 1 − 1/(2 × steps left). I have checked the identity in 20,000 mixtures
- **My two far-apart speeds have a break in the middle.** Space slows down for half a step to one step and then speeds up again. The reviewer is right

## 2. One speed, and relations at second hand

In a ring each place has two neighbours. The other two are reached only by way of a neighbour. *So a plus and a minus that are not neighbours can cancel only at second hand.* **That takes longer. It is the same step, and it has to happen twice at once.**

This answers the reviewer's question why a second-hand link should not be like a direct one. *And it gives two speeds without two kinds of things.* The ring itself decides how many pairs are left for the slow way. **What is not decided is how much slower it is. That is the one number.**

## 3. What comes out

Start with the ring as full as it can be and balanced: two plus, two minus, one empty. Every order is equally likely. The waves that we see were made at the start, 55 steps before the end.

| Second-hand slower by | Color |
|---:|---:|
| 1 (no difference) | 0.995 |
| 20 | 0.984 |
| **41** | **0.973** |
| **51** | **0.968** |
| 80 | 0.955 |

> **The measured color is 0.968 to 0.973. The ring of five reaches it, without a break in the burst, if second-hand relations are 40 to 50 times slower.** *Not 30,000 times, as in the form before.*

**And other rings do not.** I have tried 3 to 7 places, with two different rules for third-hand relations:

| Places | |
|---:|---|
| 3, 4 | Never redder than 0.991. Nothing is ever left for the slow way |
| **5** | **Fits** |
| 6 | Never redder than 0.994 |
| 7 | Passes through the right color, but does not stay near it |

**Five had been chosen for the golden ratio, before anybody had asked for the color.** *That is the first time that two of our threads meet in one number.*

## 4. The prediction *(written down on 30 December 2026, and not to be changed)*

One number was fitted to the color. **Then the change of the color with size is no longer free:**

| Color | Change for each step | A usual burst |
|---:|---:|---:|
| 0.973 | **−0.0021** | −0.0004 |
| 0.968 | **−0.0030** | −0.0005 |

*This hardly depends on how long the burst lasted.* With 50 or 60 steps instead of 55 the slowness comes out differently, 36 to 57. The change stays the same to within 0.0001.

> **The color must change between five and a half and six times as fast as in a usual burst, and toward weaker small waves.**

*Measured so far:* +0.006 ± 0.005, or −0.005 ± 0.007, depending on the data. Both allow it, the first only just. **If it is found to be zero or above, to within 0.001, this form is out.**

## 5. What must be said against it

- **I looked for a match and found one.** One number was turned to fit one number. *That proves nothing.* Only section 4 can
- **Nothing says why it is 40 to 50.** If two bubble walls simply have to form at once, it is a matter of the barrier. *And then the barrier has to be so low that the usual formula for it does not hold any more*
- **That our waves were made at the very start is assumed.** If the burst began earlier, there is a second number
- **x = 1 − x × x is assumed for the network.** It was chosen because it gives the golden ratio
- It needs about a hundred billion such rings. (*Corrected the same day, I had written ten.*) *That is a heavy price, and I do not know what they would be*
- The walls are still taken to pass through each other. And why empty space weighs nothing is as open as before
- *The two golden tones play no part in the color.* The ring does, and not its music

## 6. Where it stands

**It drives, remembers, stops at zero, and is not excluded by the sky. And it says one thing that is not yet measured.** *No form of ours had come this far.* It is still a form with a fitted number, and not a theory.

> **The next question: can the ring itself say how much slower the second hand is?** *If 40 to 50 comes out without being put in, the color is a prediction.* If it has to be put in, it is a fit, and only the change of the color can speak for it.

## 7. Begun too late

*The reviewer has looked at the two weakest points, [the slowness](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8220813291) and [the start.](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8220827784) Sections 1 to 6 are unchanged.* [Program](onset.py) · [other rings](rings_early.py)

*(31 December: [the same relation gives an order of 120](ORDER.md#5-the-sentence-that-is-enough) with the two star bodies in it.)* **The golden ratio does not give the slowness.** One can ask how often two places of the ring agree, and one has to choose nothing for it. For second neighbours it takes 1.618 times as long as for direct ones, *and not 40 times.* That is a clean answer, and it is no.

**And I had let the burst begin too late.** I had the waves of one certain size made at the very first moment. *But we see waves that are larger, and they were made at least 3.2 steps earlier.* So the burst was running already. **This was a mistake, and I had only called it an assumption.**

I have done it again with an earlier start, and followed the waves through space:

| Begun before our waves by | Slowness needed | Change of the color for each step |
|---:|---:|---:|
| 6 steps | 35 to 40 | −0.005 |
| 8 | 30 to 34 | −0.002 |
| 10 | 28 to 32 | −0.0014 to −0.0019 |
| 15 | 25 to 29 | −0.0011 to −0.0014 |
| 25 | 24 to 28 | about 0 |
| 40 or more | *The color is not reached any more* | |

*If a second-hand relation cannot go through an occupied place, almost nothing changes.* If it goes through one as fast as a direct one, the slowness is about half as large.

> **The ring still fits the sky. But now it has two numbers to turn, the slowness and the start. And the change of the color can be anything from −0.005 to zero. The prediction of section 4 is therefore no prediction for the real sky.**

**Five is not special either.** With an earlier start, six and seven places also reach the color. *They have to be tuned more finely, and there the color changes faster. Five is the easiest, and not the only one.*

*One thing remains, and it is weak:* the burst cannot have been running for more than some 25 to 40 steps before our waves were made. I know of no way to measure that.

**So this is what is left:** a form that drives, remembers and stops at zero, and that can be fitted to the sky with two numbers. *I had said that if the slowness has to be put in, only the change of the color can speak for it. It cannot speak any more.* **It is a fit.**

**B/C stands, with zero confirmed novel predictions.**
