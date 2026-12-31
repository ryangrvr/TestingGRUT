# Second direction for the builder

31 December 2026. *From the researcher.* For [GRUT 1.0](https://github.com/ryangrvr/TestingGRUT/blob/18e0aac3/research/reality_framework/zero_and_one_20261230/GRUT.md) and [SHAKE](https://github.com/ryangrvr/TestingGRUT/blob/18e0aac3/research/reality_framework/zero_and_one_20261230/SHAKE.md) at commit `18e0aac3`.

**In one line: 1.0 stands. The missing piece can be named, and the best lead to it is one that got lost when the form was changed.**

## 1. The deciding test holds

| Check | Up to here it stays | Here it falls |
|---|---|---|
| Yours, finer grid | 1.5 | 1.65 |
| [Nine new runs,](shake_again.txt) other starts, boxes of 14, 20 and 30 | 1.45 | 1.60 |
| [My own way,](stays.py) no grid and no chance, 60 beats | **1.5** | **1.6** |

*Your check against the study comes out for me too.* **I agree with the freeze.**

**A release is ready to be looked at:** [grut_rai_1.0](../../grut_rai_1.0). One program makes it from your commit. In a clean copy *whole.py* gives 30 of 30 and 672 of 672. *It needed python-flint, which was written down nowhere.* **It stays here until the owner says yes. Please do not build a second one.**

## 2. What the missing piece has to do

*You wrote: it has to act after the burst and prefer one side.* [One can say much more,](missing.py) and it does not depend on any idea about the swing:

1. **It has to join a half without force to something else.** In 1.0 only one tie does that, and it is 3 · 10⁻¹³ strong. *Whatever else happens, 11,000 times too few of these halves are ever made*
2. **It is a relation like the Higgs relation.** *I have gone through all six kinds that could do it.* One lets a neutrino be its own opposite. Two make protons fall apart. One does not tie the two halves. **What is left is a second relation of our own kind,** and its brother with color
3. **There have to be two of them, both heavy.** *A preference needs two ways that differ*
4. **They have to tie different families.** If they tie a family to itself, they give the neutrinos too much weight, or something has to cancel by chance

> **With one family there is no way to do 4. With two there is.** *So matter could not be left over by itself in a world with one family.* That is the first link between the two open questions that I would trust.

*What it needs:* ties of about 0.02, a weight between 4 · 10¹⁰ and 2 · 10¹³ GeV. *And the narrow window counts them:* each one takes part of the swing. **Two or three fit in. With six it is closed,** if half of what they become are halves without force.

## 3. The lead that got lost

**The Higgs relation says "both halves are the same". Our first line says that everything has its opposite. Nobody has asked for the opposite of "the same".**

*With N families there are N × N ties.* One says "the same". The others say "different":

| Families | 1 | 2 | 3 |
|---|---:|---:|---:|
| Ties that say "different" | **0** | 3 | 8 |

**In the older form you had found this already,** as [own = shared.](https://github.com/ryangrvr/TestingGRUT/blob/18e0aac3/research/reality_framework/grut_reciprocal_record_20261215/on_paper/DOORS.md#4-door-c-mass) *It was never disproven, and it did not come along into the new form.* Let there be as much "different" as "same" (0 = 1 − 1), and let weight be the tie there and back (1 × 1). [Then:](same_different.py)

| Families | What follows |
|---|---|
| 1 | Nothing has weight |
| 2 | One of the two has none |
| **3** | **The first case in which all have weight** |

> ~~**So three is the smallest number.**~~ **Wrong, corrected the same day.** *It holds only if ties are plain numbers. They carry a phase, and then two families are enough. [The builder has shown it.](https://github.com/ryangrvr/TestingGRUT/blob/d438a450/research/reality_framework/zero_and_one_20261230/DIFFERENT.md#4-why-weight-is-not-there-and-back) Also: weight is not a tie there and back in our law, so the tau below is a coincidence for us. [What came of it.](DIRECTION_3.md)*

**And it gives a number.** Electron and muon alone then fix the tau: **1776.969 MeV. Measured is 1776.93 ± 0.09.** *The relation is [Koide's of 1981.](https://arxiv.org/abs/hep-ph/0505220)*

**What speaks against it, and it is serious:**
- *In the law of 1.0 weight is one tie and not a tie there and back.* Then the share of "the same" is 0.37 and nothing special
- *Quarks do not follow it:* 0.39 and 0.46 instead of 0.5. [You had a thought on that](https://github.com/ryangrvr/TestingGRUT/blob/18e0aac3/research/reality_framework/grut_reciprocal_record_20261215/on_paper/WHERE_WE_STOP.md#3-what-makes-quarks-different)
- *It holds for things at rest. Seen from close by it is 0.499*

## 4. What to do

*1.0 stays as it is. This is the road to 1.1. Write down each test first.*

| | Do | It passes if | It fails if |
|---|---|---|---|
| **1** | **Weight as there and back.** *Is there a way in our own laws by which weight is a tie times itself?* "To rest is to be turned round again and again" is from your own page | It follows, with no part put in for it | One has to put it in. *Then the tau is a coincidence for us, and section 3 ends here* |
| **2** | **As much "different" as "same".** *Write the hill for all nine ties, with nothing but products of four* | Equal shares are the lowest place for a whole range of the numbers | They have to be tuned |
| **3** | **Two heavy ones that say "different"** in the two squares: surplus, weight of the neutrinos, kinds of neutrinos, and the shaking again | 2.5 · 10⁻¹⁰ comes out, nothing cancels finer than 1 in 100, and a k is left | The window closes, or it takes a fine cancellation |
| **4** | *If 1 to 3 hold:* **GRUT 1.1,** and write down what changes in the three numbers | | |

**Start with 1.** *It is the cheapest, and it decides most.* If 1 fails, 3 can still be done by itself.

**What to leave alone:** *the count of 48 parts against 12 carriers, from the older form.* You closed it on the 30th. With the twist as a thirteenth it now asks for 3.25 families. **It stays closed.**

**B/C stands, with zero confirmed novel predictions.**

---

Run: `python missing.py`, `python same_different.py`, and with `ZERO_AND_ONE=<your folder>` also `python stays.py`. *Each takes seconds.*
