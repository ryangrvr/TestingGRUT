# The same, and different

31 December 2026. *The researcher has checked [the deciding test](SHAKE.md) in two ways and agrees with GRUT 1.0. Their [second direction](https://github.com/ryangrvr/TestingGRUT/blob/3a5185e797de722d314e5a6a3bffaeee3ff15add/research/direction_20270101/DIRECTION_2.md) asks what is missing for matter to be left over, and whether that is also the reason for three families.*

## 1. The thought

**The Higgs relation says "both halves are the same". Our first line says that everything has its opposite. So what is the opposite of "the same"?** *It would be a relation that says "different", and it could only hold between different families.*

**The researcher found two things with it:**

- *Matter can only be left over if there are two heavy relations of the Higgs kind that tie **different** families together.* With one family that is impossible
- *In an older form of GRUT there was a rule that got lost:* **own = shared.** If there is as much "different" as "same", and weight is a tie there and back, then three is the smallest number of families in which all have weight. And the tau comes out right from electron and muon

## 2. The tests, written down before the calculation

| | It has to be so that | It fails if |
|---|---|---|
| **1** | **Weight is a tie there and back (tie × tie), and that follows from the laws of GRUT 1.0,** *with no part put in for it* | One has to put something in. *Then the tau is a coincidence for us, and "own = shared" ends here* |
| **2** | **As much "different" as "same" is the lowest place of a hill made only of products of four,** *for a whole range of its numbers* | It holds only if a number is tuned |
| **3** | **Our own parts know a tie that says "different".** *I go through all ties that two of our sixteen parts can have, and look which of them hold only between different families, without putting that in* | There is none, or I have to choose it by hand |
| **4** | **With two heavy ones of this kind the right amount of matter is left over:** 2.5 · 10⁻¹⁰ per portion of heat. *Nothing may cancel finer than 1 in 100 for the weights of the neutrinos, and there must be a k that leaves fewer than 3.13 kinds and holds the Higgs relation* | One of them fails |

> **GRUT 1.1 only if all four hold.** *If not, 1.0 stays what it is, and what has been learned is written down as a road and not as a part of the theory. Then 1.0 goes into the main repository.*

**What I know beforehand.** *I have thought about 1 on paper, and I expect it to fail: in our law a tie turns one half into the other, so there and back brings one to the same half again. And I expect 2 to fail, since "one" and "eight" cannot be exchanged. About 3 I have a suspicion that it holds. 4 I do not know: I see one more way in which the heavy ones could give the neutrinos too much weight, and I do not find it mentioned.*

---

*Everything below was written after the calculation.* Programs: [different_weight](different_weight.py), [different_ties](different_ties.py), [different_matter](different_matter.py)

## 3. The verdict

| | | |
|---|---|---|
| **1** | Weight as a tie there and back follows from our laws | **Fails.** *Our own law says the opposite* |
| **2** | As much "different" as "same" comes by itself | **Fails.** *It has to be tuned* |
| **3** | Our own parts know a tie that says "different" | **Holds.** *Just one kind, and it brings two relations of the Higgs kind* |
| **4** | Two of them leave the right amount of matter | **It can be done,** *but only if one chooses by hand which families they tie* |

> **By the rule written down before: there is no GRUT 1.1.** *GRUT 1.0 stays what it is. The "different" is a road, and not a part of the theory.*

## 4. Why weight is not "there and back"

**In our law a tie turns one half of matter into the other.** *Two ties in a row bring you back to the half where you started. Three turn you round again, four bring you back.* So there and back can never be the tie that joins the two halves, and that tie is what weight is.

**What our law does say is this:** *there and back is the **square** of the weight.* That is the known E² = p² + m². At rest a thing is turned round again and again, and weight is how often. **It is one tie, not two.**

*There is one other place where a square could come from: each end of a tie brings how much of it is there. But then up and down quarks would have to have the same ratios, for their left halves are one thing. They do not: the lightest up quark weighs 1 part in 80,000 of the heaviest, the lightest down quark 1 in 900.*

- **So electron, muon and tau are a coincidence for us.** *It may be more than that in nature. But we have no reason for it, and I do not count it*
- **"Three is the smallest number" does not hold in general either.** *It takes for granted that ties are plain numbers. In quantum theory they carry a phase, and with one of 1 and one of i two families already do it*

**And the hill:** *there is only one place at which the shares are equal, and it moves if one changes any of its numbers.* One and eight cannot be exchanged, so nothing holds it there. **Of 1,500 hills drawn at random, 1 in 1,000 comes within 1 in 100 of it, and that is chance.**

## 5. The tie that says "different"

**This is what I like best on this page.** *The fourth look has ten basic steps. A tie from one half to the other can be made of one step, of three, or of five. An even number leads back into the same half.* I have written down all of them, 256 in number, and nothing is put in but that:

| Made of | How many | If one exchanges the two parts | So it can tie |
|---|---:|---|---|
| **One step** | 10 | *Stays the same* | A family to itself. **The Higgs relation is one of them** |
| **Three steps** | 120 | ***Turns round*** | **Only different families** |
| Five steps | 126 | *Stays the same* | A family to itself. *Among them the one that would make a neutrino its own opposite* |

*Why only different ones? Two things of matter cannot be in the same state. That is the rule that gives atoms their size.*

> **So "different" is there by itself: it is the tie by three steps.** *For one family there is none, for two there is one, for three there are three.*

**And in it there are exactly two relations of the Higgs kind.** *The researcher had found, by quite another way: it takes two, both heavy, and they must tie different families.* **That is just what the tie by three steps brings.** I had not expected that they fit so exactly.

**One more thing comes with it.** *"The same" and "different" never mix, however the families are mixed.* So the first way in which the heavy ones could spoil the weights of the neutrinos is closed by itself.

**To be honest:** *the mathematics is known. Physicists call it [the 120, and it is antisymmetric in the families.](https://arxiv.org/abs/hep-ph/0406262)* And out of the 120 I have taken the two that look like the Higgs relation, as we did with the ten.

## 6. How much matter is left over

> *Later the same day: [this holds only if the two are not mixed with each other.](NAMES.md#5-what-i-found-on-the-way) If they are, what the strong force does on the way down is enough to leave something over.*

**If the ties act alike on all sixteen parts, nothing is left over, exactly.** *The two then have nothing in common, and a preference needs both.* So they must act differently on quarks and light parts, as those of the Higgs relation do. That is not forbidden, but it is chosen.

**Then there is a second way in which they give weight to the neutrinos,** *with an electron, a muon or a tau on the way.* It cannot vanish for ties of this kind. It is smallest if only the electron is on the way.

| Which families they tie | Enough matter without any chance cancellation | If 1 in 100 may cancel |
|---|---|---|
| Drawn at random | *Never, in 12,000 draws* | ***Never,** at most 3 in 100 of what is needed* |
| Two families only | *Never* | *Rarely, 6 in 10,000 draws* |
| **Three families, directions chosen by hand** | **Yes, 1 in 1,000 draws, up to 5 times what is needed** | *Yes, 4 in 100 draws* |

- **With three families it can be done, and with two only by a chance cancellation.** *That is a link between "why three" and "why matter", but a weak one: it hangs on how light the electron is, and that is put in*
- **It fits into the window:** *k from 1.13 to 1.5, and 3.09 to 3.13 kinds of neutrinos.* The two heavy ones weigh between 4 · 10¹¹ and 6 · 10¹² GeV
- *They pull on the size of the Higgs relation about twenty times harder than the swing does. The old riddle gets worse*
- **It would need twenty to fifty more numbers, and it foretells nothing that one could measure.** *So I would not take it into the theory, even if it were allowed*

*I had written that I saw one more way to spoil the neutrinos that the researcher had not mentioned. That was unfair: their count of allowed ties already leaves it out.*

## 7. What it says, and what stays open

- **Known now:** *what the missing piece would look like, and that our own parts have a place for it.* Nobody has to bring it from outside
- **Not known:** *why it should be there, why it ties just these families, and why with these strengths*
- **What would make it a part of the theory:** *a reason from our own two lines that fixes the directions.* Without that it is a story with too many free numbers

**[GRUT 1.0](GRUT.md) is unchanged, and goes into the main repository.**

**B/C stands, with zero confirmed novel predictions.**
