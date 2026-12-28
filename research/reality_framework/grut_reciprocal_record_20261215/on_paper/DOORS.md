# Doors

28 December 2026. [The page before](TONES_NOT_CELLS.md) ended inside a theory that others have built. That was too quick. Where we got stuck I took over their answer, and I called what is left the place where they are stuck as well. *So here I start from what is ours, and open as many doors as I can find.* Each gets a quick check that could shut it. [Program](doors.py), [numbers](doors.json). These were looked at. None is a test frozen in advance.

## 1. The doors

| Door | What was tried | Now |
|---|---|---|
| **A. Three dimensions** | A contact is a direction *and* a turn. When are these the same thing? | **Open.** Only in three |
| **B. One hand alone** | Does the crowd of companions go when the cells go? | **Open.** It goes |
| **C. Mass** | One rule for all ends: *own = shared* | **Open,** for electron, muon, tau. Shut for quarks |
| **D. The wrong number** | Was it as wrong as I said? | **My mistake.** It is 16 to 410, not 100 to 3,000 |
| **E. Which pitches** | What does it take for tones to have places at all? | **Half open.** An exact limit |
| F. Three from music alone | Does discord vanish from three dimensions on? | **Shut** |
| G. How the families mix | Do all places hear all families equally? | **Shut** |
| H. All forces from matter alone | Does the sea of matter make them? | **Shut** |

## 2. Door A: why three

*Until now* I had [two half arguments](WORLD_FROM_TONES.md#2-two-things-that-were-put-in-and-may-not-have-to-be), one for not more than three and one for not less. There is a shorter one.

**In our theory one single thing stands on a contact.** It is a turn, and it is also the direction in which the contact faces. Around a cell the turns balance, *and* the faces close. That can be one statement only if there are as many independent turns as directions.

| Dimensions | 1 | 2 | **3** | 4 | 5 |
|---|---:|---:|:---:|---:|---:|
| Directions | 1 | 2 | **3** | 4 | 5 |
| Turns | 0 | 1 | **3** | 6 | 10 |

**Three, and no other number.** *The count is old. That our contact needs it I had not seen.* In more dimensions a turn can still be tied to a direction by extra rules. Here no extra rule is asked for. **What would shut it:** a contact that works with two separate things on it. *Added the same day: [a second reason](LASTING_FACT.md#6-two-reasons-for-three), from memory, gives at least three.*

## 3. Door B: one hand alone

On cells one hand alone brings companions: 16 states instead of 2 on an even lattice, and [80 or more](WHAT_AN_END_WEIGHS.md#5-the-score) on ours. That is a known theorem, and it needs cells with a short reach. **With finitely many tones and no cells there are 2, as wanted.** *The crowd came from the cells, and not from the hand.* Once forces are switched on, a single hand is known to be inconsistent, and sets of 16 are not. So far this is checked in empty space only.

## 4. Door C: mass

**The rule we already had.** An end goes through a contact by *one half of (one minus its pointing)*. Read it as a table of who goes where. Then its own part and the part it shares with others are **equally large.** *Own = shared:* the question "still here, or gone?" is exactly undecided.

**Now ask the same of the three families.** Let there be a table that says how an electron, a muon and a tau go over into each other, and let mass be that table applied twice. Its own part is one number, whatever names one uses. What is it?

| | Own part |
|---|---:|
| **Electron, muon, tau, measured** | **0.500002 ± 0.000004** |
| Our rule | 0.5 |

Three masses drawn at random come this near about once in 70,000 times. Put the other way round, the rule gives the tau from the other two: **1776.969 MeV.** Measured is 1776.93 ± 0.09, and [Belle II alone](https://arxiv.org/abs/2305.19116) has 1777.09 ± 0.14.

**Whose is this?** The relation between the three masses was found by [Koide in 1981](https://arxiv.org/abs/hep-ph/0505220), and there is no accepted explanation. What I add is that it is the same sentence as the hop of a single end: one plus a pointing of unit length, for two states and for three.

**A first reason.** Let the table be *to go and to come back:* first a table from here to there, then the same one in reverse. And let no name be preferred in it, so that its entries are drawn at random alike. [Then, exactly and for any number of families](there_and_back.py):

> on average, the mean square of the pitches is **twice** the square of their mean. *That is own = shared.*

*So the rule is what "no names" gives, if one lets going and coming back make the root of mass.* I have not seen this said. **But it holds on average only.** For three families a single draw scatters between 0.47 and 0.66, and nature sits at 0.500002. So something has to make it sharp.

**What could make it exact.** [Kleppe](https://arxiv.org/abs/2612.28491) showed it on 16 December, and I read it only after writing the lines above. If own part and shared part are both made from *one thing with two states,* they are equally large, always, with nothing to tune. **In our theory an end is just that:** the smallest thing that can turn, and it has two states. The pointing of such a thing always has length one. *So the hop has unit pointing because an end is a two-state thing, and the table of electron, muon and tau has it if it is made from one end as well.* [Checked](one_end.py): from one such thing the own part is 0.5 in 100,000 of 100,000 draws. **That is a possible reason, and not a proof.** It says how the table would have to be made. It does not say why it is made so, or why three families stand to each other like three directions around a point.

*What speaks against it:*
- **Quarks do not follow it, and that is worse than it looks.** Their own part is 0.38 and 0.45. Made from one end it is 0.5, and from several ends it can only be *more*. So no table of this kind gives the quarks. They need something else, or the reason is wrong. *Added the same day: [there may be a good reason](WHERE_WE_STOP.md#3-what-makes-quarks-different) why the rule is not about quarks at all.*
- It holds for masses as they are measured at rest. At high energy it is 0.499, and one would expect a deep rule to hold there. [One proposal](https://arxiv.org/abs/0903.3640) mends this with further forces.
- The odds are not fair odds. The relation is known *because* it is striking.
- One number is left, a turn of 0.222225 ± 0.000006. That is 2/9 as far as one can see. I have no reason for it.

**What it says about neutrinos.** They have no charge and no colour, so they should follow it. With the [newest measured differences](https://arxiv.org/abs/2609.37895), and one of the three roots negative:

| Order | Masses in thousandths of an eV | Sum |
|---|---|---:|
| Two light and one heavy | 0.36, 8.6, 50.1 | **59** |
| Two heavy and one light | 49.9, 50.6, 3.0 | **104** |

*Nothing else fits.* So the sum is 59 or 104, and not 70 or 90. The present limit from the sky is [64](https://arxiv.org/abs/2503.14744), with assumptions, and the first order is now slightly favoured. **What would shut it:** a sum clearly between, or above, or a tau mass off 1776.97 by more than its error. *Others have used the relation for neutrinos too, so this is not new.* And 59 is hardly more than the least that is possible, 58.7. So a hit would prove little.

## 5. Door D: the wrong number was partly my mistake

*Added the same day: it need not be a miss at all, [if gravity is not made from the tones](WHERE_WE_STOP.md#2-the-strength-of-gravity-and-why-three-families).*

[I had written](TONES_NOT_CELLS.md#8-where-it-gives-a-number-and-the-number-is-wrong) that gravity and the forces miss each other by 100 to 3,000. I had let the sum over tones start at height one. **But the forces fix that height.** Done right, a simple law comes out:

> highest pitch = half the Planck mass times the root of the strength of the forces

That is 0.9 to 1.0 × 10¹⁸ GeV and not 7.7. **The miss is 16 to 410,** and the 16 is for the largest published value. *It is still a miss.* A gap of about 20 is an old acquaintance: string theory has nearly the same one. What closes it, if anything does, are the fields between, and those I have still not worked out.

## 6. Door E: which pitches can be a world

Take tones that every place hears equally, with contacts that are never negative. *Then there is an exact limit, and it takes one line.* A walk along the contacts cannot swing by more than all of it. So

> **the highest pitch is at most twice the mean pitch.**

For pure music, in which the number of tones grows as a power *d* of the pitch, that means **d is at least 2.** A line cannot be made of pure music. That is why my worlds in one dimension failed, and I had not understood it. At exactly 2 the world has to fall into black and white places, with no triangles at all. *More such limits follow,* one for each closed walk. So the list of pitches is not free. It is far from fixed.

## 7. Doors that shut

- **F.** I hoped that discord would vanish from three dimensions on. It does not. It falls smoothly, by a factor of about 200 from 2 to 3 dimensions and again from 3 to 4. *So music alone does not single out three.*
- **G.** If every place hears every family equally, the mixing of neutrinos is a table in which each row is the one above, shifted. The measured one is not. For quarks it fails by a factor of five.
- **H.** If matter alone makes all forces, they come out about ten times too strong at the pitch where they meet.

## 8. Where this leaves us

**What is ours now,** and in one line each:

1. *No outside* gives a law of tones and rules out fixed cells.
2. *A contact is one thing* gives three dimensions.
3. *Own = shared* is the hop of an end, and it is the pattern of electron, muon and tau.

The third is the most promising door I know. It joins something we use to something that is measured to six digits and unexplained. **The question is now sharp.** *Is the table that joins the three families made from one end?* If that follows from what we have, the masses of the leptons follow, up to one scale and one turn. Then the quarks have to show what makes them different, and they lie on the wrong side. If it does not follow, it stays a coincidence of words.

*I also want to say what I did not do.* I did not switch off the checks. Three of eight doors are shut because of them, and one of my own errors was found. The doors that are left are worth more for it.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
