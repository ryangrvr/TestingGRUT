# How much must a contact hold?

27 December 2026. A reviewer (ChatGPT) went after [the strength of gravity](WORLD_FROM_TONES.md#10-where-it-can-break) and found a test that needs no Planck length and no Newton constant: [issue 36](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8132230858). It compares two things this work says about a contact. **They do not fit.** This page checks that, says what I had got wrong, why the test is really our own first sentence, and what it rules out. [Measured](size_and_turn.py) ([numbers](size_and_turn.json)) · [ratios](ratios.py)

## 1. The test

- [The law of the steps](LAW_OF_STEPS.md) says: a contact of size *j* that turns by an angle counts as a phase of *j* times the angle.
- A horizon has as much to tell as its surface says. In units of size that is **2π times the size of all its contacts together.** The unknown unit drops out.

So the smallest contact, with size one half, has to account for π, which is 4.53 bits. A thing with two states holds one bit at most.

I worked the list out again in my own way. **All of it holds:**

| What is counted on the surface | Share of what is needed |
|---|---:|
| One two-way state for each smallest contact | 22.1% |
| Contacts of all sizes, in any order | 39.1% |
| Also every simple way to put the surface together | 64.7% |
| Also every way at all | 75.1% |
| Also both ends of each contact by themselves | 96.0% |

## 2. What I had got wrong

- **Two of my pages give the smallest contact two different sizes.** With [size times turn](LAW_OF_STEPS.md) taken at its word it is 12.6 Planck areas. In [the page on contacts](FROM_THE_BETWEEN.md#5-what-has-to-be-done-and-in-which-order) I had 1.9 to 2.8, from what a horizon holds. I never compared them. The test is that comparison.
- **"There is no number in the law"** is right only as long as sizes are not counted in whole turns. What follows from [an empty world at rest](LAW_OF_STEPS.md#2-what-forces-it) is that the phase goes *in step with* the size. That one unit of turn makes just one unit of phase does not follow. *I had taken the turn of a contact about itself for the tilt between two cells, and these are two different motions.* So there is **one number:** how much tilt goes with one unit of turn. In loop quantum gravity it is known as the Barbero-Immirzi parameter. I had set it to 1 without saying so.

## 3. The test is our own first sentence

*An exact statement.* Go once round a contact of a horizon. What is on one side is then in the state that weighs each size *j* by e^(−2π*j*). For every state of that kind

> **information = 2π × size + the logarithm of what the cut weighs.**

So a surface holds just what it must **if, and only if, the cut weighs nothing:** if all that can stand on it, each with its weight, adds up to one. *And that is what "there is no outside" asks for.* Where we cut an empty world is our doing. It must not cost anything, and must not gain anything.

*Corrected on 29 December:* [a cut that is made and undone leaves no trace, whatever its ends weigh](WHAT_IS_PASSED_ON.md#1-a-mistake-of-mine). So this holds for the surface of a horizon, if its contacts stand by themselves, and is not our first sentence.

With the number set to 1 one contact of a cut weighs 0.09 and not 1. **So the law, taken at its word for the smallest contacts, breaks the first sentence of the theory.**

Turned round, the sentence fixes the number. For contacts that stand by themselves it is

> −ln(1 − 1/√2)/π = **0.391.**

It is not put in by hand. The ways to put the surface together do not count here, since they are ways to cut, and cutting is ours. *Others have fixed this number in [the same manner](https://arxiv.org/abs/gr-qc/0407051), with another rule for sizes and another value.*

## 4. Does it come right by itself when contacts are grouped?

That was the reviewer's proposal. A group of contacts turns as a whole by the sum of its contacts, each with its direction. So a folded surface has less turn than its contacts have together. I followed groups of the smallest contacts, up to 344 of them, and for [flat spaces](cuts_by_size.py) up to about 500.

| | Turn of the group over that of its contacts | What it holds over what it must |
|---|---:|---:|
| Contacts lie as in a flat space without order | 0.57, at every size | **0.29,** at every size |
| Nothing keeps contacts in line, every cell in any balanced state | 0.15 at 100 contacts, 0.08 at 340 | **1.4** at 100, **2.5** at 340, and rising |

**It does not.** In line it stays too little. Loose it passes the right amount at some fifty contacts, if I carry the row back, and goes on. The two agree only for a surface folded to just 0.213, and nothing in our law keeps it there. *No rule was frozen for this. Both follow from exact sums, and only the 0.57 is measured.*

## 5. What it rules out

In all our tests [the four directions were alike](LAW_OF_STEPS.md#8-the-score-of-the-second-test), and one of them was called time. Then a tilt is a turn like any other. A turn in four like directions is a left one and a right one, and [both come in whole steps](https://arxiv.org/abs/0711.0146). So the number cannot be anything it likes.

*Exact, by going through all pairs:* for the smallest contact it can be **1, 3, 5** and so on, and nothing below 1. The same holds for one number that fits the four smallest kinds together. **0.391 is not among them.** Larger numbers make it worse, because the cost grows with them.

> **So a theory with whole turns, in which time is just like space, cannot have horizons that hold what they must.** One of three has to go: whole turns, contacts that stand by themselves on a cut, or time being like space.

**The third is the one that is wrong anyway.** Time is not like space. In real time a tilt is a change of speed and not a turn. It does not come in whole steps, and the number is free to be 0.391. *For long waves and quiet worlds it made no difference that we took time to be like space. For the smallest contacts it does.*

*What to keep in mind.* That a horizon holds this much is not measured. It is what quantum theory and gravity together say, and we take it from there. The number holds for contacts that stand by themselves. If neighbours on a cut depend on each other it changes.

## 6. What comes next

**The law of the steps in real time, with the number 0.391 and nothing else put in.** Two questions can be answered exactly for small worlds. Is there still a smallest step that treats [all five cells alike](LAW_OF_STEPS.md#9-the-smallest-step-and-a-review)? And does a cut weigh nothing when its contacts are *not* taken to stand by themselves? The second can say no, and then the first sentence and the law of the steps cannot both be true. *Added on 28 December: [it does say no](WHAT_OTHERS_FOUND.md#6-what-the-reviewer-found-meanwhile) for contacts that are turns, at 0.391. There is [another kind of contact](WHAT_OTHERS_FOUND.md#1-a-contact-may-be-a-boost-and-not-a-turn) for which no number is needed. The law [holds in real time](REAL_TIME.md#6-the-scores).*

## 7. The rest of the review

I ran the programs that came with it, read the proofs, and tried the counterexample on [rings of up to 1025 places](long_ring.py). Its powers go where the reviewer says.

- **October.** The strength of gravity from the particles that are known holds in kind: tiny or negative. In one summary the numbers were [too large by two](../../../../GRUT_III/05_ROAD_TO_COMPLETION.md). It is +1/12 or −1/4, and not +1/6 or −1/2. Corrected there.
- **Tones and gravity.** I had written that counting the tones and the law of the steps [are the same thing](WORLD_FROM_TONES.md#2-what-is-new-in-it). *That is one assumption too many.* What the tones show is that the bend of space has the same **form** as the law. That the law **is** that count, with nothing else in it, I had not said was assumed. If the law stands by itself, the known particles only correct it, and October is no objection. If it does not, October is the hardest one.
- **The hum.** I had written that the scrambling by the ripples of space [builds up with distance by itself](MUSIC.md#7-the-hum-of-space-itself). *That does not follow* from every pitch having the same share. In the reviewer's calculation for low pitches the clock reads 0.81 to 0.83, and I get the same from the program. So this is open again, and the 8 Planck masses are a guess about the highest notes.
- **Worlds from tones.** The reviewer [proved](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8131693906) that the shortcuts of a random network are impossible if all places hear alike at every pitch and the lowest tones are those of a space. *That is the half I could only see in numbers.* The other half is not safe: distances may still grow too fast. My worlds do have weak contacts over long ways, and what they carry grows slowly with size, 14, 17 and 20 at 60, 120 and 240 places.
- **And a check that nobody had asked the worlds to pass.** How often three walkers meet comes out 5% off on average with the rule, and 21% off without it, [in six fresh pairs](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8131815372).

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
