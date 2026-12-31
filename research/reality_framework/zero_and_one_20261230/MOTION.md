# The law of motion

31 December 2026. *The reviewer has found [a case in which single facts do everything right and the whole is wrong all the same,](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8241143910) and what cures it: every possible combination of facts has to be kept as well. The owner: "Every difference must remain consistent with every other difference it can combine with, throughout its evolution." And: "The most valuable next step is establishing whether GRUT's closed universe actually requires conservation across every possible interference of its relationships."*

## 1. The test, written down before the calculation

**The rule to be tested:** *a thing is found exactly once, whichever way one cuts through the world, and that holds for every combination of facts too.* A cut is a set of places that every fact passes just once.

**GRUT has a law of motion only if all of these hold:**

| | It has to be so that | It fails if |
|---|---|---|
| **1** | There is **only one way** to count how much of a thing goes through a cut, made from the state at the place, that no change alters and on which observers agree | There are several |
| **2** | The rule is needed in full. *Weaker ones do not do:* only for single facts, or only for one way of cutting | A weaker one gives the same law, or the full one does not give it |
| **3** | The law holds **in our own space,** the one that grows, and has enough solutions | It holds in flat space only, or allows hardly anything |
| **4** | It says **what else may act on matter,** and our forces and our relation for mass are among it, in the form that they have | They do not fit in, or anything at all is allowed |
| **5** | With it something can rest, and move slower than light | Everything goes on with the speed of light |
| **6** | **The rule follows from what GRUT assumes already** | It is a new assumption. *Then the law holds only under a condition* |

**What I expect from thinking it through:** *1 to 5 hold.* **6 is the one that counts.** *I think that it follows from three things that we have:* that combinations of states are states (quantum theory), that nothing gets lost or comes in (nothing from outside), and that no way of cutting is given from outside. The third I have [used once before,](GRAVITY.md#4-the-law) for gravity. *I will check whether it could be had more cheaply, from the equality of observers alone.*

---

*Everything below was written after the calculation.* Programs: [motion_law](motion_law.py), [review6](review6.py)

## 2. The verdict

| | | |
|---|---|---|
| **1** | Only one way to count | **Passed** |
| **2** | The rule is needed in full, and it is enough | **Passed** |
| **3** | It holds in our own space | **Passed** |
| **4** | It says what else may act, and ours fits in | **Passed** |
| **5** | Something can rest | **Passed** |
| **6** | It follows from what GRUT assumes | **Passed,** *if "nothing from outside" also means that nobody says from outside how to cut* |

> **By the rule written down before: GRUT has a law of motion for matter.**

## 3. The rule

> **A thing is found exactly once on every cut through the world. That holds for every combination of facts too.**

*That is the owner's sentence, in a form that one can calculate with.* I have tried it in our own space, with crooked cuts:

| What moves how | Found on the cut |
|---|---|
| Single facts that just go on, each by itself | Exactly once |
| **The same facts combined** | **Not once.** *Off by 2 in 100* |
| Another law, cut always at one time | Exactly once |
| The same, cut crookedly | **Not once.** *Off by 10 in 100* |
| **The one law that is left,** any combination, any cut | **Exactly once,** to thirteen places |

*So it is not enough if every single fact behaves. They must fit together.* **What fits together with everything else, always and everywhere, can move in only one way:**

> **How a state changes with time is given by how it changes in space, turned by its spin.**

**This is the equation that Hermann Weyl found in 1929,** *and all matter obeys it as long as it is without mass.* **We have not put it in.** The derivation is the reviewer's. *I have checked it in our own space and carried it on in sections 5 and 6.*

*And how one counts is not free either:* [there are just four numbers](GRAVITY.md#3-the-step) that one can read from a state and that no change alters.

## 4. Does GRUT demand it?

**That was the question. The answer is yes.** *It takes three things, and all three we have:*

1. **Combinations of states are states.** *Quantum theory*
2. **Nothing gets lost and nothing comes in.** *Nothing from outside*
3. **Every way of cutting is as good as any other.** *Nobody outside says what "now" is*

*The third I have used once before, before I knew of this question:* [for gravity,](GRAVITY.md#4-the-law) when no measure was allowed from outside. **So I count it as not new.** *Whoever sees it differently has to say: GRUT has a law of motion under one more condition.*

*Could one have it more cheaply?* **No.** *That all observers are equal is not enough:* they cut the world straight, each in his own way. And there are combinations for which it comes out right on all straight cuts and wrong on crooked ones.

## 5. What else may act on matter

**The rule says more than how matter moves when nothing acts on it.** *It also says what can act at all.* I have counted all that is possible for our sixteen kinds:

| | Number | |
|---|---:|---|
| **Something that turns the inner numbers from place to place** | 1024 | **That is just how forces act.** *Our [twelve carriers](SECOND_HALF.md#3-what-comes-out) are among it* |
| **A link between two states that gets a minus on exchange** | 272 | **That is just our [Higgs relation](SPIN.md#3-what-comes-out)** |
| A push on the spin in some direction | 720 | *In empty space there is no direction for it* |
| **Together** | **2016** | **There is nothing else.** *It is all that there can be* |

> **That forces come in the form that they have, and mass as well, need not be put in. Nothing else would fit together with itself.**

*We had the [forces](FORCES.md) and we had the [relation,](SECOND_HALF.md) but we did not have why they act on matter in just this way.*

## 6. How something rests

*[On the last page](MIRROR.md#5-something-moves) everything went with the speed of light.* **With the link of the second row it is different:**

| Push | 0 | 1 | 3 | 30 |
|---|---:|---:|---:|---:|
| Speed, light = 1 | **0** | 0.71 | 0.95 | 0.9994 |

*It gets closer and closer to light and never reaches it, as in nature.*

**And what is a thing at rest?** *It goes back and forth between its two halves:*

| Time | 0 | ¼ | ½ | ¾ | 1 |
|---|---:|---:|---:|---:|---:|
| Share in the half that feels the weak force | 1 | ½ | 0 | ½ | 1 |

> **To rest is to be turned round again and again. Mass is how often.** *Each half by itself goes with the speed of light, one this way and one that way, and together they stay where they are.*

**It is one thing, and not two that fly apart.** *The reviewer asked for the difference, and it is large* ([program](handoff.py)). In all three cases the middle stays where it was:

| How far spread after time | 0 | 50 | 100 |
|---|---:|---:|---:|
| Two halves that are free | 5 | 50 | 100 |
| Turned round, seldom | 5 | 30 | 59 |
| **Turned round, often** | 5 | **7** | **11** |

*That the middle rests is not enough.* [What I had on the last page](MIRROR.md#5-something-moves) was the first row, and that is no thing at rest. **Only the turning round keeps it together. And how often that is has to be put in.**

*Penrose has drawn it like this, and it is what the known equation of the electron says.* **What comes out is that it can be so. How often, for each kind, [GRUT does not say.](CLOCK.md#4-the-masses)**

## 7. Corrections from the reviewer

- **["It comes out that space speeds up"](PLACES.md#5-how-far-and-what-kind-of-space) holds under one condition.** *If a change is something that **acts**, the tenth gives our space and the eleventh gives none.* If it is something that one **compares,** the eleventh gives a space too, and that one is curved the other way. **With us changes act: that is the [third assumption.](GRUT.md#2-what-is-assumed)** *I stay with it, and say it now*
- **"One middle" is too much.** *Every observer has a different one, and none is marked out.* A [blank beginning](ONE_PASS.md#2-does-expansion-give-time-its-direction) could mark one, and that is put in
- **That at a place there is only what is made of its two facts** *is an assumption (number 14), and not only a definition.* [I had called it passed.](MIRROR.md#2-the-verdict) **It is passed under this condition**
- **A single state can never say exactly where it is.** *In a region that is 3 in 100 of all space the best one can do is to find it 6 times in 100, twice as good as guessing.* For real things that are somewhere it takes very many states. **We do not have that yet**
- *The reviewer has a [comparison of four facts](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8241078606) that tells before-and-after from side-by-side:* 9 to 1 against 1 to 9. **Right.** The old clock could not do that. *I have done it with nine places of which only tables of chances were handed over:* [four hidden pairs were foretold](handoff.py) to thirteen places, and there are four directions and one of time, as it should be

## 8. What must be said against it

- **All these equations are known,** *since 1928 and 1929.* New for us is that they are not put in
- **It is the law for one thing at a time.** *Many together, and that they come and go, is not in it*
- **It says how forces act on matter, and not how the forces themselves move**
- *How strong, and how heavy: still nothing*

## 9. Where it stands

| | |
|---|---|
| How does matter move? | **In the only way in which everything fits together with everything** |
| Why do forces act as they do? | **For the same reason** |
| What is mass? | **How often a thing is turned round** |
| How do the forces themselves move? | *Open. That is the next question* |

> **GRUT now has what it never had: a law of motion that follows from its own idea.**

**B/C stands, with zero confirmed novel predictions.**
