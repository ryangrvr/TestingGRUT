# How large is a world that has no outside?

30 December 2026. *The owner's starting lines: "The universe realized it is nothing, 0 = 1 − 1, but could be something, 1 = 1 × 1." The question here is whether they say how large the whole is.* It is the only place where a closed world and an endless one must differ. Sections 1 to 4 are thought and calculation. **Section 5 is the rule for the test, and it was pushed before the real sky was read.**

## 1. What the two lines alone say: nothing

This can be shown, and it takes three sentences. *Take an endless flat world in which every law holds that is about places and their neighbours. Cut out a block and join each face to the one across from it. Now it is finite, and at every place everything is as before.* So no law about neighbours can know the size, and 0 = 1 − 1, taken at every place and every moment, is such a law.

What fixes a size has to be a sentence about **the whole.**

## 2. The step that I add

1 = 1 × 1 says what a fact is: it gives itself back. We have an old result that belongs to it: [a difference is a fact only if something inside holds it](../grut_reciprocal_record_20261215/live_closure/FOUNDATION.md). There is no outside that could hold it instead.

The first line speaks of the whole: *all of it together is nothing.* Is **that** a fact? Only if it can be held inside. For this there has to be a place that word from every part can reach.

> **The whole is one fact. So it is not larger than what can ever come together at one place.**

**This is an added sentence, and it is mine.** It does not follow from the two lines. One can say that the sum is zero whether anybody holds it or not. *Known physics does not have this sentence, and does not need it.* What speaks for it is that it takes "no outside" seriously. What speaks against it is that nobody has ever needed it.

*Three ways to read it:*

| | What must be able to come together | |
|---|---|---|
| Full | Everything that ever happens, at one place | **Out at once.** The expansion speeds up, and so late events never reach anyone far away |
| **Strict** | Word from every part, at one place | **Tested here** |
| Weak | For any two parts, a place that hears from both | Allows a world twice as large. No sky map can test it |

## 3. The ceiling

Light is the fastest, and time has a beginning. In a world whose growth never ends, light still gets only a limited distance, because space grows away under it. *So the ceiling comes from the growth.* Without growth there would be none.

| In billions of light years, at today's scale | [Calculated](reach.py) |
|---|---:|
| From the beginning until now | 46.2 |
| From now until the end | 16.6 |
| **Together: the ceiling** | **62.8 ± 0.1** |
| The oldest light that we see comes from | 45.3 |

> **No place is farther from the best place than 62.8 billion light years.**

What goes in is measured: how much matter and light there is, and how fast space grows. *And two things are taken for granted.* That growth stays constant, as our [growth rule](THEORY.md) says. And that nothing came before the hot beginning. **If there was an early burst of growth, as many think, the ceiling is gone.** Then this whole page says nothing.

## 4. What is left between ceiling and floor

There is a floor as well. In a small world light goes around, and one would see the same circles twice in the oldest light. Nobody does. So [the nearest copy of us is farther than 0.985 times the width of what we see](https://arxiv.org/abs/2211.02603), which is 89.2 billion light years.

**So the world must be wide around us, and nowhere far from the best place.** That is a narrow gap. A measure for it is the ratio of the two. It has to be at most 62.8 / 89.2 = **0.704.**

[All ten kinds of finite flat world](shapes.py), and [those that are bent like a sphere](curved.py):

| Kind | Smallest ratio found | Under 0.704? |
|---|---:|---|
| Plain, every place alike | 0.6455 | Yes |
| *The same, as a cube* | 0.866 | **No** |
| Half turn | 0.638 | Yes |
| Third, quarter turn | 0.646 | Yes |
| Sixth turn | 0.868 | **No** |
| Three half turns | 0.642 | Yes |
| The four with a mirror | 0.638 to 0.647 | Yes |
| Bent like a sphere | CURVED | |
| Bent like a saddle | [The smallest one there is](https://arxiv.org/abs/0705.4325) would have at least nine times too much space | **No** |

*The numbers are the best that a search has found. For the plain kind the value is a known theorem.*

**And no place is special.** Nothing outside prefers one place to another. In all twisted kinds some places are better than others, as [others have worked out](https://arxiv.org/abs/2211.02603). *Only in the plain one every place is like every other.* This narrows it to one kind:

> **The world is flat, finite, and joined to itself without a turn. The nearest copy of us is 89 to 97 billion light years away. All of space holds only 1.2 to 1.7 times as much as we can see.**

*That is a clear statement, and known physics does not make it.* Most who work on this think that the world is very much larger.

## 5. The test *(frozen)*

**The oldest light is put together differently in such a world.** Only certain waves fit into it. The test asks how well the real sky fits it, compared with an endless world.

- **Worlds:** 300 of the plain kind, drawn evenly from all that are allowed, each in 48,000 positions. [Program](plain.py), with the sky itself [worked out here](sky.py)
- **Sky:** two public maps of the Planck satellite, made in different ways ([SMICA and Commander](fetch_sky.py)), tones 2 to 16. *They are stored and not looked at*
- **Measured:** the mean chance of the sky over all those worlds, divided by its chance in an endless one, as a logarithm
- **Practice:** 40 made-up skies from an endless world and 40 from closed ones not among the 300

| Rule, for both maps | Verdict |
|---|---|
| At most 1 of the 40 closed practice skies is as low as the real one | **The ceiling is out for the plain world** |
| None of the 40 endless ones is as high | **The sky speaks for a world under the ceiling** |
| Else | **Nothing is said** |

**What I know beforehand, and it is not good.** I had written that the sky can decide. *Practice says: hardly.* On an endless sky, some position of some small world always fits well by luck, about as well as the true one fits on a closed sky. My first version, with all nine kinds, [could not tell them apart](practise_all_kinds.txt): it ranked a pair rightly 61 times in 100. So I gave it up before looking at the real sky, and took the plain kind with a finer search. This one is better, and still weak. *"Nothing is said" is the likely outcome.*

*Known before the test:* the ceiling and the floor, and that the first is only a little above half of the second. I chose the strict sentence after I had seen roughly that it leaves a gap. The real sky I have not looked at.
