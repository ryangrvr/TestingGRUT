# The combined rule

26 December 2026. Written down and checked on small spaces. No world was grown. [Checks](combined.py), half a minute · [Growth bound](growth_bound.py) · [The missing step](FIRST_STEP.md) · [What memory does to space](SPACE.md)

## Outcome

1. **The first write and the pair step are one law:** every step makes two neighbours hold the same, or undoes that. It has no number.
2. **The combined rule can be written, and much of it works.** A blank world starts, a single copy is never lost, every step can be undone, and one equation holds at every place.
3. **It leaves exactly one state.** So it fails both open requirements. The crowds are not held back enough, and the size of space runs away.
4. **It also does something new.** A world under it leaves its beginning for good. That is proved.

## 1. One law

Take two places in contact. The first write joins 10 and 01 to 11. The pair step joins 00 to 11. Neither joins anything else. So both say one thing:

> **Every step makes two neighbours hold the same, or undoes it. Nothing changes alone.**

Of all undoable laws that treat two places alike, only two start a blank world, copy, and keep a single copy safe. This is one. The other also lets things move from place to place, and can be had from this one in two steps.

**The first-write theorem alone is not this law.** It says that a write needs a source that already holds something. The pair step has none. So "a difference needs a source that holds it" is broken once, at the very start. "Nothing changes alone" is not broken at all.

It is a law for this model. That it holds across everything there is has not been shown, and cannot be shown here.

## 2. The rule

- **A state** is a space, and for each site either blank or holding, with the neighbour it had it from. The first two point at each other.
- **Steps on what is held:** the law above. A site is cleared by the one it points to, if nobody points to it.
- **Steps on space:** as before, not twice while open. A new site is blank and a new link unused. So only a blank site and an unused link can go.
- **One equation at every site:** what the state is worth there is balanced against what it would be worth after each step that touches that site.

What a place costs still has to be said. I tried the two that need no new number: a place costs what its steps weigh, or it costs its share of the open walls, as today.

## 3. What it does

| | Does a blank world begin? | States left on small spaces |
|---|---|---|
| **A place costs what its steps weigh.** Holding only | Yes | **1 of 197** |
| With the source kept | Yes | **1 of 14** |
| A place costs its open walls. Holding only | **No** | |
| With the source kept | **No** | |
| *For comparison:* one equation for the whole of space | Yes | 167 of 197 |

All arithmetic is exact, up to 9 sites when only holding and 7 with sources. The first row is judged at the second of two sizes, and so are the others.

**The one state is the plainest there is:** it is the same for every space and everything held. From that everything else follows.

- **Distance.** A space counts once for each way something can be held in it. With the source kept that is about one tree. [One tree keeps 7% of the ordinary pace](SPACE.md#4-the-test). The crowds stay free to rise.
- **Growth.** Nothing in the state depends on size but the number of possibilities. See the next section.
- **Movement.** With one state left nothing can travel, as in [the laws tried before](../on_paper/bench/STEP2.md).

## 4. It runs away

Read the rule forward, with every allowed step equally likely. **Then a space of S cells gains at least 2S cells in a unit of time, on average.** *Proof.* There are always S ways to write a new site, each worth 3 cells. A site with m cells has [at most m/3 ways to lose](../on_paper/CROWD.md). Added up over all sites, twice the ways to take out a link and four times the ways to seal a site come to at most 4S/3. So all the losses together are at most S cells. ∎

So space grows at least like exp(2t). The duration goes like the logarithm of the number of cells, and not like its fourth root. **The size is not free to wander here. It explodes.** If the steps are weighed so that gains and losses balance, it [wanders](../on_paper/GROWTH.md) instead. The rule has nothing in between.

**What this settles.** An [earlier draft](https://github.com/ryangrvr/TestingGRUT/blob/faf7cf0fd95d77418b278283d5626d50e8676d5b/research/reality_framework/grut_reciprocal_record_20261215/arrow/DRAFT.md) asked whether such a world escapes from its smallest space for good, and had no proof. It does, with a chance above zero at each start, and starts repeat until one succeeds. Then the room grows without end, and the chance that what is held is ever lost adds up to less than one. So **a world can begin by itself, be undoable at every step, and still have a good chance never to forget.** The [three that cannot all hold](FIRST_STEP.md#all-the-possible-steps) can hold as nearly as one likes. The step from "chances add up to less than one" to "never forgets" is an argument, and only the growth is proved.

The direction still comes from the start. The rule reads the same both ways.

## 5. Against the finish line

| Wanted | Combined rule |
|---|---|
| Begins from blanks | **Yes** |
| A single copy is never lost | **Yes** |
| Holds at every place, with no shared pace | **Yes** |
| Weight depends on the shape of space | **Yes,** with the source kept |
| Distances stay ordinary | **No** |
| Size steered to N^(1/4) and N^(3/4) | **No** |
| A record comes out one way | **Not said** |
| Nothing added to the ledger | **No.** Starting together, and that a place can hold something |

**So four of the eight, and the two hard ones fail.** That closes this combination. It closes no more than that: laws with a longer reach, or ones that hold only for wide patches, were not tried. And the earlier laws did not fail because of the source. They had nothing held in them at all.

B/C stands, with zero confirmed novel predictions.
