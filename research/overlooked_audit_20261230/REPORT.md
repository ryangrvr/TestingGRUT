# What was overlooked

30 December 2026. An audit of the newest line of work, branch `claude/repaired-rule-20261225` at commit `776f8ab3`. The question was whether anything in TestingGRUT has been overlooked that would allow a working theory of reality.

**Short answer.** No finished theory is hidden in the record. Three things were overlooked, and each changes what to do next.

1. The test in which light and matter live together was run with extra copies of the particle in it. At clean settings matter still stays light. Whether light does is not decided, for want of draws, though the values lean that way. The sign that the law can make a mass came from the extra copies and is gone.
2. The number `c` in the first relation that nature could refute can be known on paper. It is π. The relation then gives 1/α of about 27 where 137 is measured, so that version is out. The test as frozen would also have used contaminated settings.
3. "Three families" was withdrawn for a reason that is not true. The known matter, plus one kind of field the program had already noted, makes three of the four sums vanish at once, and it is the only solution. GRUT's own law neither contains nor forces that field, so the door is closed all the same, for a true reason.

Nothing here is a confirmed new prediction. B/C stands.

**Scope.** The book, the ledger, the chain and the pages behind the newest results were read, and their programs were run. The other branches were listed and searched for item 3 only. They were not audited. The other repositories were not opened.

## 1. Extra copies of the particle

Matter in [TOGETHER](https://github.com/ryangrvr/TestingGRUT/blob/776f8ab3df24eaa7b6112d9dc5b5c3f1d584a4f7/research/reality_framework/grut_reciprocal_record_20261215/on_paper/TOGETHER.md) is an overlap fermion with a depth. Too small a depth gives no light state. Too large a depth adds copies. The states were counted at depth 1 only. The tests ran at depth 4 on nets in rows and depth 6 on nets by chance.

**On a calm net in rows** ([refine.py](refine.py)), light momenta found on the infinite lattice:

| Depth | Light species | Where |
|---:|---:|---|
| 3 | 1 | momentum 0 |
| 3.5 | at least 2 | 0 and 0.302π along the diagonal |
| **4, as used** | **3** | 0 and ±0.294π along the diagonal |

The index in a uniform field ([flux_index.py](flux_index.py)) says the same: +1 up to depth 3 and −1 at depth 4, which is one species minus two of the opposite hand.

**In the model's own rough field,** strength 0.4645 ([rough.py](rough.py)). The number is species counted with their sign, so a clean single species reads +1:

| Net | Depth 1, 2 | 3 | 3.5 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Rows, 16 places | 0 | **1.00 ± 0.00** | 0.93 ± 0.07 | 0.71 ± 0.10 | −0.72 ± 0.09 | −0.71 ± 0.10 |
| Chance, 16 places, first net | not run | 0.61 ± 0.11 | **1.00 ± 0.00** | 0.83 ± 0.12 | 0.33 ± 0.17 | 0.33 ± 0.17 |
| Chance, 16 places, second net | not run | 0.39 ± 0.14 | **0.89 ± 0.07** | 0.67 ± 0.12 | 0.67 ± 0.17 | 0.00 |
| Chance, 8 places, two nets | 0 | not run | not run | 0.54, 0.46 (± 0.11) | not run | 0.07, 0.23 |

So depth is not a free number that only has to be "large enough". It has a window. At this strength the window is about 2.75 to 3.75 in rows, and narrow, near 3.5, by chance. The counts come from 3 to 13 draws each ([first](rough.txt), [more](rough_more.txt)).

**The three draws of weight nought** ([three.py](three.py)). They turned "light stays light" on nets by chance into "not decided", and [AGAINST_NATURE](https://github.com/ryangrvr/TestingGRUT/blob/776f8ab3df24eaa7b6112d9dc5b5c3f1d584a4f7/research/reality_framework/grut_reciprocal_record_20261215/on_paper/AGAINST_NATURE.md) section 3 takes them as the sign that the law can make a mass. The same fields with the same probe have index ±1 at depth 6 and index 0 at depths 5, 4 and 3, far from any crossing. **They belong to the contaminated setting.** They are no evidence for a mass.

**The tests again inside the window** ([clean.py](clean.py), [score_clean.py](score_clean.py)). The program's own functions and published limits, with new draws and zero weights kept. Depths were chosen by counting species and not by the outcome. The first round, at depth 3, was not pushed in advance ([output](score_clean.txt)). It turned out too shallow for nets by chance. So those were run once more at 3.5, with [the rule pushed first](RULE_BEFORE_RUN.md) ([output](score_clean_chance.txt)).

| | Found | By the published limits |
|---|---|---|
| **Matter, nets in rows,** 16 to 256 places, depth 3 | power 0.264 ± 0.012, or 0.320 ± 0.038 undivided. Light matter without a force has 0.25 | **Light** |
| **Light, nets in rows,** depth 3 | gap 1.071 ± 0.002, then 1.088 ± 0.081 | **Nothing is said.** Only 3.8 of 48 draws carry the weight, and 12 are asked |
| **Matter, nets by chance,** 8 to 32 places, depth 3.5 | power 0.227 ± 0.016, or 0.303 ± 0.048 undivided | **Light** |
| **Light, nets by chance,** depth 3.5 | gap 1.043 ± 0.005, then 1.002 ± 0.036. It keeps 0.960 | **Nothing is said.** 10.5 draws carry the weight, and 12 are asked |

*For the record, nets by chance at depth 3, which is too shallow:* matter 0.153 ± 0.028, below the 0.25 of light matter. Light kept 0.965 of its gap, with 13.6 draws that count.

**So the matter half stands on both kinds of net, now with one species. The light half is not decided at a clean depth.** Both values lean the way of a force that reaches far, and neither has enough draws. No draw in either run had a weight of nought. In these runs matter does not act back on the field in the test of matter, as in the original.

## 2. The number c

The frozen relation is 1/α = (1/c + 2/3π) · ln(pitch of a cell / mass of the electron). Here c/α is the least action of a field in which left and right no longer match.

**On paper.** For any field, the action is at least (π/α) times the amount of F∧F, counted in units in which the index is a whole number. This is the Bogomolny bound. So c is at least π wherever the index follows the field, and a uniform unit of flux through two planes reaches π exactly.

**Measured** ([classes.py](classes.py)), least c over all classes with index ±1:

| Net | c |
|---|---:|
| Chance, 8, 16, 32 and 81 places | 3.06 to 3.18 |
| Rows, 16 and 81 places | 3.99 (this net is not alike in all planes) |

| | c | 1/α, for a logarithm from 46 to 55 |
|---|---:|---:|
| Nets by chance | 3.06 to 3.18 | 24 to 30 |
| Nets in rows | 3.99 | 21 to 25 |
| **Needed for 137** | **0.36 to 0.44** | 137 |

By the rule in AGAINST_NATURE section 4 this version is out, as its author expected.

**Three cautions for whoever runs the frozen test.**

- Its depths, 4 and 6 in rows and 6 and 9 by chance, are all in the contaminated range. In uniform flux the index there is −1, 0 or +1 depending on net and plane. Use the window.
- These fields carry flux round the whole world. Their weight does not grow with volume, so they give no mass per unit of volume in a large world. A mass needs a local field. In a smooth world without monopoles there is none of this kind.
- A cheaper local field was looked for by cooling rough draws ([cool.py](cool.py)). At depth 3 no draw had an index at all. At depths 6 and 9 the cheapest found had c of 9.2 and 3.8. The search was short and proves nothing.

**Added the same day.** While this audit ran, the frozen test was scored on the newest branch, at commit `86e4ae3a`. By its rule nothing is said about c. The branch is ruled out there for a better reason: with electron, muon and tau alike, no mass of this kind arises for any of them. That stands whatever c is.

One reading on that page changes with section 1. It finds c = 0 at depth 9 and concludes that the depth, a free number, sets the mass. The kernel of the calm world reaches zero between depth 9 and 10, as that page shows. A zero of the kernel is where the number of light states changes. So c = 0 there marks the entry of further copies and is no freedom of the law with one particle. Inside the window no cheap field was found.

## 3. Why three families was withdrawn

[WHICH_CUT](https://github.com/ryangrvr/TestingGRUT/blob/776f8ab3df24eaa7b6112d9dc5b5c3f1d584a4f7/research/reality_framework/grut_reciprocal_record_20261215/on_paper/WHICH_CUT.md) section 9 says that the sum for the square of the bend of space is +292 and "can never be zero, whatever matter there is". One day earlier, WHAT_OTHERS_FOUND had noted a field that counts with the other sign: the four-derivative scalar of dimension zero.

Exact sums ([sums.py](sums.py)):

| | Vacuum energy | Gravity | Bend squared, c | Bend squared, a |
|---|---:|---:|---:|---:|
| 48 ends, 12 forces, one Higgs | −68 | 0 | +292 | +1012 |
| 48 ends, 12 forces, 36 four-derivative scalars | **0** | +12 | **0** | **0** |

Given 12 forces, asking for zero in the vacuum energy and both curvature sums is three equations for three unknowns. The one solution is **48 ends, 36 four-derivative scalars and no ordinary scalar.** 48 ends are three families of 16.

**This is the theory of [Boyle and Turok](https://arxiv.org/abs/2110.06258), and not GRUT's.** Four things stand against simply adopting it:

- **The gravity sum becomes +12.** No choice of these fields makes all four rows vanish. The principle can only be kept for some rows. The two curvature sums do not depend on how one cuts off, and the gravity sum does. The program had kept the second kind and stumbled over the first.
- **The Higgs may not be elementary.** Boyle and Turok ask for this too.
- **The 36 fields are disputed.** [Cline and Hell](https://arxiv.org/abs/2603.05683) find ghosts, loss of unitarity and a fifth force. [Bateman and Turok](https://arxiv.org/abs/2607.00096) claim a way round for a four-derivative theory. Only the abstracts were read, and that one does not say it covers this field.
- **The 12 forces are still put in.**

So "it can never be zero" should be struck. The withdrawal can stand for now, for the reasons above.

## 4. A smaller point, on paper only

THE_CHAIN section 3 says that a sum over nets would let gravity reach far with active matter, at the price of a vacuum energy that has to cancel to 120 digits, since each place adds a fixed amount. VOLUME_AND_COUNT section 2 found that in this law the number of places does not hold the volume. A fixed amount per place is then a price on the number and not on the volume. At a fixed number of places it is a constant and drops out. That holds for massless matter only. It removes the 120 digits as a reason against a sum over nets. It does not give the expansion that is seen.

## 5. Does GRUT's law contain or force that field? No

[Program](forced.py), [output](forced.txt).

**It does not contain it.** Everything that runs with light in the calm world can be counted exactly. The program's own count, with a field planted as a control:

| | Things that run with light |
|---|---:|
| **The law as it is,** eight worlds, both versions | **2.0000** |
| An ordinary scalar planted | 3.000 |
| One four-derivative scalar planted | 4.000 |
| 36 of them planted | 74.0 |

The two are the shapes of gravity's ripple. A field that geometry does not see is excluded as well. The program's proof that nothing is hidden in the states was run again: none in 77 cases.

**The one scalar the law has is of the other kind.** It is the common stretch of all lengths. Its answer to a push, over Einstein's, goes to 1 for long waves (0.856, 0.964, 0.991, 0.998 in one world as the wave gets eight times longer). That is two derivatives. With four it would grow without end.

**It forces one at most.** When light matter is active, its sum gives the common stretch a law with four derivatives. This is [known](https://arxiv.org/abs/hep-th/9205015). There is one common stretch, so that is one field and not 36. With one such field both curvature sums cannot vanish for any numbers of ends, forces and ordinary scalars: the two conditions give *ends = 8 − 20 · forces* and then a negative number of scalars.

*A match that means nothing.* Per force the solution has 4 ends and 3 fields. A piece of space has 4 walls and 3 ways to pair them. But the three pairings add up to a fixed number, so only two are free, and both are shape.

**So this door is closed for GRUT's present law,** now for a true reason. The 36 fields could only be put in by hand, and then the theory would be Boyle and Turok's. *Limits:* calm worlds, weak ripples, and the kinds of matter in [sums.py](sums.py).

## 6. What to do next

1. **Correct the record, and finish the light half.** It needs about 40 more long draws by chance at depth 3.5, and more than 100 in rows at depth 3. Depth has a window. The three draws are no sign of a mass. "Never zero, whatever matter" is not so.
2. **Read the scored `c` test with the window in mind.** The verdict stays. "The depth sets the mass" does not.
3. **Leave three families alone.** Section 5 has answered the question that was open here.

The map of the whole is in [WHERE_WE_ARE](WHERE_WE_ARE.md).

## How to repeat this

Check out commit `776f8ab3` somewhere, set `GRUT_ON_PAPER` to its folder `research/reality_framework/grut_reciprocal_record_20261215/on_paper`, install numpy and scipy, and set `OPENBLAS_NUM_THREADS=1`. The commands are in [run.sh](run.sh).
