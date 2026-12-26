# What would keep distances ordinary?

25 December 2026. One page on paper. No world was grown for it. The readings come from spaces saved by runs that were already scored. [Checks](distance_check.py) · [Readings](distance.json) · [The page on growth](GROWTH.md)

## Outcome: a property is named, but no term

1. **The property: no crowding at any width.** Within r steps of a cell there are never more than C r³ cells, with the same C for every r and every size of space. That is enough for distances to keep pace. This is exact.
2. **It needs no outside reference and no number.** Steps are counted inside space, and any fixed C will do.
3. **No simple cost is shown to supply it.** Two obvious ones are ruled out below. So this is harder than the first requirement, where one term was enough on paper.

It is a second candidate. It is not derived, and nothing on the page now is shown to have it.

## 1. What it could change

The first gate of the [ledger](../no_outside_mirror/LEDGER.md) asks for a network that stays three-dimensional with distance read from its links alone. **No line leaves here, whichever way this comes out.**

## 2. What we expect

Ordinary distances grow as S^(1/3). Typical space falls behind: its power was 0.23, 0.20 and 0.17 at the [last three doublings](../both_sides/REPORT.md). So the lead has to grow without end, and faster at each doubling. **Making the same pull stronger is no answer.** Counting ways kept 0.35, 0.30 and 0.21 of the pace. If pulls add up, it would have to be 2.9, then 3.3, then 4.9 times as strong. That is a number to raise with every doubling, and not a rule.

## 3. That it can answer

**The property is enough.** Let at most C r³ cells lie within r steps, on average. Then the mean distance is at least ¾ (S/C)^(1/3), up to 1/S. *Proof.* The mean distance is the sum over r of the share of cells farther away than r, which is at least 1 − C r³/S. ∎

**Counting pieces cannot supply it.** Spaces with the same S and V have the same number of links and triangles, and with equal links the same total curvature. So a weight on spaces that depends on counts alone treats them all alike, and gives typical space. Its lead is zero. A cost for each site of a space is of this kind.

**At one site it means a ceiling on the crowd.** There are two ways to measure distance: through walls, or from site to site. If they agree within a factor F, no site can touch more than 2·3^F − 1 cells. If no site touches more than m cells, they agree within a factor m. So ordinary space, where the two agree but for rare places, needs a ceiling.

**A ceiling at sites is not enough.** [There are spheres](https://arxiv.org/abs/2509.06275) with a fixed ceiling at every site whose distances grow only as the logarithm of S. That is a theorem. So the property has to hold at every width, and not only at the smallest.

**What the saved spaces show.** The crowd is the number of cells at a site, as an average cell sees it. In space without crowding, going from 6 to 12 steps multiplies the cells reached by at most about 8.

| | Crowd at 448, 963, 2,010 and 4,144 cells | From 6 to 12 steps, at the largest size |
|---|---|---|
| Ordinary | 24, 25, 27, 27 | 6.3 |
| Typical | 38, 49, 62, 79 | 13.3 |
| One half of a history | 34, 41, 48, 57 | **10.6** |
| Whole histories, first wording, −5.5 | 30, 34, 38 | 6.6, against 5.5 for ordinary space of 2,010 cells |
| Whole histories, repaired, −5.5 | 34, 42, 48 | 6.9, against the same 5.5 |

**The crowd levels off in ordinary space and in none of ours.** One half of a history does not have the property at these sizes. For whole histories 2,010 cells are too few to say. They come from a test that was not decided, and I saw these readings before I named the property. The exact parts do not lean on them.

## 4. What it means, and how long it took

One sitting. No run is proposed.

- **What kind of rule could have it?** An argument, not a proof. Take a smooth space with an uneven patch of width r. A cost on space as it stands, with no outside reference, can see only curvature, and the total is fixed by the counts. That leaves its square: 1/r⁴ for each of r³ cells, so 1/r in all. **Wide patches are nearly free.** In a whole history the patch must also change in time, and the cost comes to about r, which grows. So the pull would have to come from how space changes. That needs unevenness to travel as a wave with no lowest frequency. The ledger already asks for such a wave, as its second gate. So the first two gates may be one.
- **Distance comes before growth.** The [term for growth](GROWTH.md) has its form only in space that is already ordinary. If a local rule had ordinary spaces, a term of that form should come with it, with a sign we do not know. Then one property would do the work of two. That is an argument too.
- The B/C verdict stands, with zero confirmed novel predictions.

## The next paper step

**Does the repaired rule put any ceiling on the crowd at one site?** That is the property at its smallest width. The cells around a site form a small world of their own, with one dimension less, so the argument of the growth page can be tried there. If nothing steers the crowd, the repaired rule fails this requirement as well, with no run. If something does, the next width can be asked about.

*Answered on 26 December:* [the rule forces no fixed ceiling](CROWD.md), and nothing in it steers the crowd. So it does not supply the property. That does not prove that its spaces must crowd, so "fails with no run" above was too strong.

GRUT has used a ceiling before: a fixed capacity for each constituent (A16 in the book). There it was put in by hand, with a number.
