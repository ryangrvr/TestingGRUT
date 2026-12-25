# One equation for space, and a clash with "written once for ever"

25 December 2026. A derivation on paper. No world was grown for it, nothing here enters the [ledger](../no_outside_mirror/LEDGER.md), and the B/C verdict stands. [Checks](check.py) · [The first derivation](PRICE.md)

## Result

1. **"Written once for ever" cannot be a quantum law in imaginary time.** An [earlier note](../first_write_order/DERIVATION.md) of mine said that it was. That is wrong, and is corrected there.
2. **A small change repairs it:** a piece may not be written twice *while it is open*.
3. **Then one equation holds,** with no outside clock. The fair lottery and "every order counts" both follow from it, and the time spent in a space is a square.
4. **It says nothing yet about whether such worlds look like ours.** None has been grown.

## 1. The clash

In a quantum law that reads the same in both directions, every past P is a state. Joining a past to the mirror image of a past gives their overlap, W(P, P′). The overlap of a state with itself is its length squared. It cannot be negative, and **a state of length zero overlaps with nothing.**

Take one space of 8 cells and 6 sites. Here are two pasts of it.

- **A:** two cells, 12345 and 12346. It seals the wall 1234.
- **B:** four cells, 12356, 12456, 13456 and 23456. They all share the link 56, and seal it.

| Written once for ever | Mirror of A | Mirror of B |
|---|---|---|
| **A** | Forbidden: 1234 would be written twice | Allowed: a world of six cells |
| **B** | Allowed | Forbidden: 56 would be written twice |

So A has length zero and still overlaps with B. **No quantum law does that.** The combination A − B would have a negative length squared, and so a negative chance. ∎

Nothing else about the rule matters here, neither the lottery nor the price. It does not help to let the state remember more, because the overlaps themselves are at fault. A law that also allows *unwriting* could be quantum, but that is a different rule.

## 2. The repair

> **A piece may not be written again while it is open. Once it is sealed, a new link between the same two sites is a new link.**

**Does the first-write theorem allow this?** Yes. It speaks about one slot: a second write on it erases the first. It does not say that a later link between the same sites uses the same slot. "Once for ever" came from a further step that I did not name: that a piece is known by its sites. The repair says that a piece is known by its writing.

**What survives:**

- **One-way order.** Every wall still has one writer and one reader.
- **Space never branches.** Each writing exchanges k cells for 5 − k in a whole space, and gives a whole space. So space is one closed sphere at every stage, by construction.
- **The world is still a sphere.** Each cell is added along one disc of the surface, so the past stays a ball.
- **There are not too many worlds.** A space of S cells allows at most 6S writings, and the lottery divides by S. So N writings weigh at most (6g)^N in all.
- **The count of pieces** in [PRICE.md](PRICE.md).

**What is lost:**

- A world no longer has to keep making new sites. A fixed set can be rewritten without end.
- Whether a writing is allowed depends on what is open *now*. So some orders of writing one history are allowed and others are not. "Every order counts" becomes "every allowed order counts".

## 3. The equation

Let S be the number of open walls, which is the number of cells of space. Let M turn a space into every space that one allowed writing can make of it. Let g be the weight of one writing.

**Both ways alike.** Every writing is undone by exactly one other, and it is allowed whenever the writing was. So M is symmetric, once each kind of space is counted with its symmetries. A price of sites keeps it symmetric, and so does any weight for each piece written.

**The sum over pasts.** Let Ψ(X) be the sum over all pasts of a space X and all allowed orders, with a factor g for each writing and 1/S for each stage. Adding one more writing to every past gives back the same sum. So

> **(S − g M) Ψ = 0**, everywhere except at the first cell, where the right side is 1.

There is no time in it. The left side is an energy, H = open walls − g × writings, and the equation says that it is zero. This is the discrete form of what is known as a Wheeler–DeWitt equation. ∎

**The square.** Take all finished worlds that begin and end with one cell. Measure time in rounds, as [before](../inside_clock/DERIVATION.md). The time spent as space X comes from every way in and every way out:

> **time spent as X ∝ Ψ(X)²**, for spaces with no symmetry of their own. Others carry their number of symmetries as a factor.

*Proof.* The sum over finished worlds is the entry of H⁻¹ at the first cell. Making X cost u more changes it by −u times the entry from the first cell to X, times the entry back. The two are equal, because H is symmetric. ∎

**The way round.** Suppose that space at a moment is a state, that states change linearly, and that the energy counts open walls and adds up over parts that do not touch. Write out the evolution step by step. Every allowed order of writing appears once, and each stage of S walls has weight 1/S when all durations count. **So "every order counts" and the fair lottery are not extra premises. They follow from linear change and energies that add.**

## 4. What else follows

- **There is a threshold.** The sums converge for g below a value g_c, which is at least 1/6 when sites have no price. There H is at least (1 − g/g_c) S. So it is a proper energy: real, positive, and bounded below. With time made real it gives an evolution that keeps chances adding to one.
- **Below the threshold there is always a gap.** Only finitely many spaces have a given size, so the levels are separate and the lowest lies above zero. **A wave with no lowest frequency, which gravity needs, is possible only at the threshold,** where worlds become large. That tells us where to look, and does not say that such a wave is there.
- **The two derivations fit together.** A weight for every piece written is the same equation with a price of sites, times a factor that depends only on the space at hand.

## 5. What it does not give

- **The general rule for chances.** The square is shown for one question: how long the world is a given space.
- **Complex amplitudes.** Everything here is in imaginary time. Making time real is a further step, and it is a premise.
- **Good worlds.** They could crumple, thin to threads or never settle. When [rewriting was allowed freely](../holding/REPORT.md), the front broke into about 200 pieces. The repaired rule forbids that by construction, which is no evidence about its shape.
- **An arrow.** The equation reads the same both ways, and it needs to. The first cell is still put in by hand.
- **Novelty.** Sums over histories with a symmetric step, and squares that come from them, are standard. So is the [concern about positivity](https://arxiv.org/abs/1510.06376) in such models. What is new here is only that GRUT's own rule failed the test, and how little it takes to repair it.

## 6. What this would mean for the ledger, if the worlds hold up

"Every order counts" would go, because linear change is already on line 12. "Written once" would stay, in the repaired wording. Line 5, the clock, would still need its growth gate, which two tests have not passed. **None of this is entered now.** The two-sided size test and every earlier test used the old rule, and their results are about that rule.

## Checked by machine

On all 8 kinds of closed space with at most 7 sites: the symmetry exactly, and the equation and the square to at least six digits. The two pasts A and B are written out piece by piece. `python check.py` takes a few seconds.
