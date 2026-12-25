# From the first write to a one-way world

23 December 2026. [The last test](../intrinsic_3d_survival/REPORT.md) found that a network made only of links collapses unless its history has a one-way order. That order was put in by hand. Here it is derived from GRUT's first write, given cells.

## 1. A second write erases the first

[The first-write theorem](../live_closure/FOUNDATION.md) says that an internal, reversible write needs at least three states. With s the source and w the record, they are (0, blank), (1, blank) and (1, written).

**Lemma.** In this smallest slot, writing twice leaves the slot blank.

*Proof.* The write keeps s. For s = 1 only two states are available, blank and written. A reversible map that takes blank to written must take written to blank. The same holds for a quantum evolution, up to a phase, because the two states are orthogonal and span the whole sector. ∎

So a record in the smallest slot cannot be written twice. This is a ban and not a cost. A larger slot could count its writings, so the lemma holds for the smallest slot only.

## 2. What is supplied

1. **Cells.** A cell is D + 1 sites, all linked to each other. Its pieces are its sites, links and so on, up to its D + 1 walls.
2. **A closed world.** Each wall is shared by exactly two cells. The world is finite and in one part.
3. **One smallest slot for each piece.**
4. **A cell is one event.** It receives what is already written only through whole walls. It writes every other piece it has.

Nothing is said about time, moments, space, its shape, or its topology. The number D is supplied.

## 3. What follows

**Every wall has one cell before it and one after.** Of the two cells that share a wall, one writes it. If the other wrote it too, the wall would be blank. So the other receives it, and it can only receive what is already written. This is the one-way order that the last test had to add. A folded wall, with both neighbours on the same side of time, has two writers or none.

**Every piece is written by exactly one cell.** Let a cell receive the walls opposite its sites Q. The pieces that lie on none of those walls are exactly the pieces that contain all of Q. The cell writes these, so by the lemma none of them was written before.

**A history is a shelling.** Put the cells in any order that respects who writes for whom. Each new cell then meets the earlier ones in whole walls and nothing else. Mathematicians call such an order a shelling, and three known results apply.

- **The world is a sphere.** A shellable closed world [must be one](https://arxiv.org/abs/1510.05419) (Danaraj and Klee). Its overall shape does not have to be supplied.
- **Space never branches.** At every stage the written part is a ball and its open walls form a sphere. Each event exchanges k of those walls for D + 1 − k others. Space cannot split, merge or grow a handle.
- **There are not too many worlds.** In every dimension the number of shellable spheres grows [only exponentially](https://arxiv.org/abs/0902.0436) with the number of cells (Durhuus and Jonsson; Benedetti and Ziegler). The number of tangled networks grows like N!, which is what [dissolved GRUT's free swaps](../no_outside_mirror/REPORT.md). A world written once cannot be lost that way.

**A world that goes on must keep making new sites.** A given set of n sites has finitely many pieces, and each can be written once.

## 4. What does not follow

- **An arrow.** Read a shelling of a sphere backwards and it is again a shelling. The first write gives an order. It does not say which end is the beginning.
- **A pace.** Nothing makes the parts of space advance together. One region may be written thousands of times over while another waits.
- **Cells, and the number D.**
- **The weight of a history,** and so whether a typical world is extended, crumpled or a tree. That needs a calculation.

In two dimensions the calculation has been done by others. Choosing a writer for every wall under these rules is the same as a [bipolar orientation](https://arxiv.org/abs/1511.04068) of a triangulated sphere. With every history counted once, the typical world is a known rough random surface, Liouville quantum gravity with γ = √(4/3). It is not smooth.

## 5. Two ways to weigh histories

**Without a clock.** Every history counts once. A history is who writes and who reads each wall, and nothing more.

**With a clock.** Each cell also has a time t, later than the cells it receives from. An open wall, written and not yet read, costs the same per unit of time wherever it is. All times count. This is the imaginary-time form of a quantum law with energy

H = (number of open walls) − g × (sum over all allowed events).

The cost per wall only sets the unit of time. So the clock adds a rule but no number.

*Corrected 25 December 2026:* this is not true of the rule as used here, where a piece may be written only once in all of history. Then what is allowed depends on what has been sealed and not only on space as it is now, and [no quantum law has that form](../on_paper/EQUATION.md). It is true if a piece may not be written again *while it is open*. Every test so far used the first rule, except where rewriting was switched on for comparison, and the results stand as results about that rule.

GRUT already lists [a clock](../no_outside_mirror/LEDGER.md) among its outside references. *Corrected later the same day:* an earlier version said that this clock is shared by the whole world. It is not. Each cell has its own time and compares it only with the cells it touches, and the weight is the same as that of [a fair lottery with no times](../inside_clock/DERIVATION.md).

## 6. What is not new

Events that exchange walls of a triangulated space, with a causal order between them, go back to [Markopoulou](https://arxiv.org/abs/gr-qc/9704013) and [Markopoulou and Smolin](https://arxiv.org/abs/gr-qc/9702025) in 1997. Shellings are older. What GRUT adds is a reason for the rule: a record in the smallest slot cannot be written twice.
