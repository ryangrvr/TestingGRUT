# The loose-end law

26 December 2026. **Sections 1 to 5 were frozen and pushed before the test was run.** [Test](loose.py) · [Would one state be enough?](ONE_STATE.md) · [The combined rule](COMBINED.md)

## 1. The problem

A blank world must be able to begin. But where things may start anywhere, the trees of what is held end after a step or two, and far places are not tied. [The page before](ONE_STATE.md#7-what-this-says) proposed to make starts rarer by asking for emptiness around them.

**That proposal is closed on paper.** In a law whose steps can be undone and count the same, the state is the same for everything that can be reached. So it does not matter how rare a step is. The new condition only shuts out cases in which two starts lie side by side. Trees still end.

## 2. The law

> **A tie between two neighbours can be made or undone, as long as one of the two has no other tie.**

A place holds something if it has a tie. That is all there is. Nothing is said about who started.

- **It is one sentence for four steps.** Two blanks tie: a start. A blank ties to a holder: a copy. A holder with one tie loses it: a clearing. Two that have only each other let go: an end.
- **It is local, it can be undone, and it has no number.**
- **Nothing changes alone.** A place is cleared only together with the tie to a neighbour that shares with it. The last two let go together, as before.
- **Ties never close a loop,** since a new tie always ends at a place that had none. And every set of ties without a loop can be reached from blank: build each tree outward, tie by tie.
- **So each such set counts once.** Mathematicians call it the uniform forest.

**What is dropped is who was first.** Before, each place kept which neighbour it had it from. The two that started pointed at each other, so a tree of n places counted n − 1 times, once for each place where it could have started. That favours many small trees. Now a tree counts once.

## 3. What is known about it

- **In two dimensions no tree goes on without end,** [whatever a tie counts](https://arxiv.org/abs/1912.04854). This is proved.
- **In three dimensions and more, trees without end do appear** [once a tie counts enough](https://arxiv.org/abs/2107.01878). This is proved too. On a cubic grid "enough" was [measured](https://arxiv.org/abs/cond-mat/0610193) as 0.43365, and as 0.2103 in four dimensions. **Here a tie counts 1, and nothing was chosen.**
- **What is over is without mass, and for a reason.** The proof goes through a hidden symmetry that is broken. That keeps the mass at zero without tuning.

So this law can reach far only where space has at least three dimensions. That is a consequence and was not put in. It does not say why there are exactly three.

## 4. The test

*The four conditions.* **It can change** the finding that beginning from blanks and reaching far exclude each other. **I expect** all six checks to pass. **It can say no:** a control below the threshold must end, and the old rule runs beside it. **It takes** about ten minutes.

1. **Grids** of three dimensions, 10, 20 and 40 wide, of four, 6, 12 and 18 wide, and of two, 32 to 256 wide. From blank, and from one tree over everything.
2. **Space that changes.** Spaces of 448, 963 and 2,010 cells are rebuilt all the time, while ties come and go. A new place is blank and a new link untied. So only a blank place can be sealed, and only an untied link can go. Once by this law, and once with who started remembered.
3. **All small cases, exactly:** every space of at most 8 sites with every set of ties, with one equation at every site.

**Checked before the freeze.** Both samplers and the list agree with exact counts of forests. From blank, the list reaches every forest on every space of up to 7 sites. *Seen before the freeze:* single readings to time the programs. One was the largest tree on a grid 20 wide, from blank, with 75% of the places.

## 5. The rule for the answer

**Reach.** "Goes on without end" if the largest tree keeps more than 0.8 of its share from the second-largest size to the largest. "Ends" if it falls to less than a third. "Not decided" otherwise, or if the two beginnings differ by more than a quarter.

**The law works, for what is held, if all six hold:**
1. Trees go on without end on the grid of three dimensions.
2. And also where space itself changes.
3. The control, with a tie counting 0.2, ends.
4. The law's own steps get there from blank, within a tenth. (Elsewhere a quicker way to the same counts is used.)
5. A blank world begins, with one state and one equation at every place.
6. The chance that two places share a tree falls to its lasting value as a field without mass does, within a fifth. Without mass the number read is 2.34. With a mass of an eighth it is 3.0.

**What a pass would not mean.** It says nothing about ordinary distances. I read those as well, and expect only a few per cent of the ordinary pace. It says nothing about how the size of space grows. And that ties reach far does not yet show that something moves like light.

---

*Everything below was written after the score. Sections 1 to 5 are unchanged.*

## 6. The score

[Raw score](loose.json). **Five of the six checks pass. As coded, the verdict reads "does not pass", because of check 5.**

| Check | Result |
|---|---|
| 1. Three dimensions | **Pass.** The largest tree keeps 73%, 73% and 72% of all places at 10, 20 and 40 wide |
| 2. Space that changes | **Pass.** 87%, 87% and 86% at 448, 963 and 2,010 cells |
| 3. The control ends | **Pass.** 2.8%, 0.56%, 0.10% |
| 4. Its own steps, from blank | **Pass.** 73% at 10 wide, 68% at 20 wide |
| 5. One state | **Fails at 7 sites, passes at 8** |
| 6. No mass | **Pass.** 2.37 ± 0.07, where 2.34 is without mass |

**About check 5.** Section 4 speaks of every space of at most 8 sites. There a blank world begins and 1 state of 172 is left. But my script also asked for one state at the smaller size, and there 5 of 10 are left. That was a mistake in the script. Larger spaces only add equations, and [with those of 8 sites added](loose_after.json) the same ten configurations have one state. So the check holds as the page describes it, and fails as I coded it. I leave the raw verdict as it is.

**Also seen:**
- *Four dimensions:* 84% at every width. *Two:* 18%, 7%, 2.5%, 0.8%. So ties end there, as the theorem says.
- *The old rule in changing space:* 68%, 61%, 49%. It falls at each size, though by the frozen rule it had not yet ended.
- *The law's own steps are slow.* At 20 wide three runs gave 68%, 74% and 76%, around the expected 73%.
- *Distances:* 7% of the ordinary pace, as with one thing before.

## 7. What this says

1. **Beginning from blanks and reaching far do not exclude each other.** What cut the ties was the memory of who started. Without it, one law does both.
2. **It takes no number,** and it is far from the threshold on every grid tried.
3. **The tie has no mass, and nothing was tuned for that.** It follows from a symmetry of the law.
4. **It needs at least three dimensions.** That is the first time in this work that a law for records asks something of the dimension of space. It gives "at least three" and not "exactly three", so [line 1 of the ledger](../no_outside_mirror/LEDGER.md) stays.

| The finish line | Now |
|---|---|
| Begins from blanks | **Yes** |
| A single copy is never lost alone | **Yes** |
| One equation at every place | **Yes,** on all spaces of at most 8 sites |
| Far places are tied | **Yes** |
| Distances stay ordinary | No. [With cells holding as well, nearly](BOTH_HOLD.md#6-the-score) |
| Size grows like spacetime | Not looked at. In the combined rule it ran away, and nothing here changes that |
| A record comes out one way | Not said |
| Nothing added to the ledger | No. The law itself would be one line, where there were two |

**What it does not show.** A tie without mass is what something moving like light would need, but it is not enough. On a grid of four dimensions the fall is right, 5.4 ± 0.4 where 5.4 is without mass, but that is too coarse to tell. The hidden symmetry is also of an unusual kind, and whether anything that can be observed moves in this way is open.

The mathematics of these forests is not ours. New here is what they are used for, and the one-sentence law whose own steps lead to them. Whether that has been written down before was not searched for. B/C stands, with zero confirmed novel predictions.
