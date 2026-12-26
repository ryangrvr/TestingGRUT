# Reconnection that depends on what is held

26 December 2026. **Sections 1 to 4 were frozen and pushed before any count for the three candidates was read.** Paper and exact counting on small spaces. No world is grown. [Test](reconnect.py) · [The combined rule](COMBINED.md)

## 1. The question

The [combined rule](COMBINED.md) leaves one state. In it the steps on space ignore what is held. Suppose a reconnection is allowed only where the two sites concerned hold something. Is more than one state left, while space still reconnects?

## 2. A proof that comes first

**Take any law whose steps can be undone and that says, for each step by itself, that the state gives back what it takes. Then the states left are exactly as many as there are groups of configurations that cannot reach each other.** *Proof.* Each step forces the state to have the same value before and after. So it has one value on each group, and that value is free. ∎

A blank world and all it can become are one group. So:

> **For laws that hold step by step, a world that begins blank has exactly one state, whatever condition is put on the steps.**

A condition can only cut the configurations into more groups. That raises the number of states, but the new ones lie where a blank world never comes. The same holds if a step multiplies the state by a fixed number instead of keeping it: then it is at most one per group. This is not new mathematics. It is how solvable dimer models behave, with one state for each sector.

So in this class "more than one state" and "begins from blanks" are at odds with each other, and reconnection is not to blame. **What is left to test is the weaker law, one equation at each site, where several steps share one equation.** The proof does not cover it.

## 3. The candidates

Everything is as in the combined rule except the reconnections. The reverse of each step has the same condition, or the step could not be undone.

| | A reconnection that makes or unmakes the link between two sites is allowed if |
|---|---|
| **1. Different places** | both hold, and had it from different places |
| **2. Both hold** | both hold |
| **3. Parity** | always, but a bit turns at each reconnection and each start together |

None has a number to choose. In 1 and 2 a link in use still cannot go.

**Changes made to the proposal before the freeze**

1. **Only states that a blank world can reach are counted.** By section 2, the total can be raised by cutting off parts. The older rules show it: without reconnection 5 states are left at 8 sites, and 4 of them lie where a blank world never comes.
2. **"A site with more links than at the start" is replaced.** Writing a new site already does that, with no reconnection. I count the reconnections a blank world reaches, and the spaces it reaches.
3. **Six sites are too few.** The answer is read two sizes below the largest, and with six there is nothing left to read. With the source kept I use 7 and 8, and 8 and 9 without.
4. **"Room for one" is already in the rule.** A site holds one thing at most. So that candidate comes down to number 2. A limit on links for each site would be a new number.
5. **A bit on each loop of four is not defined well enough to list.** I use one bit for the whole. Section 2 covers any version, step by step.

## 4. The rule for the answer

One equation at every site, with the two costs of the combined rule. Read at the larger size.

- **Closed** if a blank world cannot begin, if one state is left in the part it can reach, or if it reaches no reconnection.
- **Not decided** if more than one is left but fewer than at the smaller size.
- **Open** if more than one is left and not fewer. The count is a ceiling, because larger spaces add equations. So this would not be a success yet.

**What I expect:** all closed, with one state, and with reconnections reached. If so, the obstruction is not in the condition on the steps.

**Checked before the freeze:** the test gives every published count again, section 2 holds in all nine cases solved outright, and every step of the candidates can be undone. One size further than published, at 8 sites with the source kept, the combined rule still leaves 1 state of 460.

---

*Everything below was written after the score. Sections 1 to 4 are unchanged.*

## 5. The score

[Raw score](reconnect.json), one equation at every site, read at the larger size. The cost of a place is what its steps weigh.

| Candidate | States left that a blank world reaches | Spaces it reaches | By the frozen rule |
|---|---:|---:|---|
| 1. Different places, source kept | **4** of 460 | 20 of 20 | **Open** |
| 2. Both hold, source kept | 1 of 460 | 20 of 20 | Closed |
| 2. Both hold, holding only | **5** of 197 | 304 of 304 | **Open** |
| 3. Parity, source kept | 1 of 460 | 20 of 20 | Closed |
| 3. Parity, holding only | 1 of 197 | 304 of 304 | Closed |

With the other cost, open walls, no candidate lets a blank world begin. All of those are closed.

**I expected all of them to be closed. Two were not.**

## 6. Are the extra states real?

The count is a ceiling, so I looked closer. These are exact counts too, but they were chosen after the score.

- **They sit at the edge of the listing** ([after](reconnect_after.json)). They differ from the common state in only 6 of the 460 configurations, and 5 of the 197. All of those are on spaces where every two sites are already linked. On every smaller space one state is left.
- **None of them ends anywhere.** No state that stops within the listing holds at every size. So an extra state would have to go on to larger spaces without end.
- **Equal weights change nothing.** That also holds for the combined rule, which had been tested only with weights that have no pattern.
- **Equations on larger spaces remove them** ([edge](reconnect_edge.json), [followed outward](reconnect_local.json)). I added the exact equations around the few that were left, on spaces of up to 10 sites.

| | Ceiling at the score | With larger spaces |
|---|---:|---:|
| Both hold, holding only | 5 | **1: closed** |
| Different places, source kept | 4 | **2: not settled** |

The last one hangs on a single configuration out of 460. Six sites are all linked and all hold. They fall into two threes, and each three had it from one site of the other. There no reconnection is allowed, so little ties it to the rest. More equations around it did not settle it.

## 7. What this says

1. **"More than one state" and "begins from blanks" are the pair at odds,** and for laws that hold step by step this is proved. Reconnection is not the cause: every candidate reaches every space in the listing.
2. **A condition on the reconnections is not enough.** Two of the three candidates are closed. The third has at most one state to spare on these spaces, and it differs from the common one in one configuration. That is no sign yet of anything that could travel.
3. **The older rules had no states to spare either.** Without reconnection, all but one lay where a blank world never comes.

So the obstruction is in how the equations tie the configurations together, and not in which steps are allowed. What has not been varied freely is the cost of a place. Only two were tried: one leaves a single state, and the other lets nothing begin. The next question on paper is whether any cost read from a site's surroundings lets the equations at neighbouring sites agree with each other and still leaves room.

No line of the [ledger](../no_outside_mirror/LEDGER.md) moves. B/C stands, with zero confirmed novel predictions.
