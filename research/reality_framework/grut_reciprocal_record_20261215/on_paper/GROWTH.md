# What would make worlds grow like spacetime?

25 December 2026. One page on paper. No world was grown for it. [Proof](GROWTH_PROOF.md) · [Checks, 20 seconds](growth_check.py) · [The equation it starts from](EQUATION.md)

## Outcome: a term is named

1. **If nothing steers the size of space, duration cannot grow with a power below one half.** That is exact.
2. **To reach one quarter, the rule needs one extra cost, growing as the cube root of the size of space.** Its simplest form is a cost for each open site.
3. **It is not shown that the repaired rule is forced to one half.** The ways its spaces can be built may already hold such a cost. That could not be decided on paper.

The term is a candidate. It is untested, and it is not entered as a line.

## 1. What it could change

The clock on line 5 of the [ledger](../no_outside_mirror/LEDGER.md), which waits for a growth gate, and the premise "every order counts". **No line leaves the ledger here, whichever way this comes out.** If the term cannot be derived from the first write, using it would add a line.

## 2. What we expect

S is the number of cells of space, N the cells written, D the duration in rounds. Every open wall is used once in a round, so a stage of S walls lasts 1/S. Let each writing add or remove a cell with equal chance. After N writings S has wandered to about √N, and D ≈ N/S ≈ √N.

| | Duration | Space |
|---|---|---|
| Nothing steers | N^(1/2) | N^(1/2) |
| Ordinary spacetime | N^(1/4) | N^(3/4) |

## 3. That it can answer

**The balance is exact.** In worlds that finish, a space of S cells sees S writings in each round. Each changes S by 1 or 3, and every change happens as often as its reverse. This follows from the equation with nothing added, and was checked on all 8 spaces of at most 7 sites. With cells of three sites each writing is exactly a fair coin.

**The bound is exact.** Steering shows itself as a push outward that grows without limit, or as a shortage of worlds. Let the number of finished worlds of N cells fall short of steady growth by a factor exp(−c N^s). Without such a push, the power of the duration is at least **(1 − s)/2**. With no shortage that is one half. One quarter needs s of at least one half.

**The term.** Let a stage cost S + c Sᵖ in place of S, with c above zero. A world of breadth S then pays about c D Sᵖ, and being broader than chance costs about S/D. They balance at D ∝ N^((1 − p)/(3 − p)).

| Extra cost grows as | Duration | Ordinary for |
|---|---|---|
| None | N^(1/2) | One dimension of space |
| S⁰ | N^(1/3) | Two |
| **S^(1/3)** | **N^(1/4)** | **Three** |

**Only p = 1/3 gives one quarter,** if the cost depends on size alone. Solved by exact recursion up to 65,536 cells, the three powers come down to 0.525, 0.350 and 0.277, and are still falling. In the last row the shortage has s = 0.499.

**It needs no outside reference.** Ordinary space of S cells has about 0.148 S + 1.8 S^(1/3) sites. The first part only shifts the price of a cell. The second is the term, with the right sign. So it can be stated from inside: **each open site costs something in every round that it stays open.** The price of sites is something else, and is paid once.

**What is not exact.** With five-site cells the size of space does not fix the balance: two spaces of 12 cells already allow different writings.

## 4. What it means, and how long it took

One sitting. No run is proposed.

- **The repaired rule stays open, and is not simulated again** unless this term is derived.
- **The last readings do not settle it.** They were near one half at 2,000 to 4,000 cells. Powers come down slowly: there the law with no steering reads 0.57, and one with c = 1 reads 0.32.
- **It may not be enough.** The term has this form in space that is already ordinary. It is not shown to make space ordinary. It also makes sites dearer, which could crumple space.
- **It is not new to physics.** In Einstein's theory it is the curvature of space, and [a related program](https://arxiv.org/abs/0807.4481) reads such a cost out of its simulated worlds.
- The B/C verdict stands, with zero confirmed novel predictions.

## The next paper step

**Does the first write make every open piece wait, or only the walls?** The present equation counts open walls, and that was a choice. A space of S cells and V sites has S walls, 2S triangles, S + V links and V sites. If all counted alike, the total would be 4S + 2V. The term would then be there, with no number to choose.

*Answered later on 25 December:* [the first write is silent](WAITING.md). The term is a new input. "No number to choose" was wrong too, because "alike" is itself a choice.

I noticed this after I knew which term was needed, so it is no evidence. If the first write does not say it, the term is a new input, and the route is closed for spacetime unless the rule's own counting supplies it.
