# What a place may cost

26 December 2026. **Sections 1 to 5 were frozen and pushed before any count was read, except for the two costs already scored.** Paper and exact counting on small spaces. No world is grown. [Test](cost.py) · [The combined rule](COMBINED.md) · [Reconnection that depends on what is held](RECONNECT.md)

## 1. The question

The combined rule has one equation at every place. In it, what the state is worth, times the **cost** of the place, equals what it would be worth after each step that touches the place. Two costs were tried. "What its steps weigh" leaves one state. "Its share of the open walls" lets nothing begin. Is there a cost, read from the surroundings of the place, under which a blank world begins and more than one state is left?

## 2. What can be said first

**A. Cost and weight of steps are one freedom.** Suppose a blank world begins with a state that is zero nowhere. Divide every state by it. The law becomes the first cost, what its steps weigh, with other weights for the steps. *Proof.* Put the state in place of the cost and divide. ∎ So looking for a cost is the same as looking for weights.

**B. Endlessly many local costs let a blank world begin.** Take a fixed factor for each site, each cell and each holder, and multiply them. What the steps weigh, each times the factor by which it changes that product, is a local cost, and the product is a state for it. Solvable models of this kind are [known](https://arxiv.org/abs/2408.15319). So **a list of plain counts cannot close the class**, whatever it shows.

**C. If all steps weigh more than nothing, the state above is positive, and space cannot grow beyond some size, then exactly one state is left, whatever the cost.** *Proof.* After the division in A, the value at each configuration is an average over the steps that touch each place. Take the configurations where it is largest. All their neighbours have the same value, and so on until the start is reached. The same holds where it is smallest. So it is the same everywhere. ∎ Any extra state must therefore draw on endless growth, or on a state that is not positive.

## 3. What was changed in the proposals

1. **"Scalar costs are closed by Perron and Frobenius" is not adopted.** That theorem singles out the top state only. Four configurations in a ring, with positive steps and no cost, leave two states. C is what holds, and it needs a positive state and a limit on size.
2. **"The two costs are the ends of one family, and coefficients 1 are enough" is not adopted.** By B the costs that work are special mixes. So the list has your plain counts, two mixes with coefficients without pattern, and costs made from a state.
3. **A cell and an open wall are the same thing in a space.** They are one entry.
4. **The signed rule as written is the first control.** It puts a sign where a reconnection closes a *unique* triangle. But the new link has the three corners of the old wall around it, so it closes at least three. A direction of turning is not defined either, since sites have no order. I use signs that are defined.
5. **The one configuration left in RECONNECT is not shown to be an effect of the edge.** An extra state can be added to the common one and leave the blank as it was. It stays unsettled.

## 4. The list

Steps and spaces as in the combined rule. All reconnections are allowed. A blank world reaches every configuration in the listing.

- **Controls:** the two costs already tried.
- **Plain counts, coefficient 1:** the open walls at the place; its links; its neighbours that hold; whether it holds; the places its neighbours had it from; how many had it from here; the steps that touch it; one for each place; nothing. Each with all steps alike, and with weights without pattern.
- **Mixes:** between the two controls; and every count at once.
- **From a state:** a minus for each site, each cell or each holder, in all seven combinations, with steps alike. No number is chosen. Also any fixed factors, taken without pattern.
- **Signed:** a minus for every reconnection (with the first cost this is one of the seven above); a minus where the link closes an odd number of triangles; a minus where both ends hold from different places. Each also with the open walls as the cost.
- **The plain sum** of the place as it is and after each step, equal to nothing.

**A second question:** which small changes of the first control, read in any way from how many steps of each kind touch the place, still let a blank world begin? By B there are at least three.

## 5. The rule for the answer

Sizes: up to 7 and 8 sites with the source kept, 8 and 9 without.

- **Closed** if a blank world cannot begin. Then larger spaces need not be looked at, since they only add equations. Also closed if one state is left at the larger size.
- **Candidate** if more than one is left, the number does not fall on the same spaces when the size goes up, and the states differ on spaces where some link is missing.
- **Not settled** otherwise. Then exact equations on larger spaces are added around what is left, as in RECONNECT.

**What would be closed:** the costs in the list. For weights and coefficients without pattern, also almost every other choice of them, since special choices form a thin set. **What would not be closed:** the special choices themselves.

**What I expect:** the plain counts and the mixes cannot begin. The costs from a state begin, and leave one state. For the ones with signs I am not sure, because C does not cover them. For the second question I expect exactly three.

---

*Everything below was written after the score. Sections 1 to 5 are unchanged.*

## 6. The score

[Raw score](cost.json). **Every cost in the list is closed, with the source kept and without.**

| Costs | Does a blank world begin? | States left, of 460 with sources and 197 without |
|---|---|---:|
| First control: what its steps weigh | Yes | 1 |
| Second control: its share of the open walls | No | |
| All nine plain counts | **No** | |
| Both mixes | **No** | |
| All eight costs made from a state | Yes | **1** |
| Signed, with what the steps weigh | Yes | **1** |
| Signed, with the open walls | No | |
| The plain sum | No | |

At the smaller size and with sources, "nothing" still began, with four states. At the larger size it no longer does.

**Read after the score:** by statement A, what remains is steps whose weight depends on the surroundings. So I took costs made from a state with one factor for each site, by its links, whether it holds, and how many had it from it. All factors were without pattern. [One state is left at all four sizes](cost_after.json).

**The second question is not settled, and my expectation was wrong.** I expected exactly three small changes. The ceiling is 5 on the smallest spaces with the source kept, and it was 15 one size earlier. Without sources it is 24, and it was 47. It is still falling. With the source kept I had also missed one that works: a factor for each pair that started together.

## 7. What this says

1. **For laws with one equation at each place, changing the cost does not help.** Plain counts let nothing begin. Every cost found that lets a world begin leaves it one state.
2. **For most choices this now holds in general.** It covers almost all fixed weights for the eight kinds of step, and almost all factors of the kind just named. Special values form a thin set. Those tried, with signs, are closed as well.
3. **It is not a proof for the whole class.** Special values, and factors that read further than one site, are open.
4. **The one state is always as plain as can be.** Under each of these costs it is a product of factors, one for each part of space. It ties distant places together only through the counting of spaces. **Corrected the same day:** with sources kept, the trees tie places together as well, though in this state [only over a step or two](ONE_STATE.md#6-the-score).

**The requirement itself now needs a look.** I asked for more than one state because with one, nothing seemed able to travel. But a beginning is a condition that picks out a state. A world that starts from a given beginning may have just one, and what happens in it would then show as relations inside that state. So "begins" and "more than one state" may be the wrong pair to ask for together. What a world needs may be one state that is not plain. That is a question for paper, and it comes before any further law is tried.

No line of the [ledger](../no_outside_mirror/LEDGER.md) moves. B/C stands, with zero confirmed novel predictions.
