# The step the first write does not have

26 December 2026. One page of algebra. No world was grown. [Checks, under a second](first_step.py) · [What makes a record stay](RECORDS.md) · [From nothing to something](ZERO_TO_ONE.md)

The starting point is the owner's: 0 × 0 = 0 and 1 × 1 = 1, but 1 + 1 = 2. And zero has to be a state, an absence that is still something, and not absolute nothing.

## Outcome

1. **The first write multiplies.** So a blank world can never start. That is not a price to pay but a gap in the law.
2. **For two places there are only two steps that could start one, and only one of them spares the last copy:** two blanks in contact start together, 00 ↔ 11.
3. **No law can start by itself, never lose anything, and be undoable at every step.** One of the three has to give.
4. **With the pair step, what gives is small.** A single copy can still never be lost. The whole can be, but only after a time that grows exponentially with the room.
5. The step is not in the first-write theorem. To use it would add a line to the [ledger](../no_outside_mirror/LEDGER.md).

## Zero as a state

**Multiplying.** A place writes into a blank neighbour with a chance proportional to what it holds: source × blank. With a source of zero that is zero at every try, and zeros add up to zero.

**Adding.** A chance ε that does not depend on a source adds up: ε + ε + ε grows without limit, however small ε is.

**Nothing and blank are not the same.** Absolute nothing has no states. A blank world has exactly one. Of the 2ⁿ states of n places it is *one*, and it counts like any other. Quantum theory makes the same difference: the vacuum is a state that a law can act on, and the zero vector is not. Whatever acts on the zero vector gives zero. So the void can be the start of something, and absolute nothing cannot.

## All the possible steps

Two places in contact have four states: 00, 10, 01 and 11. Take every law whose steps can be undone and that treats the two places alike. Two steps lead out of 00.

| Step added to copying | Does a blank world start? | Can a single copy be lost? | Can everything be lost? |
|---|---|---|---|
| None | No | No | No |
| **One of two blanks starts:** 00 ↔ 10 | Yes | **Yes** | Yes |
| **Both start together:** 00 ↔ 11 | Yes | **No** | Yes |

That is the whole list. Letting what is held move as well changes nothing in it.

**Why all three cannot hold.** If a blank world can start, some step leads out of blank. If every step can be undone, that step leads back in. So everything can be lost. ∎ The grown worlds of this program already show it. They have a cell that is written from nothing, [the first](../first_write_order/DERIVATION.md), and its reverse, the last.

**So the step is 00 ↔ 11.** It is the only one that leaves the last copy safe. Two blanks give two written places at once. **One plus one is where it begins.**

## What it does to a blank world

Let there be n places with L contacts, and let the pair step happen at a rate ε at each contact. Exactly, for any network and any speed of copying:

- **It stays blank for 1/(Lε) on average.** One place alone has no contact, so it still stays blank for ever.
- **Then it is written for (2ⁿ − 1)/(Lε) on average.**

If the pair step is as likely as any other step, there is no number to choose.

**The accumulation of disorder.** A blank world has one state, and is as ordered as a world can be. A written one has 2ⁿ − 1. So once it has started, disorder piles up, and *that* is what keeps it from going back. The time it stays written is the number of its states, divided by the ways into them. Memory lasts here because disorder grows, and not in spite of it.

## With the source kept

If each place keeps [where it had something from](SPACE.md), the first two point at each other. **Each is the other's source.** Before, there was one place in every tree that could not say where it came from. Now there is none. Following the pointers always ends in two that name each other.

The start can then be undone only when nothing else is left but those two. With all places in contact:

| Places | 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| Written states, holding only | 7 | 15 | 31 | 63 |
| **Written states, with sources** | **9** | **81** | **885** | **11,835** |

So a world that remembers where things came from forgets that it began far more rarely still.

## Checked against the two open requirements

- **Distance:** the pair step changes nothing. A space of V sites has V − 1 pairs that could be the first two, for each of its trees. That is a count, and [counts do not see shape](../on_paper/DISTANCE.md).
- **Growth:** the step says how a world starts, and not how its space grows. It does not steer the size of space.

## What it does not say

- **Why two blanks would do this.** The step is found by elimination. (Since then: it and the first write are [one law](COMBINED.md#1-one-law).) It is the only one that fits, and nothing on the page derives it. The first-write theorem keeps the blank pair fixed.
- **Where contact comes from.** Two places that touch are still given.
- **A direction of time.** The step can be undone. If it could not, a world would start and never lose anything, and that would be an arrow. But then it would be put in by hand.
- In quantum theory a world that starts blank is blank more often than this, though less and less with size: 50%, 31%, 16% and 2% of the time for 2, 4, 6 and 8 places.
- No line leaves the ledger, and B/C stands. In physics steps of this kind are known as pair creation.
