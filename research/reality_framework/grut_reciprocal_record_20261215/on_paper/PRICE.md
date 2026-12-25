# Where the price of sites could come from

25 December 2026. A derivation on paper. No world was grown for it, nothing here enters the [ledger](../no_outside_mirror/LEDGER.md), and the B/C verdict stands. [Checks](check.py) · [The second derivation](EQUATION.md)

## Result

1. **The rule.** If every piece of a world carries the same weight w, that is exactly a price of sites **a = 6 ln w**, and nothing else changes except the price of cells. With four-site cells it is 2 ln w.
2. **The first-write theorem, as it stands, gives w = 1.** The price is then 0, and the world is a thread.
3. **Counting what records can say has the wrong sign.** It gives a price above zero. Every world of five-site cells that settled had one below zero. I first reported this with the sign reversed. See [the correction](#5-correction).
4. **A price below zero needs a new premise:** that a blank slot is not supplied, and has to be found. The theorem does not contain it.

## 1. What a cell writes

A piece is a site, link, triangle or wall. A cell has five sites. It reads k walls, and writes every piece that contains all of the k sites opposite them. A cell has 2^(5−k) − 1 such pieces, not counting the cell itself.

| Walls read | Pieces written | Sites | Links | Triangles | Walls | What happens to space |
|---|---|---|---|---|---|---|
| 0, the first cell | 30 | 5 | 10 | 10 | 5 | It begins |
| 1 | 15 | 1 | 4 | 6 | 4 | One site and 3 cells more |
| 2 | 7 | | 1 | 3 | 3 | 1 cell more |
| 3 | 3 | | | 1 | 2 | 1 cell fewer |
| 4 | 1 | | | | 1 | One site sealed, 3 cells fewer |
| 5, the last cell | 0 | | | | | It ends |

Let n₁ to n₄ count the cells of each middle kind. Space begins and ends with 5 sites and 5 cells. So n₁ = n₄, and then n₂ = n₃. The world has 5 + n₁ sites and 2 + 2n₁ + 2n₂ cells. Adding up the table:

> pieces = 30 + 16 n₁ + 10 n₂ = **6 × sites + 5 × cells − 10**

By kind, each site brings 1 site, 3 links, 2 triangles and no walls. The rest goes with the number of cells. ∎

For a past of a space, before the last cell, the same sum gives

> pieces = 6 × sealed sites + 5 × cells + (4 × sites of space + 2 × cells of space − 5)

The bracket is fixed once the space is given.

With four-site cells the count is 2 × sites + 3 × cells.

## 2. The rule that assigns the price

Our worlds weigh exp(a · sites − c · cells). Let each piece also carry a weight w, the same for all. The world gains the factor w^pieces. So

> **a = 6 ln w** with five-site cells, and **a = 2 ln w** with four-site cells.

The price of cells moves by 5 ln w or 3 ln w, and that only sets the size. If kinds of piece differ, a = ln w(site) + 3 ln w(link) + 2 ln w(triangle). Walls never count.

**So the price is not a separate number once w is known.** One w must serve both kinds of cell. That is a real test, because the two prices are then tied together, 3 to 1.

## 3. Which row the first-write theorem selects

The [theorem](../live_closure/FOUNDATION.md) finds the smallest slot that can take a reversible record. It has three states: no source and blank, source and blank, source and written.

- **What can a written piece say?** One thing. If it is written, the source was set. So there is one content to count.
- **Where does the blank come from?** The theorem starts from it: the receiver "has a ready value 0 for either source preparation". The blank is handed over, at no cost.

One content and a free blank give w = 1 and **a = 0**. At that price our worlds become [threads](../holding/REPORT.md), with space stuck near 60 cells. **So the theorem as it is used now selects the row that fails.**

## 4. What would have to change

| What is assumed about a slot | w | Price, five-site cells | Price, four-site cells | What is known there |
|---|---|---|---|---|
| **The theorem as it stands.** Blank supplied, one content | 1 | **0** | 0 | A thread |
| Blank supplied, q contents, all counted | q | +4.16 for one bit | +1.39 | Not run. Further from every price that settled, on the side of threads |
| Blank supplied, contents drawn by chance | 1 | 0 | 0 | A thread |
| **Blank not supplied.** Source set, blank and written equally likely | 1/2 | **−4.16** | −1.39 | Not run. Just past −4.5 |
| Nothing supplied, all three states equally likely | 1/3 | −6.59 | −2.20 | −6.5 settled, and its distances were too short |
| Blank not supplied, q contents counted | q/(q+1) | −2.43 for one bit | −0.81 | Not run. −3 did not settle |

**Giving records more to say moves the price the wrong way.** To get below zero, the theorem has to stop assuming its blank. The change would be this:

> *Nothing outside the world supplies blanks. Before it is written, a slot is as likely to be in any one of its states as in any other.*

This is in the spirit of "no outside mirror". It also touches something already on our list. A supply of blanks is a supply of order, and [ARROW_OF_TIME.md](../../../../ARROW_OF_TIME.md) says that such a supply is where the direction of time gets in.

**But it is not a result.**

- It is a new premise. It would trade one line of the ledger for another.
- It does not fix the row. The theorem does not say whether the source must be found as well as the blank. That is the difference between 1/2 and 1/3.
- I looked for it after I found the sign, and knowing which prices settle. So it cannot count as evidence.
- "Nothing to tune" holds only for the smallest slots. A larger slot allows many fractions.

**What I would expect at −4.16:** not a pass. At −4.5 the worlds missed the settling gate at one size, and duration grew as the 0.323 power, where 0.25 is ordinary. That price is close by.

## 5. Correction

In a survey on 24 December I said that records with one bit each would give a price of −4.16. **The sign was wrong.** Counting contents gives +4.16. I had not checked the convention in the engines, where a world weighs exp(a · sites) and −8 makes sites rarer.

So the table in that survey is withdrawn, and so is the claim that a world whose records say something would have room. The count of pieces was right.

## 6. Status

- **Shown:** the count of pieces, the rule a = 6 ln w, and that the theorem as it stands gives 0.
- **Not shown:** any reason for w below 1.
- **Nothing is to be run at a derived price** until the [two-sided size test](../both_sides/TEST.md) has scored, and until the choice between 1/2 and 1/3 has been made on paper, for a reason that does not mention the results.
