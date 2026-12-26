# As many kinds as possible

26 December 2026. **Sections 1 to 4 were frozen and pushed before the run.** [Test](as_many.py) · [The page before](LONGER.md)

## 1. The question

With 24 kinds of thing held at places and at cells, distances grow as in ordinary space. With 32 they fall slowly behind, and with 16 they run ahead. Nothing sets the number, so it is [put in by hand](LONGER.md#6-can-counting-set-the-number-by-itself). One version has no number in it: as many kinds as possible. Does space then come to rest at something, and is it ordinary?

## 2. On paper

Let f be the number of ways to lay the ties of one kind in a given space. With K kinds that space counts fᴷ.

- **Without end,** only the spaces with the most ways are left. That version is well defined, and it has no number of kinds.
- **On the way there nothing turns round by itself.** The mean of log f can only go up with K, because its slope is the variance of log f. So every further kind pulls towards the same spaces.
- **What this does to distance is not fixed by that.** If the spaces with more ways are the shorter ones, more kinds make space shorter, until the best spaces are reached.

**A rough forecast.** I take the distance below ordinary space to go as a + b/K and fix a and b by 24 and 32 kinds. At 4,144 cells that gives −19.6 points for 48 kinds, −23.5 for 96 and −27 without end. At 2,010 cells it gives −14, −17 and −19. Space would then fall behind the faster the more kinds there are.

## 3. The test

48 and 96 kinds, at 2,010 and 4,144 cells, from a crumpled and from a stretched beginning. The program, the number of sweeps and the readings are those of [the first test](BOTH_HOLD.md). The seeds are new.

*The four conditions.* **It can change** whether this line has any version without a number put in. **I expect** a gap of about 4 points between 48 and 96 kinds at 4,144 cells, with an error of about 1. **It can say no** either way: levelling off would speak against my forecast. **It takes** about half an hour.

*Seen before the freeze:* only how fast the program runs with 48 and 96 kinds. No distance was read.

## 4. The rule for the answer

The two beginnings must meet, within 4 points of distance and 1 of crowd, at both sizes and for both numbers of kinds. If not, "not decided". Then at 4,144 cells, with the two beginnings averaged:

| 96 kinds against 48 | What it means |
|---|---|
| Within 2 points | **It levels off.** Many kinds all give the same space, and the number no longer matters. Then its growth with size is worth a test |
| More than 2 points shorter | **It falls further behind.** There is no version without a number that keeps ordinary distances. This line is then closed as a way to do without an input |
| More than 2 points longer | **It turns back.** The number matters there too. Nothing is claimed |

*Everything below was written after the score.*
