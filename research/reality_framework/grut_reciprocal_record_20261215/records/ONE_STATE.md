# Would one state be enough?

26 December 2026. **Sections 1 to 5 were frozen and pushed before the list in section 4 was tried.** Paper and small exact checks. No world is grown. [Checks](one_state.py) · [What a place may cost](COST.md)

## 1. The question

Every cost that lets a blank world begin leaves it one state, and that state is plain: a product of factors, one for each part. I had asked for more than one state, because with one nothing seemed able to travel. Is one state enough, if it is not plain?

## 2. On paper

**A. One state can carry everything that travels.** Physics has exact cases. Empty space with light in it, or with gravitational waves, is one state, and it is [known in closed form](https://doi.org/10.1063/1.1665133). So "more than one state" was the wrong demand.

**B. What matters is the far tie.** Take a configuration and two steps far apart. Compare the four amplitudes: neither step, one, the other, both.

> far tie = (both × neither) ÷ (one × the other)

If it is 1, then doing something here does not change what doing something there is worth. This is your cross-ratio.

**C. "Fails to factor between neighbours" is too weak.** By statement B of the cost page, any factor for a pair of neighbours can be put into the state, and a local cost for it exists. The state then fails to factor because the factor was put in. But as soon as the two steps are further apart than the factor reaches, the far tie is exactly 1. So this test is passed without anything being able to travel.

**D. States with only short factors cannot carry light.** In the state of light the far tie never becomes 1. Between two small disturbances its logarithm falls as one over the fourth power of the distance. With a mass it dies off much faster. And for laws in which each part is satisfied by itself and none counts below nothing, [it is proved](https://arxiv.org/abs/2406.06415) that whatever moves over long distances spreads like heat or slower, and not like light. The costs made from a positive state are of that kind. The proof is for a space that does not change, so for us it is a strong hint. Gravity gets round it: in its law at each place, the size of space counts with a minus sign.

**E. A plain state can still tie far places, if something in it is forgotten.** With one thing held everywhere and its sources kept, every tree counts the same. That is plain, and the law is local. Forget the sources, and a space counts once for each of its trees. Then the far tie of two new links is less than 1 at every distance. It differs from 1 by a sixth power of the distance. No number is tuned. So section 7 of the cost page was wrong to say that distant places are tied only through the counting of spaces.

**So the answer on paper is yes, one state is enough, but "not plain" is not the condition. The far tie has to differ from 1 at every distance.** For something that moves like light, it must also fall in the right way.

## 3. What was changed in the proposals

1. **The joint factor alone does not make a candidate,** by C. "The two hold from each other" is moreover the factor for each pair that started together, which the cost page already found.
2. **"No cost read from the surroundings gives such a state" is not adopted.** It was not derived, and E speaks against it: a local law with something forgotten does give one.
3. **"Only by tuning" is not adopted.** Trees need none, and neither do [dimers on a cubic grid](https://arxiv.org/abs/cond-mat/0305318).
4. **That none of the 5 and 24 changes reaches far is not adopted.** It is plausible and was not shown.
5. **The number of trees on four sites:** closing a path to a ring gives 4 times as many, and joining two ends of a star gives 3 times. The conclusion there, that the change depends on the whole space, is right.
6. **The two-part law with a bit on each link is closed on paper.** If the bits are free, a space counts 2 for each link. If they must agree around every triangle, it counts 2 for each site but one. Both are plain, so the far tie is 1. And a test at 8 sites could not tell: each reconnection touches five sites, so two separate ones need ten.

## 4. What is tried

**First list: your joint factors.** For a linked pair: the two hold from each other; one had it from the other; both hold; both hold from the same place.
- *In the cost.* The number of such pairs at the place is added once, taken off once, added any number of times, or multiplies the cost by any fixed factor for each. Each with all eight costs made from signs, and with any fixed factors.
- *In the state.* Any factor, or a minus, for each such pair, and the cost made from it.

**Second list: how far does the present state reach?** By E, sources can tie far places. But a blank world must be able to start, and the rule lets it start anywhere. Many starts mean many trees, and a tie ends where its tree ends. So I take the plain state of the combined rule on a fixed grid of 12, 24 and 48 places a side, and look at the largest tree. A start counts 1, 1/4 or 1/16. Two beginnings: blank, and one tree over everything.

*The four conditions.* It can change point 4 of the cost page's section 7, and what is asked of the next law. I expect trees that end, and end later when starts are rarer. The program gives the exact numbers on three and four places. It takes a few minutes.

*Seen before the freeze:* one short run to time the program, with a start counting 1/64, far too short to settle. It still had nearly the one tree it began with. I replaced 1/64 by 1/16 for that reason.

## 5. The rule for the answer

- **In the cost:** closed if a blank world cannot begin. If one can at the larger size, its far tie is what has to be looked at next.
- **In the state:** by C none can be a candidate. This only checks that one state is left.
- **Reach:** "ends at some distance" if the share of the largest tree falls to less than a third from 24 to 48. "Goes on without end" if it keeps more than 0.8. Otherwise, or if the two beginnings differ by more than a quarter, "not decided".

**What I expect:** no changed cost lets a world begin. Reach ends in all three cases.

---

*Everything below was written after the score. Sections 1 to 5 are unchanged.*

## 6. The score

[Raw score](one_state.json).

**Joint factors in the cost: all closed.** Under none of the 180 changed costs can a blank world begin, not even at the smaller size.

**Joint factors in the state:** each leaves one state, in all ten cases tried. By section 2C they are no candidates.

**How far the present state reaches:**

| A start counts | Largest tree, share of 24 wide | of 48 wide | By the frozen rule |
|---|---:|---:|---|
| **1, as in the combined rule** | 0.9% | 0.16% | **Ends at some distance** |
| 1/4 | 3.4% | the two beginnings differed | Not decided |
| 1/16 | 21% | the two beginnings differed | Not decided |

With a start counting 1, two places next to each other are in one tree 38% of the time. At 4 steps it is 2%, and at 16 steps one in ten million.

**[Read after the score](one_state_after.json), with more time on the largest grid:**
- *1/4:* the two beginnings now agree, at 0.7% and 0.6%. By the same rule this ends too.
- *1/16:* from blank the largest tree is 1.8%. The one that began as a single tree is still at 32% and falling slowly. That is not settled.

## 7. What this says

1. **One state is enough in principle.** What it needs is a far tie that differs from 1 at every distance. "Not plain between neighbours" is not enough, and it can be had for nothing.
2. **The present state does not have it.** Its sources could tie far places, but the trees end after a step or two.
3. **What ends them is the start.** The rule must let a blank world begin, and it lets things start anywhere and at any time. The easier a start, the shorter the reach. So "begins from blanks" and "reaches far" pull against each other. That is the obstruction that "more than one state" was standing in for. It was seen on a grid that does not change, and it is not proved.
4. **A far tie would not be the end of the matter.** The one that trees give falls in its own way, and it has not been shown to be that of light or gravity. And one thing remembered kept [only a few per cent](SPACE.md#4-the-test) of the ordinary pace of distance.

**What this points to.** A start could need emptiness around it: two blanks start together only if none of their neighbours holds anything, and end only under the same condition. That is local, it can be undone, a single copy stays safe, and it brings no number. A blank world could still begin, and once something is held nearby, starts would be rare. It has not been tried here. The first thing to check is how far its trees reach. **Added the same day:** this is [closed on paper](LOOSE_END.md#1-the-problem). Forgetting who started [does what it was meant to do](LOOSE_END.md#6-the-score).

No line of the [ledger](../no_outside_mirror/LEDGER.md) moves. B/C stands, with zero confirmed novel predictions.
