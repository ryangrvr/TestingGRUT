# Does the repaired rule put a ceiling on the crowd at one site?

26 December 2026. One page on paper. No world was grown for it. [Checks, seconds](crowd_check.py) · [The page that asked](DISTANCE.md) · [The equation](EQUATION.md)

## Outcome: it forces no fixed ceiling

1. **The only ceiling the rule forces is 2V − 6 cells at one site,** in a space of V sites. That rises with the space, so it is not the property.
2. **Nothing in the equation steers the crowd.** By the rule fixed before this step, the repaired rule does not supply the distance property, already at its smallest width. That is recorded as a further limit on it.
3. **It is not shown that its spaces must crowd.** "Not steered" turned out to be weaker than I had expected. On what a typical space does, the equation is silent, and the page stops there.

## 1. What was at stake

The first gate of the [ledger](../no_outside_mirror/LEDGER.md). No line leaves in either case.

## 2. What was expected

The growth page showed that a count with nothing to steer it can wander without limit. The crowd m, the number of cells at a site, looked like such a count. The cells around a site form a small world with one dimension less, whose space is a closed surface of m triangles.

## 3. What the equation says

**What one writing does to a site it touches:**

| Walls read | The crowd at the site changes by |
|---|---|
| 1 | +2. A new site is written, and it starts with 4 |
| 2 | 0 or +2 |
| 3 | 0 or −2 |
| 4 | −2. The site in the middle is sealed, with 4 |

**The balance is exact.** Every step from m to m + 2 happens as often as the step back, and sites are written as often as they are sealed. Checked on all 8 spaces of at most 7 sites.

**Is a crowded site treated differently?** There are four places in the rule where that could happen.

| Part of the rule | Does it see the crowd? |
|---|---|
| The cost of waiting | No. Every open wall costs the same, whoever its sites are |
| The weight of a writing | No. It is the same everywhere |
| The price of sites | No. It counts sites. It also sets the average crowd, 4S/V, and it is a chosen number |
| "Not twice while open" | **Only through links.** A site cannot be linked again to a neighbour it already has |

**The ways to gain and to lose both grow in step with the crowd.** A site with m cells has m to 2m ways to gain, and at most m/3 ways to lose. Nothing grows faster than the crowd itself, and that is what a pull back would need.

**What the ban gives.** A site with m cells has m/2 + 2 different neighbours. So m is at most 2V − 6. This is reached: there are spaces of every number of sites in which all sites are linked, and then every site has that crowd. By a known theorem the rule's writings connect all spaces of this kind, so each of them has some weight.

**Why this does not prove crowding.** The growth page looked only at worlds that reach N cells. A site's small world is under no such demand, and can stay small by itself. Here is an exact case. Take spaces built only by writing new sites into walls, and count each once. A wall at a site is split into four, and three of them stay at that site. Since three quarters is less than one, the crowd dies out. As an average cell sees it, it is **28 at every large size**, with nothing to steer it. Those spaces fail in the other way: they are trees, and their distances are too long.

So whether a typical space crowds depends on the balance of all these ways together, and on the price. The equation does not say it by itself.

**What was measured, and is no proof.** In spaces saved from the test that was not decided, the crowd under the repaired rule was [34, 42 and 48](distance.json) at 448, 963 and 2,010 cells. In ordinary space it was 24, 25 and 27.

## 4. What it means, and how long it took

One sitting. No run is proposed, and no candidate is added.

- **The repaired rule supplies neither requirement.** Growth needs something that steers the size of space, and distance needs something that holds the crowd at every width. The rule has nothing that is shown to do either.
- **It is not proved that no such rule could work.** "Does not supply" is not "cannot have".
- **This corrects the last page.** It said that if nothing steers the crowd, the rule fails with no run. What follows is only that the rule does not guarantee the property.
- There is no more to ask this rule on paper that I can see. The next question should be about what a rule must contain, and not about this one.
- The B/C verdict stands, with zero confirmed novel predictions.
