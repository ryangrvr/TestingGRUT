# Do the two beginnings meet, given more time?

26 December 2026. **Sections 1 to 3 were frozen and pushed before the run.** [Test](longer.py) · [Does it hold at twice the size?](LARGER.md)

## 1. The question

At 16,600 cells the space that began crumpled and the one that began stretched [had not met](LARGER.md#5-the-score) when the run ended. They were 7.9 points apart with 24 kinds of thing and 4.2 with 32. The one that began stretched was still getting shorter. Either it needed more time, or there are two states.

## 2. The test

All four runs go on from their last reading. 24 kinds get 17,000 more sweeps and 32 kinds get 14,000. Then each gives 20 readings, as before. The program is the same. The two crumpled ones go on as well, though they had stopped changing. That costs no time, since the computer has four cores, and it shows whether they stay where they are. The ties had not been saved, so they are drawn again first, as in [LARGER.md](LARGER.md#4-the-run-was-cut-off-and-how-it-is-finished).

*The four conditions.*

- **It can change** whether this counts as a state of space at 16,600 cells.
- **I expect,** worked out before the run: over the last 10,000 sweeps the distance between the two about halved. If that goes on, they end about 2 points apart with 24 kinds and 1 with 32. The means are then about 301.2 and 296.9. For check 1 the mean must be at least 299.6 with 24 kinds and 297.2 with 32. **So I expect 24 kinds to hold, and 32 kinds to miss check 1 by a little,** because distance falls behind.
- **It can say no:** staying apart counts as no.
- **It takes** about two hours, with the owner's go-ahead. The number of sweeps is fixed, not the time.

## 3. The rule for the answer

The checks and limits are those of [LARGER.md](LARGER.md#3-the-rule-for-the-answer). **One thing is stricter: staying more than 4 points apart now counts as two states, and no longer as "not decided".** There will be no third helping of time.

| What comes out | What it means |
|---|---|
| Both hold | **The state holds** up to 16,600 cells |
| Only 32 kinds hold | The number of kinds needed goes up with size. Then the idea is in trouble |
| Only 24 kinds hold | With 32 kinds distances are not ordinary. Then it hangs on the number of kinds, which is put in by hand |
| Neither holds | There is no such state at this size, for these numbers of kinds |

Whatever comes out, the number of kinds and the number of places for each cell stay put in by hand, and this is space at one moment.

*Sections 1 to 3 end here and are unchanged. Everything below was written after the score.*

## 4. The score

[Raw score](longer.json). **Only 24 kinds hold.** In both cases the two beginnings met. The control, nothing held, fails, as it must.

| At 16,600 cells | 24 of each | 32 of each | Ordinary |
|---|---:|---:|---:|
| Distance, from crumpled | 305.6 | 297.1 | 314.2 |
| Distance, from stretched | 302.9 | 296.5 | |
| **The two beginnings meet,** within 4 | **Yes**, 2.7 | **Yes**, 0.6 | |
| 1. Distance gains as before, 0.85 to 1.15 | **Yes**, 1.09 | **No**, 0.83 | |
| 2. No crowding within 8 steps | **Yes** | **Yes** | |
| 3. No crowded place | **Yes** | **Yes** | |
| 4. Spread of distances, 0.27 to 0.36 | **Yes**, 0.33, 0.32 | **Yes**, 0.29, 0.29 | 0.33 |

I had expected this outcome, with means of 301.2 and 296.9. They are 304.3 and 296.8.

**There is one state, not two, at this size.** For 24 kinds the two beginnings even changed places. The crumpled one went up from 301.0 to 305.3 while it settled, and the stretched one came down from 307.3 to 302.6. So I was wrong that the crumpled one had stopped changing.

## 5. How exact is that?

[Read after the score](longer_after.json) ([program](longer_after.py)). It does not change the verdict.

**Check 1 is a blunt tool, and I had not worked that out.** Two runs of the same thing differ by a point or so. That alone moves the ratio by about 0.05 to 0.1. 32 kinds missed the limit by 0.02 now, and the last time they missed it on the other side. So by this check alone, the pass of 24 and the miss of 32 are both within the error.

**All four sizes together say more.** This is how many points each lies above or below ordinary space:

| Cells | 2,010 | 4,144 | 8,300 | 16,600 | Distance grows with the power |
|---|---:|---:|---:|---:|---:|
| 16 of each, from the pilot | about −2 | +11 | | | |
| **24 of each** | −9.1 | −11.8 | −11.8 | −9.9 | 0.312 ± 0.007 |
| **32 of each** | −11.6 | −15.7 | −14.8 | −17.4 | 0.292 ± 0.003 |
| Ordinary space | 0 | 0 | 0 | 0 | 0.316 |

The errors are rough, because each comes from only four pairs of runs. For 16 kinds at 2,010 cells the two beginnings were still 10 apart.

- **24 kinds keep pace with ordinary space.** They are about a tenth shorter at every size.
- **32 kinds fall slowly behind.** So the miss does not look like chance, though it is small. Most of it comes from the smallest size and the largest.
- **16 kinds run ahead.** They stretch.

**This looks like a balance and not like a state that looks after itself.** Fewer kinds stretch space and more kinds shorten it, and 24 lies about where the two cancel. It also fits that 24 kinds settle more slowly and vary more. In [the page before](BOTH_HOLD.md#7-what-this-says) I had said "a state and not a crossing, as far as this goes". At this size that no longer looks right. It is not proved either: 32 kinds could still level off, and other numbers were not tried here.

## 6. Can counting set the number by itself?

On paper: **no, if kinds may simply come and go.** Let W(K) be the number of ways to build a space with K kinds, all spaces taken together. Each space counts once for every way to lay the ties of each kind, so W(K) is the sum over spaces of fᴷ, where f is the number of ways for one kind. For any such sum

> W(K)² ≤ W(K − 1) · W(K + 1).

So each further kind multiplies the ways by at least as much as the one before. Put any fixed price on a kind. Then either no kind pays, or from some number on every further kind pays more than the last. The number falls to nothing or goes up without end. **It never settles in between.** If each kind also ends by itself at a fixed rate, more kinds mean more endings, and a number in between is possible. But then it goes up without end as space grows.

So 24 stays put in by hand. The argument is about kinds that fill all of space. It says nothing about things held only here and there.

## 7. What this says

1. **At 16,600 cells, eight times the first size, crumpled and stretched spaces still end in the same one,** with no crowded place.
2. **With 24 kinds its distances grow like those of ordinary space.** Nothing else here has done that from counting alone. *Added 27 December: [but it is not round](../on_paper/LIGHT.md#5-our-spaces-are-not-round). Its slowest ripples show lumps on the largest scale, which distances do not.*
3. **But it hangs on the number of kinds.** That is what the frozen table says for this outcome, and the look at all sizes points the same way. A number that has to be right, and that nothing sets, is an input and not a result.
4. **Larger runs would not help.** They would only show more exactly where the balance lies.
5. **One version has no number in it: as many kinds as possible.** By section 6 that is also where counting goes if a kind costs little. Since 32 fall behind and 24 do not, I would expect it to fall further behind. It has not been looked at. *Added the same day: [it was](AS_MANY.md#7-the-score), and it is not decided. 48 kinds fall further behind, and 96 are too stiff to settle.*

**Mistakes of mine.** I had not worked out how exact check 1 is before I froze it, neither here nor in the two tests before. And I had taken the crumpled beginning with 24 kinds to be at rest.

What is put in by hand stays: that cells hold as well, the number of kinds, that it is the same at places and at cells, the number of places for each cell, and cells with four corners, which make space three-dimensional close up. This is space at one moment.

No line of the [ledger](../no_outside_mirror/LEDGER.md) leaves. B/C stands, with zero confirmed novel predictions.
