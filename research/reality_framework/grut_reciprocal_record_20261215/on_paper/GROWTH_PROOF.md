# Proof of the bound in GROWTH.md

25 December 2026. [The page](GROWTH.md) · [The equation](EQUATION.md)

**Claim.** Take finished worlds of N cells under the repaired rule. Suppose that S never gains more than b cells on average in one round, whatever came before. Let the number of such worlds fall short of steady growth by a factor exp(−c N^s), with s = 0 if there is no shortage. Then the duration D, up to a few worlds that do not count and up to logarithms, is at least of order N^((1−s)/2).

**The balance.** Let Ψ solve the equation (S − gM)Ψ = 0 away from the first cell. In worlds that finish, a space X turns into Y at the rate gM(X,Y)Ψ(Y)/Ψ(X). By the equation these rates add up to S(X). So a stage lasts 1/S on average, and D is the sum of 1/S over the stages. The time spent as X is proportional to Ψ(X)², and M is symmetric. So every change happens as often as its reverse. Each writing changes S by +3, +1, −1 or −3.

**One writing.** In a stage of S walls, a writing gains at most b/S on average. Since eˣ ≤ 1 + x + x² for |x| ≤ 1, for 0 < θ ≤ 1/3 the average of exp(θ × change) is at most exp(θb/S + 9θ²).

**Many writings.** So exp(θ(S − 5) − θbD − 9θ²n) does not grow on average, where n counts writings and D runs up to that stage. The chance that S − 5 − bD ever reaches m within N writings is then at most exp(−θm + 9θ²N). With θ = m/(18N) that is exp(−m²/(36N)). Put m = K√N.

**Finished worlds of N cells.** Take g below its threshold by a factor 1 − 1/N. At this g the sum over all finished worlds is at most N/5, because S − gM is at least S/N. So worlds of N cells make up at least 5/(4N) × exp(−c N^s) of the whole, for N of 2 or more. Among them the chance above is at most exp(−K²/36) divided by that share. It vanishes if K² is a little above 36(c N^s + log N).

**The end.** N writings take D ≥ N/(largest S). So D(5 + bD + K√N) ≥ N. If bD is the largest term, D is at least of order N^(1/2). If K√N is, D is at least of order N^((1−s)/2). ∎

**What it does not say.** That b stays bounded, or that s = 0, for the repaired rule. Neither has been shown.

The argument uses the fair lottery and steps of at most 3, and nothing about what may be rewritten. For the old wording the bound N/5 on the sum would have to be checked.
