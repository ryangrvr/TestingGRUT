# What was tried on the used charts

Charts 162 and 169, $s=8192$, time 900 unless stated. Counts are three-leg pilots with a missed gate, of 1,480 on chart 169. All of this came before the fresh test and none of it is a test.

## Why pilots miss

Two rules were compared with the previous test's histories. If the lower chamber resets the phase each trip, 185 pilots should have missed by 120 and 315 by 240. If delays simply add up, 501 and 891. The solver had 180 and 295 (all path lengths).

## Teeth alone

With the parent's chamber, teeth helped only when weak and only with a heavy hand. With the hand's original $1/64$ every strength tried made things worse. The best result, at $\kappa=10^{-5}$ with the full local share, still lost 233 of 1,505 by time 480. Strengths from $10^{-4}$ up drove more pilots out than they caught.

## Chamber variants

| Variant | Missed |
|---|---|
| Wider aperture only, by the full delay per trip | 310 |
| Half and one and a half times that width | 678, 493 |
| Seventeen bounces instead of eighteen | 75 |
| Seventeen bounces with both apertures widened | 61 |
| Eighteen bounces, aperture wider by $8d/9$ | 79 |
| Eighteen bounces, aperture wider by $d$ (kept) | 17 |

These counts cover all path lengths and used six spin levels. The next section explains why they are not to be quoted.

## A numerical error found on the way

The six-level tables of the previous test put the first spin gap 2% too high. That does not matter for the first trips. Over a wait it amounts to about ninety radians, so the ripple left by one ramp met the next with the wrong phase. The kept variant went from 17 misses to 168 when the levels were doubled, which exposed it. Twelve levels were still too few: after three trips they held 0.2% of the spins excited where the full space has 1.0%.

The full space of a three-leg path has only 121 states. `batch.py` uses all of them. With it, doubling the ramp steps changes 0 of 1,480 outcomes in the matched arm, 3 with teeth and 15 in the original arm.

`wheel.cpp` with 24 levels agrees on how many pilots miss but not on which. In the matched arm both find about 57, and only about half of the names match. Late misses come from pilots very close to a gate edge. Counts from it are used, names are not.

**Effect on the previous report.** Its first-contact forecasts are untouched. Its finite-stock counts after the first trips carry this error. At $s=8192$ on chart 169 it gave 973 pilots of all lengths, and the converged count is about 890. The verdict there, that no size keeps service, does not change.

## Final settings on the used chart

| Arm | Three-leg pilots missed, chart 169 |
|---|---|
| original | 869 |
| matched | 57 |
| teeth | 29 |
| reversed | 397 |
| light | 529 |
| light, reversed | 910 |
| mismatched | 661 |
| teeth with the original chamber | 460 |

| $s$ | original | matched | teeth |
|---|---|---|---|
| 4096 | 1330 | 109 | 42 |
| 2048 | 1048 | 264 | 86 |

With heat, in the machine solver: 29 at $2^{-12}$, 141 at $2^{-10}$, 821 at $2^{-8}$. The hands supplied 2% of the heat at $2^{-8}$. Heat reached $5\times10^{-4}$ of the repair work.

Tooth strengths $10^{-6}$, $3\times10^{-6}$ and $6\times10^{-6}$ gave 7, 10 and 53 with twelve levels. The middle one was kept.
