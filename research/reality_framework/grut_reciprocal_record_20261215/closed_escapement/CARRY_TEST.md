# Does the rebuilt clock carry a distant signal?

22 December 2026. Written and pushed before any signal was computed on charts 170, 172, 173 and 175. [TEST.md](TEST.md) left this out, and its files are unchanged.

## Baselines

Two different numbers have been quoted for the change at distant receivers. The 0.203% to 0.210% in the working theory belongs to an earlier device with prepared phases and no finite spins. With finite spins the [previous test](../autonomous_conversion/scores.json) found 0.33% to 1.19% at $s=8192$, which failed its 0.1% limit. The question here is whether the new chamber and hands repair that.

## Method

The drive, launch, readout and visible forces are the parent's. [carry.cpp](carry.cpp) sends the pulse through a core whose paths carry their own spins at $s=8192$ in 24 levels, with the pulse acting back on every pilot. The comparison is the same device with ideal springs in place of spins and every pilot on time. The change is the norm of the difference over the norm of the reading, across twelve readings at all sites four or more links from the center. The pulse lasts 5 or 10 time units and is launched at 0 or 849. For the late launch the clock runs from 0, so earlier misses and ripples are kept.

Arms are original, matched and teeth, as in TEST.md. A path is late if its pilot missed any gate before the last reading.

## What the used charts showed

Charts 162 and 169 were used to write this test.

| Launch | Original | Matched | Teeth |
|---|---|---|---|
| 0 | 0.34% to 1.17% | 0.013% to 1.16% | 0.013% to 1.16% |
| 849 | 0.99% to 2.02% | 0.86% to 1.93% | 0.44% to 0.93% |

Almost all of the change was in the readings at the two ends of late paths. On chart 169 at launch 0, three late pilots of 1,505 made 99.6% of it. The largest core error with teeth was 8.8%, close to its limit.

## Gates

| Gate | Condition | Expected |
|---|---|---|
| strict signal | teeth, change below 0.1% on every chart, launch and pulse | **fail** |
| core | teeth, every core reading within 10% of the stationary prediction | pass, narrowly |
| late clock improved | at launch 849, root mean square change over the eight cases with teeth at most 0.75 of the original | pass |
| damage stays local | teeth, at each launch, at least 85% of the summed squared relative change is at the ends of late paths | pass |
| away from late ends | teeth, change below 0.4% on every case once those ends are left out | pass |
| step | teeth, chart 170, launch 0, doubling the steps changes the reading by less than 1% | pass |
| ledger | energy closes to $10^{-3}$ in every run | pass |

No arm is retuned on these charts. A strict failure is reported as a failure even if every other gate passes.
