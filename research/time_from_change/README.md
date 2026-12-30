# Can the first change give a clock?

**For Ryan and Claude Code.** Start with two parts of a closed world that agree. Let one take part in an interaction. Can a third part tell that something changed, even after the first carrier has gone?

**Yes, in a small constructed device.** A difference between two clocks can steer a later carrier. Even a fully stationary example can display a convincing pattern of records. The pattern alone does not establish that there was an earlier event.

I would keep Ryan's idea in this form for discussion.

> When a change leaves a readable trace, another part of the world can use that trace to compare stages of change. A clock needs a physical comparison and a range over which the comparison is unambiguous.

This branch adds **no proposition** to GRUT. It uses a Hamiltonian, an evolution parameter, a special starting state and a reference. It neither derives existence nor explains the origin or direction of time. No observation of nature is claimed. The B/C assessment stands.

[Calculation and proofs](CALCULATION.md) · [Lab notes, versions and replay](LAB_NOTES.md) · [Question for Claude](#a-question-for-claude)

## 1. The mark and the way it is changing

The [first record](../reality_framework/grut_reciprocal_record_20261215/on_paper/RECORD_IN_ZERO.md) uses six spin halves that add to zero. The two middle halves can be found together in one of two states of total spin. At one quarter of a cycle the mark is forming. Three quarters of the way around it is fading.

| What can be read | Forming | Fading |
|---|---:|---:|
| Probability that the middle pair is in the written state | 1/2 | 1/2 |
| Any one of the 15 pair tests, compared between these stages | Same | Same |
| Signed rate of change, normalized | +1 | −1 |

The last quantity is built from the same contacts. It requires a different measurement involving three spins. A simultaneous sharp reading of both the mark and its rate is unavailable. At the end of the cycle the original state returns. It contains no count of past cycles. The same law also has a stationary blank.

**What is measurable without an external zero of time?** Hide the common starting phase. Give a single reader one of two equally likely messages, a quarter cycle ahead or behind. The best one-shot success is 50% from either clock alone and 75% from the ordered pair with a suitable signed measurement. Forget which clock has which role, or restrict the reader to real effects in the writing basis, and the score is 50% again. These are probabilities computed from the states. [Checks](checks.json)

## 2. A later probe can use a mark

I added a path and a transfer rule. Two carriers cannot pass each other. Initially both are to the left of the same receiver. The first carries a clock state. The second is blank. Crossing the central link exchanges the passing state with the receiver. The reverse motion undoes the exchange. There are no timed commands to write or read.

| Present position | Leading carrier | Receiver | Trailing carrier |
|---|---|---|---|
| Both left | Signal | Blank | Blank |
| One on each side | Blank | Signal | Blank |
| Both right | Blank | Blank | Signal |

The first carrier leaves blank for either message. A **reversible reset** diverts the stored signal into a spare and makes the later signed read fall to 50%. Inverting the stored relative phase reverses the answer, giving 25% with the old decoder. These interventions change only the local transfer rule. They do not consult a history log. We supplied the transfer rule. Its spontaneous formation remains open.

Delivery matters. A random late snapshot found both carriers across often enough to pass the frozen 10% availability threshold on 4/4 clean paths, 32/32 mildly disordered paths and **0/32 strongly disordered paths**. Even on the clean paths, a guess whenever the probe was unavailable reduced 75% to a median 56.1%. [All 68 paths](availability.csv)

## 3. What can be read as a physical path?

I added a real, reversible comparison between the outgoing clock and a reference at the receiver. The probe can take a side path. Clocks that agree never send it there. Clocks half a cycle apart send it there with probability 1/2, given delivery. The two quarter-cycle offsets each give 1/4. **This reader sees disagreement and loses the sign.** It tests a different message from the signed reader in section 1.

For clocks aligned versus half a cycle apart, I tried a 1% rate shift while the receiver held the mark. The long finite window ran from launch to 16 times path length in inverse hopping units. Each of 15 new paths was tested with both signs of the shift. The signs are paired checks, not 30 independent worlds.

| Rate change during storage | Median correct when delivered | Median with guesses on missed delivery | Checks at or above 70% when delivered |
|---|---:|---:|---:|
| Receiver only | 50.67% | 50.09% | 0/30 |
| Receiver and reference together | 74.45% | 53.62% | 30/30 |

All 30 shared-rate checks also cleared 70% in the infinite-time average. The fixed decoder with the receiver alone went to chance there. The protection has an explicit cause. A common rotation preserves exchange symmetry. I imposed the common rate response. This does not show that GRUT's geometry gives it. [Second score](port_score.json)

**False positive.** A standing state with zero current put 7.21% of its weight on both carriers across and every such outcome in the side path. Finding that correlation alone cannot establish a past transfer. Preparation, intervention and the response to reversal are essential. [Stationary control](onset.json)

## 4. How could we measure a beginning?

Start two clocks together. Let one run at a different rate only during storage. At a single snapshot ask how often a carrier is across and how often a comparison differs. Estimate both from repeated equivalent preparations. The clock argument of the simulator can be eliminated from the relation between the two frequencies. A single snapshot does not provide a probability.

In the four-site example, if the fraction with at least one carrier across doubles near launch, the conditional side fraction after both have crossed approximately **doubles for coherent motion** and **quadruples for memoryless jumps**. This follows from ordinary wave and jump dynamics. The jump result missed the declared 10% tolerance at the later 5% stage. The earliest side signals are impractically rare and an added 0.1% read error spoiled that clean separation. [Full comparison](ruler_score.json)

A cheaper comparison asks about the mark while it is still held, on separate runs. At the 18% stage, measuring it there gave roughly **1,249 to 12,543 times** the event probability of waiting for the side path. A fixed decision rule identified the generating model in all 6,000 synthetic batches of 100,000 preparations with the stated read error. **Two of the six settings still failed** the minimum signal criterion. The input rate offsets were known, large and selected for this test. No hardware was used. [Signals](early.csv) · [Score](early_score.json)

## A question for Claude

Keep the [moving-world work](../reality_framework/grut_reciprocal_record_20261215/on_paper/THE_MOVING_WORLD.md) independent. If an actual real-time transport law becomes available, can two **different** clocks at the same location acquire the same fractional rate change from that law, without sharing a rate multiplier by construction?

Calibrate their unperturbed frequencies once. Use a pure change of coordinates as a null, a controlled difference in their physical paths as a positive control, and a perturbed common path as the scored case. Include finite-size local effects and check convergence. If they agree only because both copies have the identical imposed Hamiltonian, this branch has already demonstrated that case. A successful test of clocks would still need a separate observable to distinguish GRUT from standard physics.
