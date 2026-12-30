# What can a world tell from one snapshot?

[Time from change](README.md) · [Calculation](audit_clocks.py) · [Full output](audit_clocks.txt) · [Moving-world comment](https://github.com/ryangrvr/TestingGRUT/issues/36#issuecomment-8209041690)

Ryan asked what survives when the simulation logs disappear. This follow-up checks two interpretations of elapsed time. The first concerns an actual stochastic change in the six-site ring. The second concerns a step in an algorithm for sampling possible geometries. They count different things.

**Most useful result.** Even at equilibrium, a snapshot of the ring without names, colors or a timestamp identifies the last change with probability **26/35 = 74.29%**. The best guess without seeing the ring gets **62/105 = 59.05%**. The same snapshot predicts the next change equally well. This establishes a short-lived statistical trace. It supplies no preferred direction of time.

## 1. A calculation with all the logs deleted

I used the law in [YESTERDAY.md](https://github.com/ryangrvr/TestingGRUT/blob/080fa4120b6f3f2018f17c87fb198fe826bdee6a/grut_rai_fresh/YESTERDAY.md) and its [program](https://github.com/ryangrvr/TestingGRUT/blob/080fa4120b6f3f2018f17c87fb198fe826bdee6a/grut_rai_fresh/tried/yesterday.py). Start with one mark, equally likely to have either color. A filled site copies itself to a blank neighbour or clears an identical neighbour. Each directed contact acts at unit rate. A blank source does nothing.

No second color can appear and the last mark survives. Discard the conserved color. There are 63 nonempty binary patterns. All allowed transitions and their reverses have equal rates. The patterns communicate, so the settled distribution within this sector is uniform. Removing rotations and reflections gives 12 distinct shapes. Keep the multiplicity of each shape.

Sample at an arbitrary time in the stationary process. Let k be the number of marked sites and e the number of undirected edges joining two marks. The total rate of actual changes is 2k. Of these, 2e directed contacts can clear a neighbour. Time reversal converts a clear into a write. Thus

    Pr(last change was a write | shape) = e/k
    Pr(next change is a clear | shape) = e/k.

For example, if the marks and blanks alternate, a write could never have produced the snapshot. Every write leaves two marks next to each other. The last change had to be an erasure, and the next one must be a write. With three consecutive marks the probabilities above are both 2/3.

| What the reader gets | Best chance of identifying the last change |
|---|---:|
| Prior alone, always guess clear | 62/105 = 59.05% |
| Number marked | 32/45 = 71.11% |
| Shape, using only k and e | 26/35 = 74.29% |
| All labeled sites | 26/35 = 74.29% |

The prior for a write is the average of e/k, or 43/105. The optimum averages max(e/k, 1−e/k) over the 63 states. The code checks these fractions by exact enumeration and separately from the stationary transition rates. No one supplied the time of the last jump. Even the time since the last change has a conditional distribution. Its survival probability at duration t is exp(−2kt), exactly the same as the wait to the next change. The units come from the contact rate. One snapshot cannot reveal the actual duration.

**How quickly is it lost?** A different protocol picks a typical actual change in stationary traffic and looks after a specified lag. Writes and erasures then have equal prior probabilities. States at change times have different sampling weights from states at random times. The optimal shape reader scores 71.875% immediately, 52.090% after one rate unit and 50.557% after three. The mirror question about a change that far ahead gives exactly the same scores with the decision reversed. This is a weak trace at one unit. These are information bounds for a reader that can see the whole shape. No internal device that implements the decision was built.

## 2. The 1.42 bits

The young-world calculation at day two reproduces the auditor's conditional entropies. Compare how much uncertainty there was *before* seeing today with how much remains afterward. Removing the color subtracts one bit from prior entropies and mutual information, leaving conditional entropies unchanged.

| Named states, color removed | Yesterday | Tomorrow |
|---|---:|---:|
| Uncertainty before seeing today | 4.277499 | 5.814048 |
| Uncertainty after seeing today | 3.759035 | 5.180261 |
| Information gained from seeing today | **0.518464** | **0.633787** |

Yesterday is easier to guess because the start was highly restricted. The gain from seeing today favors tomorrow by 0.115322 bits. The same sign holds using only shapes, with a smaller difference of 0.058037 bits. This sign can change at later ages.

For yesterday Y, today T and tomorrow F, the difference in remaining uncertainty is

    H(F|T) − H(Y|T) = H(F) − H(Y) + I(Y;T) − I(F;T)
                    = 1.536549 − 0.115322 ≈ 1.421227 bits.

For the entire state of any stationary process, H(Y,T) = H(T,F) by time translation. Subtract H(T) from each side. The two conditional entropies must agree even without reversibility. In this particular settled ring, both mutual informations are 0.502530 bits after removing color, or 0.207246 using shape alone. This score cannot identify an arrow in a stationary process. It allows information in both directions.

## 3. Which event did a receiver record?

Two implementations show why this question needs a physical definition of the source. Consider twice as many proposed contact attempts. At each one draw a fresh fair bit independent of the past. A blank source still does nothing. With an occupied source, use one of two devices.

| Device | Bit 0 | Bit 1 |
|---|---|---|
| Toggle | Leave target alone | Flip target |
| Assign | Clear target | Fill target |

After averaging over the bit, both make the target change with probability one half. Both reproduce every entry of the original generator and give identical probability laws for the observed ring trajectories. The code checks the two matrices directly. For a specific attempt at equilibrium, hide the source, contact, bit and whether anything happened. Read only the ring shape.

- For Toggle, each bit selects a permutation of the state space for each directed contact. Both preserve the uniform distribution. Success is 50% at every lag.
- For Assign, the two conditional distributions differ. With u=2e and v=2k−2e the state probabilities given the bit are [1 ± (u−v)/12]/63. The pooled distribution is uniform. With equal priors optimal success is 1/2 plus one quarter of the sum of the absolute differences. That is **11/18 = 61.11%** immediately and **51.06%** one rate unit later. A fresh future bit gives 50% by independence.

The two bits have different physical meanings. They are auxiliary inputs in this calculation. Neither is inferred to be an actual degree of freedom of GRUT. The ring's state law alone cannot select such a meaning. The distinction matters if the intended claim is causal memory of a fresh input. The direction was supplied by specifying an independent input and a later read. No fresh bit was needed for the last-change calculation in section 1.

For a moving world, use alternatives defined relative to something physical, for instance aligned with a second object versus transverse to it. If two unlabeled histories differ only by an overall rotation, every rotation-invariant reader ties. Compare a chosen event to a natural reversed event and also to an independent future input. They test separate questions. Match conserved quantities, include an untouched receiver, and divert the signal as a causal control. Keep elapsed age and event identity as separate scores.

## 4. The other clock belongs to the sampler

The [moving-world design audit](https://github.com/ryangrvr/TestingGRUT/blob/080fa4120b6f3f2018f17c87fb198fe826bdee6a/research/overlooked_audit_20261230/AUDIT_MOVING_WORLD.md) anticipated finite-size problems. [The builder's page](https://github.com/ryangrvr/TestingGRUT/blob/7461f7fd151a11d8948452b59172afe147e27dd7/research/reality_framework/grut_reciprocal_record_20261215/on_paper/THE_MOVING_WORLD.md) reports 11 dropped flat grids and leaves test A without a verdict. Those issues are separate from the displacement test in sections 9–10. I used its [update loop](https://github.com/ryangrvr/TestingGRUT/blob/7461f7fd151a11d8948452b59172afe147e27dd7/research/reality_framework/grut_reciprocal_record_20261215/on_paper/own_ripples_freeze.py#L15-L27) and [recorded step widths](https://github.com/ryangrvr/TestingGRUT/blob/7461f7fd151a11d8948452b59172afe147e27dd7/research/reality_framework/grut_reciprocal_record_20261215/on_paper/own_ripples_freeze_runs.json). I did not rerun the expensive geometry jobs.

Consider a uniform box with zero weight in the cost function, independent single-vertex Gaussian proposals of width d and every proposal accepted. Hold the width fixed over measurement. A tagged coordinate receives a centered displacement with coefficient 1−1/N when chosen, −1/N otherwise. Thus each of the N attempts in a sweep multiplies the expected phase by

    z = 2π²d²
    c = [exp(−z(1−1/N)²) + (N−1) exp(−z/N²)]/N.

The saved reference is at sweep 30. The score averages c^(N s) at s = 16 through 30. For a synthetic independent acceptance probability a replace c by 1−a+ac. To compute the standard deviation, expand each cosine product into half the sum of cosines of the sum and difference. The code averages their exact factors over the shared steps and the single factor over the remaining steps.

| Width | Uniform control | Mean score | Standard deviation |
|---:|---|---:|---:|
| 0.5 | Accept all | ≈0 | 0.03300 |
| 0.0235298 | Accept all | **0.79564** | 0.03553 |
| 0.0235298 | Independently accept 1/12 | 0.98107 | 0.00565 |
| 0.0235298 | Independently accept 5/192 | 0.99404 | 0.00278 |

At the small width even the fully accepted free walk exceeds 0.5 with probability at least 98.57% by the one-sided variance bound. The two gravity-only scores were 0.98171 and 0.99957. The last two control rows use observed acceptance fractions as illustrations. Real acceptance is state dependent. These controls do not explain away the cause of the low acceptance or prove fluidity.

The width is adapted during warm-up in the original experiment. This follow-up asks what its final value allows a free walker to do within the same observation window. The original threshold detects slow motion in that algorithm. A more direct test would measure the equilibrium response to strain across sizes with different samplers for the same distribution. A real-time mobility claim needs a physical evolution rule. The separate neighbour-overlap test uses a different statistic.

## Replay and status

These are follow-up calculations after the published scores, without preregistration. Run `python3 audit_clocks.py` with NumPy and SciPy. It uses a 63-state matrix exponential, finite sums, and rational checks. My first check used a separate sum over Poisson-distributed contact attempts. It agrees with the matrix exponential for the entropies and change-time scores above. The uniform-walk moment calculation was also checked against 4,096 free walks as reported on the issue. The saved script computes the moments directly, so it needs no random draws. No claim about expansion, observed matter or a new fundamental law follows. B/C unchanged.
