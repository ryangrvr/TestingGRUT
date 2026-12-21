# First return on the next clock class

Follow-up diagnostic, 21 December 2026. We have seen the six-size service results and the resolved first events to time 24 on the fastest hands ($a=5$). The long runs include later hands in aggregate. No per-pilot result for $a=8$ has been scored. Freeze the following limited transfer test on **both** charts before extending the event logger.

Use the same twelve-state, $s=8192$ spin blocks for both clocks. Take the lowest eigenvalue of the projected $K+wB$ divided by $2s$, relative to its value at $w=1/8$, as $U(x)$. Denote $u=U(0)$ and the extra time per ramp in hand periods by

$$
d=\frac14\int_0^1\frac{dx}{\sqrt{1/16+x/2-U(x)}}-\frac12.
$$

Use the stored zero-field departure phase $\phi$ in periods relative to the upper opening. Wrap phases into $[-1/2,1/2)$, with open half-width $1/36$. No fitted delays. For a three-leg line, predict a rejected upper return in either of the following cases.

1. The first lower arrival $\phi+d$ is outside the aperture. Reflect and test the upper arrival at $\phi+2d$ for rejection.
2. Otherwise, add $1/(18\sqrt{1-16u})$ repeatedly to the lower arrival, stopping at the first open aperture after at least one complete lower flight. Test that phase plus $d$ against the upper aperture.

The primary score is the confusion matrix for **three-leg** $a=8$ pilots with the live weak latch at 128 steps, through time 60. Require both precision and recall at least 80% on each chart and a resolved first upper encounter for every eligible pilot. Retain all five-leg results separately. The latter can lack the square witness assumed by the rule. Also test a conditional forecast replacing the calculated lower release by its logged phase when a lower release occurs, while keeping the lower-flight assumption for the unconditional score. Compare the classifications to 64 steps and to the 128-step latch-off arm. Keep $a=5$ as the development sample. This diagnostic concerns the first missed contact. It does not predict long-time trip counts or validate independent growth histories.
