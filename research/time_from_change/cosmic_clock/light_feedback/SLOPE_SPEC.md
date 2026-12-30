# Follow-up to the fixed-scale check

30 December 2026 • The primary [test](TEST_SPEC.md) deliberately gave no new spectral index. The strong acoustic amplification in [feedback.json](feedback.json) raises a more specific question. Does the *slope estimator* itself select a history of how modes are prepared? This is a sensitivity diagnostic after seeing the amplification. Neither start is inferred from a microscopic model.

Keep the physical scales of the compensated feedback row at K_i=40. Evaluate the same two sides ln(k/k*)=±1 as bath.py, with no amplitude refit, computing each actual crossing and measuring 4.5 e-folds thereafter. Compare

1. **Equal ratio.** Initialize each mode ln(40) e-folds before its own crossing, as in the builder's program.
2. **Common slice.** Initialize the entire field at the single time ln(40) e-folds before the pivot crossing. Retain precisely the same transfer and noise equations and the same pivot. The two side modes now start between ratios of about 15 and 109.
3. **Same physical state.** For each side propagate both its state covariance and accumulated noise from the earlier start to the later one. Include only the remaining noise afterwards. Require the stitched power to reproduce the earlier-start power to relative 10⁻⁴. This isolates a preparation change from a change of numerical integration boundaries.

Compare P*, P±, the finite-difference slope 1+ln(P+/P−)/2, and its noise-only and local-initialization variants. Require the same-ratio slope to match the archived 0.923676 to within 0.002, the pivot powers to agree to relative 10⁻⁴, and changes under numerical tightening to be below 10⁻⁴ in relative powers. Use 0.003 as a descriptive scale to flag sensitivity of the two-sample slope. Only the two point quotient is tested. No proposed sky spectral index for a burst started at a finite common time.
