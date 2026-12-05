# Mediator calibration and encounter-host scope

## Finite-shot phase estimate

The existing additive-linear oscillator test has an open phase of 0.455 rad and a bare closed-loop budget of 0.2275 rad. The open trajectory saturates the applicable corrected bound. For the closed qubit comparator, independent upward allowances of 5% on each coupling-uncertainty budget, residual limits of 2% of each nominal budget, and 0.030 rad on phase leave 0.075555 rad before other calibration and systematic allowances. This is the existing model feasibility margin. A geometric-displacement gate is an experimental precedent for preparing the additive linear arm. [Pinned mediator analysis](https://github.com/ryangrvr/TestingGRUT/blob/ee949af84826b5c25af34f2edd8a53b5311ce5/research/reality_framework/grut_mediator_gate_20261202/GATE_RESULTS.md) · [Leibfried et al.](https://doi.org/10.1038/nature01492)

To translate the phase allowance into an illustrative data requirement, take three complex coherences relative to the same unforced branch. Use six separate real and imaginary settings with independent dichotomic outcomes in \([-1,1]\) and equal shots \(n\) per setting. Assume a known lower bound \(v=0.90\) on the modulus of each true coherence and reliable phase unwrapping. A coordinate error at most \(a\) makes the complex error at most \(\sqrt2a\). A disk of that radius around a coherence of modulus at least \(v\) subtends angle at most \(\arcsin(\sqrt2a/v)\) on either side. The three phase errors add to at most 0.030 rad if

\[
a=v\sin(0.030/3)/\sqrt2.
\]

Hoeffding's bound for each sample mean and a union bound over the six settings give failure probability at most \(12\exp(-na^2/2)\). For simultaneous confidence of 99%, the resulting sufficient budget is **350,139 shots per setting**, or **2,100,834 shots per trajectory**. This conservatively covers phase sampling alone. Contrast calibration, bounds on conditional displacement, force uncertainties, drift, run-to-run correlations, state preparation/readout errors and explicit joint terms require separate controls. The estimate assumes calibrated dichotomic means and does not use data from an apparatus. Confidence for the other allowances has not been allocated. [Shot-budget calculation](MEDIATOR_SHOTS.json)

## Where the encounter network is supplied

R2 generates occupied accounting relationships from attachments inside a prepared encounter network. Its local operators, information-speed estimates and root's accountable component all refer to that network. The identity witness uses a supplied cycle and a prepared encoding. Neither test addresses formation of the network of possible microscopic encounters.

There is already a constraint on one simple extension. If one root can make \(M\) equal-amplitude, orthogonal attachment moves of strength \(g\) from the same configuration, the outgoing norm is \(\sqrt M |g|\). Uniform bounded local strength on that preparation therefore requires controlling the number of simultaneously distinguishable moves, weighting their amplitudes, or adding physical restrictions on when they are available. This follows from orthogonality and does not specify a spatial dimension. A test of host formation still needs a dimension and volume-growth comparison alongside the full-generator response of independent internal probes and collective exterior receivers. Virtual transitions must remain in that comparison. [R2 encounter assumptions and locality analysis](https://github.com/ryangrvr/TestingGRUT/blob/3fe0aec4c457d72b89bfc41b3672cfa789c0a486/research/reality_framework/grut_distributed_readiness_20261203/RESULTS_AND_PROOFS.md)
