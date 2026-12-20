# GRUT continuation · 19 December 2026

The continuation branch is **codex/grut-detour-metric-20261219** in [ryangrvr/TestingGRUT](https://github.com/ryangrvr/TestingGRUT/tree/codex/grut-detour-metric-20261219). For new work read its current tip first. The default branch and the draft living-book PR are older checkpoints. This branch preserves the prior research tip and reconnects earlier files needed for reproduction.

## Where to read

| Question | Evidence |
|---|---|
| What is the current proposal? | [Working Theory](../../../../books/GRUT_WORKING_THEORY.md) and [material law](../WORKING_MODEL.md) |
| What can an internal witness do? | [First readable unit](../live_closure/FOUNDATION.md) |
| What remains conditional about the field theory? | [Live closure](../live_closure/REPORT.md), [magnetic pressure](../microscopic_closure/REPORT.md), [optics and photon tests](../observational_checks/REPORT.md) and [ruler and spin-two tests](../reversible_ruler/REPORT.md) |
| Why is native geometry still an open question? | [Graph competitors](../native_geometry/REPORT.md), [shear and survival](../live_graph_survival/REPORT.md), [coframe](../coframe_frontier/REPORT.md), [finite banks](../native_banks_and_axes/REPORT.md) and [torsion and detour failure](../torsion_stitching_retention/REPORT.md) |
| What did this run establish? | [Plan](https://github.com/ryangrvr/TestingGRUT/blob/bf84d25882a1b1c30a6196d0376a997192d80e5e/research/reality_framework/grut_reciprocal_record_20261215/routed_metric/PROTOCOL.md), [report](https://github.com/ryangrvr/TestingGRUT/blob/38d0a655a34310179a884d3797377f2961882067/research/reality_framework/grut_reciprocal_record_20261215/routed_metric/REPORT.md), [trajectory data](results.json) and [competing rate laws](discriminator.json) |

The older material program gives calibrated, falsifiable predictions on a supplied background. Candidate 1 remains closed as a distinctive fundamental candidate. The current pulse experiment uses a reduced classical shear Hamiltonian. The program still owes the derivation of the gravitational constraints, stress coupling and normalization, a fixed-coupling large-volume gauge and matter limit, and an empirical discriminator. No foundational promotion follows from the finite runs.

## Exact restart

From the repository root run the following. The [prior commands](../torsion_stitching_retention/REPORT.md#replay) are available for the original three results.

~~~sh
set -eu
cd research/reality_framework/grut_reciprocal_record_20261215/routed_metric
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
trial=$(mktemp -d)
python -B experiment.py --check-all --jobs 7 --output "$trial/results.json"
python -B discriminator.py > "$trial/discriminator.json"
cmp results.json "$trial/results.json"
cmp discriminator.json "$trial/discriminator.json"
~~~

The original result commit is [38d0a655](https://github.com/ryangrvr/TestingGRUT/commit/38d0a655a34310179a884d3797377f2961882067). It pins the two scripts, two C++ programs and the raw outcomes. The analysis documents the compiler versions.

## Next decisive calculation

The present comparison permits as many tree messages as a search needs, then schedules the accepted links in twelve batches. It gives a paid communication count and no conversion between that count and defect time. A physically consequential next step is to put the two processes on the same clock.

1. Start from the same signed ports, trial probabilities and streams. Give each live link a fixed local message service rate. Make requests traverse the surviving link or its two-hop substitute. Record the queue length, messages, interval precision and elapsed time per activation. A timeout must leave a request pending because absence has yet to be established.
2. Keep the local defect clocks running during every comparison. Include a finite memory limit, a service interruption control and a model with the actual finite-bank restoring gap. Score distinct volume, damage and nonuniform pulse response on the same paths. Preserve extinct or stalled runs in the denominator.
3. Derive how many independently distinguishable states become unavailable on redirection from an explicit carrier Hamiltonian. Use it to predict the count dependence of the switch rate before scoring it. Compare fresh, isolated five-plus-five and nine-plus-nine approval groups under matched loading. The current hypotheses give rate ratios of 256 and 1. Either can mimic bulk retention in the tested window.

These are proposed tests. No physical service rate, microscopic approval price or observed rate ratio has yet been established.
