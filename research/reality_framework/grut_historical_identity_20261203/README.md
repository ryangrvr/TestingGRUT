# GRUT follow-up · R2 timing and recoverable historical identity

3 December 2026. This packet follows the published R2 checkpoint `df36bea2868b47962137f7466e3d9bfbec04a4ff`. The distinct R2 archival manuscript closes at that checkpoint. The editable living manuscript included with this follow-up records the subsequent analyses. The program's foundational verdict remains **B/C**.

| Track | Result | Open question |
|---|---|---|
| [R2 timing](R2_TIMING.md) | Same Hamiltonians. A later observed window passes the 10% actuation check on all six tested finite carrier hosts with at least four sites. The registered window remains a failure. The original separate-work arms do not pass the extended-window check. | High terminal delivery across growing branching families and identification of a mechanism that produces it. |
| [Historical identity](IDENTITY_AND_REPAIR.md) | One bounded local law recovers an unknown encoded qubit after one unknown bit flip while recording the fault's location. The repaired configuration can exchange amplitude with damaged states inside the same invariant logical sector. | A joint test with R2 commitment, active revocation and an audit refresh route. Robustness to other faults and a paid rate of repeated service. |
| [Mediator calibration and encounter support](MEDIATOR_AND_HOST.md) | The independent mediator branch retains the open-trajectory correction and adds a finite-shot estimate. The encounter host remains supplied in both model families. | Apparatus calibration and a common construction that generates a spatially useful encounter structure. |

The strongest new distinction concerns audit capacity. A closed unitary cannot restore multiple orthogonal fault alternatives to the same pure physical state and leave their distinguishing information nowhere. A distributed audit can meet that constraint and preserve logical coherence when its outcome depends on the fault alone. The identity model supplies the repetition encoding, blank audit, ideal resonant exchange rates and an input fault family. Its demonstrated operation is a single service with a local readout. Independent reproduction is pending.

## Replay

[Follow-up protocol](TEST_SPEC.md) was committed locally before results at `7462b3fe038c7b1879bfd36224778818c9890e44`. The original R2 protocols and source are included unchanged. From this directory use Python 3.12.16 and the recorded [requirements](requirements.txt). The full spectral replay includes the original ladder's 7,942-state matrix and can take several minutes.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
replay_dir=$(mktemp -d)
python3 -B r2_spectrum.py --output "$replay_dir/R2_SPECTRUM.json"
python3 -B validate_timing.py --data "$replay_dir/R2_SPECTRUM.json" --output "$replay_dir/TIMING_CROSSCHECK.json"
python3 -B identity.py --output "$replay_dir/IDENTITY.json"
python3 -B mediator_shots.py --output "$replay_dir/MEDIATOR_SHOTS.json"
cmp R2_SPECTRUM.json "$replay_dir/R2_SPECTRUM.json"
cmp TIMING_CROSSCHECK.json "$replay_dir/TIMING_CROSSCHECK.json"
cmp IDENTITY.json "$replay_dir/IDENTITY.json"
cmp MEDIATOR_SHOTS.json "$replay_dir/MEDIATOR_SHOTS.json"
~~~

In a different arithmetic environment, compare the replay assertions, reported probabilities and exact rational fields. Eigenvalues, tiny weights and SVD results may differ in floating-point bytes. The threshold checks and exact results explain the scientific comparison. [Pinned R2 evidence](https://github.com/ryangrvr/TestingGRUT/tree/3fe0aec4c457d72b89bfc41b3672cfa789c0a486/research/reality_framework/grut_distributed_readiness_20261203)
