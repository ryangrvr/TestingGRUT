# GRUT stationary formation, causal access and historical repair

2 December 2026. This research packet extends the [frozen Research Edition 1.0](https://github.com/ryangrvr/TestingGRUT/blob/759b0d604430ddd08b52ed9b1239e3a993740d59/books/GRUT_WORKING_THEORY.md), Chapters 9–14 and 20–22. The scope is finite stationary Hamiltonian models, exact reductions, specified large-size limits, and adverse controls. The proofs and interpretation are in [RESULTS_AND_PROOFS.md](RESULTS_AND_PROOFS.md).

| Frozen specification | Replay and complete scalar output |
|---|---|
| [Assembly, probes and finite repair](TEST_SPEC.md) | [Assembly](assembly.py) and [results](ASSEMBLY_RESULTS.json); [repair](renewal.py) and [results](RENEWAL_RESULTS.json); [simultaneous model](combined.py) and [results](COMBINED_RESULTS.json) |
| [Branching and repair-triggered release](EXTENSION_SPEC.md) | [Branching](branching.py) and [results](BRANCHING_RESULTS.json); [release](release_signal.py) and [results](RELEASE_RESULTS.json) |
| [Physical readiness signal](COORDINATION_SPEC.md) | [Reduced dynamics](coordination.py) and [results](COORDINATION_RESULTS.json); [labelled representation](physical_oracle.py) and [results](ORACLE_RESULTS.json) |
| [Branching without physical arrival ranks](RANK_FREE_SPEC.md) | [Replay](rank_free.py) and [results](RANK_FREE_RESULTS.json) |
| [Competing phase rates and alternating coupling](RATE_SPEC.md) | [Replay](rate_sensitivity.py) and [results](RATE_RESULTS.json) |

## Replay

The builder used Linux, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, and one thread per numerical library. Install the packet's pinned [Python dependencies](requirements.txt) in an environment that can resolve the wheels. The full input is constructed explicitly in the source and specifications. No experimental files must be fetched. Run from this directory with a fresh output path.

~~~sh
sha256sum -c SHA256SUMS
python3 -B verify_replays.py --out /tmp/grut-stationary-fresh
~~~

Pass an unused path. The driver preserves fresh JSONs, stdout logs and REPLAY_CHECKS.json at that path. It checks every recursively located scalar and structure. On a different arithmetic platform the tolerance is \(10^{-10}\) absolute or \(10^{-9}\) relative; thresholds and exact integer/count decisions must agree. Extremely small analytical upper bounds come from the proofs and their parameters, and isolated floating-point tails should not be treated as independent resolution at that scale. The source embeds the seeds for sampling and the independent coherence control. No reported result uses a live network or an unseeded random experiment.

The primary spec was created as a GitHub commit object before its numerical evaluation: [745c939](https://github.com/ryangrvr/TestingGRUT/commit/745c939964d6b797871aefa27e1ac1a8a245f298). Subsequent specs were locally committed before their corresponding computations. Their SHA-256 hashes are in the packet manifest. The local specification commits (kept different from the remote archival pin) were 9e0ff30c2583d0d7b8d57502c0b1e5ac5213c5df, 345e4c17446158e1eaa79f022fdd67785f2f74d9, 7ea1738d0a66249f6a8f99600ec2d6140eee1e9d, and abc377d7b9c4e2bc87c4df79b293f5e7a6ba4da4. The archived report distinguishes predeclared numerical gates, derived results, diagnostic comparisons and scope limits. The independently coded labelled enumeration and separate numerical propagation paths are in-house cross-checks. The fresh builder replay matched every byte in all nine result JSON files. Its [check record](BUILDER_REPLAY_CHECKS.json) covers 1,890 scalar fields. External reproduction is pending.

The package uses the repository's license. The report credits the established methods used and attributes no novelty to them.
