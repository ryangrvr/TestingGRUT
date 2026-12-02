# GRUT Research Edition 1.0 · Reproduction evidence

The frozen manuscript is TestingGRUT commit 759b0d604430ddd08b52ed9b1239e3a993740d59. These files are the selected evidence for the central results. The repositories remain the source index for wider research. The two license notices at the tops of their archived directories come from the corresponding repositories. The release's claim map uses paths relative to this directory.

| Scope | Repository pin |
|---|---|
| TestingGRUT S2, developmental D and I packets, F-series, CP-12, Candidate 1 and C1–C4 | 54ef3edfc186dcaa86307e3b91fd59220e302a0d |
| Original V1–V4 exchange and register ZIP files, new builder logs | 98614c171c78103b686e2e3558f8dcb0c2d6664c |
| V5, adaptive parity and population audit, first differentiation and readout experiment | d155fc4bc2a76a804f4ba644b47718ae846ef789 |
| Research Edition 1.0 label, formation, readout and mediator tests | 98614c171c78103b686e2e3558f8dcb0c2d6664c |
| GRUT-RAI acquired routing | 5ae95e060b48bf508aa65cdf11121cadfaa630d5 |
| GRUT-RAI constituent, capacity, establishment, graph and renewal work | f3f506c742958029deb73ef833cee569d27b1860 |

## Commands

First run the directory manifest with `sha256sum -c SHA256SUMS`. For the new replays use a scratch output directory. The builder used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0, SymPy 1.14.0 and Node.js 24.22.3 on Linux. Use `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Use the packet's original dependency and tolerance requirements if they are stricter. C1 uses a C++17 compiler and OpenMP. The C2 certificate requires the documented extended binary precision. Machine-readable versions are in ENVIRONMENT.json.

| Replay | Run from the named directory |
|---|---|
| V1–V4 | TestingGRUT/research/reality_framework/grut_developmental_spin_archive_20261201/README.md lists the nested originals and entry points. Unpack each separately before running. |
| V5 and adaptive parity | In grut_developmental_parity_replays_20261201, run the three JS programs with Node. Compare each program's standard output to its same-name JSON file. |
| First differentiation/readout | In grut_u1_differentiation_first_20261201, use python3 -B replay.py and compare with RESULTS.json. |
| Gauge, formation, readout and mediators | In grut_edition1_controls_20261201, run python3 -B relational_replay.py and python3 -B physical_replay.py. Compare with RELATIONAL_RESULTS.json and PHYSICAL_RESULTS.json. |
| GRUT-RAI U₁ controls | From GRUT-RAI, use the commands in each program packet's README. The rational verifier for the staged contact also imports earlier replay modules from this same archive. |
| Candidate 1 C1–C4 | From each packet run the commands in REPRODUCTION.md. The full C1 run and cross-packet C2–C4 checks use the preserved sibling inputs. Generate outputs at fresh paths. |
| D7 and I3 | Use the D7 README and I3 REPRODUCTION.md from those packet directories. These include their comparison commands. |
| Other evidence | S2 and S1 REPRODUCTION_INDEX.md identify the required protocols, source pins, expected output and older source routes. |

## Builder reruns for the Research Edition

The raw outputs in builder-reruns are separate from the archived originals. Three Node records are byte-identical to the originals. The finite U₁ graph and development replays ran using the published scripts. D7's physical comparison covered 800 archived values. Both I3 calculations matched the 2,624-value check within its frozen tolerance. The full C1 replay reproduced the two energetic channel values and allowances and completed all 1,932 Jost points and 34 radial batches. C2, C3 and C4 reproduce their published JSON byte for byte. The production log records the actual inputs and time taken.

During assembly of this archive, trial invocations exposed omitted sibling files for C1 and C3. The final archive includes the missing profile, pole input, energy result and closure-fork result at their fixed source revision. The final passing runs were made inside this extracted evidence tree. This is a corrected archive dependency set. The scientific protocols and original result files were used byte-for-byte.

The reported benchmarks are finite. Independent reproduction remains pending for the new results. The full scientific scope and archived counterexamples are recorded in the manuscript and each packet.
