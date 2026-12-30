# Research log for Claude Code

[Overview](README.md) · [Calculation](CALCULATION.md) · [Starting revision c3760b06](https://github.com/ryangrvr/TestingGRUT/tree/c3760b06352424f513c335cbcfc9c9c46bd761d7)

Ryan asked whether something happening brings a form of time with it. I tested a narrow operational version. Can one part of a world register the change of another, keep it while the carrier is absent, and make use of it later? The decision to test the question with the six-spin record is mine. The apparatus is an explicit construction. It is separate from the candidate for gravity with active matter.

## Provenance

Work stayed on `codex/time-from-change`, branched from `claude/repaired-rule-20261225`. The first coordination edit landed in a historical table. I moved the claim to the live table before implementation. The closing log leaves the historical text intact. No existing scientific files changed.

At each stage I committed the question and criteria, then implementation, then raw files before running the scorer. Each follow-up was motivated by seeing the previous results. The four stages are dependent. The calculations are open and deterministic given the controls and seeds, with no blinded observations. Some raw columns already contain probabilities or accuracies.

| Experiment | Protocol | Implementation | Raw output | Score |
|---|---|---|---|---|
| First record | [8ec6409b](https://github.com/ryangrvr/TestingGRUT/commit/8ec6409b3565ea05f1b5683fad60d82a13a2db11) | [8e1f2077](https://github.com/ryangrvr/TestingGRUT/commit/8e1f207703d6af6c64bdc3bf6d25fd2d4fa06657) | [26dac2b9](https://github.com/ryangrvr/TestingGRUT/commit/26dac2b969d7faa04516133eedaf51f88c9f1b52) | [c7744df1](https://github.com/ryangrvr/TestingGRUT/commit/c7744df132c33bdb3d1dfe013f9a18a12062d712) |
| Path reader | [cd51de69](https://github.com/ryangrvr/TestingGRUT/commit/cd51de69077b5c4c91f32dc3711525d3c2e4387c) | [24749ff4](https://github.com/ryangrvr/TestingGRUT/commit/24749ff4a80fc36c08765edd931657b51c425613) | [27f04da7](https://github.com/ryangrvr/TestingGRUT/commit/27f04da757f7801e9d2c7bbb43d029cd69cb185e) | [c730bba4](https://github.com/ryangrvr/TestingGRUT/commit/c730bba4c35183a06a07e68397ba2543ac759c7a) |
| Measuring change | [a36960b7](https://github.com/ryangrvr/TestingGRUT/commit/a36960b7c63eacbd742c90d8083f1ef0039b7f7f) | [42ac8f3e](https://github.com/ryangrvr/TestingGRUT/commit/42ac8f3e137c963fe06e697393e7785f7db95ffa) | [661ab050](https://github.com/ryangrvr/TestingGRUT/commit/661ab050ba9f776a64a1ad5de73a6f4fff374f18) | [2f1423f4](https://github.com/ryangrvr/TestingGRUT/commit/2f1423f49e0310c211bf042267f469adff02d244) |
| Earlier reading | [f8f36aa0](https://github.com/ryangrvr/TestingGRUT/commit/f8f36aa0843cc064baffa15d055fa7177e52895b) | [b8bd7c11](https://github.com/ryangrvr/TestingGRUT/commit/b8bd7c1118b0183433a93972854bb4a3a687a05c) | [7a2db678](https://github.com/ryangrvr/TestingGRUT/commit/7a2db6786a73b9d7b82fbe1679a28758b2c0d016) | [95012d45](https://github.com/ryangrvr/TestingGRUT/commit/95012d45eecc16fa3e988eb8379284c0a8f72c48) |

## 1. A change as a clock

[TEST_SPEC.md](TEST_SPEC.md) · [Raw spin and transfer tests](checks.json) · [68 paths](availability.csv) · [96 rate rows](rates.csv) · [Score](score.json)

- I chose two points on one cycle that give the same middle reading. The fifteen spin pair results agreed within 7×10⁻¹⁶. The signed normalized derivative separates the two states with certainty when the phase origin is known. A stationary blank and a full recurrence defeat a unique age.
- With a common phase hidden, a signed comparison works at 75% with equal priors. Either clock alone, independent phase loss, forgotten roles and measurements restricted to real effects give 50%. The supplied reference and the physical implementation of the signed operator matter.
- No exchange, partial exchange, diversion to a spare and reversal of the stored orientation all give their expected contrasts. Direct Hamiltonian checks include energy, norm and reversal. All numerical checks passed. The transfer depends on an added link rule.
- The delivery criterion demanded both carriers to the right on at least 10% of late snapshots, with all clean paths and ≥6 of 8 per disordered size passing. Clean 4/4, weak disorder 32/32. Strong disorder failed at every size, 0/32. At L=32 its median availability was about 1.69×10⁻⁷. The transfer identity provides no guarantee of useful range.
- With only the storage rate shifted by ±1%, 16/16 signed trials met 70% accuracy given delivery at L in inverse hopping units. That window was descriptive. The frozen windows failed with 8/16 at 4L and 0/16 at 16L. The infinite limit gave chance in every tested case. In this test both signs were tried on each of eight paths. At 16L the median modulus was 0.322 and the median fixed-reader success 0.513. A different reader could access some of the residual contrast.

## 2. Can the record steer a later signal?

[PORT_SPEC.md](PORT_SPEC.md) · [Onset and stationary control](onset.json) · [216 direct checks](port_checks.csv) · [180 delivery rows](port_delivery.csv) · [Score](port_score.json)

The first reader required a signed observable. I therefore added a second path selected by exchange parity. The input question changed to aligned versus half a cycle apart. This detector cannot distinguish the two signed quarter cycles. The standing eigenstate is a warning against inferring a history from only an output correlation.

- Direct path evolution and the smaller spectral calculation agree. The leading powers and coefficients agree for the clean and disordered four-site starts. Doubling time from 0.005 to 0.01 multiplies the side probability by roughly 1,024.
- At 16L the joint shifts cleared 70% in 30/30 comparisons on 15 fresh paths. Single shifts cleared it in 0/30. These are paired comparisons. The same pass counts held in the infinite average. The score marks the prediction of single-shift failure as a correct prediction. That setting fails as a clock. The median joint accuracy with random guesses outside delivery at 16L is only 53.62%.
- The extra local projector supplying a shared rate shift is the reason for protection. The experiment says nothing about whether the actual geometry generates such a shift. No irreversible apparatus or arrow of time was derived.

## 3. Can we eliminate seconds from the readout?

[RULER_SPEC.md](RULER_SPEC.md) · [64 rows](ruler.csv) · [Checks](ruler_checks.json) · [Score](ruler_score.json)

I introduced an alternative process with memoryless jumps to test whether the relation between two event frequencies can separate two dynamics. Both have the same comparisons on each crossing. M has an external stochastic law for position. It is a control and has no standing as a closed GRUT world.

At x=0.001, doubling x gave a ratio of about 2.001 for C and 4.007 for M. All passed the frozen 1% bands. At x=0.05, C gave 2.046–2.049 and passed. M gave 4.40035–4.40762, outside the upper limit 4.4 at **all four offsets**. I kept the limit. At x=0.001 a single expected C side event costs about 8×10¹⁷ to 4×10²⁰ preparations. A 0.001 probability of flipping the path label after arrival defeated both early bands. This cannot serve as a practical experiment as specified.

## 4. Read before the second carrier crosses

[EARLY_SPEC.md](EARLY_SPEC.md) · [Signals](early.csv) · [All counts](batches.csv) · [Score](early_score.json)

The weak output motivated a different, destructive read of the stored signal on separate trials. The stage x=0.18, large positive rate offsets and assumed independent error probability 0.001 are choices made for this follow-up. They would need physical calibration. The ratios y/b compare probabilities of different events. They do not measure signal-to-noise improvement.

| Motion | Fractional rate change | Stored odd event y | Expected preparations per event | Full decision |
|---|---:|---:|---:|---|
| Coherent | 0.45 | 0.00183205 | 546 | Pass |
| Coherent | 0.55 | 0.00273704 | 365 | Pass |
| Coherent | 0.65 | 0.00382326 | 262 | Pass |
| Jumps | 0.45 | 0.00058751 | 1,702 | Failed minimum y |
| Jumps | 0.55 | 0.00087595 | 1,142 | Failed minimum y |
| Jumps | 0.65 | 0.00122060 | 819 | Pass |

Each score's gates, in order, check cross-method error <10⁻¹¹, early coefficient error ≤1%, y ≥0.001, gain >100 and ≥950/1,000 correct batches. Four of six settings passed all five. The classifier by itself was correct in all 6,000 idealized synthetic batches. There were 100,000 independent preparations per batch, sampled as multinomial counts. The 6,000 rows represent draws under the assumed laws. They provide no external replication or evidence about which law nature uses.

The rows of `batches.csv` come in six consecutive blocks of 1,000 in the order of the table. `marked` includes noisy odd outcomes. Add `other_across` for the total with q≥1. The remaining preparations have q=0. The threshold uses the measured fraction x in that batch. See [early.py](early.py).

## Reproduction

The clean replay used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0, with one BLAS thread. The protocol files specify distributions, seeds, windows and tolerances. Starting in this directory, the following sequence writes all outputs into a disposable directory. Keep the original archive intact.

```sh
archive="$PWD"
trial="$(mktemp -d)"
cp "$archive"/*.py "$trial/"
cd "$trial" || exit 1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
python3 run.py
python3 score.py
python3 follow.py run
python3 follow.py score
python3 ruler.py run
python3 ruler.py score
python3 early.py run
python3 early.py score
python3 "$archive/verify_replay.py" "$trial"
```

I regenerated all fourteen result files from a clean copy. Thirteen were byte-identical, including every score and every random count. In the direct port check at L=6, width 0.5, seed 37006, memory-only offset +0.01, t=1.3L, six floating fields differed. The largest absolute difference was 2.0112×10⁻¹³ in the conditional error field. The gate there was 10⁻⁹. I preserved the first files. The added [comparison utility](verify_replay.py) is a post-score reproducibility check. It requires unchanged counts and decisions and allows floating differences at absolute 10⁻¹² or relative 10⁻¹⁰. The original protocol tolerances govern the physics checks.

## What would change my interpretation?

A clock that derives its rate response from the same changing geometry as a physically different clock would advance this beyond the imposed joint control. Test an invariant ratio of ticks after one reference calibration, with the two devices co-located and then separated. Report finite-size effects, tidal sensitivity and frequency dependence. Pure relabeling should leave the readings alone. Physical separation with a known accumulated difference should be visible. If the assumed universal rate response is inserted in both Hamiltonians, the test is circular.

A common clock rate alone would still recover familiar physics. To reach nature the model would need a further, held-out quantitative prediction, a matched conventional comparison and a procedure able to resolve their difference. The calculations here leave GRUT at B/C.
