# Reflection from a formed clasp contact

6 December 2026 · GRUT U₁ · Chapter 22

**Result.** The occupied contact supplies a six-cycle with a reflection fixing both apices. Using that reflection for the inverse half of one work history makes the additional spectator phases cancel. The exchange sign follows from the odd reflection parity reached at the matter midpoint. This gives a record test from the retained arms and newly written clasps. Transport along the removed clasps is unnecessary.

This packet audits the [common-edge square note](https://github.com/ryangrvr/TestingGRUT/pull/35#issuecomment-7452769365) and extends the [work-assisted contact calculation](https://github.com/ryangrvr/TestingGRUT/blob/17684f331a1d5baee49091040f304ddb10cadcd4/research/reality_framework/grut_selective_contact_20261205/ASSISTED_SPEC.md). The two developments have distinct gates and resource counts. [Frozen continuation](TEST_SPEC.md) · [Reciprocal matching follow-up](RECIPROCAL_SPEC.md) · [Proofs](ANALYSIS.md)

## Square audit and weaker physical symmetry

The full-square complex, rotation-only real, and rotation-only complex comparisons reproduce. Their alternating-pair detector probabilities at $\pi/2$ are zero, zero, and one, respectively. The passive source and individual port probabilities match within $3.4\times10^{-16}$. All three additional imperfect-square cases obey the covariance bounds for a common Hermitian phase law. At the largest tested residual, $\delta=0.0999583$, the active detector probability is $0.00250032$, within the conservative bound $(5\pi^2/2)\delta^2$. [Audit outputs](data/results.json)

The formed graph has a weaker symmetry than the square picture. Its actual matching extends the origin port transposition into a partner port transposition. This reflection fixes both apices, preserves the arms and the occupied clasps, and commutes with the inherited probe and formation dynamics. It does not exchange old and new roles. The local work law can therefore allow distinct spectator terms on the two modules and on the new clasps. The half route ends with both fermions occupying ports swapped by the reflection. The reference route reverses the same half. The exchange route reverses its mirror. This makes the phase $-1$ when the fermions were on the apices, and $+1$ with both fermions parked. Occupations are the preparations in both cases.

The result uses the actual graph after contact. The matching provides the physical motion that takes the two-fermion state to the odd midpoint. Reflection covariance constrains both responses to the same spectator interaction. The geometry and the local law play separate, visible roles. A wrong transport that leaves both fermions at the apices has exact covariance and gives bright. A common physical edge phase that violates the reflection also gives bright, with midpoint transport intact. They isolate the two necessary checks. [Matter and control effects](data/results.json)

## Collection and contact retention

The first stationary extension keeps the original assisted formation and one work excitation. It reallocates addresses from the forty-mode receiving bank. With one outlet, the parked preparation collects at least 89.53% and gives at least 86.93% joint collection and audited internal delivery. The active pair leaves the outlet exactly dark. It reaches the fermion midpoint, then work reflects toward the contact. Its minimum joined probability falls to 31.97%. A one-outlet physical zero can therefore coexist with poor retention.

The follow-up permits both cross-clasp matchings with equal amplitudes. It removes the weak pre-contact lanes that selected one alignment in the preceding law. The symmetry exchanging the partner ports maps the complete formed branches into one another. The matching weights are numerically equal at all recorded samples. In each observed matching the same geometry rule derives a permitted reflected return. The new readout uses both the even and odd terminal combinations with identical tails, inside the declared forty work slots.

| Preparation and physical readout | Min. joined | Min. appropriate collection | Min. joint collection and audited inner delivery | Max. wrong collection |
|---|---:|---:|---:|---:|
| Parked, one outlet, two possible matches | 98.2428% | 89.5329% | 86.9262% | 0 |
| Exchanging, one outlet, two possible matches | 31.9727% | 0 | 0 | 0 |
| Parked, two outlets, two possible matches | 98.2428% | 89.5333% | 86.9266% | 0 |
| Exchanging, two outlets, two possible matches | 98.2428% | 89.5333% | 86.9266% | 0 |
| Both clasp exchange terms cut | 0 | 0 | 0 | 0 |

The extrema cover both ordinary probe profiles at $16,17,18$. In the two-outlet law the joined probability, archive probability and correct-outcome probability of the two matter preparations coincide by unitary equivalence after interchanging collector labels. The absence of a wrong output is exact in the ideal invariant sector. The quoted amounts of completion and retention are sampled probabilities. Exterior ordinary carrier arrival in the dual comparison stays below $4.015\times10^{-6}$ probability at those samples. Expanded trace-distance measurements remain separate from this continuation. [Single matching trajectories](data/trajectories.json) · [Two-match trajectories](data/reciprocal.json)

## Scope and replay

The contact creates the bonds and matching record used by the reflection test. The common gate law is an independently checkable premise and needs sufficient physical transport. The occupied loop and its reflection do not by themselves guarantee that the fermions are moved to the required midpoint. The two-outlet result retains the organization in either record outcome without a preferred matching in the unformed interaction. The star backbones, meeting support, reversible traversal rule, receiving modes and symmetry of the local interactions are specified. This constrains access in the declared class of ordinary fermion models. The foundational standing is B/C.

The main comparison was frozen locally in `423cfb5399be9030b479d00f0bf4bf549efd8df4` and the follow-up in `f74e1e86a39e4b6f9d14f9bcdc32e8f61bd6bc09`. The replay uses the preceding [selective-contact generator](https://github.com/ryangrvr/TestingGRUT/blob/17684f331a1d5baee49091040f304ddb10cadcd4/research/reality_framework/grut_selective_contact_20261205/model.py) from the sibling repository directory. The checked generator blob is `9aca2b0eb611784f74851288406899d2449e0985`. Use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.

```bash
python research/reality_framework/grut_formed_exchange_symmetry_20261206/replay.py --output /tmp/grut-formed-exchange
```

The largest reduced active matrix has 8,350 states. The labelled single-matching matter audit includes 13,888 states with the source device live and its ordinary carrier absent. It agrees with the reduction to $2.8\times10^{-14}$ in state-vector norm. Fresh replay matched all three numerical datasets. The model and in-house validation are included. External replication is pending. [Manifest](MANIFEST.sha256)
