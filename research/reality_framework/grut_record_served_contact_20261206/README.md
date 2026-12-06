# A contact record preserves an exchange signal

6 December 2026. This finite comparison extends the [formed-contact reflection experiment](https://github.com/ryangrvr/TestingGRUT/blob/215224c5d90ae564ab07c0148d9c621cf30cf173/research/reality_framework/grut_formed_exchange_symmetry_20261206/README.md) and checks the unscripted apex-return example in the physical-organization synthesis. It asks whether the same stationary law can join two prepared components, keep the contact available and use it to carry a measurable distinction.

The microscopic law changes the occupied graph and lets both matter particles hop on all occupied bonds. A single work excitation can leave the site that would undo the new contact. The resulting record of the encounter changes which reversal moves are immediately available. A second comparison lets the same excitation write two physical register bits. Both comparisons use conventional fermions and hard-core bosons with matched one-particle matter dynamics.

## From a fixed contact to a reversible contact

The fermion preparation is even under the reflection that makes the earlier work-guided midpoint odd. A reflection-symmetric matter-only Hamiltonian leaves that midpoint inaccessible from the apices. The probability of finding both original apices occupied gives a different test that uses all allowed matter histories.

| Effect at $Jt/\hbar=2\pi/3$ | Fermions | Hard-core bosons |
|---|---:|---:|
| Both apices occupied, fixed joined cycle | 100.0000% | 0.4304% |
| Contact joined, live 45-state comparison | 34.6092% | 52.9826% |
| Contact joined and both apices occupied, live comparison | 14.7774% | 13.6932% |
| Both apices occupied given a joined contact, live comparison | 42.6980% | 25.8448% |

The joint live contrast is 1.0842 percentage points at the central time and spans $-2.1233$ to $+4.0527$ points on a 4,001-point grid over the original window. The stronger fermionic conditional return has a smaller joined probability to multiply. The ensemble result includes both effects. The calculation independently matches the fixed-cycle formulas, the open-path and flux controls, and the first differing fixed and live moments. [Derivations](ANALYSIS.md#exchange-on-fixed-and-live-graphs)

## The record bank passes its storage test

The primary run uses $g=\kappa=8J$, the same initial state, and a bank with 64 addresses available when joined. The two orthogonal matching sectors share the bank. With one work excitation, this gives 1,935 graph, work and matter states. The clasp can reverse only from address zero. The away-record effect is joint occupation of a joined matching and a bank address above zero.

| Registered quantity over $Jt/\hbar\in[2\pi/3-0.10,2\pi/3+0.10]$ | Required minimum | Sample minimum | Lower estimate with interval allowance |
|---|---:|---:|---:|
| Away record, fermions | 80% | 99.9676% | 99.5176% |
| Away record, hard-core bosons | 80% | 99.9851% | 99.5351% |
| Fermion minus boson probability of an away record and both apices occupied | 40 pp | 94.8908 pp | 93.5908 pp |

At the central time the unconditional joint probabilities are 99.9124% for fermions and 0.5138% for bosons. The matched storage cut keeps $g=8J$ and the same allocated bank, and forbids propagation along it. The away-record event then has exactly zero support. Even counting the more inclusive event of joined contact and both apices occupied, the cut's minimum contrast on the same mesh is 5.0011 points, compared with 94.8908 points for the primary joint event. With the working bank but $g=J$, away-record minima are about 37.4% and the registered contrast misses 40 points. With the clasp term cut, joined outcomes have exactly zero support. High exchange rate and working storage are both needed in this comparison. [Frozen test](TEST_SPEC.md) · [Compact results](data/results.json) · [All storage samples](data/storage.json)

## Equal observable organization can hide different futures

At $Jt/\hbar=0.30$, condition on the same first matching and apex occupation. The two outcomes of reading the work address are 1 and 4, with production probabilities 8.4383% and 2.6655%. The resulting states have identical graph, matter and total work, as well as the same mean and variance of energy. Under the same subsequent law the probabilities of the contact undoing at the declared time are 20.2743% and 0.1543%. Any one prediction computed from the shared description has a worst-case error of at least 10.0600 percentage points for this binary observation. The exact first possible reversal probabilities scale as $t^4$ and $t^{10}$, respectively. The conditioning and the diagnostic final measurement are ideal projective operations here. [Closure test and proof](ANALYSIS.md#when-the-effective-state-is-insufficient)

## The physical readout misses its readiness gate

The readout law adds two initially blank bits. Forward and reverse work hops at addresses 32 and 35 apply the same reversible local controlled flips at the two apices. The three moves between them can use $0,1,5,3$ or $0,1,4,3$, depending on the accepted matching. These paths are occupied in their respective graphs. The sensor addresses, couplings and work support are supplied. The first moment at which reading is attempted is specified by the prospective window. The law itself makes no time-dependent switch. The full state dimension is 7,740.

| Registered quantity over $Jt/\hbar\in[2\pi/3+0.30,2\pi/3+0.50]$ | Required minimum | Sample minimum | Lower estimate with interval allowance |
|---|---:|---:|---:|
| Work has reached the readout region, fermions | 60% | 28.4683% | 28.0183% |
| Work has reached the readout region, hard-core bosons | 60% | 28.9373% | 28.4873% |
| Ready, record 11 and both apices occupied, fermions | 15% | 20.7072% | 20.0572% |
| Fermion minus boson probability of that same joint effect | 10 pp | 20.6766 pp | 19.3766 pp |

The register can record repeated reversible crossings. Record 11 is a physical output of those gates, with final apex occupancy checked independently by an ideal verification effect. Cutting the two controlled flips while retaining their registers makes record 11 exactly impossible. The readiness rows refer to the present work address $s\ge35$. The probability that the work excitation is in this region starts too low for the joint readout test to pass. The recorded contrast passes its own threshold. Both results use the frozen window. [All physical-readout samples](data/sensors.json)

## Reproduction and scope

Use Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. There is no random seed.

~~~sh
python replay.py
sha256sum -c MANIFEST.sha256
~~~

The test was frozen locally before running the bank variants. The SHA-256 of the frozen text is recorded in all three output files. The replay constructs the matter operator by restricting two ordered hard-core walkers, then projects onto the antisymmetric or symmetric sector. It compares dense diagonalization and direct exponentiation for the inherited case, tests the analytical moments, and evaluates the sparse whole-window propagation at 201 samples per arm with independent absolute-time center checks. The largest norm or center-vector discrepancy in the stored window runs is below $8.1\times10^{-14}$. The interval allowances use bounds on $\|[H,E]\|$, with a numerical margin of $10^{-9}$. These are numerical comparisons with analytical interpolation bounds. [Propagation and effects](dynamics.py) · [Replay](replay.py) · [Checksums](MANIFEST.sha256)

The initially prepared arms, alternate clasp support, rate ratios, finite bank and sensing couplings enter the physical account. The comparison produces no 3D causal phase or new law against matched conventional physics. It establishes why production, survival and useful readout belong to the same test, and gives a quantitative history witness for the effective state it uses. The physical readout failure is part of that evidence. Independent reproduction is pending. [Foundational reopening criteria](https://github.com/ryangrvr/TestingGRUT/blob/54ef3edfc186dcaa86307e3b91fd59220e302a0d/research/reality_framework/grut_s2_final_synthesis_20261128/RESEARCH_REOPENING_CRITERIA.md)
