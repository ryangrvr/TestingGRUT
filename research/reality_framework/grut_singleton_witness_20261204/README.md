# Singleton admission under live bond dynamics

4 December 2026 · GRUT U₁ finite result · Manuscript Chapter 22

**Decision.** The singleton and written-witness guard passed the exterior suppression thresholds for two prepared triangles. It failed the common delivery and retention gate on those triangles and both common formation and service windows from unstructured starts. An exact support obstruction closes this guard as a mechanism for merging intact mature components. This narrows the U₁ construction. The program-level verdict remains B/C.

The [frozen specification](TEST_SPEC.md) combines bond reservation and writing, two-mode record transport, an internally triggered fault, audited repair and recharge, and one carrier. The graph evolves through the entire run. Capacity, pair registers, the elementary interactions, and the source device are supplied. The blank and one-reservation starts supply no extended geometry. The fixed-tag stress comparisons supply two saturated triangles. Neither preparation represents a generic thermodynamic state.

## Formation and joint service

The entries are minima over both probes, both initial conditions, three times per window, and the primary sizes $N=6,7$ at capacity $c=2$. Formation is a sufficiently large source component of written bonds. The joint event also requires the recharged audit and carrier delivery to a nonsource vertex in that same component.

| Encounter law | Formation at $t=3,3.5,4$ | Joint at $t=3,3.5,4$ | Formation at $t=5,5.5,6$ | Joint at $t=5,5.5,6$ |
|---|---:|---:|---:|---:|
| Required | 60% | 15% | 60% | 15% |
| Singleton plus written witness | 22.26% | 0.488% | 1.14% | 0.098% |
| Unrestricted direct reservation plus witness | 47.42% | 0.870% | 3.99% | 0.165% |
| Singleton with witness cut | 22.50% | 0.498% | 1.21% | 0.102% |

The guarded arm's largest joint value on the entire sampled grid was 8.81% at $N=6,t=7$ and 3.84% at $N=7,t=8$. The four-site control and the five-site capacity-three diagnostic reached 4.93% and 2.66%, respectively, in the guarded arm. At $N=6$ the repair cut eliminated all joint service for both probes. The capacity-three trial gives a finite branching control. Its space and time range provides no dimension estimate. [Exact gate values](data/gate.json) · [Trajectories](data/)

## Prepared-region stress

The table takes extrema over both probes and the three registered times. An intact triangle has all three original bonds written at the sampled time. The exterior receiver sees the original exterior carrier modes and pair registers wholly inside those exterior tags. Access to cross registers, source registers and free-stock measurements is outside that receiver definition. The expanded receiver retains every pair register and the original exterior carrier modes.

| Initial record mode and law | Min. inner delivery | Min. intact source triangle | Max. exterior arrival | Max. exterior trace distance | Max. trace distance with all pair registers |
|---|---:|---:|---:|---:|---:|
| Required for guarded arm | 15% | 50% | 5% and half the matched comparator per sample | 10% | — |
| Away, guarded screened | 2.835% | 10.092% | 0.09492% | 0.14110% | 17.0344% |
| Away, unrestricted screened | 3.464% | 1.512% | 5.50900% | 5.54023% | 22.0504% |
| Away, guarded contact-only | 2.765% | 10.091% | 0.01585% | 0.02787% | 17.6610% |
| Away, unrestricted contact-only | 2.955% | 1.508% | 3.48214% | 3.49005% | 22.0932% |
| Away, witness cut screened | 2.315% | 10.956% | 0 | 0 | 13.9688% |
| Return, guarded screened | 8.261% | 11.268% | 0.13374% | 0.21742% | 27.4617% |
| Return, guarded with record transport cut | 0.795% | 3.597% | 0.02516% | 0.03110% | 7.6143% |

Both guarded away arms kept exterior arrival below half the matched unrestricted value at every sample. Their respective maxima for *joint* inner delivery and intact triangle were 10.58% and 10.61%. Starting at the return mode and cutting transport also lowered useful delivery. The return-mode control compares identical initial record locations. With the witness cut in the away trial, saturated triangles are disconnected in the graph of occupied capacity for all times. Bond stages within each triangle still evolve. [Prepared trajectories and receiver distances](data/prepared.json)

With both original core bonds present at readout, the guarded screened probability of all six sites joining peaked at 0.00392% in the registered window. The unrestricted comparison reached 5.471%. Readout of both bonds permits histories in which they were erased and rewritten. Holding those occupations fixed throughout evolution gives the exact result below.

## What the guard rules out

A reservation supported by a written two-link witness stays inside an existing occupied component. A cross-component reservation under the direct term needs a singleton. The inverses preserve the same rule and can detach only singleton vertices when they cut a component. Thus two specified occupied cores that start apart remain apart if the dynamics preserves their occupations. The fixed-core enumeration visits 44 possible occupation patterns and zero joined patterns in the guarded law. The unrestricted control visits 152 patterns including 60 joined patterns, and reaches 53.19% join probability somewhere on the diagnostic grid, with the selected core occupations fixed in both cases. The unguarded and guarded laws use the same capacity.

Starting from two saturated triangles with records away and a carrier already launched, the first cross reservation comes at order $t^{10}$ in amplitude with the guard, versus $t^7$ with unrestricted reservations. The contact-only arrival orders are $t^{12}$ and $t^9$. The weak screened hop restores order $t^7$ in both laws once slots at the two endpoints are free. These are support calculations at short times. The finite-time suppression figures use full evolution. [Proofs and their scope](ANALYSIS.md) · [Matrix checks](data/audit.json)

## Implication for the research path

Use the guard as a finite model of suppressing external access. A coarsening successor must specify a physical encounter between two already organized components, a legal capacity allocation and a reversible change of links that keeps a declared core in each. A simultaneous degree-preserving exchange is a simple support example. It still requires a physical activation mechanism and a separate leakage test. An unrestricted exchange would give every eligible pair of cores a new shortcut. The live comparison should cut the proposed encounter, open it without its physical condition, and retain both inner service and the fixed-tag exterior receiver. A geometry claim requires a route beyond a degree-two written graph and a common propagation limit.

## Replay and provenance

The specification was frozen before numerical evaluation in local commit `4f6ca23bcdedc6e6261ceb4d8be28fe440b48235`. Its SHA-256 is `7fadb5ce020ced61b02406cc0d11a3a4d37a185b97eb5ef3253977fb325d07fc`. The exact baseline manuscript is [2beb1c2](https://github.com/ryangrvr/TestingGRUT/blob/2beb1c223e9f09df2fdb3aea4437f5b2400e1164/books/GRUT_WORKING_THEORY.md). The replay reuses the elementary graph enumeration helpers from the [preceding pilot](https://github.com/ryangrvr/TestingGRUT/blob/c49b38bc4f88b0f19b454ae6ed36c2290019ffca/research/reality_framework/grut_u1_differentiation_pilot_20261204/pilot.py). The new generator, exact orbit reduction, receiver, and audits are in this directory. [Manifest](MANIFEST.sha256)

From the repository root with Python 3.12, NumPy 2.3.5, and SciPy 1.17.0, run

```bash
python research/reality_framework/grut_singleton_witness_20261204/replay.py all --output /tmp/grut-witness-replay
```

The replay uses deterministic initial conditions, one thread per BLAS library, no path-length cutoff and no random draws. Runtime values vary. The largest evolved active basis has 230,704 coherent orbit states and represents exact evolution in the label symmetry sector of the chosen preparation. The four-site independent labelled generator agrees to $2.3\times10^{-16}$ in the intertwining check. The largest direct absolute-time versus time-series error is $1.2\times10^{-14}$ in vector norm. Norm error is below $7.7\times10^{-15}$ on the archived full grids. These are numerical consistency checks. The separate labelled implementation and receiver check were run in-house. External replication is pending.
