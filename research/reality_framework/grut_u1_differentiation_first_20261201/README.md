# Differentiation-first and memory-readout controls

1 December 2026. These are two bounded controls under declared stationary Hamiltonians. The specification was committed locally before the evaluation. Neither fixture supplies an extended causal geometry or selects a foundational law. [Pre-execution specification](TEST_SPEC.md) · [Recorded output](RESULTS.json)

## A channel restricted by binding

The organization basis consists of labelled partial matchings $M$. Every vertex has one unit of capacity. The stationary organization term adds or removes one pair with amplitude $\kappa_N=(N-1)^{-1/2}$. In the one-excitation sector, each matched pair supports a hop of amplitude one. In the screened arm the residual hopping amplitude is $q_i q_j/(N-1)$, where $q_i$ is the free-capacity bit. Empty organization initially gives a complete probe graph. Binding creates distinguishable inner channels and removes the direct background at their endpoints. The residual all-pair control uses the same weak rate on every unoccupied link. The contact-only control omits it. In all three arms the organizer still couples eligible matching records.

From blank, the occupation probability on grades is computed at time one. Grade $k$ is the equal normalized sum of $k$-pair matchings. Each grade-$k$ configuration has $\binom{N-2k}{2}$ insertions and every next-grade configuration has $k+1$ deletions. Hence the reduced matrix element equals $\kappa_N\sqrt{(k+1)\binom{N-2k}{2}}$. The full enumerations through eight vertices agree with the grade calculation within the audited tolerance.

| Vertices | Mean paired fraction | Standard deviation | Probability at least one-quarter paired |
|---:|---:|---:|---:|
| 4 | 0.585084 | 0.236612 | 0.958636 |
| 8 | 0.580783 | 0.164270 | 0.999931 |
| 16 | 0.580119 | 0.114762 | 0.999994 |
| 64 | 0.580007 | 0.056762 | 0.9999999999 |
| 256 | 0.580019 | 0.028299 | 1 to shown precision |
| 1024 | 0.580024 | 0.014139 | 1 to shown precision |

The paired fraction is a count of dimers at one time from the declared unmarked preparation. The concentration observed across these finite sizes concerns tiny constituents. Its asymptotic behavior, stability across initial states, and the emergence of a connected geometry after binding require different tests.

### Whole-generator readouts

At time one the source tag is measured before the probe is inserted. The reported branch is the source paired with vertex one. The probability of having any partner equals the mean paired fraction by permutation symmetry. The joint numerical evolution after that intervention keeps every matching change. Receiver views are joint exterior probe registers and joint exterior probe registers plus all matching records. The latter is a deliberately generous mathematical access test. The physical tag read and insertion are supplied interventions.

| Vertices | Arm | Partner probability | Original tag still present | Exterior probe contrast | Exterior plus all records |
|---:|---|---:|---:|---:|---:|
| 4 | Screened | 0.84210 | 0.45767 | 0.01395 | 0.16928 |
| 4 | Residual all-pair | 0.48094 | 0.44905 | 0.36795 | 0.48078 |
| 4 | Contact-only | 0.73151 | 0.51580 | 0.00853 | 0.27021 |
| 6 | Screened | 0.86534 | 0.65683 | 0.01602 | 0.18370 |
| 6 | Residual all-pair | 0.57973 | 0.65157 | 0.29331 | 0.41446 |
| 6 | Contact-only | 0.82884 | 0.67935 | 0.00963 | 0.23190 |
| 8 | Screened | 0.89238 | 0.74757 | 0.01122 | 0.17127 |
| 8 | Residual all-pair | 0.66239 | 0.74424 | 0.23490 | 0.34989 |
| 8 | Contact-only | 0.87391 | 0.75982 | 0.00719 | 0.20253 |

The three fixed-time criteria passed. The comparison between screened and contact-only reverses when the receiver gains the matching records. The latter reveal changes even when little probe occupancy reaches the exterior. Number conservation makes the first contrast an exterior-arrival probability, accessible in principle by number detection and aggregation. The second trace distance is an unrestricted supremum on its larger algebra. In the one-excitation state, tracing out the source-pair modes leaves an occupied block and a vacuum block. The latter differs from the vacuum-arm state by a rank-at-most-three matrix. The replay diagonalizes this difference on its support.

The model still admits virtual routes. From a fully matched state a screened sender can reach an outside site by deleting both involved dimers and then hopping between free sites. The two deletion orders add. The leading exterior probability is

$$
\frac{(N-2)\kappa_N^4}{9(N-1)^2}\,t^6+O(t^8).
$$

The corresponding first amplitude orders are one in the residual all-pair control, three in the screened arm and four in the contact-only arm, where a new pair is made before hopping. This is a finite-order support calculation in a prepared perfect matching. The latter can have a small probability in the unmarked formation experiment.

### Bounds that keep all allowed paths

Let $P_e$ select the original paired tag $e$. Compare the full Hamiltonian with $P_e H P_e+(I-P_e)H(I-P_e)$. When $e$ is present its endpoints support a fixed inner hop and the rest of the matching can still evolve. The matrix connecting $P_e$ to its complement is the unique deletion map of amplitude $\kappa_N$ from each basis configuration. Its norm is exactly $\kappa_N$. Duhamel's formula bounds the difference between the two evolved state vectors by $\kappa_N t$. The reference confines the probe to the pair, so exterior probability and tag-loss probability are at most $\min(1,\kappa_N^2 t^2)$ in the screened arm. At $t=\pi/2$ the partner probability is at least $\max(0,1-\kappa_N^2 t^2)$. This bound includes re-pairing and all virtual paths in the full generator. Under the reference, both sender alternatives give identical reduced states on outside probe modes plus all matching records. A triangle inequality and restriction of trace distance therefore give a joint receiver bound $\min(1,2\kappa_N t)$. Probe contrast and record-assisted contrast have different guarantees.

The spectral energy is extensive in the vacuum and one-probe sectors. The norm of the map from grade $k$ to $k+1$ is bounded by the square root of its maximum absolute row sum times its maximum absolute column sum. The unscaled sums are $k+1$ and $\binom{N-2k}{2}$. Thus $\|H_{\rm org}\|\le N$ and $\|H_{\rm probe}\|\le2$, in the fixed units. The screening guarantee benefits from dilution of a fixed pair's microscopic deletion amplitude. A fixed-rate bound for growing internally connected regions is a different target.

The labelled matching sector also has at least $(N-1)!!$ orthogonal configurations. Its maximum possible entropy per vertex is therefore at least $\tfrac12\ln N+O(1)$ in nats, despite the spectral energy bound. This is a state-space count with labels retained, not the entropy of the pure evolving state. It exposes the need to decide which relational distinctions and storage costs survive a physical large-system limit.

## Protected history and an active pointer

The second control uses the open encoded Ising chain with eight supplied blocks and a ready pointer. Define $r=h/K$ and normalized anticommuting strings

$$
\Gamma_M=\mathcal N_M\sum_{j=1}^M r^{j-1}X_{<j}Z_j,\qquad
\mathcal N_M=\sqrt{\frac{1-r^2}{1-r^{2M}}}.
$$

The bare commutator norm is $2K\mathcal N_M r^M$. A fixed incompatible end term $\eta X_1$ adds norm $2|\eta|\mathcal N_M$ to the commutator with the bare mode, since it commutes with the other strings. This term invalidates an exponential certificate for this observable if it stays of fixed strength. An alternative protected observable with the changed Hamiltonian would require a separate derivation.

Let $\Gamma_\ell$ be the same expansion truncated and renormalized on the first $\ell$ blocks. Its overlap is $a=\mathcal N_M/\mathcal N_\ell$. The normalized tail anticommutes with it. Consequently

$$
\|[\eta\Gamma_\ell\otimes X_R,\Gamma_M\otimes I]\|
=2|\eta|\sqrt{1-a^2}.
$$

One obtains a flip bound $(t(B_0+2|\eta|\sqrt{1-a^2})/2)^2$, with $B_0=2K\mathcal N_Mr^M$, by integrating the corresponding cross-sector generator. For pointer contrast, compare with the part of the bare Hamiltonian commuting with $\Gamma_M$ and an ideal coupling $\eta\Gamma_M\otimes X_R$. The generator difference has norm at most $B_0/2+|\eta|\sqrt{2(1-a)}$. At $t=\pi/(4|\eta|)$, the ideal pointer states have unit $Y_R$ contrast. The actual contrast is at least one minus twice $t$ times this norm, clipped at zero.

| Added term | Pointer contrast | Maximum wrong-history probability across two starts |
|---|---:|---:|
| Spectator pointer | 0 | 0.00008665 |
| Fixed incompatible end term | 0 | 0.02710133 |
| One-block reader | 0.95860001 | 0.01636089 |
| Four-block reader | 0.99940839 | 0.00058652 |

The four-block reader passes both finite criteria with the same generator acting during retention and readout. Its analytic guarantees are contrast at least $0.88071$ and history error at most $0.003555$ over the readout, and the measured values improve on both. For a fixed support $\ell$ the commutator estimate has a nonzero tail bound as $M$ increases. Keeping the readout error scale exponentially small in $M$ on this construction requires controlling that tail. The result supplies a prepared multiblock readout interaction. Repair, replenishment and changes of chain support still have to be tested under the same combined law.

## Replay and status

From this directory, run:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B replay.py
~~~

The executable checks the grade reduction against full evolution, verifies the support orders, bounds, and chain commutators, and prints all fixed controls. The runtime is recorded in the output. There is no seed because the orbit reduction and time propagation are deterministic. The source interaction, state preparation and readout class define the domain of this witness. Independent review is pending. Foundational verdict B/C.
