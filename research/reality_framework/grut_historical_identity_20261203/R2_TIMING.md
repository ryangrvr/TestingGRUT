# What limits R2 actuation and delivery

Timing analysis of the unchanged R2 generators from the published checkpoint `df36bea2868b47962137f7466e3d9bfbec04a4ff`. The follow-up protocol was fixed locally before evaluation. It evaluates the finite separate-work, co-transition root-latch and co-transition physical-carrier arms. It also replays the existing fixed nonuniform diamond. The original common-window failure remains in force. [R2 baseline evidence](https://github.com/ryangrvr/TestingGRUT/blob/3fe0aec4c457d72b89bfc41b3672cfa789c0a486/research/reality_framework/grut_distributed_readiness_20261203/RESULTS_AND_PROOFS.md)

## Time windows and spectral overlap both matter

Every nominal finite carrier host with \(N\ge4\) clears 0.10 actuation at the later sampled times \(t/N=(2.07,2.32,2.57)\). The lowest of the 18 probabilities is 10.8240%, independently checked by sparse propagation within the builder run. The original times \((0.75,1.00,1.25)\) still fail. The later observations use the same dynamics and actuation predicate. They test a window found by scanning the existing hosts. The later result provides no out-of-sample agreement, no common near-unit delivery, and no guarantee between the three sampled times.

Some timing losses can be very large. The binary carrier host reaches 67.45% terminal delivery at \(t/N=0.79\), compared with 2.73% at \(1.30\). The ladder is different. Its peak in the whole extended grid is 24.47%, close to the original 23.80%. The diamond reaches 47.73% on the extended grid. Those maxima are measured on samples from \(t/N=0\) through \(32\) spaced by 0.01. The ideal path's 70.42% at 2,048 sites and \(t/N=1.30\) is a different host and size comparison.

| Host | Separate work, mean actuation | Separate work, highest sampled actuation | Co-transition carrier, mean actuation | Co-transition carrier, mean delivery | Co-transition carrier, highest sampled delivery |
|---|---:|---:|---:|---:|---:|
| Diamond | 1.9075% | 10.4947% at \(5.41N\) | 23.0449% | 17.6411% | 47.7290% at \(2.03N\) |
| Ladder | 0.3603% | 1.0686% at \(30.80N\) | 19.7083% | 16.6971% | 24.4744% at \(1.50N\) |
| Binary | 0.3860% | 4.7624% at \(20.12N\) | 18.2954% | 11.8105% | 67.4476% at \(0.79N\) |

Mean means the infinite-time average in the finite model. None of the original three separate-work arms clears the three-point threshold anywhere in the scan. The co-transition with a root latch alone has mean actuation 10.1144%, 5.9544%, and 14.0999% on the diamond, ladder, and binary host, respectively. Thus the nature of the device that takes up the output also changes the coherent dynamics. Only the carrier arm measures transport away from the root.

The nonuniform diamond increases mean delivery from 17.64% to 18.01% but reduces the original \(1.30N\) sample from 36.24% to 23.61%. It changes the number of numerical energy groups from 113 to 117 and still misses the original common actuation window. These comparisons isolate timing effects and measure weak time-averaged overlap. They do not isolate reversible reopening or the choice of attachment ancestry as the general microscopic cause.

## Dark-space check

Let \(P\) be the chosen outcome, \(\Pi_E\) an eigenspace projector, and \(s\) the seed. For finite Hermitian evolution,

\[
\overline{p}\,=\sum_E\|P\Pi_E s\|^2.
\]

Energy-group contributions in the replay are independent of the basis selected inside a degeneracy. At a given time the cross-energy terms can raise or lower the probability by \(p(t)-\overline p\). In each eigenspace, only the kernel of the action of \(P\) there is dark for all times. If \(W\) is the projection of the seed onto the sum of those kernels, the all-time probability is bounded by \(1-\|W\|^2\). The raw results also include the separate triangle-inequality ceiling \((\sum_E\|P\Pi_E s\|)^2\), capped by one. See [Godsil, Average Mixing of Continuous Quantum Walks](https://arxiv.org/abs/1103.2578).

The computed dark seed weight is at most \(2.8\times10^{-17}\) across 32 mode and outcome comparisons. Changing the spectral and null-space tolerances from \(10^{-11}\) to \(10^{-9}\) leaves the reported weights and averages unchanged. A separate exact rational calculation proves zero dark seed weight at energy zero for actuation and delivery on the unperturbed diamond, ladder, and binary carrier hosts. The coefficient system uses the bipartite configuration graph. On the seed's parity, remove the target rows and let \(A\) be the integer adjacency block to the opposite parity. The dark space at zero energy on that parity is \(\ker A^{\mathsf T}\). The code projects the seed onto it exactly by subtracting its projection on an independent set of columns of \(A\) and verifies the orthogonality with integer arithmetic. The opposite parity is orthogonal to the seed. The binary carrier seed puts about 16.27% of its weight at zero energy. For each outcome there are eight independent zero-energy dark vectors on the seed parity, with zero overlap with the seed. These results provide no evidence that trapping in an invariant dark space explains the missed windows. The nonzero-energy checks are numerical.

The spectral reconstruction matches the archived sample probabilities to at most \(1.3\times10^{-14}\) absolute error in the recorded environment. Growth history, release, and outlet timing are still a physical design problem. The primary comparison now separates a window-sensitive 0.10 actuation threshold from persistently low delivery in the ladder over this scan. [Raw energy-group data](R2_SPECTRUM.json) · [Replay source](r2_spectrum.py) · [Frozen follow-up test](TEST_SPEC.md)
