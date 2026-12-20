# Post-publication audits and research handoff

4 December 2026. These checks extend the GRUT working record after the [Research Edition 1.0-r2 deposit](https://zenodo.org/records/23069654) and the [pinned R2 checkpoint](https://github.com/ryangrvr/TestingGRUT/commit/df36bea2868b47962137f7466e3d9bfbec04a4ff). They retain the registered R2 timing failure and the distinction between finite actuation, successful delivery, formation and a shared causal geometry.

## Continuous actuation on the later R2 interval

The [timing follow-up](../grut_historical_identity_20261203/R2_TIMING.md) selected three later samples by scanning the original finite carrier hosts. The present retrospective check uses the original generators, six hosts of size at least four, and the same actuation effect. It certifies a probability of at least **0.104740019 throughout \(2.07\le t/N\le2.57\)**. The bound applies to this interval on the six finite hosts. Wider branching-family liveness, reliable terminal delivery and the original registered comparison retain their prior evidence. [Raw interval certificate](R2_CONTINUOUS_WINDOW.json) · [Replay](r2_later_window.py)

For the archived co-transition carrier law, the phase boundary between acted and nonacted states has exactly one unit-strength entry per incident row and column of the cross block. Consequently \(\|i[H,P_{\rm acted}]\|=1\), and the probability is 1-Lipschitz in physical model time. In scaled time the sample spacing is \(0.001\). Every intervening time is within \(N/2000\) of a checked physical time.

The replay steps from the exact seed with step \(N/1000\). Let \(d\) be the dimension, \(B\) the largest absolute row sum, \(\theta=NB/1000\le1/2\), and \(M=10^{15}\) the fixed-point denominator. The exact order-eight polynomial for unitary evolution over one step has operator error at most \(\theta^9/9!\) by the integral Taylor remainder for Hermitian evolution. Computing its terms by recurrence and rounding real and imaginary coordinates down contributes at most \((d+1)/M\) in vector norm in each term. The error in a previous term is multiplied by at most \(1/2\). The summed rounding error is therefore at most \(16(d+1)/M\) per step. The step error is bounded by \(2\theta^9/9!+16(d+1)/M\) provided the approximate state has norm at most two. Unitarity and the checked global error below one close that induction. Each probability error is at most three times the vector error. The certified lower bound subtracts both this allowance and \(N/2000\) from the minimum fixed-point sample.

## The first repeated repair diagnostic

The preliminary three-site repetition-code model uses a stationary local four-exchange repair path and a three-state audit count per site. At the ideal transfer time, two prescribed flips at the same site restore the logical state and increase the same audit count to two. A second flip at a different site leaves only **4.24%** joint Bell-state and correctly located audit fidelity at the chosen time. An exhausted count stalls the third same-site flip. These checks use externally prescribed flips. They preserve the failed changed-site comparison on its own law and preparation.

The [subsequent finite integration](../grut_finite_integration_20261203/README.md) joins two internally generated fault rounds with an ordered physical clock, separate audit slots and finite fuel transfer. It passes its own prepared-device test for changed-site faults. Its result fixes a different architecture with a larger preparation account. [Preliminary source replay](repeat_audit_check.py) · [Raw output](REPEAT_AUDIT_RESULTS.json)

## Thin shells and the entropy required for a graph geometry

Fix \(d\ge3\) and retain physical labels in the sector of simple \(d\)-regular graphs. Let \(\mathcal G_N\) contain graphs in which \(|B(v,R_N)|\le K_N\) for all but \(\delta_N N\) vertices, where \(R_N\to\infty\), \(\delta_N\to0\), \(\log K_N/R_N\to0\) and \(K_N\le N\). Balls use the occupied graph's distance. These are assumptions on a candidate graph phase and do not identify operational distances on their own.

Remove edges incident to the exceptional vertices. At any remaining vertex in the induced graph its radius-\(R_N\) ball contains at most \(K_N\) vertices. Choose \(\epsilon_N=\exp[(\log K_N+1)/R_N]-1\). Some concentric ball grows by at most a factor \(1+\epsilon_N\) at one step before radius \(R_N\), since the product of larger growth factors would exceed \(K_N\). Cut its boundary edges and repeat. The components so obtained have size at most \(K_N\), and at most \(d(\delta_N+\epsilon_N)N=o(N)\) cut edges suffice.

For an ordered partition with block sizes \(s_1,\ldots,s_b\), the labels can be assigned in \(N!/\prod_i s_i!\) ways. The number of simple degree-at-most-\(d\) graphs inside a block of size \(s\) is at most \(\exp[(d/2)s\log s+O_d(s)]\), by choosing at most \(ds/2\) edges between its labels. Combining those factors gives \(\log(N!)+(d/2-1)\sum_i s_i\log s_i+O_d(N)\). There are at most \(2^{N-1}\) ordered block-size sequences and \(N^{o(N)}\) choices of cut edges. Therefore
\[
\log|\mathcal G_N|
 \le \log(N!)+(d/2-1)N\log K_N+o(N\log N).
\]
Counting matchings of \(dN\) stubs and dividing by \((d!)^N\) gives \(\log D_G=(d/2)N\log N+O_d(N)\) for the full simple labelled regular sector because the simplicity probability stays bounded away from zero at fixed \(d\). This strengthens the earlier [counting audit of one prescribed lattice class](https://github.com/ryangrvr/TestingGRUT/blob/317f6c5159fc94eac652c6ee88edcc652b0a6e16/research/reality_framework/cp12_general_regular_sector_audit/REPORT.md#result-d--the-important-entropy-competitor-at-k3-is-often-connected). [Configuration model simplicity](https://arxiv.org/abs/1307.6344)

In particular, \(d=6\), \(R_N=\lfloor N^{1/6}\rfloor\) and a uniform cubic ball upper bound imply \(K_N=O(\sqrt N)\). The fraction of qualifying graph states is then at most \(\exp[-N\log N+o(N\log N)]\). If an initial graph state satisfies \(\|\rho_G\|_\infty\le e^{O(N)}/D_G\) and is prepared independently of at most \(e^{O(N)}\) additional apparatus states in a fixed tensor sector, the same leading suppression bounds the probability of this graph event at every time under any unitary on that sector. The proof uses the rank of the event and preservation of the largest eigenvalue of the closed state. This statement scopes one labelled graph encoding, its near-uniform initial class and its chosen ball metric. Other state counts or preparations need their own analysis. [Finite partition check](verify_geometry_count.py)

## GitHub research record

The [living working theory](https://github.com/ryangrvr/TestingGRUT/blob/grut-working-theory/books/GRUT_WORKING_THEORY.md) follows the established manuscript branch. It links results to the evidence commits. Each subsequent analysis can record its law, preparation, comparisons and acceptance criterion with the source and outputs, then update the affected claims in the manuscript. Preserve a failed test at its original threshold when recording a follow-up. Incoming reviews and concise decisions can link individual commits or file sections.

The immediate candidate question is which explicit writing and release terms can make a contact stable while keeping formation accessible. Reuse the [differentiation pilot](../grut_u1_differentiation_pilot_20261204/README.md) to compare creation of strong long-range shortcuts, active readout, and finite resource costs under the same dynamics.

## Replay

Run from this directory with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The later-window checker imports the archived R2 source from its sibling directory. All checks here are internal.

~~~sh
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
replay=$(mktemp -d)
python3 -B r2_later_window.py --output "$replay/R2_CONTINUOUS_WINDOW.json"
python3 -B repeat_audit_check.py > "$replay/REPEAT_AUDIT_RESULTS.json"
python3 -B verify_geometry_count.py > "$replay/GEOMETRY_COUNT_CHECK.json"
cmp R2_CONTINUOUS_WINDOW.json "$replay/R2_CONTINUOUS_WINDOW.json"
cmp REPEAT_AUDIT_RESULTS.json "$replay/REPEAT_AUDIT_RESULTS.json"
cmp GEOMETRY_COUNT_CHECK.json "$replay/GEOMETRY_COUNT_CHECK.json"
~~~

