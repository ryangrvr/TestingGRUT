# Recoverable historical identity under a stationary local law

## The protected degrees of freedom

If a finite Hermitian \(H\) preserves the range of \(Q\), its off-diagonal blocks \((I-Q)HQ\) and \(QH(I-Q)\) vanish by adjunction. Consequently \(\operatorname{Tr}(Q\rho(t))\) is constant. The R2 external-breach control is one instance. Coupling to additional degrees of freedom can permit repair of a subsystem while changing its audit or environment. It cannot restore an exactly isolated full-state sector from that sector's orthogonal complement under the same law.

This construction preserves a logical identity and allows its physical configuration to change. Prepare \(\alpha|0^N\rangle+\beta|1^N\rangle\) on a supplied cycle with \(N\ge3\). Each site has a four-state local register \(q_i\), initially zero. The declared faults are \(I\) and the individual \(X_i\) at preparation. The law and the physical initialization of the audit are common to every identity and fault placement.

On site \(i\), condition on the two neighbors agreeing on a bit \(b\). Let \(d=1-b\) and \(h=b\) in the formula for the local data bit. The local operator is the sum of the exchanges below, tensored with the identity off its site and its two neighbors. Each exchange includes its adjoint.

| Transition in local data and audit | Matrix element | Physical role |
|---|---:|---|
| \(\lvert d,0\rangle\leftrightarrow\lvert d,1\rangle\) | \(\sqrt{3}g\) | Records local disagreement |
| \(\lvert d,1\rangle\leftrightarrow\lvert h,2\rangle\) | \(2g\) | Corrects the bit and retains a record |
| \(\lvert h,2\rangle\leftrightarrow\lvert h,3\rangle\) | \(\sqrt{3}g\) | Writes a local physical service outcome |

The law is translation invariant on the cycle and invariant under a global exchange of the two classical labels. Each term has bounded support and all rates are fixed with \(N\). The audit position identifies the fault. The terminal register is a local output, with no modeled distant receiver.

In the one-fault preparation precisely the faulty site's center disagrees with two agreeing neighbors. It remains the only such site until restoration. Once the data return to uniform alignment, every blank register is inactive. The one active register can advance or reverse on its local exchange chain. These observations prove closure and disjointness of the healthy empty-audit state and the four service states of each fault site within each label. The two labels have identical Hamiltonian blocks. On their joint invariant sector, the action of \(H\) is

\[
I_{\rm logical}\otimes\left(0\oplus\bigoplus_{i=1}^N 2gJ_x^{(3/2)}\right).
\]

Each label has \(1+4N\) accessible states. The full-state projector onto the two-label enlarged sector commutes with \(H\). The projector onto aligned data does not commute with \(H\). The reverse \(q_i=2\to1\) exchange takes aligned data to a fault state. Protection refers to the information encoded in the two labels and their coherence across all intermediate stages, including a logical state entangled with a reference.

## Delivery and physical records

The engineered four-state exchange block has the stated spin-rotation form because the adjacent matrix elements of \(2gJ_x^{(3/2)}\) are \(\sqrt3g,2g,\sqrt3g\). Starting from the first basis vector, the occupation probabilities are the binomial weights of three rotated spins. Set \(u=gt\) in units \(\hbar=1\). Restored data have probability \(3\sin^4u\cos^2u+\sin^6u\). The local service outcome has probability \(\sin^6u\). At \(t_*=\pi/(2g)\) it is exact, including the audit. The phase of terminal transfer is the same for both logical labels and all fault sites. With no fault the healthy state and blank registers are stationary.

By linearity, a coherent sum of no-fault and single-flip alternatives factors into the restored logical qubit and the corresponding superposition of audit patterns at the transfer time. The coefficient of the no-fault audit can carry a different phase from the other audit coefficients. Those phases are independent of the logical label.

| Time divided by \(t_*\) | Restored data | Restored data and terminal audit | Terminal audit with unit rates |
|---:|---:|---:|---:|
| 0.90 | 0.998233 | 0.928367 | 0.119995 |
| 1.00 | 1.000000 | 1.000000 | 0.194623 |
| 1.10 | 0.998233 | 0.928367 | 0.291947 |

The 0.90 service gate passed at all three registered samples. The code checked the local columns for both labels and all locations on 3-, 5-, 9-, 33- and 129-site cycles. A separately assembled full 512-dimensional tensor-product Hamiltonian matches every column in the three-cycle identity sectors and gives Bell-and-audit fidelity 0.9999999999999991. The near-unity entry is arithmetic error from an exact result. These are internal calculation checks.

## What the controls establish

| Control | Result and scope |
|---|---|
| On-site phase fault | The redundant bit code has no local phase syndrome. A logical Bell state becomes orthogonal to the intended Bell state while the repair terms stay inactive. |
| Two adjacent flips on a five-cycle | Every unaligned triplet has unequal neighbors around its disagreeing center, or its center is already aligned with its equal neighbors. The blank-audit preparation has no correction transition. |
| Second successive fault at the already serviced site | The occupied terminal register and the new disagreement have no outgoing term in the tested preparation. Another successful service needs an available audit resource and dynamics to make it available. |
| Remove the audit and use a reversible conditional flip on a three-cycle | The healthy vertex couples equally to three one-fault leaves. A particular faulty leaf has only one third of its weight in the symmetric bright direction. The probability at the healthy vertex is at most \(1/3\), attained at the first peak. |
| Change the terminal audit to record the logical label | An explicit additional local tag copies that label on the final edge. Both classical labels are restored exactly at \(t_*\), with Bell fidelity \(1/2\) after tracing out the tag. A successful classical repair readout alone cannot certify quantum identity. |

The three-cycle dark bound concerns its audit-free Hamiltonian. The general audit capacity bound below does not require a symmetric star. A calibrated readout time and a blank initial service register are part of this construction. Finite unitary evolution admits reversal and recurrence. The model does not establish permanent actuation, thermal robustness, automatic reuse of finite audit capacity, conversion of R2 external-breach states, or encounter-host formation.

## Audit dimensions for exact and approximate repair

For orthogonal fault inputs \(\lvert d_j,e_0\rangle\), the evolved states \(\lvert\phi_j\rangle=U\lvert d_j,e_0\rangle\) are orthonormal. Let \(P=\lvert h\rangle\langle h\rvert\otimes P_{\rm audit}\) pick one fixed pure restored organization and an audit space of dimension \(D\). The sum of all successful probabilities obeys

\[
\sum_{j=1}^K\langle\phi_j|P|\phi_j\rangle
=\operatorname{Tr}\!\left(P\sum_{j=1}^K|\phi_j\rangle\langle\phi_j|\right)\le D.
\]

Thus exact restoration requires \(D\ge K\), and mean or worst-case success at least \(1-\epsilon\) requires \(D\ge\lceil K(1-\epsilon)\rceil\). Exact restoration preserves all \(K\) fault distinctions in degrees of freedom other than the fixed pure target, whether anyone reads them or not. For 128 single-bit fault locations and the no-fault preparation, \(K=129\) and a packed register needs eight qubits of basis capacity. Here the \(N+1\) outcomes are realized by the blank register pattern and the \(N\) distinct single-site terminal patterns. The full local audit allocation is larger. This inequality does not price preparation, transfer, or reset, and its rank premise changes if the target organization is allowed to keep fault distinctions.

Knill and Laflamme's exact error correction conditions frame the distinction between logical information and fault syndromes. The audit inequality above is the corresponding finite-rank consequence of closed unitarity for this target. The GRUT result is the explicit stationary local realization and its controls, under the supplied repetition code and fault family. [Exact quantum error correction](https://arxiv.org/abs/quant-ph/9604034) · [Continuous quantum error correction by cooling](https://arxiv.org/abs/quant-ph/0501038)
