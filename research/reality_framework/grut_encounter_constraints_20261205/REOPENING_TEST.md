# A reopening test for physical record access

5 December 2026. The [S2 criteria](https://github.com/ryangrvr/TestingGRUT/blob/54ef3edfc186dcaa86307e3b91fd59220e302a0d/research/reality_framework/grut_s2_final_synthesis_20261128/RESEARCH_REOPENING_CRITERIA.md) allow a single independently justified restriction or distinctive tested consequence to reopen a foundational question. For the encounter branch, the first target is to derive which physical receiver can access a record when the projected dynamics and ordinary occupation data leave that choice free. This is a proposal and an algebraic precheck. The physical selection premise and experiment remain open.

## A pair that an acceptable premise must distinguish

Keep a source $|s\rangle$ and two equal-energy physical record modes $|q_1\rangle,|q_2\rangle$. In the one-excitation sector take

$$
D=\Delta I_2,\quad
B_\theta=g\,|b_\theta\rangle,\qquad
|b_\theta\rangle=\frac{|q_1\rangle+e^{i\theta}|q_2\rangle}{\sqrt2},
\qquad
H_\theta=\begin{pmatrix}g^2/\Delta&B_\theta^\dagger\\ B_\theta&D\end{pmatrix}.
$$

Use the same fixed physical receiver $R=|r\rangle\langle r|$, with $|r\rangle=(|q_1\rangle+|q_2\rangle)/\sqrt2$ set by a balanced coherent readout. The comparison changes the coupling phase relative to that readout. Rephasing both the coupling and receiver is a coordinate change and preserves the measured overlap.

All arms share the projected inverse response $z-g^2/\Delta-g^2/(z-\Delta)$ at every energy. They also share both individual coupling magnitudes, full spectrum, source survival and the occupation history of each original record mode. They conserve excitation number and have nonnegative energy. The two real arms $\theta=0,\pi$ also admit the same time reversal by conjugation in the specified port basis. Both have a zero mode, with different vectors $|s\rangle-(g/\Delta)|b_\theta\rangle$. Existence of a zero eigenvalue, number conservation, locality on this finite port graph, and independent intensity calibration leave the receiver contrast free.

Starting in $|s\rangle$ and comparing with the vacuum in the same local receiver gives

$$
D_R(t)=P_Q(t)\frac{1+\cos\theta}{2},\qquad
P_Q(t)=\frac{4g^2}{(\Delta+g^2/\Delta)^2}
\sin^2\!\left[\frac{(\Delta+g^2/\Delta)t}{2\hbar}\right].
$$

The record component is always proportional to $|b_\theta\rangle$, since the remaining record direction is decoupled. The accessible mode is a vacuum and one-excitation mixture, so its trace distance to vacuum equals its occupation. At $g=1,\Delta=10$, and $t_* = \pi\hbar/(\Delta+g^2/\Delta)$ the three arms give the following percentages. Direct diagonalization checks the analytic values.

| Relative phase | Source occupation | Each original record mode | Fixed receiver contrast |
|---|---:|---:|---:|
| $0$ | 96.07882% | 1.96059% | 3.92118% |
| $\pi/2$ | 96.07882% | 1.96059% | 1.96059% |
| $\pi$ | 96.07882% | 1.96059% | 0 |

## A physical premise that could close the choice

Identify an internal reference transformation with coefficients $v_s,v_Q$ in those **same physical source and record coordinates**. If a microscopic symmetry independently requires $H(v_s,v_Q)^\mathsf{T}=0$ with $v_s\ne0$, the lower block forces

$$
B=-D v_Q/v_s .
$$

For a single retained source this determines its coupled record direction from the full symmetry action and physical record block. With $D=\Delta I$, it also fixes the detector fraction $\langle b|R|b\rangle$ from the direction of $v_Q$. The independently identified action is the substantive premise. Just fitting $v_Q$ from the held-out measurement or choosing the null vector of a fitted Hamiltonian would preserve the original freedom.

The prediction can allow finite symmetry error. If $\|Hv\|\le\varepsilon\|v\|$, then $B$ is within $\delta=\varepsilon\|v\|/|v_s|$ of $-D v_Q/v_s$. With the same calibrated $g,\Delta$ and compensated source diagonal, the bound on $|\langle r|B\rangle|$ gives a quantitative interval for $D_R(t_*)$. In particular, independent aligned and orthogonal references with that common error give a contrast difference at least $P_Q(t_*)(1-2\delta/g)$ when $\delta<g/2$. This supplies an error-dependent target rather than a threshold chosen after observing a readout.

## The verdict-changing calculation

1. **Derive the physical reference.** Start with the selective-contact work bank and its archived phase control. Its rail transfer and bank geometry are supplied, and its phase control tests sensitivity to a prescribed phase. The new calculation must derive a shared transformation of source and records from a physical symmetry or conserved quantity of the forming organization. The transformation needs operational identification independent of the disputed readout. Alternatively, derive another premise that directly restricts the gauge-invariant detector overlap. If both real arms above remain admissible under the proposed premise, record the surviving counterexample and stop that proposal. [Existing selective-contact specification](https://github.com/ryangrvr/TestingGRUT/blob/17684f331a1d5baee49091040f304ddb10cadcd4/research/reality_framework/grut_selective_contact_20261205/TEST_SPEC.md)
2. **Hold the receiver fixed across two organization states.** Use the same source controls, response calibration and accessible physical modes. Derive the predicted contrast and uncertainty for both from the independently specified transformation. Freeze the comparator's allowed dependence on organization before observing the receiver. A common receiver fraction in the two states incurs at least half the contrast difference as a worst-case error. Ordinary mediation with an independently allowed organization-dependent phase is a stronger alternative and can agree. Such agreement leaves the empirical distinction unresolved. Independent calibration or further held-out controls have to separate the predictions.
3. **Apply the S2 gate at its actual scope.** A reviewed theorem selecting a physical receiver and excluding a matched admissible completion on independently motivated premises can justify reopening this part of foundational selection. Empirical discrimination requires a calibrated observation with uncertainty, predeclared rejection and independent replication. A fit within an unrestricted conventional model class supplies no exclusion. A full theory would require additional results concerning geometry and matter, after the first restriction survives.

The concrete deliverable is one physical observable and a bound that a named competing completion cannot meet under the same controls. An independently derivable receiver contrast is the first target for the present branch. The two stronger matched arms and the conditional sufficient relation above are established. GRUT's current laws have yet to provide the independent physical reference. [Encounter proof][Encounter] · [Archived verdict][Verdict]

[Encounter]: https://github.com/ryangrvr/TestingGRUT/blob/6b16c294e673237948b996f579f1b74d8aaa6322/research/reality_framework/grut_encounter_constraints_20261205/ANALYSIS.md#a-held-out-measurement-from-the-same-eliminated-sector
[Verdict]: https://github.com/ryangrvr/TestingGRUT/blob/54ef3edfc186dcaa86307e3b91fd59220e302a0d/research/reality_framework/grut_s2_final_synthesis_20261128/FINAL_PROGRAM_VERDICT.md
