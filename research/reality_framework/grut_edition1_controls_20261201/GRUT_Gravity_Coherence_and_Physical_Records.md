# GRUT — Gravity, coherence, and physical records

28 November 2026. A conditional weak-field calculation for the GRUT working picture. The model treats a physical record as information stored by an interaction inside the world. The same model gives ordinary attraction for localized sources and a quantitative boundary for explaining its two-mass dynamics with local measurements and classical messages.

## Summary

In the two-path, Gaussian phase-diffusion model defined below, let $J$ be the joint gravitational phase coupling in inverse seconds and let $\Gamma$ be the independently calibratable two-by-two phase-noise rate matrix. The unconditional two-mass evolution is reproducible in the continuous-time limit by local measurement and classical feedback exactly when
$$
\det\Gamma\ge4J^2.
$$
Below the boundary the specified balanced product preparation becomes entangled at sufficiently short times in the mathematical model. The finite-time formula determines which usable times actually show it. Above the boundary an explicit feedback construction matches the entire reduced evolution for any initial two-mass state. A genuine physical record of the disturbing phases can supply additional information that separates otherwise identical descriptions. The determinant criterion uses the full covariance, so individual dephasing rates alone are insufficient.

Related physics includes the gravitational branch-phase proposal of Bose et al., the classical-force noise inequality of Kafri and Taylor, and the measurement-and-feedback gravity model of Kafri, Taylor and Milburn. The results here are derived for the specified two-path system. [Branch phases](https://arxiv.org/abs/1707.06050) · [Classical-force noise inequality](https://arxiv.org/abs/1311.4558) · [Measurement and feedback](https://arxiv.org/abs/1401.0946)

## A common weak-field energy

Use narrow, slowly moving paths held at relative distances $r_{ij}$, $i,j\in\{0,1\}$. Neglect transitions between the paths and treat retardation and radiation as outside the quasistatic effective model. The ordinary Newtonian potential $\Phi$ is determined by making
$$
E[\Phi;\rho_{\mathrm m}]
=\int d^3x\left(\frac{|\nabla\Phi|^2}{8\pi G}+\rho_{\mathrm m}\Phi\right)
$$
stationary in $\Phi$ at fixed mass density and fixed asymptotic boundary. The stationarity equation is $\nabla^2\Phi=4\pi G\rho_{\mathrm m}$. Evaluating the energy at the solution gives $\frac12\int\rho_{\mathrm m}\Phi$. For separated sources this gives $E_{ij}=-Gm_A m_B/r_{ij}$ for their interaction, after omitting individual self-energies.

The coherent working hypothesis applies these energies to the joint path alternatives. Use $Z_i$ with eigenvalue $+1$ on path 0 and $-1$ on path 1. Removing a constant and local phases gives $H=\hbar JZ_AZ_B$, where
$$
4\hbar J=E_{00}+E_{11}-E_{01}-E_{10}.
$$
This difference cancels every additive energy of the form $e_A(i)+e_B(j)$. A localized pair gives the ordinary force $-Gm_A m_B/r^2$ in the direction of increasing separation. With superposed sources, $J$ governs the phase that survives separate local phase calibrations. The elapsed time $t$ is the calibrated hold duration of the physical apparatus.

Add a zero-mean Gaussian phase vector $\xi=(\xi_A,\xi_B)^\mathsf{T}$ with covariance $2t\Gamma$ and
$$
\Gamma=\begin{pmatrix}\gamma_A&\kappa\\ \kappa&\gamma_B\end{pmatrix}\succeq0.
$$
Use commuting random local rotations $\exp[-i(\xi_A Z_A+\xi_B Z_B)/2]$. The single-path visibilities are $a=e^{-\gamma_A t}$ and $b=e^{-\gamma_B t}$. The two simultaneous-path visibilities are
$$
u=e^{-t(\gamma_A+\gamma_B+2\kappa)},\qquad
v=e^{-t(\gamma_A+\gamma_B-2\kappa)}.
$$
All four are measurable in principle using matched phase calibrations. In a finite-duration version the underlying input is the pair of accumulated phases and their joint covariance. The time-homogeneous generator below additionally assumes independent increments. Conditional tag information may be lost when the phase record is ignored.

## The exact finite-time threshold

Prepare $|+\rangle_A|+\rangle_B$. In the path basis, multiply the density matrix element from eigenvalue pair $z'$ to pair $z$ by
$$
\exp\!\big[-iJt(z_Az_B-z'_Az'_B)-t(z-z')^\mathsf{T}\Gamma(z-z')/4\big].
$$
Partial transposition on $B$ preserves the two eigenspaces of the simultaneous bit flip. For parity $p=\pm1$, use the orthonormal basis $(|00\rangle+p|11\rangle)/\sqrt{2}$, $(|01\rangle+p|10\rangle)/\sqrt{2}$. Four times the partial transpose in this basis is
$$
M_p=\begin{pmatrix}
1+p v & b e^{2iJt}+p a e^{-2iJt}\\
b e^{-2iJt}+p a e^{2iJt} & 1+p u
\end{pmatrix}.
$$
Each diagonal entry is nonnegative. In the $p=+1$ block, $(1+v)(1+u)/(2ab)=\cosh((\gamma_A+\gamma_B)t)+\cosh(2\kappa t)$ and the off-diagonal squared divided by $2ab$ is $\cosh((\gamma_A-\gamma_B)t)+\cos(4Jt)$. The first quantity bounds the second. In the other block, the corresponding condition for a negative determinant reduces to
$$
\boxed{\sin^2(2Jt)+\sinh^2(\kappa t)>\sinh(\gamma_A t)\sinh(\gamma_B t).}
$$
For two qubits a negative partial transpose is necessary and sufficient for entanglement. [Peres](https://arxiv.org/abs/quant-ph/9604005) · [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

The leading coefficient of the difference of the two sides at small $t$ is $4J^2-\det\Gamma$. For necessity, the Cauchy–Schwarz inequality on the positive power series terms gives $\sinh(\gamma_A t)\sinh(\gamma_B t)\ge\sinh^2(t\sqrt{\gamma_A\gamma_B})$. Since $|\kappa|\le\sqrt{\gamma_A\gamma_B}$ and $\sinh^2 x-x^2$ is increasing for $x\ge0$, the difference $\sinh(\gamma_A t)\sinh(\gamma_B t)-\sinh^2(\kappa t)$ is at least $t^2\det\Gamma$. The sine term is at most $4J^2t^2$. Thus the specified preparation entangles at some positive time in the ideal model exactly when $\det\Gamma<4J^2$. Equality belongs to the nonentangling side. A proposed physical test must establish the finite-time inequality at a time in its validated quasistatic regime.

At $|J|t=0.20$, the two rows below have exactly the same marginal dephasing. They differ in a joint observable.

| $(\gamma_A,\gamma_B)/\lvert J\rvert$ | $\kappa/\lvert J\rvert$ | $\det\Gamma/J^2$ | Smallest partial transpose eigenvalue |
| --- | ---: | ---: | ---: |
| $(3,3)$ | 0 | 9.00 | $+0.067842788$ |
| $(3,3)$ | 2.7 | 1.71 | $-0.018696666$ |

## Constructing a model that uses classical messages

For $\det\Gamma<4J^2$, the appearance of entanglement from the stated product input excludes all protocols made of local operations and classical communication between $A$ and $B$ with no shared entanglement. For a fixed transcript, their product Kraus operators keep the two sides separable. Mixtures of those transcripts also preserve separability.

For the other side of the boundary an explicit construction is available in the instantaneous-feedback approximation. In a short step $\epsilon$, take a local two-outcome measurement on side $i$ with outcome $r=\pm1$ and effect $(I+2r g_i\sqrt{\epsilon}Z_i)/2$, where $g_i>0$ sets the measurement strength. Follow its positive square-root update by local rotations generated by $r\sqrt{\epsilon}F_i$, where $F_i=(S_{Ai}Z_A+S_{Bi}Z_B)/g_i$ and $S$ is real symmetric. The rotations on the other side use the transmitted classical outcome. Let $D=\operatorname{diag}(g_A^2,g_B^2)$ and choose $S_{AB}=J/2$. The first-order generator from the two measurements and rotations is
$$
\mathcal L\rho=-iJ[Z_AZ_B,\rho]-\frac14\sum_{ij}\Gamma_{ij}[Z_i,[Z_j,\rho]],
\qquad
\Gamma=2(D+SD^{-1}S).
$$
Indeed the single-step jump amplitude is $g_iZ_i-iF_i$ and its Hamiltonian term is $g_i Z_i F_i$. The two imaginary cross dissipator terms cancel by symmetry of $S$. The two Hamiltonian terms add to $JZ_AZ_B$ plus a constant. Repetition and the small-step limit give the displayed generator on every input state.

To solve the covariance equation, write $B=\Gamma/2$ and choose a positive diagonal scaling $T$ of determinant one with $TBT=\begin{pmatrix}q&c\\c&q\end{pmatrix}$, where $q=\sqrt{B_{AA}B_{BB}}$ and $c=B_{AB}$. With $s=J/2\ne0$, set $TDT=xI$ and $TST=\begin{pmatrix}y&s\\s&y\end{pmatrix}$. Matching $c$ gives $y=cx/(2s)$, and matching $q$ gives
$$
q=\left(1+\frac{c^2}{4s^2}\right)x+\frac{s^2}{x}.
$$
A positive solution $x$ exists exactly when $q\ge\sqrt{c^2+4s^2}$, equivalent to $\det\Gamma\ge4J^2$. When $J=0$, shared classical randomness implements the local phase diffusion directly. These statements concern the unconditional two-mass dynamics. They do not assign a unique physical environment to a given covariance or establish relativistic propagation of the feedback model.

## Measuring a physical record of the disturbance

Suppose the coherent interaction has a real phase monitor with output $Y=\xi+\eta$, where $\eta$ is independent zero-mean Gaussian readout error with covariance $2tN$. The monitor observes the disturbance, with path-independent signal statistics and no extra unmodeled coupling to the masses. Use local phase rotations to subtract the conditional mean $\Gamma(\Gamma+N)^{-1}Y$. With $\Gamma+N$ invertible the corrected noise rate in the finite-duration experiment is the Schur complement
$$
\Gamma_{\mathrm{res}}=\Gamma-\Gamma(\Gamma+N)^{-1}\Gamma.
$$
This follows from Gaussian conditioning and is a prediction from independently specified monitor statistics. The conditioned covariance is independent of the observed value, so averaging the corrected runs yields the same residual covariance. A perfect monitor of the disturbing phases recovers the ideal coherent channel by local correction. This form of information-assisted recovery has conventional quantum-information precedent. [Gregoratti and Werner](https://arxiv.org/abs/quant-ph/0403092)

For example, take $\Gamma=3|J|I$ and $N=1.5|J|I$ at $|J|t=0.20$. Then $\Gamma_{\mathrm{res}}=|J|I$. The smallest partial transpose eigenvalue changes from $+0.067842788$ unmonitored to $-0.076994398$ after the registered correction. Above the unconditional noise threshold a measurements-and-messages implementation exists, yet the additional physically available record of an independent disturbance can change which predictions are distinguishable. A classical-message mediator whose full dynamics are local across the cut cannot reveal entanglement by conditioning on its own transcript starting from an unentangled state. The monitor is an extra physical input. A fit to the unconditional damping does not identify that input.

A test must independently calibrate the phase combination, the joint noise and the monitor, and bound other entangling interactions. Failure to see the finite-time entanglement with a positive predicted margin and controlled uncertainties would reject the joint coherent model with those calibrated assumptions. If the monitor only reports some other quantity, its residual covariance and backaction have to be established separately.

## A whole-system check with three masses

Consider one probe $A$ and $n$ sources. Let the probe couple with strength $J$ to each source through $Z_AZ_i$, and let each system have independent dephasing rate $\gamma$. Prepare the sources in $(|0^n\rangle+|1^n\rangle)/\sqrt{2}$, initially in a product with $A$. Within the two-dimensional source subspace each $Z_i$ is the same logical $Z$. The probe couples with strength $nJ$ to that logical qubit, whose dephasing rate is $n\gamma$. Interactions among sources of the form $Z_iZ_j$ contribute a constant within this subspace. The initial entanglement within the source group is a supplied resource. There is zero initial entanglement across the tested probe–source cut.

Each separately operated probe–one-source pair admits the classical-message implementation when $\gamma\ge2|J|$. The collective cut entangles at some positive time when $\gamma<2\sqrt n\,|J|$. At $n=2$, $\gamma=2.5|J|$ and $|J|t=0.12$, the pair ratio $\det\Gamma/J^2$ is $6.25$, above its boundary of four. Across the collective cut $\det\Gamma/J^2=12.5$ and $4(nJ)^2/J^2=16$. Direct diagonalization of the full three-qubit partial transpose gives a lowest eigenvalue of $-0.006491978$. Separate classical reconstructions for the pairs do not imply a classical-message realization across the full cut. The examples assume the same pair couplings and individual rates after assembly, independent dephasing, and coherent source preparation. Shared source noise can change the scaling. Multi-mass gravity-induced entanglement has published precedents. [Multi-mass comparison](https://arxiv.org/abs/2210.17259)

## Reproduce the examples

This small check uses the full density matrices. It requires Python and NumPy. Set $|J|=1$ for the dimensionless examples.

~~~python
import numpy as np

def minimum_partial_transpose(grid, energies, amp, covariance, t):
    cuts = grid[:, None, :] - grid[None, :, :]
    damping = t * np.einsum("abi,ij,abj->ab", cuts, covariance, cuts) / 4
    phases = t * (energies[:, None] - energies[None, :])
    rho = np.outer(amp, amp) * np.exp(-damping - 1j * phases)
    n = len(amp) // 2
    pt_a = rho.reshape(2, n, 2, n).transpose(2, 1, 0, 3).reshape(2*n, 2*n)
    return np.linalg.eigvalsh(pt_a)[0]

pair = 1 - 2 * np.array(list(np.ndindex(2, 2)))
pair_energy = pair[:, 0] * pair[:, 1]
pair_amp = np.full(4, .5)
gamma = 3 * np.eye(2)
monitor = 1.5 * np.eye(2)
residual = gamma - gamma @ np.linalg.solve(gamma + monitor, gamma)
covariances = [gamma, np.array([[3, 2.7], [2.7, 3]]), residual]
for cov in covariances:
    print(f"{minimum_partial_transpose(pair, pair_energy, pair_amp, cov, .2):+.9f}")
trio = 1 - 2 * np.array(list(np.ndindex(2, 2, 2)))
trio_energy = trio[:, 0] * (trio[:, 1] + trio[:, 2])
trio_amp = .5 * (trio[:, 1] == trio[:, 2])
print(f"{minimum_partial_transpose(trio, trio_energy, trio_amp, 2.5*np.eye(3), .12):+.9f}")
~~~

Expected outputs are $+0.067842788$, $-0.018696666$, $-0.076994398$, and $-0.006491978$. A separate check compared analytic blocks to full diagonalizations across 5,000 seeded parameter samples, with maximum spectrum difference $8.88\times10^{-16}$. It verified 2,017 admissible feedback decompositions and checked convergence of explicit finite-step instruments to the generator on a representative nonzero cross-noise case. These are internal checks of the specified algebra and synthetic examples.

## Physical status

This calculation is a working connection between interaction, information access and the outcomes visible to observers inside the system. Ordinary quantum mechanics and coherent weak-field gravity supply its dynamical rules. The Gaussian noise and monitor are explicit model inputs. The result permits a precise comparison with one class of alternative explanations that reproduce the static force. Physical realization and validation in an actual gravity experiment are open. Cosmological initial conditions, strong-gravity dynamics, and a distinctive fundamental law for GRUT remain open. [Final GRUT program record](https://github.com/ryangrvr/TestingGRUT/blob/54ef3edfc186dcaa86307e3b91fd59220e302a0d/research/reality_framework/grut_s2_final_synthesis_20261128/FINAL_PROGRAM_VERDICT.md)
