# Can a de Sitter tower produce the flat TT cut?

**Coalescence works in an explicit family. The archived coefficients leave even the majority share of the first rung undetermined.** At $H\Delta=1$ one example gives **32.09%**, the other **68.49%**. They agree on the flat logarithm, the certified orders of zero-midpoint absorption and all pole locations. Neither is a derivation of the finite-curvature kernel.

[Question fixed before calculation](CUT_TEST.md) · [Code](cut.py) · [Numbers](cut.json) · [Manuscript under review](https://github.com/ryangrvr/TestingGRUT/blob/f54a815375af6092f68bebc8aa0753a44bc8d6eb/books/GRUT_WORKING_THEORY.md)

![Two first-rung shares and convergence at fixed positive lag](cut.png)

## Identify the measured object

| Object | What the archive provides | Meaning of a pole |
|---|---|---|
| [Thermal toy](../../../../calc/finite_T_pole_structure.py) | Noise correlation with a thermal coth factor | An exponential in noise. The retarded kernel in this experiment is temperature independent |
| [Retarded TT susceptibility](../../../../books/BOOK_IV_GRAVITY_SPACETIME_RESPONSE.md) | $\chi=-\Sigma_R$ in the absorption convention | A mode of response to a source |
| [De Sitter calculation](../../../../GRUT_de_Sitter_Absorptive_Response_v1.0/GRUT_de_Sitter_Absorptive_Response_v1.0.md) | One-loop absorption in relative time at fixed Wigner midpoint | Continuing the slice requires information outside the controlled expansion |
| Free propagator or fully dressed detector | Each needs its own operator, state and projection | A pole of a self-energy need not survive inversion and readout |

[Arnaudo, Carballo and Withers](https://arxiv.org/abs/2510.18956) treat a related limit for the Schwarzschild Green function. That operator and its boundary conditions differ from this calculation.

For positive toy weights $n^p e^{-nx}$ the first share is $e^{-x}/\operatorname{Li}_{-p}(e^{-x})$. Factoring out the first term leaves a strictly decreasing positive denominator, so the crossing is unique.

| Residue power $p$ | At $x=1$ | At $x=2$ | $x$ for 90% | $x$ for 99% |
|---:|---:|---:|---:|---:|
| 1 | 39.958% | 74.765% | 2.970 | 5.296 |
| 3 | 6.125% | 35.839% | 4.322 | 6.679 |
| 4 | 1.533% | 17.950% | 5.004 | 7.371 |
| 5 | 0.307% | 7.215% | 5.689 | 8.063 |

Here $x$ is dimensionless. For the response below it is $H\Delta$ in the lag of that transform. Identifying it with a detector's elapsed cosmic time would require a clock map.

## Flat limit

The [response convention](../../../../PHYSICS_LEDGER/WALL_KR_CONTRACT_BENCHMARK_VERDICT.md) gives $J_{\rm eff}=\omega\,{\rm Im}\chi$. Thus $s=5$ corresponds to $\mathrm{Im}\chi=A\omega^4$ at positive frequency, $A=3/(1280\pi)$. Put $C_\chi=2A/\pi$. Odd extension and an Abel regulator give the positive-lag kernel

$$
K_0(\Delta)=C_\chi\lim_{\epsilon\downarrow0}\int_0^\infty\omega^4 e^{-\epsilon\omega}\sin(\omega\Delta)\,d\omega
=\frac{24C_\chi}{\Delta^5}.
$$

Take $K_H=C_\chi H^5\sum_{n\ge1}a_n e^{-nH\Delta}$. Fixed positive lag and $a_n=n^4+O(n^2)$ give exactly this limit by Riemann summation. Using $H^6 n^5$ would give $120/\Delta^6$ times the normalization.

For $\Re z>0$, subtract the Taylor polynomial of degree four of each $1/(z+nH)$ about a fixed positive point before summing. The remainder is summable, giving a meromorphic function $F_H$ up to a polynomial. Its fifth derivative removes these contact terms.

$$
F_H^{(5)}(z)=-120C_\chi H^5\sum_{n\ge1}\frac{a_n}{(z+nH)^6}
\longrightarrow -120C_\chi\int_0^\infty\frac{u^4}{(z+u)^6}\,du
=-\frac{24C_\chi}{z}.
$$

Integration recovers $-C_\chi z^4\log(z/\mu)$ modulo contacts. With $z=0^+-i\omega$ this has imaginary part $A\omega^4$. The poles on the negative real Laplace axis condense into a cut. This proof takes $H\to0$ at fixed lag or frequency. Keeping $H\Delta=1$ sends the lag to infinity. The two operations answer different questions.

## Two positive continuations

At midpoint $\bar u=0$ the certified terms read

$$
\frac{{\rm Im}\chi}{A}=\omega^4+\beta H^2\omega^2+\gamma H^4+\lambda H^6/\omega^2+\cdots,\quad
(\beta,\gamma,\lambda)=(104/9,127/3,1280/9).
$$

The order-five sector is quarantined. Choose the same zero contribution there in both examples. Explicit midpoint terms, including $H^3$ contributions, preclude promoting this construction to the full two-time kernel. The high-frequency evaluator stops at $\omega/H=\sqrt{104/9}$. We use no extrapolation of its series to score low-frequency data.

Define

$$
b_n=n^4-\beta n^2+\gamma-\lambda/n^2,\quad
S=\gamma/2+\lambda\zeta(2),\quad R=S+b_1+b_2.
$$

For $q=1/4,3/4$ take $a_1=qR$, $a_2=(1-q)R$, $a_n=b_n$ for $n\ge3$. Here $R=121.22395617\ldots>0$, $b_3>0$ and $b_n$ increases thereafter. Set $\delta_n=a_n-b_n$. Then $\delta_1+\delta_2=S$.

Fix the odd local terms by polynomial division of $a_n y/(n^2+y^2)$, $y=\omega/H$. Assign $\sum n^2=\zeta(-2)=0$ and $\sum 1=\zeta(0)=-1/2$ to the polynomial pieces. Equivalently, add $y(y^2+\beta)/2$ to the convergent sum $y\sum_n(y^4+\beta y^2+\gamma-\lambda/n^2+\delta_n)/(n^2+y^2)$. Every numerator is positive for these two examples. Real even contacts remain free. Partial fractions of $\coth(\pi y)$ give

$$
\frac{{\rm Im}F_H}{C_\chi H^4}=
\frac{\pi}{2}(y^4+\beta y^2+\gamma+\lambda/y^2)\coth(\pi y)
-\frac S y-\frac{\lambda}{2y^3}
+\sum_{i=1}^2\frac{\delta_i y}{y^2+i^2}.
$$

The $1/y$ term cancels. The residual starts at $(-\lambda/2-\delta_1-4\delta_2)/y^3$, of order $H^7$ at fixed $\omega$. Moving weight $\eta$ from rung 2 to rung 1 changes the transform by $C_\chi H^5\eta[(z+H)^{-1}-(z+2H)^{-1}]$. Its leading $H^6/z^2$ change is **real** on the frequency axis. An independently controlled dispersive coefficient at that order or an absorptive coefficient at order seven could distinguish this pair. Further free rungs could still defeat uniqueness.

| Family | First share at 1 | At 2 | 90% at |
|---|---:|---:|---:|
| $q=1/4$ | 32.092% | 70.289% | 3.299 |
| $q=3/4$ | 68.488% | 95.177% | 1.490 |

At $H=1/1024$, $\Delta=z=1$ in the respective tests, the time and fifth-derivative ratios to the flat answer are 0.999999082 and 0.999998163. Independent sums checked the polylogarithm, differentiated transform and absorption formula at 55-digit precision. The largest recorded discrepancy was below $1.1\times10^{-53}$.

**Decision.** The actual pole content of the nonstationary de Sitter kernel remains open. Neither thermal spacing nor certified high-frequency absorption fixes the first-rung share. The decisive calculation would project the full two-time retarded correlator for a specified state and receiver and determine its low-frequency continuation independently of the ansatz.
