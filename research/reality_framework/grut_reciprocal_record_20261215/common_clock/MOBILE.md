# A conserved population in a dynamical spacetime

**Subsequent test, 20 December 2026.** The [direct comparison on the grown networks](../micro_to_mobile_continuum/REPORT.md) failed the predicted spectral match. The continuum has a finite unstable band. A separate microscopic hopping model passed a timing test on 24 fresh graphs. The [primary manuscript](../../../../books/GRUT_WORKING_THEORY.md#can-the-network-generate-the-continuum-response) records the revised status.

20 December 2026 · Continuum proposal accompanying the [finite theory](THEORY.md)

## 1. Action and matching

Consider a material phase dense enough for an irrotational continuum description. In the local rest frame let $\nu$ measure the number of carriers per physical volume in units of 27 per reference volume. The finite preparation $M=9$ at unit volume has $\nu=1$. In normalized units the cost $V=m+\epsilon x$ and inertia $i$ refer to a unit of this density. At small velocities the fixed-density parameters are therefore $I=\nu i$, $b^2=\nu\epsilon$, $\Omega^2=\epsilon/i$. For the illustrative numbers use $m=i=\epsilon=\lambda=1$. The rest energy $m$ and inverse compressibility parameter $\lambda$ are new calibrations. They have no numerical derivation from the graph.

Use signature $(-+++)$ and unit reference light speed. Let $Q=(r,\chi)$, $G=\operatorname{diag}(1,e^{-2r})$, $u=e^r$, $x=\cosh r-1+e^{-r}\chi^2/2$, and let $\theta$ be a velocity potential. Define

$$
y=\sqrt{-\nabla_\mu\theta\nabla^\mu\theta},\qquad
X=-G_{ab}\nabla_\mu Q^a\nabla^\mu Q^b,\qquad
D=\sqrt{V^2-i V X}.
$$

Here $D$ is a scalar cost, distinct from electric displacement in the finite theory. Choose the future flow $U^\mu=-\nabla^\mu\theta/y$. On $V>0,D>0,y>D$ the action is

$$
S=\int d^4x\sqrt{-g}\left[
\frac{M_{\rm Pl}^2}{2}(\mathcal R-2\Lambda)+\mathcal L_{\rm SM}
-\frac u4 F_{\mu\nu}F^{\mu\nu}-\frac\chi4 F_{\mu\nu}\widetilde F^{\mu\nu}
+\frac{(y-D)^2}{2\lambda}\right],\qquad F=dA .
$$

Use the dual convention $F\widetilde F=-4\mathbf E\cdot\mathbf B$. The additional source-free gauge sector couples to visible matter only through the metric in this edition. Einstein gravity, the Standard Model, orientation and the fluid ansatz are supplied. A neutral experimental analog would need independently specified preparation and probes. The pinned shear of the graph, the earlier neutral ruler and the older single-determinant alternative are not additional fields in this action.

The last term arises by varying an auxiliary density in $\nu(y-D)-\lambda\nu^2/2$. Its equation is $\nu=(y-D)/\lambda$. Shift symmetry gives $\nabla_\mu(\nu U^\mu)=0$. Subtracting the charge term $\nu y$ at fixed density gives $-\nu D-\lambda\nu^2/2$. Expanding the square root then yields $-\nu V+\nu iX/2+O(X^2)$. This matches the collective record at small rates. The saturation modifies large momenta. An empty region or a shock requires a separate treatment.

For $P=(y-D)^2/(2\lambda)$ the material stress apart from the gauge field is

$$
T_{\mu\nu}=P g_{\mu\nu}+\nu y U_\mu U_\nu+
 \nu A_*G_{ab}\nabla_\mu Q^a\nabla_\nu Q^b,\qquad A_*=iV/D .
$$

Vary the complete stress in Einstein's equation. The gauge equations are $\nabla_\mu(u F^{\mu\nu}+\chi\widetilde F^{\mu\nu})=0$ and $dF=0$. With $L_g$ the gauge Lagrangian, the record equation is $\nabla_\mu(\nu A_*G_{ab}\nabla^\mu Q^b)+\partial_a(P+L_g)=0$, where the partial derivative holds the gradients fixed. This supplies a definite backreaction on a specified metric theory. The irrotational pressure method is conventional. See [fluid velocity potentials](https://arxiv.org/abs/1502.05042). The density cost and matching are the hypotheses tested here.

## 2. Why use this square root?

Simply multiplying the earlier kinetic action by the local population makes a rolling background dangerous. In the class above let $D(Q,X)$ temporarily be arbitrary, $A_*=-2D_X>0$, and $C_*=-4D_{XX}$. In the rest frame take a wave covector with time component $\omega$ and space component $\mathbf k$. Write $\Delta=\omega^2-|\mathbf k|^2$ and $Z^a=\dot Q^a\omega-\nabla Q^a\cdot\mathbf k$ in an orthonormal target frame. The highest-derivative matrix for $(\delta\theta,\delta Q)$ is

$$
\mathcal P=\begin{pmatrix}
\omega^2/\lambda-\nu|\mathbf k|^2/y & (A_*/\lambda)\omega Z^T\\
(A_*/\lambda)\omega Z & \nu A_*\Delta\,1_2+(A_*^2/\lambda+\nu C_*)ZZ^T
\end{pmatrix}.
$$

At a nonzero null wave the top-left entry is $D\omega^2/(\lambda y)>0$. Eliminating it leaves $\nu(C_*-A_*^2/D)ZZ^T$. Thus keeping both record fronts on the reference light cone for generic gradients requires $(D^2)_{XX}=0$. Fixing the value and slope at zero gives $D^2=V^2-iVX$. This is a selection **within** the pressure ansatz given the common-front requirement. Slower record fronts or another fluid coupling change the inference.

For example, take the quadratic approximation $D=V-iX/2$, $V=i=\nu=\lambda=1$, and homogeneous $X=0.36$. The coupled squared speeds are 0.411271 and **1.335982**. The latter exceeds the reference value one. The square root gives 0.355556 and 1 there, with the other record polarization also at 1.

With the selected cost the determinant factors exactly,

$$
\det\mathcal P=\frac{(\nu A_*)^2}{\lambda}\Delta^2
\left[\omega^2-c_s^2|\mathbf k|^2+\frac{A_*}{D}|Z|^2\right],
\qquad c_s^2=\frac{\lambda\nu}{y}.
$$

The two null eigendirections are independent by the elimination above. For homogeneous motion the third squared speed is $c_s^2 D^2/V^2$. For general gradients a sufficient regularity condition is

$$
(A_*/D)\ \|\nabla Q\|_{\rm op}^2<c_s^2 .
$$

Then the third quadratic is negative at $\omega=0$ and positive at both reference null values. Its two roots lie strictly between them. The time matrix is positive definite. This is a local principal-part result on the stated branch. It does not guarantee global smooth evolution or stability of all lower-frequency modes. Gauge and gravitational principal operators have the reference front in standard hyperbolic gauges. The inter-sector terms here involve at most one differentiated perturbation.

[Direct second differences](continuum.py) of the uneliminated gradient dependence of $P$ on 48 backgrounds and five covectors per background gave a largest scaled matrix discrepancy of $1.34\times10^{-7}$ or less. The analytic determinant and direct determinant differed by less than $4.0\times10^{-16}$ in the scaled comparison. [Output](continuum.json)

## 3. A pressure calibration predicts a third line

Hold a uniform magnetic background, zero electric displacement, a stationary record, and a homogeneous density. Neglect gravitational response on the sample scale. For transverse propagation the in-plane oscillator block of the [fixed-density theory](THEORY.md#7-a-test-that-connects-the-scales) is unchanged. The perpendicular polarization drives the radial record. Here $T=\delta\theta/\sqrt{\lambda}$, $R=\sqrt I\,\delta r$ and $z$ is the normalized gauge amplitude. Set

$$
\mu^2=\Omega^2/u_0,\quad g_B^2=\Omega^2(1/u_0-u_0),\quad
\alpha=\epsilon\sinh r_0/\sqrt{\lambda I},\quad
c_s^2=\lambda\nu/(V_0+\lambda\nu).
$$

Linearizing the pressure term gives $(\dot T-\alpha R)^2/2$. Its canonical transform on a real Fourier quadrature gives

$$
H_2=\tfrac12\left[p_z^2+p_R^2+p_T^2+k^2z^2+(k^2+\mu^2)R^2+c_s^2k^2 T^2\right]
+g_B k zR+\alpha R p_T .
$$

No extra line can be inferred by simply counting fields. It has to appear in the measured coordinate. For $w=\omega^2$ the characteristic equation is

$$
(k^2-w)\left[(k^2+\mu^2-w)(c_s^2k^2-w)-\alpha^2c_s^2k^2\right]
-g_B^2 k^2(c_s^2k^2-w)=0 .
$$

At zero magnetic field both couplings vanish. For a nonzero field this generally yields three poles visible to a gauge kick. The normalized weights in the table are the coefficients of $\sin(\omega_j t)/\omega_j$ in the response to unit $p_z$. The code obtains them by projecting the full canonical generator onto its three frequency subspaces. Frequencies are in units of the vacuum gap. The sample uses $B_*=k=1$ and $\nu=1$.

| Preparation and polarization | Frequencies | Impulse strengths |
|---|---|---|
| Fixed, perpendicular | 0.780015, 1.675050 | 82.18%, 17.82% |
| Mobile, perpendicular | 0.640309, 0.813865, 1.681405 | 14.79%, 67.89%, 17.32% |
| Either, in plane | 0.780015, 1.675050 | 50%, 50% |

At the ten-carrier loading, the mobile perpendicular frequencies are 0.669192, 0.821572 and 1.664117, with weights 14.77%, 68.11% and 17.12%. These are ideal material predictions. A distinct acoustic branch can also occur in ordinary coupled media. A test needs the independently measured pressure, loading, vacuum gap, field and impulse calibration. The entire set of readings matters.

## 4. An actual instability

Completing squares in $p_T$ and $z$ leaves $k^2+\mu^2-g_B^2-\alpha^2$ for the radial mode. At arbitrarily small nonzero $k$, positivity needs $\Omega^2u_0>\alpha^2$. A negative margin also makes the product of the two acoustic squared speeds negative. This test is independent of front causality.

At the unit field, $M=3$ gives a margin of $-1.1875$ and a low-frequency squared speed of $-0.239351$. The uniform mobile phase is unstable. At $M=10$ the margin is $+0.629555$. A three-carrier graph run with an injected pulse has no mobile current, so it cannot contradict the instability.

A useful dilution experiment prepares successive resting samples at $\nu=a^{-3}, B_*=a^{-2}$ starting at one. Then

$$
\frac{\alpha^2}{\Omega^2u_0}=\frac{a}{4\sqrt{1+1/a}} .
$$

The margin crosses zero at $a^3-16a-16=0$, namely $a=4.42863949$. This is a sequence of local equilibria. A uniform vector field has anisotropic stress. This calculation does not describe an exact isotropic universe with a dynamically important vector, or establish how quickly an unstable mode grows in an expanding background.

## 5. Expansion without the imposed vector

Now take spatially flat homogeneous expansion with $F=0,\chi=0$. Variation of $\theta$ gives $a^3\nu=\nu_0$. At this fixed conserved number the record action per comoving volume is $-\nu_0 D-\lambda\nu_0^2/(2a^3)$. Hence the record energy per normalized carrier $e=V^2/D$ is constant. Its kinetic energy and stored deformation can interchange even as the volume expands. The material stress gives

$$
\boxed{\rho=\nu_0 e\,a^{-3}+\tfrac12\lambda\nu_0^2a^{-6},
\qquad p=\tfrac12\lambda\nu_0^2a^{-6}.}
$$

This satisfies $\dot\rho+3H(\rho+p)=0$. With $M_{\rm Pl}=1$, no visible matter or cosmological constant, and $a(0)=\nu_0=\lambda=1$, Friedmann's equation integrates to $a^3=1+\sqrt{3(e+1/2)}\,t+3et^2/4$. Starting at $r=0.9$ at rest, $e=\cosh(0.9)$. Direct evolution reaches $a=10$ at $t=29.387393$ with $p/\rho$ falling from 0.258654 to 0.000349. The maximum relative discrepancy in $a^3$ is below $5\times10^{-14}$ on the primary run.

The leading term dilutes like nonrelativistic matter because a conserved stock retains energy per carrier. The other term provides positive pressure. The sector alone does not drive accelerated expansion. Identifying it with dark matter would additionally require a production mechanism, perturbation growth, abundance, clustering and observational tests. A vacuum energy would still enter independently.
