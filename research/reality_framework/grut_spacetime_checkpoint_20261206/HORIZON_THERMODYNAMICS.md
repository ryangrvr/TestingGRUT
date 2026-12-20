# What organizational entropy can contribute to horizon thermodynamics

6 December 2026. This calculation uses ordinary local quantum field theory and the thermodynamic derivations of Einstein dynamics. The goal is to see whether the finite-bath and access results in the Working Theory can fix an input to those derivations. It gives a constraint on which entropy can enter a candidate gravitational law, and an explicit entropy difference at matched gravitational data. [Spacetime checkpoint](README.md) · [Working Theory, Chapter 7](https://github.com/ryangrvr/TestingGRUT/blob/2bfef8edf532bdd6777bc069a2d4a9eb5427379b/books/GRUT_WORKING_THEORY.md#chapter-7-resources-timing-and-solvency)

## What the reversible local derivation needs

Take $c=k_B=1$ and keep $\hbar$ explicit. On a local Rindler horizon choose an affine null generator $k^a$ and affine parameter $\lambda$ ending at $p$ with $\lambda=0$. The approximate boost is $\xi^a=-\kappa\lambda k^a$. Require vanishing expansion and shear at $p$. To leading order on a short past segment, the Raychaudhuri equation and the boost energy flux give
$$
\delta A=-\int\lambda R_{ab}k^ak^b\,d\lambda\,dA,\qquad
\delta Q=-\kappa\int\lambda T_{ab}k^ak^b\,d\lambda\,dA .
$$
With the Unruh temperature $T_U=\hbar\kappa/(2\pi)$, a universal entropy per area $\eta$, and the reversible assumption $\delta Q=T_U\,\eta\,\delta A$ on every such horizon, the null contractions agree with coefficient $2\pi/(\hbar\eta)$. Since the relation holds for all null vectors, conservation of $T_{ab}$ and the Bianchi identity give
$$
G_{ab}+\Lambda g_{ab}=\frac{2\pi}{\hbar\eta}T_{ab},
\qquad
G=\frac{1}{4\hbar\eta}.
$$
This derives the field-equation form conditionally, with $\Lambda$ an integration constant. Local Lorentzian geometry, boost thermality, the entropy-area law and its coefficient are inputs. [Jacobson, local horizon thermodynamics](https://arxiv.org/abs/gr-qc/9504004)

A smooth record-dependent density $\eta(x)$ faces a separate local constraint. For $S[\Sigma]=\int_\Sigma\eta(x)\,dA$, its derivative on a generator is $dS/d\lambda=\int_\Sigma(\dot\eta+\eta\theta)dA$. At the same equilibrium point $\theta=0$, the term $k^a\nabla_a\eta$ contributes at first order in the affine segment length, whereas $\delta Q/T_U$ starts at second order for a regular stress tensor and a boost vanishing at $p$. Reversible matching for every null direction therefore requires $k^a\nabla_a\eta=0$ for every $k^a$, hence $\nabla_a\eta=0$. A varying entropy density needs a different equilibrium condition, an entropy production term or other changes in the premises. The nonequilibrium derivation for curvature-dependent entropy already illustrates that distinction. [Eling, Guedens and Jacobson](https://arxiv.org/abs/gr-qc/0602001)

The matter entropy and access data at fixed metric also leave the value of $\eta$ free. One may keep the same continuum matter theory, vacuum state, modular flow, and relative entropies on flat space while varying the finite Einstein–Hilbert coefficient of the gravitational effective action. With a corresponding flat reference solution, the change affects the metric's response to a source and the area term in generalized entropy. It leaves the fixed-background matter comparison identical. Matter-loop renormalization of the area term does not fix this finite gravitational matching parameter. An independent ultraviolet or gravitational input is needed to derive it. [Entropy and coupling renormalization](https://arxiv.org/abs/hep-th/9401070)

## What carries across from the finite-bath ledger

For a product input of a system and a Gibbs bath, a joint unitary yields the exact finite-bath relation $\beta\Delta Q=\Delta S_{\rm erased}+I(S':B')+D(\rho'_B\Vert\tau_B)$, with positive heat counted into the bath. This identity uses a specified reservoir state and energy operator. GRUT's finite-bath calculations share that structure. For a small change along a finite Gibbs family, the last term starts as $(\Delta Q)^2/[2\,\mathrm{Var}_{\tau_B}(H_B)]$. That follows by expanding the log partition function to second order in inverse temperature. The variance is an independent property of the bath. A horizon is specified by a region and its observable algebra, and assigning it a finite-bath variance would require a physical regulator and an independently matched reservoir. [Reeb and Wolf](https://arxiv.org/abs/1306.4352)

On a fixed algebra with reference state $\omega_0$, the corresponding exact statement for density matrices at a faithful regulator is
$$
\Delta S_{\rm matter}
=\Delta\langle K_0\rangle-D(\rho\Vert\rho_0),
\qquad K_0=-\ln\rho_0 .
$$
The relative entropy has a continuum definition even when the individual entropies do not. Its first derivative about a regular reference vanishes. This is why the entanglement first law is a first-order statement. For a vacuum ball of radius $R$ in a four-dimensional conformal theory, the vacuum modular Hamiltonian is a weighted energy integral with weight $2\pi(R^2-r^2)/(2R\hbar)$. For a nearly constant perturbation of energy density this gives $\delta\langle K_0\rangle=(2\pi/\hbar)(4\pi R^4/15)\delta T_{00}$. The leading fixed-volume area variation in a tangent rest frame is $-(4\pi R^4/15)\delta G_{00}$ about the matched reference. Combining them with the area entropy and *postulating stationarity* yields the same coefficient $2\pi/(\hbar\eta)$ in the conformal, first-order case. At finite change the relative entropy, geometric corrections and the physical identification of the algebras matter. In particular the relative-entropy term by itself is a difference between modular energy and matter entropy at fixed reference. [Jacobson, entanglement equilibrium](https://arxiv.org/abs/1505.04753)

The area coefficient in this comparison follows by expanding the tangent rest slice's geodesic ball. With intrinsic spatial scalar curvature $\mathcal R$ at its center, $V=4\pi R^3(1-\mathcal R R^2/30+\cdots)/3$ and $A=dV/dR$. Holding $V$ fixed gives $\delta R=R^3\delta\mathcal R/90$ and $\delta A|_V=-4\pi R^4\delta\mathcal R/30$ at leading order. The extrinsic curvature vanishes at the center of the tangent slice in the equilibrium comparison, so the geometric Gauss relation gives $\delta\mathcal R=2\delta G_{00}$ there.

The 2026 result *From Quantum Relative Entropy to the Semiclassical Einstein Equations* relates coherent-state relative entropy to horizon flux by modular methods on a bifurcate Killing horizon, and uses the Bekenstein–Hawking proportionality to relate that flux to area. Its coherent-state result and the independent area input are both relevant here. The following comparison probes the extension from the coherent case to a mixture at the **same** flux. [Published derivation](https://doi.org/10.1103/lmq8-nsty)

## A continuum test at matched stress and modular heat

Use the Minkowski vacuum of a free real scalar, the right Rindler wedge $W$, and a smooth Weyl displacement $U_f$ supported inside $W$ with finite boost energy. Let $\omega_+$ and $\omega_-$ be the normal wedge states obtained by opposite displacements, and let $\bar\omega=(\omega_++\omega_-)/2$. Their difference is whether a binary field displacement is fixed or averaged over. A mixture is an admissible state under closed evolution. A retained classical preparation label can represent it in a larger description, with the label's physical support kept outside the gravitational comparison.

Field reflection $\gamma$ sends $\phi$ to $-\phi$, preserves the vacuum and interchanges $\omega_\pm$. Every stress-tensor observable is even under this symmetry. The preparations $\omega_+$ and $\bar\omega$ thus agree on all stress-tensor correlation functions, as well as on their one-point stress and vacuum modular energy. On the fixed background the boost energy increment is
$$
q_W=\frac{2\pi}{\hbar}\int_{t=0,\,x>0}x\,
 \Delta\langle T_{00}\rangle\,d^3x .
$$
Here the free scalar uses the stress convention of the wedge calculation and the displacement data are supported away from the wedge edge. By the vacuum modular boost and the coherent-state relative-entropy formula,
$$
D_W(\omega_\pm\Vert\omega_0)=q_W .
$$
In a factorizing regulator a wedge-local unitary leaves the wedge entropy unchanged. The algebraic relative-entropy statement gives the regulator-independent comparison used below. [Casini, Grillo and Pontello](https://arxiv.org/abs/1903.00109)

Donald’s relative-entropy identity for the binary ensemble, with the excitation first in $D(\cdot\Vert\cdot)$, gives
$$
D_W(\omega_+\Vert\omega_0)-D_W(\bar\omega\Vert\omega_0)
=\chi_W,\qquad
\chi_W=\tfrac12 D_W(\omega_+\Vert\bar\omega)+
       \tfrac12 D_W(\omega_-\Vert\bar\omega).
$$
The two terms defining $\chi_W$ are equal by field reflection. This is the Holevo information of the sign in the wedge, with $0<\chi_W\le\ln2$ for distinct local displacements. In a common regulator it is also the extra matter entropy of the mixture relative to either sign at the same $q_W$. Extending the fixed-volume stationarity condition to exact finite saturation with full matter entropy would require $\eta(\Delta A_{\rm mix}-\Delta A_{+})=-\chi_W$. That would give different areas at matched stress. The ordinary entanglement first law remains valid for first-order variations about the reference. [Relative entropy identities for normal states](https://msp.org/pjm/1981/96-1/pjm-v96-n1-p08-s.pdf)

There is a direct observable bound without assigning an entropy to the unregulated wedge vacuum. For a smeared field quadrature inside $W$, scale the vacuum variance to one and choose a displacement giving the means $\pm d$. The measured laws are $p_\pm(y)=\mathcal N(\pm d,1)$ and $p_+/[(p_++p_-)/2]=e^{dy}/\cosh(dy)$. Data processing gives the continuum bound
$$
\chi_W\ \ge\
d^2-\mathbb E_{Y\sim\mathcal N(d,1)}[\ln\cosh(dY)].
$$
For $d=1$ this gives $0.33683082$ nats. Using only the sign of the quadrature gives the weaker bound $\ln 2-h_2(\Phi_{\rm N}(-1))=0.25571394$ nats, with $\Phi_{\rm N}$ the standard normal distribution function. These are calculations for an ideal physical field observable. They give a bound on the entropy gap, with no inferred metric shift. Gaussian quadrature and the binary distribution check use vacuum statistics and one standard deviation of coherent displacement.

## Which entropy is available to gravity

Let $\mathcal A^+$ be the part of the wedge algebra fixed by $\gamma$. The average $E_+(O)=(O+\gamma(O))/2$ is a normal conditional expectation, and both $\bar\omega$ and the vacuum extend their restrictions to $\mathcal A^+$ through $E_+$. Monotonicity under restriction and under this extension gives equality for the relative entropy of the two extended states,
$$
D_W(\bar\omega\Vert\omega_0)
=
D_{\mathcal A^+}(\omega_+|_{\mathcal A^+}\Vert\omega_0|_{\mathcal A^+}).
$$
Thus the part removed by restricting this comparison to even observables is exactly $\chi_W$. This is an algebraic access statement. The full set of physically measurable metric effects may be smaller than this even algebra.

If the matter–gravity dynamics and the metric instruments respect field reflection, the same equivalence holds for every subsequently measured metric statistic. For a metric effect $M$ and common evolution $\mathcal U$ with this symmetry, the pulled-back effect $\mathcal U^\dagger M\mathcal U$ is even, so $\omega_+$ and $\bar\omega$ give the same probability. The usual semiclassical equality of metric response follows already from the common stress tensor. This stronger statement applies within a symmetry-respecting quantum description as well. It assumes matched initial metric and probe data and a detector without a field-sign reference. It is a claim within the specified matter–gravity theory, with no assumption about exact global symmetries of a microscopic quantum gravity.

For a proposed entropy correction, this gives a concrete constraint. A term that uses the full wedge entropy gap as a gravitational source would split two preparations that the declared gravitational observables cannot distinguish. A relevant entropy must at least agree on states that coincide on the observables available to the hypothesized gravitational coupling. Restriction to a specified invariant algebra achieves that for this comparison. It leaves the size of the area coefficient, locality of a proposed source, and the actual algebra selected by gravity to be derived. The familiar first-order horizon laws, the finite-bath entropy balance and the continuum entropy gap fit together without adding a metric degree of freedom. There is no independently derived new curvature response in this test, so the foundational verdict stays B/C. [Foundational reopening criteria](https://github.com/ryangrvr/TestingGRUT/blob/54ef3edfc186dcaa86307e3b91fd59220e302a0d/research/reality_framework/grut_s2_final_synthesis_20261128/RESEARCH_REOPENING_CRITERIA.md)
