# What would distinguish the proposed record from conventional fields?

The [pinned candidate](https://github.com/ryangrvr/TestingGRUT/blob/f54a815375af6092f68bebc8aa0753a44bc8d6eb/books/GRUT_WORKING_THEORY.md) contains both a neutral model and two earlier photon hypotheses. Keep their charge assignments separate. This is a constructed comparison at classical or tree level. It uses no new event data.

[Algebra and numerical checks](comparator.py) · [Results](comparator.json) · [Photon conventions](../observational_checks/REPORT.md#3-a-real-photon-comparison)

## The two linking equations carry different information

When $P_n>0$ and $n<C$ the fixed-count exclusion law gives

$$
R_n=\frac{P_{n+1}}{P_n}=\frac{C-n-M}{C-n},\qquad
\frac{C-n}{C}(1-R_n)=\frac{M}{C}.
$$

The second expression is the assigned service rate. The program verified 45,760 admissible positive-occupation cases through $C=64$ with exact rational arithmetic. This is an implementation identity. An independently measured hazard still tests exclusion against independent occupancy or a barrier. With $C=18,M=9,n=5$ the ratio is $4/13$. No ratio is defined after the conditioning event has vanished.

For the frozen-density record let $f$ come from service trials. At fixed volume and shear the conditional prediction is

$$
f\left[(\mu/\Omega)^4-1\right]=\frac{B^2}{3C\epsilon_0}.
$$

Fix the kinetic law, calibration, population, background and receiver before reading $\mu$. If the same $C,\epsilon_0$ apply at two populations, $f_i[(\mu_i/\Omega_i)^4-1]/B_i^2$ must agree. At one population the following independent two-field test cancels the absolute energy scale and common frequency units.

$$
\mathcal R(B)=\frac{\mu(2B)^4-\Omega^4}{4[\mu(B)^4-\Omega^4]}=1.
$$

Use the same branch at both fields, nonzero denominator, and a separate vacuum measurement. Near zero field the subtraction can be poorly conditioned. A unit ratio alone does not select the model. Repeating the test at different independently determined populations would also test its proposed stock dependence.

## Vacuum degeneracy

Write $M=M_{\rm BI}$, $X=F^2/4$, $Y=F\widetilde F/4$ up to orientation, $x=X/M^4$, $y=Y/M^4$. With $t$ the fraction of the static quartic assigned to a Born–Infeld contact, its Lagrangian in units of $M^4$ is

$$
L_t=\frac{1-\sqrt{1+2tx-t^2y^2}}{t},\qquad L_0=-x.
$$

For a parity-complete comparator take a real scalar $\phi$ and pseudoscalar $a$, ordinary canonical kinetic terms, equal vacuum mass $\Omega$, and couplings $g(\phi X+aY)$, $g=\sqrt{\alpha}\,\Omega/M^2$, $t=1-\alpha$. A single real linearly coupled scalar contributes a rank-one outer product to the quadratic form in $X,Y$. A nonzero exchange contribution in **both** independently matched parity channels needs rank two. Matching only an unpolarized yield is a weaker requirement.

In the minimal model, eliminating both stationary fields adds $\alpha(x^2+y^2)/2$. At tree level each vacuum exchange makes that same contribution times the propagator factor. In the archived $++\to++$ normalization, away from the width region, with $v=s/\Omega^2$,

$$
\widehat{\mathcal M}=1-\alpha+\frac{\alpha}{1-v}.
$$

Thus $\alpha=1$ and $1/2$ reproduce the complete split and determinant vacuum curves, respectively, including 2 and 1.5 at half the pole invariant. Each parity has the same photon coupling and hence the same tree photon width as its counterpart. Under the same branching and acceptance assumptions the archived yield comparison cannot separate the mechanisms. There is no new CMS exclusion here. The parameter $\alpha$ was selected for each comparison.

The minimal comparator is distinguishable with one more static coefficient. If $L(B)=-B^2/2+c_4B^4+c_6B^6+\cdots$, the target gives $-c_6/(4c_4^2)=1$. The two minimal alternatives give $(1-\alpha)^2=0,1/4$. An allowed scalar self-interaction or a local sixth-order photon term can change this test.

## Match the entire static curve too

Allow one specified field-dependent mass. Define dimensionless $u=\Omega\phi/M^2$, $v_a=\Omega a/M^2$, with the kinetic terms still canonical in the original fields. Take the algebraic Lagrangian

$$
L=L_t+\sqrt{\alpha}(xu+yv_a)-\tfrac12 A(x,y)(u^2+v_a^2),
\quad A=\frac{\alpha}{2[c_1(x,y)-c_t(x,y)]},\qquad
c_t=\frac{t}{1+tx+\sqrt{1+2tx-t^2y^2}}.
$$

Work near the vacuum on the regular branch with $A>0$. Since $L_t=-x+c_t(x^2+y^2)$ and $A(0,0)=1$, elimination gives exactly $L_1$. The mass dependence introduces no new tree four-photon vertex with only external photons. Both completions have the previous vacuum amplitudes. This new function was designed for the match. It adds a physical assumption.

For $b=B/M^2$, set $p=\sqrt{1+b^2}$ and $q=\sqrt{1+tb^2}$. At zero electric field,

$$
A=\frac{(p+q)(p+1)(q+1)}8,\qquad
\epsilon_\parallel=p-\frac{\alpha b^2}{A}.
$$

The relaxed parallel dielectric is $p$. Relaxing $v_a$ adds $\alpha b^2/A$ to its clamped value. At fixed magnetic flux and **fixed electric displacement**, the even mode has no linear electric mixing. The odd coordinate induces a compensating electric field. The two squared gaps in vacuum units are

$$
\mu_{\rm even}^2/\Omega^2=A,\qquad
\mu_{\rm odd}^2/\Omega^2=A+\alpha b^2/\epsilon_\parallel=Ap/\epsilon_\parallel.
$$

Taking both second derivatives at fixed electric field would miss the odd shift. Independent differentiation checked the Legendre correction and 153 static points per comparator. At $b=1$ the clamped transverse propagation speeds squared for perpendicular incidence are positive and below one in both examples. These are local checks. No all-background ultraviolet consistency claim follows.

| Fixed law | Gaps at $b=1$ in vacuum units | $\mathcal R$ from $b=1/2,1$ |
|---|---|---|
| Original split | 1.189207, 1.189207 | 1 on both branches |
| Matched ordinary fields, $\alpha=1$ | 1.207107, 1.682522 | 1.089176, 1.822233 |
| Earlier determinant | 0.992558, 1.007498 | Governed by its own gap law |
| Matched ordinary fields, $\alpha=1/2$ | 1.331065, 1.487759 | 1.295339, 1.351199 |

The determinant entries use the two archived $k\to0$ eigenvalues. The table concerns the gapped coordinates. A photon receiver can lose its residue in a zero-momentum limit. A test needs a record readout or a controlled finite-momentum extrapolation, an independent static calibration and a resolved background. No accessible apparatus for order-one $B/M^2$ at the quoted collider scales has been demonstrated. A field-dependent kinetic term could fit a chosen gap while preserving these static and vacuum matches. These ratios discriminate the specified models. They do not identify a unique underlying mechanism.
