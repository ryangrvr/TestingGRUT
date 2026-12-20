# GRUT shared gravity and relative response

7 December 2026 · TestingGRUT PR #35 · Foundational verdict B/C

Two physical sectors can share a long-range gravitational response and retain records of which sector was disturbed. An autonomous quadratic law gives an example with one normalizable massless mode and a continuous spectrum that carries the difference between the sectors. The same spectrum sets their static force contrast, their time-dependent response and the strength of their quantum records. Those connections survive when the old GRUT numerical inputs are discarded.

The flat-space result admits a linear spin-2 realization. Its straightforward de Sitter continuation fails the helicity-zero stability test. A covariant effective realization with one Einstein metric and a relative scalar continuum passes the corresponding vacuum check and gives a different relation between force and light bending. It takes the Einstein action and the second matter sector as inputs. Its observable is a fixed response shape and a relation between receivers, with an unmeasured physical scale. Both the positive result and the failed continuations are part of the working theory.

## The constraint from the original draft

The original *GRUT_TOE_upload 2* used an exponential response in time and a factor $1+\alpha/[1+(\tau k_{\mathrm{phys}})^2]$ in a cosmological quasi-static calculation. Its physical intuition was that inaccessible degrees of freedom could carry history while the full law stayed fixed. The relaxation time, impedance, decoherence frequency and cosmological fits are outside this calculation. The question here is whether the two response forms can describe one passive, Lorentz-invariant flat vacuum.

Fix independently normalized source channels $A,B$, together with their physical receiver couplings. Work in a fixed positive exchange channel, such as conserved transverse traceless stress. Assume a stable translation-invariant vacuum, Lorentz-invariant nonlocal response, a positive physical spectrum, and independent calibration or subtraction of local contact terms. In units $c=1$, put $s=|\mathbf k|^2-(\omega+i0)^2$. The spectral representation and its dimensionless response at spacelike momentum $Q>0$ are

$$
D(s)=\frac{Z}{s}+\int_{0^+}^{\infty}\frac{d\Sigma(u)}{s+u},
\qquad
F(Q)=Q^2D(Q^2).
$$

Each pole residue and the measure are positive semidefinite matrices. Inserting physical intermediate states writes each contribution as a Gram matrix of source amplitudes. For $Q_H>Q_L$,

$$
\Delta F=F(Q_H)-F(Q_L)
=\int_{0^+}^{\infty}
\frac{u(Q_H^2-Q_L^2)\,d\Sigma(u)}{(Q_H^2+u)(Q_L^2+u)}
\succeq 0 .
$$

Consequently,

$$
|\Delta F_{AB}|^2\leq \Delta F_{AA}\Delta F_{BB}.
$$

A probe's own normalized response can only strengthen toward shorter distances in this class. A mixed response can strengthen toward longer distances because a state may couple to the two sources with opposite signs. That gain requires changes in both diagonal responses. If either diagonal is constant across a band, there is no mixed gain there. If both sectors are interchangeable, the visible-sector diagonal change is at least as large as the mixed gain in the same normalization. If $F(Q_H)$ has exact rank one in the common direction for all the calibrated sources, its perpendicular directions have zero spectral weight and cannot acquire a response at smaller $Q$. This uses the positivity of the physical exchange spectral measure. Similar methods restrict attempts to modify long-wavelength gravity. [Niedermann and Padilla, *Gravitational Mechanisms to Self-Tune the Cosmological Constant*](https://arxiv.org/abs/1706.04778)

There is an immediate sign test on the older response. If $1+\alpha/(1+\tau^2Q^2)$ with $\alpha>0$ describes a flat-space diagonal in the above normalization, its propagator is

$$
\frac{1+\alpha}{s}-\frac{\alpha}{s+\tau^{-2}}.
$$

The massive pole has negative residue for every positive $\alpha$. The original use on FLRW is a separate curved-background claim. Converting it into a flat vacuum law by replacing a physical wavenumber with frequency requires a physical derivation.

There is also a difference in analytic structure. With Fourier transform $\int dt\,e^{i\omega t}$, the causal exponential has transform $(1-i\omega\tau)^{-1}$ and its pole is at $-i/\tau$. The draft places this pole in the upper half plane despite using this transform. At imaginary frequency $\omega=iQ$ and $\mathbf k=0$, the complete causal factor is $(1+\tau Q)^{-1}$. Lorentz-invariant continuation of this factor gives $(1+\tau\sqrt{s})^{-1}$, with the retarded branch. The real part on the real frequency axis cannot independently specify a rational spatial exchange. Putting this exponent's positive enhancement into a diagonal also fails monotonicity. The same time dependence is possible in a mixed channel.

## A local law that supplies the spectrum

Assign real coordinates $u_{j,A},u_{j,B}$ to the two sectors at internal level $j=0,\ldots,N$ and ordinary spatial point $\mathbf x$. Sector interchange sends the relative coordinate $u_{j,-}=(u_{j,A}-u_{j,B})/\sqrt{2}$ to its negative and fixes the common coordinate $u_{j,+}=(u_{j,A}+u_{j,B})/\sqrt{2}$. The physical port is level zero. In each channel the same link law acts at every level,

$$
H_\pm=\frac12\int d^3 x\left[
\sum_{j=0}^{N}\!\left(\frac{\pi_{j,\pm}^2}{w_{j,\pm}}+
w_{j,\pm}|\nabla u_{j,\pm}|^2\right)
+\frac{\rho}{d}\sum_{j=0}^{N-1}
(u_{j+1,\pm}-r_\pm u_{j,\pm})^2
\right].
$$

Here $w_{0,\pm}=B_\pm>0$, $w_{j,\pm}=\rho d>0$ for $j>0$, $r_+=e^{-md}$, $r_-=1$, and $\rho,m,d>0$. Equivalently the matrix in the original sector basis transfers the relative component with unit weight and the common component with weight $e^{-md}$. Level $j$ labels physical fields. The laws of ordinary spatial propagation are supplied in the gradient and kinetic terms. No process selects the number of spatial dimensions in this model. Without the probing source, the Hamiltonian is autonomous, bounded below and conservative. With a source, the response is to the interaction with the physical port. Retarded boundary conditions describe an unexcited incoming continuum. The mathematics relates to localization in clockwork models and boundary propagation into an infinite internal direction. [Giudice and McCullough, *A Clockwork Theory*](https://arxiv.org/abs/1610.07962) · [Dvali, Gabadadze and Porrati, *4D Gravity on a Brane in 5D Minkowski Space*](https://arxiv.org/abs/hep-th/0005016)

Each zero mode must annul every spring, so $u_{j,\pm}=r_\pm^j u_{0,\pm}$. Its boundary pole residue is

$$
Z_\pm(N)=\left(B_\pm+\rho d\sum_{j=1}^N r_\pm^{2j}\right)^{-1}.
$$

At fixed $d$, the common mode retains finite norm as $N\to\infty$. The relative mode has residue $1/(B_-+\rho Nd)$ and disappears from the boundary spectrum in that limit. If both channels have unit transfer, neither has a surviving isolated pole. If both have exponentially localized transfer, two massless poles survive. Sector interchange alone permits all three cases. The declared local transfer rule selects one shared pole.

Take $d\to 0$ with a half-line in $y=jd$. Its link energy contains $(\partial_y u+m_\pm u)^2$ with $m_+=m$ and $m_-=0$. At Euclidean $s>0$ the bulk solution at fixed port displacement is $u(y)=u(0)e^{-y\sqrt{s+m_\pm^2}}$. Substitution into the action gives

$$
D_+(s)=\frac{1}{B_+s+\rho(\sqrt{s+m^2}-m)},\qquad
D_-(s)=\frac{1}{B_-s+\rho\sqrt{s}} .
$$

The common pole is $Z_c=(B_++\rho/(2m))^{-1}$. The relative continuum extends to zero invariant mass, while the common continuum begins at $m$. The measurable crossover and relaxation rate is $\gamma=\rho/B_-$. At $Q\ll m$, $0\leq F_+(Q)/Z_c-1\leq Q^2/(4m^2)$. The two boundary fields give $F_{AA}=F_{BB}=(F_++F_-)/2$, $F_{AB}=(F_+-F_-)/2$ and

$$
F_-(Q)=\frac{1}{B_-}\frac{Q}{Q+\gamma},
\qquad
2m(Z_c^{-1}-B_+)=\rho=B_-\gamma .
$$

Thus a common pole, its continuum threshold and its high-momentum normalization constrain the relative crossover when the relative normalization is independently measured. The two sides of this identity use the same local stiffness. In principle they can be compared without observing the internal fields individually. When $Z_c>B_-^{-1}$ and $\gamma\ll Q\ll m$, the mixed response has an intermediate plateau $(Z_c-B_-^{-1})/2$. Its low-momentum value is $Z_c/2$. For the dimensionless illustration $(B_+,B_-,\rho,m)=(1,3,1,8)$, scanning from $Q=\gamma/20$ to $4\gamma$ reduces the mixed response by $0.12520717$ and increases the diagonal by $0.12558648$. The matrix bound is nearly saturated because the relative continuum supplies most of the change.

## Response and records from the same closed law

In either channel the continuum measure $d\Sigma_\pm=\sigma_\pm(u)\,du$ above $u=m_\pm^2$ has density

$$
\sigma_\pm(u)=\frac{\rho\sqrt{u-m_\pm^2}}
{\pi\big[(B_\pm u+\rho m_\pm)^2+\rho^2(u-m_\pm^2)\big]} .
$$

It has positive weights and obeys $Z_\pm+\int\sigma_\pm(u)\,du=1/B_\pm$, with $Z_-=0$. At zero spatial momentum $1-B_-sD_-(s)=\gamma/(\gamma-i\omega)$. Its normalized step response is $1-e^{-\gamma t}$ for $t\geq0$. The exact finite-chain step is $B_-\sum_\ell z_\ell[1-\cos(\mu_\ell t)]$, with mode masses $\mu_\ell$ and residues $z_\ell$. Energy-conserving evolution produces a relaxing *port response* when the internal waves have space to propagate away. A finite closed chain can return a signal. For internal length 24 and spacing 0.025, the largest discrepancy from the half-line step at the six declared times up to $6/\gamma$ is $0.00127241$. Define the vacuum noise by $S(t)=\langle\{\delta u(t),\delta u(0)\}\rangle/2$ for each pair of ports. Its Fourier spectrum for positive frequency is $S(\omega,\mathbf k)=\hbar\,\mathrm{Im}\,D_R(\omega,\mathbf k)$.

For $p=\sqrt{\omega^2-|\mathbf k|^2}$ between 0 and $m$, and $\omega>0$, only relative modes contribute continuous noise. This gives $S_{AA}=S_{BB}=-S_{AB}$, with

$$
\frac{S_{AA}}{\hbar}=\frac{\rho}{2p(B_-^2p^2+\rho^2)} .
$$

The negative cross spectrum is accompanied by positive noise in both ports. The common receiver has zero continuous noise in this band. The massless pole lies at the separate light-cone boundary.

For an explicit record test, let two histories drive the two ports with sources $(f,0)$ and $(0,f)$ in one real spatial mode $|\mathbf k|=\gamma$. They have identical common sources and put opposite coherent displacements in the relative modes. With unit normalized source $\widetilde f(E)=e^{-E^2/(2\gamma^2)}$, the relative state overlap has modulus $e^{-\Gamma}$, where

$$
\Gamma=\frac{1}{2\hbar}\int_0^\infty
\frac{\sigma_-(u)|\widetilde f(E)|^2}{E}\,du,\qquad E=\sqrt{\gamma^2+u}.
$$

This follows from the vacuum-to-coherent-state response of each forced oscillator and multiplication of their overlaps. In the illustration with $\hbar=1$, $\Gamma=0.07066381$, the ideal full relative-mode receiver has trace distance $0.36303605$, and each history supplies $0.01310827$ units of energy to the relative modes. The two common-mode states are identical. The record calculation assumes ideal source histories and access to the relative state, and supplies no guarantee for a restricted detector. These are perturbative quantum records in a specified physical channel.

## The gravitational interpretation and the cosmology failure

For a flat-space spin-2 realization, replace each free kinetic term by the quadratic Einstein kinetic term and each spring by the Fierz–Pauli quadratic form of $h_{j+1}-r_\pm h_j$. The field-index diagonalization is the same as above. It gives the massless graviton for every normalizable zero eigenvector and positive-mass Fierz–Pauli modes for the rest. Couple the boundary tensors to separate conserved stresses. At $Q\to0$ on Minkowski space the exchange is that of linearized GR with a single stress sum and residue $Z_c$. The tensor propagator is a controlled quadratic realization, while the nonlinear Einstein vertex and the physical dictionary for the second stress tensor are open. [Hinterbichler, *Theoretical Aspects of Massive Gravity*, Sections 2–4](https://arxiv.org/abs/1105.3735)

The massive spin-2 trace projector has coefficient $1/3$, whereas the massless projector has $1/2$. For slow matter and traceless light scattering off the same source, define the normalized responses so they agree for the shared GR pole. The massive contribution to the slow response is $4/3$ times its light response. Across any two momenta the flat quadratic tensor model therefore gives

$$
\Delta F_{\mathrm{slow}}=\frac43\Delta F_{\mathrm{light}}.
$$

This holds for the same physical source and for linear exchange after subtracting matched local terms. For the example, if Solar System force calibration and delay probes are both in the short-distance linear plateau, the effective PPN $\gamma_{\mathrm{PPN}}-1$ equals $-5/28$. This follows from $\gamma_{\mathrm{PPN}}=2F_{\mathrm{light}}/F_{\mathrm{slow}}-1$. Such a plateau is incompatible with the Cassini result $(2.1\pm2.3)\times10^{-5}$. No physical length or nonlinear Solar System solution is assigned here. A spectrum that crosses the observation's band needs an explicit force and propagation fit instead of the constant-PPN comparison. [Bertotti, Iess and Tortora, Cassini measurement](https://doi.org/10.1038/nature01997)

The direct de Sitter continuation keeps this mass operator and uses the de Sitter Fierz–Pauli kinetic operator for each spin-2 mode. The relative continuum always contains $0<\mu^2<2H^2$ for $H>0$, so it has negative-norm helicity-zero states. The fraction of its port spectral weight in the forbidden band is $(2/\pi)\arctan(\sqrt{2}H/\gamma)$, or 8.9439% at $H/\gamma=0.1$. Even arbitrarily small nonzero weight is a failure of this continuation. This is a bound on the extension with the unchanged four-dimensional spectrum. It constrains any attempt to claim stable cosmic gravity from the Minkowski calculation alone. [Higuchi, *Forbidden mass range for spin-2 field theory in de Sitter spacetime*](https://doi.org/10.1016/0550-3213(87)90691-2)

## A covariant effective law with a relative scalar

One way to keep the response structure and pass the vacuum stability check is to use a scalar for the relative channel. Supply the measured Einstein metric $g$, let $\theta(x,y)$ be a real scalar on the internal half-line, and write $\theta_0=\theta(x,0)$. In units $c=\hbar=1$ with the reduced Planck mass $M_{\mathrm{P}}$, the effective action is

$$
\begin{aligned}
S={}&\frac{M_{\mathrm{P}}^2}{2}\int d^4x\sqrt{-g}\,(R-2\Lambda)\\
&-\frac{M_{\mathrm{P}}^2}{2}\int d^4x\sqrt{-g}\left[
B_-g^{\mu\nu}\partial_\mu\theta_0\partial_\nu\theta_0+
\rho\int_0^\infty dy\,\big(
g^{\mu\nu}\partial_\mu\theta\,\partial_\nu\theta+(\partial_y\theta)^2\big)\right]\\
&+S_{\mathrm{m}}[\psi_A,e^{2\theta_0}g]+S_{\mathrm{m}}[\psi_B,e^{-2\theta_0}g].
\end{aligned}
$$

The two matter actions are copies in this declared law, and their interchange sends $\theta$ to $-\theta$. The conformal weights $\pm1$ in the chosen field normalization are specified. The relative scalar is sourced by the difference of the two matter traces. At $\theta=0$ with equal traces throughout the history, the Einstein equation sourced by the sum holds exactly at the classical level. Around vacuum or this background in the weak flat limit, retarded relative exchange is $M_{\mathrm{P}}^{-2}D_-$ for the declared source. The unmodified relative mass operator is nonnegative. In vacuum de Sitter it gives ordinary minimally coupled scalar modes of nonnegative $\mu^2$, with positive time kinetic terms and the usual local wave speed. The Minkowski odd-channel continuum thus survives the *linear vacuum* stability check when it is scalar. Stability and predictions for an evolving matter background still depend on the two stress histories. This replaces the all-tensor extension for the covariant effective comparison. It supplies no microscopic derivation of the matter copies, the Einstein action, $M_{\mathrm{P}}$, $\Lambda$, or the portal strength. The two-channel scalar–Gauss–Bonnet timing law remains a separate archived comparison.

Define $G_N=(8\pi M_{\mathrm{P}}^2)^{-1}$ using the long-wavelength or trace-balanced GR response. A point source of calibrated slow matter changes the potential for another slow mass by the scalar contribution with charge sign $a_A=+1$, $a_B=-1$. Linear force coefficients in momentum space, normalized to the GR coefficient, and the calibrated light response are

$$
\mathcal F_{XY}(Q)=1+2a_Xa_Y F_-(Q),\qquad \mathcal L_{XY}(Q)=1 .
$$

The factor two follows from the Newtonian Einstein potential $-\delta\rho/(2M_{\mathrm{P}}^2 Q^2)$ and the scalar potential $-a_X a_Y D_-(Q^2)\delta\rho/M_{\mathrm{P}}^2$. The linear scalar changes the conformal metric seen by clocks and slow matter. Its contributions to the two metric potentials cancel in light bending, and its stress in the Einstein metric is quadratic about vacuum. At the crossover $Q=\gamma$ with $B_-=3$, the same-sector slow response is $4/3$, the mixed-sector slow response is $2/3$, and the light response is unity. The two slow shifts are opposite and the low-momentum limit is GR for every entry. A compensated equal-and-opposite perturbation of the two mass densities has zero linear lensing source and an odd slow-matter response. An unscreened Solar System entirely on the short-distance plateau of this illustration would have $\gamma_{\mathrm{PPN}}-1=-0.8$, also incompatible with Cassini under that condition.

An independent physical determination of the scale remains open. The same-sector force in both constructions weakens toward longer wavelengths. Even with sector $B$ inaccessible, the same-sector force and light comparison constrains the scalar contribution in the linear regime. The general two-sector formula uses separately accessible, independently calibrated probes.

### The same spectral density on an expanding background

Classical stability of each scalar mode leaves a quantum infrared question. On a de Sitter stage of constant $H>0$, prepare the modes that cross the horizon during $N$ e-folds in the usual incoming subhorizon vacuum. Count the extra coarse-grained variance from those crossings. Assume vacuum metric backreaction is perturbative and exclude initial superhorizon modes from this count. For light canonical mass $\mu$, the leading long-wavelength result is

$$
V_\mu(N)\simeq\frac{3H^4}{8\pi^2\mu^2}
\left(1-e^{-2\mu^2 N/(3H^2)}\right).
$$

Each e-fold supplies $H^2/(4\pi^2)$ for very light modes. Outside the horizon their amplitudes decay at rate $\mu^2/(3H^2)$ per e-fold. In the limit $\mu\to0$ the variance is $H^2N/(4\pi^2)$. For fixed positive mass the variance saturates. [Starobinsky and Yokoyama, light scalar fluctuations on de Sitter](https://arxiv.org/abs/astro-ph/9407016)

The exact relative measure per unit mass is $2\gamma/[\pi B_-(\gamma^2+\mu^2)]$. Its zero-mass limit is $2/(\pi\rho)$. At large $N$, the leading contribution is from $\mu=O(H/\sqrt{N})$. Integrating $V_\mu$ against this measure and dividing by $M_{\mathrm{P}}^2$ gives

$$
\operatorname{Var}_{\mathrm{added}}(\theta_0)
\sim\frac{\sqrt{6}}{4\pi^{5/2}}\,
\frac{H^3}{M_{\mathrm{P}}^2\rho}\sqrt{N} .
$$

Here $\int_0^\infty (1-e^{-a\mu^2})\,d\mu/\mu^2=\sqrt{\pi a}$. The asymptotic prediction applies when $H/\sqrt N\ll\min(H,\gamma)$ and the resulting fluctuations remain in the linear regime. The replay integrates the light interval $\mu\leq H/10$ at $H=\gamma$ using the full superhorizon exponent $3-2\nu$, with $\nu=\sqrt{9/4-\mu^2/H^2}$, and the Hankel-mode amplitude $2^{2\nu-3}|\Gamma(\nu)/\Gamma(3/2)|^2$. At $N=10^4$ and $10^6$ it recovers 92.99% and 99.30% of the leading $\sqrt{N}$ result. Those durations check the asymptotic scaling in the model. They are free choices for the replay.

A single free massless scalar gives linear growth in $N$ under this preparation. A single positive mass gives eventual saturation. The continuum predicts $\sqrt{N}$ growth with a coefficient set by the same $\rho=B_-\gamma$ that controls the flat-space response. For two ideal co-located clocks sharing a trajectory, $\log(d\tau_A/d\tau_B)=2\theta_0$. The added variance of this instantaneous log rate ratio is four times the displayed result. This requires a physical clock comparison and a specified cosmological preparation. The modewise stationary vacuum for an eternal stage has an infrared-divergent variance at the coupled boundary, since each light contribution scales as $\mu^{-2}$ and the measure per unit mass tends to a nonzero constant. The classical scalar stability check passes. A stationary quantum vacuum with finite fluctuations at the physical port fails this preparation. The finite-stage result gives no relation to the observed cosmological perturbations until $H$, the duration, the portal source and backreaction are calibrated.

There is a scale-free relation in this class. Suppose a gapless relative scalar has no isolated zero mode and a measure per unit mass $\sigma(\mu^2)2\mu\sim C\mu^a$ at small mass, with $-1<a<1$, positive $C$, and finite total spectral weight outside the infrared. In flat space substitute $\mu=Qz$ into $F_-(Q)$. The infrared exponent is $\zeta_{\mathrm{force}}=1+a$, because the finite integral is $\int_0^\infty z^a/(1+z^2)\,dz$. With the same measure and minimal coupling on a finite de Sitter stage, substitute $\mu=H\sqrt{3/(2N)}\,z$ into the horizon variance. The finite integral $\int_0^\infty z^{a-2}(1-e^{-z^2})\,dz=\Gamma((1+a)/2)/(1-a)$ gives $\zeta_{\mathrm{variance}}=(1-a)/2$. Under those shared-spectrum and preparation assumptions,

$$
\zeta_{\mathrm{force}}+2\zeta_{\mathrm{variance}}=2.
$$

The half-line law fixes $a=0$. Within this class the two exponents cannot be chosen independently. This is a relation between a weak-field force measurement and a statistic of physical clocks on an expanding background. It does not select the underlying spectral measure or require an unmeasured sector to carry the observed perturbations.

## A held-out spectral comparison

The scalar model's projected relative shape, divided by its short-distance relative normalization $1/B_-$, is $f(Q)=Q/(Q+\gamma)$. The same spectral shape occurs for traceless tensor probes of the flat model. A single extra stable mediator with independently adjustable nonnegative gap and positive residue gives $g(Q)=A Q^2/(Q^2+\mu^2)$, for the same linear source and after calibration of analytic terms. The common pole cancels from the relative measurement. The rate $\gamma$ can be fixed by the normalized step response before the spacelike comparison. The shape is also the coefficient of the slow-force contrast in the scalar realization. It gives the following prospective normalized readings.

| $Q/\gamma$ | Continuum | One pole with the same normalization and midpoint | Best one-pole fit with both free |
|---:|---:|---:|---:|
| $1/3$ | 0.25000000 | 0.10000000 | 0.19577380 |
| $1$ | 0.50000000 | 0.50000000 | 0.55422620 |
| $3$ | 0.75000000 | 0.90000000 | 0.69577380 |

The inverse of $g$ is affine in $Q^{-2}$. Thus $1/g_2=(1/g_1+9/g_3)/10$. For uniform absolute error $e<1/4$, a necessary condition is

$$
\frac{1}{1/2+e}\leq\frac{1}{10(1/4-e)}+\frac{9}{10(3/4-e)}.
$$

Its first equality is $e_*=(8-\sqrt{34})/40=0.05422620$. The three fitted values in the table attain it with $A=0.71871860$ in these units and $\mu/\gamma=0.54479033$. A free mass and normalization therefore miss at least one reading by 5.42262% of the continuum's short-distance relative response. An independent numerical fit gives $0.05422617$ at its stopping tolerance. The direct differential versus GR is the correlated force and lensing effect. The three-point comparison also separates the fixed continuum shape from a single extra force carrier. A conventional positive continuum with the same spectral measure can reproduce the full linear comparison and the Gaussian record statistics. This limits what an experiment on these observables could identify.

## Verification and standing

| Check | Result | Standing |
|---|---|---|
| Old diagonal rational enhancement as a flat, passive exchange law | Negative massive residue at every $\alpha>0$ | Fail |
| One shared massless pole from the declared links | $Z_c=16/17$, with the relative residue tending to zero | Pass in the half-line limit |
| Both link choices uniform or both localized | Zero or two surviving boundary poles | Adverse controls behave as predicted |
| Continuum reconstruction by spectral integration | Maximum spacelike errors $1.11\times10^{-16}$ and $5.55\times10^{-17}$ on the sample grid | Pass |
| Closed time evolution and quantum record calibration | Finite chain converges to the step response, with coherent overlaps fixed by the spectrum | Pass in the declared class |
| Single massive mediator with free gap and strength | Certified normalized error floor $0.05422620$ | Fails the three-point comparison |
| Unchanged tensor spectrum on de Sitter | Relative spectral weight in the Higuchi-forbidden interval for every $H>0$ | Fail |
| Einstein metric and relative scalar continuum | Positive classical vacuum spectrum and a fixed leading-order force–light relation | Pass in the declared vacuum and weak-response regimes |
| Scalar horizon fluctuations | Finite-stage growth in $\sqrt{N}$, divergence in the modewise eternal-vacuum limit | Finite-stage scaling passes, stationary quantum port state fails |
| Independent identification of sector $B$, a cutoff, or a physical crossover scale | No independent matching calculation | Open |
| Foundational selection or empirical discrimination from an otherwise matched continuum | Equivalent linear completions remain, with no measured anomaly established | B/C |

Run from the repository root in Python 3.12 with NumPy 2.3.5, SciPy 1.17.0 and pytest 8.4.2.

```sh
python research/reality_framework/grut_spectral_response_20261207/spectral_response.py \
  --output research/reality_framework/grut_spectral_response_20261207/results.json
python -m pytest -q research/reality_framework/grut_spectral_response_20261207
```

The replay checks boundary inversion against closed-chain diagonalization, the continuum reconstruction, finite-size and spacing controls, the one-pole fit, the noise and coherent record budgets, and the gravity limits. The five spacelike sample momenta, all worked parameters and the exact numerical outputs are in [results.json](results.json). This is an internal verification of the declared models. A physical continuation needs a calibrated microscopic source for the relative sector. Fitting $\gamma$ to a gravitational anomaly leaves that physical selection unresolved.
