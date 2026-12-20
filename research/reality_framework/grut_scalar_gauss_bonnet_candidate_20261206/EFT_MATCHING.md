# Covariant EFT and binary matching for the fixed gravity benchmark

6 December 2026. The benchmark has a controlled expansion in the exterior curvature scale and the orbital speed. The leading intrinsic excess remains $-1.29789\times10^{-13}$ s/s for the specified $5+1.4\,M_\odot$ binary. The first corrections to the isolated nonspinning black hole's scalar charge from the specified action and one independent cubic curvature operator can be calculated. Their contribution is about $10^{-18}$ s/s for a unit coefficient at the reference length. The total timing allowance still requires a matched binary error estimate. [Frozen timing specification](TIMING_SPEC.md) · [Arithmetic](data/eft.json)

## Local vacuum action and domain

Use the four-dimensional classical effective action for $g_{\mu\nu}$ and a massless real scalar $\phi$. Impose diffeomorphism invariance, take $\phi$ to be parity even in the vacuum gravitational sector, and impose constant shift invariance of the local equations. The linear $\phi\mathcal{G}$ action shifts by an Euler term, with the appropriate boundary term when the spacetime has a boundary. Exact shift invariance in these equations excludes a scalar potential and a term $\phi^2\mathcal{G}$. Vacuum parity excludes $\phi\,{}^\star RR$. Use the fixed matter coupling and calibrate the matter description separately. Field redefinitions of the vacuum action induce matching terms in $S_m$, including couplings of the matter stress tensor. Pure vacuum power counting alone leaves the matter Wilson coefficients unspecified.

Let $X=\nabla_\mu\phi\nabla^\mu\phi$ and let $\ell$ denote a reference derivative length. At four derivatives, integrate by parts and use the leading vacuum equations $R_{\mu\nu}=2\nabla_\mu\phi\nabla_\nu\phi$ and $\Box\phi=0$ in a locally flat matching background. For example, $R_{\mu\nu}\nabla^\mu\phi\nabla^\nu\phi$ reduces to $2X^2$, $(\nabla_\mu\nabla_\nu\phi)^2$ is equivalent in the action to $(\Box\phi)^2-R_{\mu\nu}\nabla^\mu\phi\nabla^\nu\phi$, and $X\Box\phi$ is proportional to the leading scalar equation. The other Ricci and trace-Hessian terms reduce by the same identities. Up to local field redefinitions and surface terms, the complete four-derivative vacuum bulk basis in this class is
$$
\mathcal L_4=\lambda^2\phi\mathcal{G}+c_4\ell^2 X^2 .
$$
A constant coefficient of $\mathcal{G}$ can contribute to boundary and thermodynamic quantities. It drops out of the local bulk equations. At six derivatives the pure-curvature sector on a Ricci-flat background reduces, after integrations by parts and Bianchi identities, to the parity-even cubic invariant
$$
\mathcal L_6\supset b_3\ell^4\mathcal C_3,\qquad
\mathcal C_3=R_{\mu\nu}{}^{\rho\sigma}R_{\rho\sigma}{}^{\alpha\beta}R_{\alpha\beta}{}^{\mu\nu}.
$$
Use the curvature convention in which $\mathcal C_3=96m^3/r^9$ on Schwarzschild. Scalar terms include $X\mathcal{G}$ and $X^3$. The proposed contraction $R^{\mu\alpha\nu\beta}\nabla_\mu\phi\nabla_\nu\phi\nabla_\alpha\phi\nabla_\beta\phi$ vanishes by antisymmetry in $\mu,\alpha$. The spherical monopole calculation below uses the full strictly derivative scalar sector through its single conserved-current property. A general six-derivative binary waveform would require a larger matched operator calculation. [Curvature basis and power counting](https://arxiv.org/abs/2205.08551) · [Cubic vacuum operator](https://arxiv.org/abs/2108.06824)

Write the Einstein prefactor as $M_{\mathrm{Pl}}^2/2$ and use $\varphi=\sqrt2 M_{\mathrm{Pl}}\phi$. The dimension-seven scalar–graviton vertex scales as $(\lambda^2/M_{\mathrm{Pl}})\varphi(\partial^2h)^2$ up to convention factors. The formal flat-space amplitude scale is about $724$ eV. Eikonal causality constrains the actual cutoff to be parametrically at most of order $\hbar c/\lambda=3.95\times10^{-10}$ eV, with order-one normalization and infrared qualifications in the argument. This bound leaves the attainable cutoff and its microscopic degrees of freedom open. The working regime uses background and fluctuation inverse lengths much smaller than the actual cutoff wavenumber. The numerical one-scale estimates use $\ell=\lambda$ as their reference length. Both stellar structure and the black-hole matching require support in this regime. A claimed UV completion must separately account for laboratory and astrophysical constraints on its own new degrees of freedom. The eikonal bound alone gives no universal fifth-force or superradiance exclusion. [Eikonal causality and power counting](https://doi.org/10.1007/JHEP08(2022)157)

| Scale for the benchmark | Value |
|---|---:|
| Black-hole mass length $m$ | $7.3831$ km |
| Schwarzschild radius | $14.7663$ km |
| Inverse radius in energy units | $1.34\times10^{-11}$ eV |
| Orbital semimajor axis | $1.1873\times10^6$ km |
| Reduced dipole wavelength $c/\Omega$ | $4.2083\times10^8$ km |
| $r_H/a$ | $1.244\times10^{-5}$ |
| Orbital $x=(v/c)^2$ | $7.96\times10^{-6}$ |

Order-reduce on the GR-connected branch at constant asymptotic $\phi$ and with no incoming scalar radiation. For one-scale coefficients, put $\epsilon=(\ell/m)^2$. The sourced scalar begins at $O(\epsilon)$. Its stress and its Gauss–Bonnet feedback begin at $O(\epsilon^2)$ in the metric, as does the cubic curvature term. At each order evaluate higher derivatives using lower-order fields. This scheme uses the modes of the leading-order initial-value problem. Exact evolution of selected higher-derivative operators can access spurious modes or regimes where the leading equations are inadequate. Loss of hyperbolicity has been found for some nonlinear sGB collapse data. The adiabatic weak-curvature comparison here uses exterior solutions with a small derivative expansion. [Nonlinear collapse comparison](https://doi.org/10.1103/PhysRevD.99.084014)

## What protects the isolated scalar charge

The scalar equation can be written $\nabla_\mu J^\mu=-\lambda^2\mathcal{G}/4$. Here $J^\mu$ is the covariant current from the strictly shift-invariant part, with $J^\mu\to\nabla^\mu\phi$ in the asymptotic flux. For example, the quartic derivative term gives $J^\mu=(1-c_4\ell^2 X)\nabla^\mu\phi$. In a static spherical metric $ds^2=-A(r)dt^2+B(r)^{-1}dr^2+r^2d\Omega^2$ the equation has the first integral
$$
\partial_r\!\left(r^2\sqrt{A/B}\,J^r\right)
=-\lambda^2\partial_r\!\left[(B-1)\sqrt{B/A}\,A'\right].
$$
A smooth stationary current has zero flux at a regular bifurcation surface. The expression in square brackets there is $-2\kappa$ with $\kappa=\frac{1}{2}\sqrt{A'(r_H)B'(r_H)}$ and the time normalization fixed at infinity. At infinity the bracket vanishes and the current flux on the left tends to $-Q$, where $\phi=\phi_\infty+Q/r+\cdots$. Therefore
$$
Q_{\mathrm{BH}}=2\lambda^2\kappa .
$$
A regular star has zero current flux and zero Euler surface term at its center, which gives $Q_{\mathrm{NS}}=0$ in the isolated problem. For a stationary black hole with a smooth bifurcate Killing horizon and symmetry-inheriting fields, the corresponding surface argument uses $\iota_K {*J}$, where $K$ is the horizon-generating Killing field. This contraction vanishes on the bifurcation surface and the Euler term gives $Q=\lambda^2\kappa\,\chi(\mathcal{B})$, with $\chi(\mathcal{B})$ the Euler characteristic. The same current argument requires the derivative contributions to vanish in the asymptotic monopole flux. This is the horizon-charge theorem with the present action normalization. [Horizon integral](https://arxiv.org/abs/1805.02668) · [Horizonless stars](https://arxiv.org/abs/1510.02152)

In Schwarzschild the regular first-order profile throughout the exterior is
$$
\phi-\phi_\infty=\frac{\lambda^2}{2m}
\left(\frac{1}{r}+\frac{m}{r^2}+\frac{4m^2}{3r^3}\right).
$$
At fixed regular metric, quartic kinetic terms change the profile while keeping this $1/r$ coefficient fixed. Their one-scale size in the local kinetic equation is $O(c_4(\ell/m)^2(\lambda/m)^4)$. Backreaction can change $\kappa$. A new kinetic scale can also change the propagation of time-dependent perturbations and hence the radiated flux. The published two-scale cubic Galileon example separately estimates near-horizon suppression of perturbations and finds little change in the stationary monopole on the branch above the usual minimum mass. Its propagation result is a distinct matching problem for this binary. A rolling cosmological scalar also changes the hypotheses of the isolated-current argument. [Two-scale Galileon screening](https://doi.org/10.1103/z1mw-z5tk) · [Kinetic screening and rolling scalar boundary data](https://arxiv.org/abs/2512.23683)

## Explicit spherical correction at fixed ADM mass

Let $\kappa_0=1/(4m)$. Through the first relative correction at one-scale power counting,
$$
\frac{Q_{\mathrm{BH}}}{\lambda^2/(2m)}
= \frac{\kappa}{\kappa_0}
=1+\frac{73}{480}\left(\frac{\lambda}{m}\right)^4+
\frac{b_3}{8}\left(\frac{\ell}{m}\right)^4+O(\epsilon^3).
$$
For a direct check of the sGB contribution set $B=f=1-2\mu(r)/r$, $A=N^2 f$, $N(\infty)=1$, and $\mu(\infty)=m$. Strip the $\lambda^2$ factor from the leading scalar gradient and call the result $p$:
$$
p=-\frac{1+2m/r+4m^2/r^2}{2mr^2}.
$$
Strip $\lambda^4$ from the first metric corrections $\delta\mu,\delta N$. Variation of the radial action gives the gradients below, with $f$ on the right set to the Schwarzschild function.
$$
\delta\mu'=\frac{1}{2} r^2 f p^2+p(f-1)f'-2[p(f-1)f]',\qquad
\delta N'=rp^2-\frac{2}{r}(f-1)p'.
$$
They yield $\delta\mu(2m)=-49/(320m^3)$, $\delta N(2m)=-361/(960m^4)$ and $\delta\mu'(2m)=-3/(16m^4)$. The shift in $N(r_H)(1-2\mu'(r_H))/(2r_H)$ gives the coefficient $73/480$.

An independent calculation uses the on-shell Euclidean free energy at fixed inverse temperature $\beta=8\pi m_0$. The metric variation of the leading action vanishes at that fixed boundary. Integrating the scalar kinetic and source terms by parts gives
$$
\delta F_{\mathrm{GB}}=-\frac{\lambda^4}{2}\int_{2m_0}^{\infty} r^2 f p^2\,dr
=-\frac{73\lambda^4}{960m_0^3}.
$$
The first cubic correction is $\delta F_3=-(b_3\ell^4/4)\int_{2m_0}^\infty r^2\mathcal C_3\,dr=-b_3\ell^4/(16m_0^3)$. Differentiating $\beta F$ yields the ADM energy. A term $\delta F=-a_*/m_0^3$ gives $\delta m=2a_*/m_0^3$ at fixed $\beta$ and $\delta\kappa/\kappa_0=2a_*/m^4$ at fixed energy. This recovers the static charge correction by a second route. [Static sGB perturbation theory](https://arxiv.org/abs/1909.05258) · [Cubic temperature shift](https://arxiv.org/abs/2108.06824)

| Contribution to the reference orbit from the static charge | Relative charge shift | Shift of the dipole $\dot P_b$ |
|---|---:|---:|
| Specified sGB backreaction | $3.20\times10^{-6}$ | $-8.30\times10^{-19}$ s/s |
| Cubic curvature, per unit $b_3$ at $\ell=\lambda$ | $2.63\times10^{-6}$ | $-6.82\times10^{-19}$ s/s |

For $\lvert b_3\rvert\le1$ this gives a combined magnitude of at most $1.52\times10^{-18}$ s/s for those two terms. The bound applies to the two displayed contributions at this order and in the nonspinning calculation. A generic Wilson-coefficient range, scalar propagation correction and rotating compact-object remainder need separate control.

## Matching to the period derivative

First match compact objects on scales $r_H,R_{\mathrm{NS}}\ll a$. Use a worldline mass and couplings to the long-distance fields, together with matched spin, scalar-gradient polarizability, curvature tides and dissipation as the requested accuracy warrants. In the present normalization the leading source is $+\sum_A Q_A\int(\phi-\phi_\infty)\,d\tau_A$ about the matched asymptotic background. Equivalently $Q_A=-\partial m_A/\partial\phi$ at fixed intrinsic label in the matched action. Its companion boundary data include the excised horizon and its shift response. The matched charge is determined by the horizon solution and the asymptotic scalar normalization. [Worldline EFT](https://arxiv.org/abs/hep-th/0409156) · [Scalar charge and mass matching at fixed Wald entropy](https://arxiv.org/abs/1909.05258)

Next integrate out potential modes with $k^0\sim v/a$ and $|\mathbf{k}|\sim a^{-1}$. Single-scalar Newtonian exchange is proportional to $Q_{\mathrm{BH}}Q_{\mathrm{NS}}=0$. GR therefore supplies the leading matched binding energy. Other conservative effects enter at higher orders. Radiation modes have $k^0\sim|\mathbf{k}|\sim v/a$ in units $c=1$. The dipole wave is $\mathbf{n}\cdot\dot{\mathbf{D}}/r$ with $\mathbf{D}=\eta M d\,\mathbf{r}$ and $d=Q_{\mathrm{BH}}/m_{\mathrm{BH}}-Q_{\mathrm{NS}}/m_{\mathrm{NS}}$. Its kinetic stress coefficient is $1/(4\pi)$ in this normalization. The angular integral gives $\mathcal F_D=\langle|\ddot{\mathbf{D}}|^2\rangle/3$. Coupling the resulting retarded radiation to the slowly decaying orbit gives
$$
\Delta\dot P_b=-2\pi\eta v^3 d^2 g_D(e),\qquad
g_D(e)=\frac{1+e^2/2}{(1-e^2)^{5/2}}.
$$
This is the leading classical balance-law result. A higher-order in–in computation would match conservative dynamics and radiation together, including compact-object response, any kinetic renormalization and standard propagation tails. The scale of a unit relative 1PN coefficient is $x|\Delta\dot P_b|=1.03\times10^{-18}$ s/s. The corresponding scale on the GR baseline is $3.09\times10^{-17}$ s/s. For an ordinary massless propagation tail the weak-field parameter is $M\Omega\sim v^3$. Power counting gives these scales before the coefficients are calculated. [Post-Newtonian scalar and tensor waves](https://arxiv.org/abs/2105.13972)

## What an independently measured null would exclude

The frozen five-percent candidate allowance is $6.49\times10^{-15}$ s/s. Allowing the maximal $|\chi|\le0.20$ leading spin suppression uses 2.03 percentage points and leaves $3.85\times10^{-15}$ s/s on the weakening side. A uniformly bounded additional reduction of at most 3.03 percent of the remaining slow-spin signal would fit inside that side of the allowance. Any subclass whose matched predictions meet the full frozen envelope inherits the near-GR five-sigma decision threshold, $\mathcal{R}>-5.33\times10^{-14}$ s/s with the stated observation budgets. A residual centered exactly at zero has a simpler criterion. The minimum remaining excess over the allowed subclass must exceed $7.00\times10^{-14}$ s/s, or 53.93 percent of the central signal. If only the charge difference varies, this requires its magnitude to exceed 73.44 percent of the central value. These criteria concern the whole corrected decay prediction. Order-one naturalness is a power-counting premise and the computed matching terms are partial inputs to the error budget. [Primary timing benchmark](TIMING_SPEC.md) · [Spin and nuisance qualifications](SOURCE_QUALIFICATION.md)

## A comparison across different binaries

The stationary weak-coupling law predicts the specific charge $q=Q/m=(\lambda^2/2)\,F(\chi)/m^2$ for a black hole with
$$
F(\chi)=\frac{2\sqrt{1-\chi^2}}{1+\sqrt{1-\chi^2}} .
$$
Here $F$ is the *charge* factor, so the single-black-hole flux factor is $F^2$. Define a reduced dipole strength from eccentric binary timing as $D_{\mathrm{time}}=-\mathcal{R}/(2\pi\eta v^3 g_D)$. For a weakly coupled, quasi-circular inspiral in the quadrupole-driven regime, define $D_{\mathrm{GW}}=-7168\eta\,\beta_{-1}/5$ using the coefficient $\beta_{-1}$ of $v_f^{-7}$ in the tensor Fourier phase, where $v_f=(\pi M_z f)^{1/3}$ and $M_z$ is the redshifted mass. The leading radiation laws give $D=d^2$ in either case. Each individual measurement estimates the same kind of charge contrast. Fitting a separate contrast in every binary would let a generic dipole model reproduce all those leading observables. [PN matching and phase conventions](https://arxiv.org/abs/2105.13972) · [GW230529 dipole test](https://arxiv.org/abs/2406.03568)

Across different binaries the fixed law makes an extra prediction. Calibrate on a nonspinning $5+1.4\,M_\odot$ BH–pulsar measurement and hold out a nonspinning $5+10\,M_\odot$ two-black-hole inspiral. Eliminating $\lambda$ gives
$$
\frac{D_{\mathrm{GW}}}{D_{\mathrm{time}}}=
\left(1-\frac{5^2}{10^2}\right)^2=\frac{9}{16}.
$$
Under the fixed benchmark this corresponds to $\beta_{-1}\simeq-9.28\times10^{-9}$ for the two-hole inspiral. At 10 Hz and zero redshift the raw correction is $-0.0130$ radians before parameter refitting. Any fit would need measured spins, matched conventional phasing and acceleration calibration for the radio system. This cross-binary comparison separates the sGB mass law from an equal charge-per-mass prescription for black holes, calibrated to the same first system. That prescription predicts a zero two-hole dipole. A generic dipole model with independently adjustable charges includes the sGB pattern, and ordinary sGB predicts the same $9/16$.

The cubic curvature term does provide a shift beyond ordinary sGB after calibrating out the light hole's charge. At fixed masses, $q_{10}/q_5$ receives a fractional change $2.63\times10^{-6}b_3[(5/10)^4-1]$. In the two-hole comparison this gives a fractional shift of $+1.64\times10^{-6}b_3$ in $D_{\mathrm{GW}}/D_{\mathrm{time}}$ from static matching. A second timing binary with a $10\,M_\odot$ hole, same pulsar mass and same orbit would have a leading excess near $-9.1\times10^{-15}$ s/s. After the first calibration the cubic contribution changes this by about $4.5\times10^{-20}b_3$ s/s. These numbers use nonspinning bodies and $\ell=\lambda$. They give the static-charge contribution, with the ordinary sGB backreaction in both alternatives. They also show the precision problem for using this correction as a separate prediction at the current coefficient and orbital scales.

Genuine law selection would require an independent calculation of $\lambda$ and its correlated Wilson coefficients, or another observable large enough to resolve those correlations. A concrete microscopic constraint is that a strictly derivative dependence on $\phi$, with shift-inert integrated fields and an invariant measure, leaves the effective functional independent of a constant $\phi$ on a closed geometry. On manifolds with nonzero Euler characteristic, a bulk $\phi\mathcal{G}$ term changes that functional. A completion in that class therefore cannot generate the required coefficient by integrating out those fields alone. The mechanism that supplies the Euler shift response and its scale remains to be specified. Strong-field or two-scale predictions would need fresh domain and matching checks before comparison with observations. The present contribution tests the weak-coupling law and its first static curvature correction. The benchmark coupling is an independent input.

The replay uses Python 3.12 and SymPy 1.14.0. It checks the two routes to the static coefficient, recovers the benchmark timing flux normalization and evaluates the cross-binary relation and allowance. Compare its output with [the stored values](data/eft.json).

~~~sh
python eft_check.py
~~~
