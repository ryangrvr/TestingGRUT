# Bimetric scalar stability and the differential GR test

**B/C stands.** Both fixed $q=2$ de Sitter vacua pass the helicity-zero kinetic check. Neither fixed law provides a scalar-stable linear matter-era continuation in the one-sided dust and exactly proportional two-fluid histories tested here. On the passing vacua, a conserved traceful source gives a curvature response of opposite sign to the calibrated GR response. This separation is a consequence of the bimetric action. The operational record theory on its Einstein–matter law gives the same outcome probabilities as GR plus quantum thermodynamics.

Use TestingGRUT [revision 7d02781](https://github.com/ryangrvr/TestingGRUT/tree/7d027811650f380de5fb271e62a2bcc9dd227953), equal positive Planck masses $M$ and the Hassan–Rosen conventions of the preceding comparison. Keep the reference $\beta=(5/2,1,0,1,5/2)$ and the matched curvature control $\beta=(25/8,1/2,5/8,1/2,25/8)$. Here $m$ is the bimetric interaction scale. $q$ denotes the constant proportional metric ratio and $y$ its FLRW counterpart. The scalar–Gauss–Bonnet action and its frozen parameters belong to a separate observational comparison. [Action and proportional solutions](TWO_METRIC_COMPARISON.md) · [Existing operational law](WORKING_THEORY.md)

## 1. The de Sitter scalar kinetic term

For $f=q^2g$ on de Sitter, let $H$ be the $g$-frame Hubble rate and $\mu^2$ the Fierz–Pauli mass squared in that frame. Define

$$
\delta_H=\mu^2-2H^2,\qquad
M_-^2=M^2\frac{q^2}{1+q^2}.
$$

Let $u_{\mu\nu}$ be the relative fractional metric perturbation and $\mathcal E[u]=\delta(G+\Lambda_g g)[u]$. In signature $(-+++)$ the quadratic relative action has Einstein term $-M_-^2 u^{\mu\nu}\mathcal E[u]_{\mu\nu}/4$ and mass term $-M_-^2\mu^2(u_{\mu\nu}u^{\mu\nu}-u_{\mathrm{tr}}^2)/8$, where $u_{\mathrm{tr}}=\bar g^{\mu\nu}u_{\mu\nu}$. Introduce the scalar Stückelberg field $\pi$ and make the conformal shift

$$
u_{\mu\nu}=\hat u_{\mu\nu}+2\nabla_\mu\nabla_\nu\pi+\mu^2\bar g_{\mu\nu}\pi
$$

in the scalar part of the decomposition. $\mathcal E[2\nabla\nabla\pi]=0$ by background diffeomorphism invariance. The conformal shift cancels the two-derivative $\hat u$–$\pi$ mixing. The scalar terms with two derivatives then combine as

$$
\mathcal L_{\pi,\mathrm{deriv}}=
M_-^2\left(\frac34\mu^4+\frac32\mu^2H^2-\frac32\mu^4\right)(\nabla\pi)^2
=-\frac{3M_-^2}{4}\mu^2(\mu^2-2H^2)(\nabla\pi)^2 .
$$

The terms in parentheses come from the Einstein conformal term, the difference $(\nabla_\mu\nabla_\nu\pi)^2-(\Box\pi)^2$ under integration by parts, and the conformal cross term of the mass. The integrated difference is $-3H^2(\nabla\pi)^2$. Algebraic mixing is irrelevant to this principal derivative check. On exact de Sitter the standard Fierz–Pauli representation gives the same Higuchi sign for the physical helicity-zero norm. Where the coefficient is positive, its wave principal part is luminal. At $\delta_H=0$ this check degenerates and a traceful probe cannot be treated by dividing by $\delta_H$. [Bimetric proportional perturbation equations](https://arxiv.org/abs/1512.00021) · [Higuchi's de Sitter result](https://doi.org/10.1016/0550-3213(87)90691-2)

| Fixed action | $q$ | $H^2/m^2$ | $\mu^2/m^2$ | $\delta_H/m^2$ | Scalar kinetic check |
|---|---:|---:|---:|---:|---|
| Reference | $1/2$ | $11/8$ | $25/8$ | $3/8$ | Pass |
| Reference | 1 | $13/6$ | 4 | $-1/3$ | Fail |
| Reference | 2 | $11/2$ | $25/2$ | $3/2$ | Pass |
| Matched curvature | $1/2$ | $47/32$ | $25/8$ | $3/16$ | Pass |
| Matched curvature | 1 | $7/3$ | $9/2$ | $-1/6$ | Fail |
| Matched curvature | 2 | $47/8$ | $25/2$ | $3/4$ | Pass |

At $q=2$ the curvature control halves the scalar kinetic margin at the same tensor mass and normalized source residues. The $q=1$ rows have positive tensor mass squared and decay of the homogeneous tensor on an expanding background. Their scalar kinetic terms have the opposite sign. Tensor damping thus permits a false positive on scalar health.

## 2. Matter continuation with dust only on the observed metric

Use spatially flat FLRW with $g$ scale factor $a_g$, $f$ scale factor $y a_g$, and positive lapse $n_f$ in $g$ proper time. Take $x=\rho_g/(m^2M^2)$, $p_g=0$ and $\rho_f=0$. On both fixed actions $J(y)=\beta_1+2\beta_2 y+\beta_3 y^2>0$ for $y>0$. The bimetric FLRW constraint therefore takes its dynamical branch $H=yH_f$. Combining both Friedmann equations and dust continuity gives

$$
\begin{aligned}
x&=F(y)=-\beta_1\frac{(y^2-1)(y-1/2)(y-2)}{y},\\
\frac{H^2}{m^2}&=\frac13\left(\beta_4 y^2+3\beta_3 y+3\beta_2+\frac{\beta_1}{y}\right),\\
y'&=-3F(y)/F_{,y}(y),\qquad n_f=y+y',\qquad
\frac{\mathcal B}{m^2}=-\frac{y F_{,y}}{3},
\end{aligned}
$$

where primes denote $d/d\ln a_g$. $\mathcal B$ is the high-frequency scalar kinetic diagnostic in this singly coupled branch. The two positive-density intervals are $0<y<1/2$ and $1<y<2$. Near $y=1$ the second interval has $\mathcal B<0$. In the allowed low-$y$ interval $F_{,y}<0$ throughout. The high-$y$ interval has a single density maximum at $y_*=1.582567425$. This root satisfies $3y_*^4-5y_*^3+1=0$. On its $q=2$ side, going backwards in the expansion increases the dust density only up to this maximum.

At the maximum $F_{,y}\to0$ while $F>0$. Consequently $y'$ and the lapse diverge and the kinetic diagnostic vanishes. $d(H^2/m^2)/dy$ is nonzero and positive there for both actions, so $\dot H$ and the flat-FLRW Ricci scalar diverge on this continuation. There is no arbitrarily dense dust phase on that branch at fixed law. [Generalized kinetic condition and FLRW constraints](https://arxiv.org/abs/1503.07436) · [Two-fluid perturbation derivation](https://doi.org/10.1088/1475-7516/2014/06/037)

For the small-$y$ interval, compute the scalar characteristic in the short-wavelength linear regime. With $\omega$ the frequency in $\ln a_g$ and $k$ the comoving wave number, the singly coupled formula gives $c_s^2=(a_gH/k)^2\omega^2$ at leading order. After substituting dust continuity its exact rational expression is

$$
c_s^2=
1-\frac{F(J+yJ_{,y})}{yJ F_{,y}}
-\frac{3(1+y^2)(\beta_1-\beta_3y^2)F}{y^3F_{,y}^2}.
$$

The replay obtains the same expression by substituting the background into De Felice et al. Eq. (4.46). Polynomial root isolation finds exactly one zero on $0<y<1/2$ for each action. Toward early high density $c_s^2$ tends to $-1$. A negative value gives growth proportional to $k/a_g$ in the WKB regime, which is distinct from the usual Hubble-scale dust instability. [General singly coupled dispersion, Eq. (38)](https://doi.org/10.1016/j.physletb.2015.06.062) · [Independent scalar characteristic, Eq. (4.46)](https://doi.org/10.1088/1475-7516/2014/06/037)

| Fixed action | $q=1/2$ arm $c_s^2=0$ at $y$ | Dust density $x$ at the zero | $c_s^2$ at $y=0.1$ | $q=2$ arm maximum density $x$ |
|---|---:|---:|---:|---:|
| Reference | 0.224916233 | 2.061190096 | −0.507418006 | 0.429612526 |
| Matched curvature | 0.180189811 | 1.562511913 | −0.360397448 | 0.214806263 |

The gradient already fails at finite $y$ and finite curvature where $\mathcal B>0$. For example $H^2/m^2$ at $y=0.1$ is $413/120$ and $1129/480$ in the two actions. The linear interpretation needs a range of physical wave numbers large compared with the background scales and below the applicable interaction cutoff. The calculation gives no nonlinear completion or cutoff for the unstable phase. It uses dimensionless densities, since an absolute $m$ and cosmic matter history were never fixed.

## 3. Exactly proportional matter in both sectors

Give both sectors separately conserved fluids with the same $p/\rho=w$ and impose $\rho_f=\rho_g/q^2$, $p_f=p_g/q^2$. This preserves $y=q$, $n_f=q$ exactly and gives $H^2=H_{\mathrm{vac}}^2+m^2x/3$. A radiation fluid supplies a regular example with positive fluid sound speed. Dust below is the pressureless limit. In the two-fluid scalar equations use the regular expression

$$
\mathcal B=2W+\frac{q^2(\rho_f+p_f)}{M^2},
\qquad
2W=\mu^2-2H^2
$$

on the proportional branch. This expression resolves the zero-over-zero background quotient if the relative lapse is one. To verify regularity, allow unequal density normalizations for the same $w$. Separate conservation gives $y^2\rho_f/\rho_g=\chi/y^{1+3w}$ for constant $\chi$. The background equation is $F(y)-x(1-\chi/y^{1+3w})=0$. At $\chi=q^{1+3w}$ its derivative in $y$ is $F_{,y}(q)-(1+3w)x/q<0$ on the positive-margin vacua. The nearby backgrounds have a smooth constant-ratio limit at the finite densities tested. The scalar perturbation variables remain regular in that limit.

Set $d_H=\delta_H/m^2>0$ for the vacuum. With Eq. (4.46) at common lapse, the dimensionless diagnostic and high-frequency characteristic reduce to

$$
\mathcal B/m^2=d_H+(1/3+w)x,\qquad
c_s^2=\frac{3d_H+(w-1)x}{3d_H+(1+3w)x}.
$$

The kinetic sign stays positive for the fluids considered. The characteristic becomes negative above $x_{\mathrm{crit}}=3d_H/(1-w)$. At $x=9d_H$, the squared speeds are $-1/2$ for dust and $-1/7$ for radiation. The formal large-density limits are $-1$ and $-1/3$, respectively. This uses the two-fluid action, for which $\mathcal B$ contains the second sector's enthalpy. The one-sided sign condition on $W$ alone is insufficient there. [Two-fluid kinetic and gradient equations, Eqs. (4.42), (4.46) and (4.47)](https://doi.org/10.1088/1475-7516/2014/06/037)

| Fixed action | $q$ | $x_{\mathrm{crit}}$, two dust fluids | $x_{\mathrm{crit}}$, two radiation fluids |
|---|---:|---:|---:|
| Reference | $1/2$ | $9/8$ | $27/16$ |
| Reference | 2 | $9/2$ | $27/4$ |
| Matched curvature | $1/2$ | $9/16$ | $27/32$ |
| Matched curvature | 2 | $9/4$ | $27/8$ |

Thus an exactly balanced pair of ordinary fluids extends the proportional background to high density and still fails the scalar gradient check. The calculations cover the fixed equal-Planck-mass laws and the two stated matter continuations. Other actions, matter ratios, interaction cutoffs and nonlinear evolutions would require their own calculation.

## 4. A differential test at fixed measured stress

Use a passing proportional de Sitter vacuum and a weak independently calibrated $g$-sector probe stress $T^g_{\mu\nu}$, with no $f$-sector probe. Require covariance conservation including apparatus support. Both $\delta R_g$ and the source trace $T=\bar g^{\mu\nu}T^g_{\mu\nu}$ are linear comparisons to the same background with constant $R$. Measure curvature by metric probes in the sourced volume and determine the stress trace separately. The test requires $T\ne0$ and perturbations small enough for linearization. A sufficient trace-amplitude restriction is $|T| \ll M^2\delta_H$, together with small metric and derivatives for the full solution. A traceless source and an exterior vacuum Ricci scalar would both give a null in this comparison.

Write $\gamma_g=\delta g$, $\gamma_f=\delta(f/q^2)$, $u=\gamma_g-\gamma_f$ as a tensor, and $v=(\gamma_g+q^2\gamma_f)/(1+q^2)$. In this paragraph $u_{\mathrm{tr}}$ denotes the trace of $u$. Let $M_+^2=M^2(1+q^2)$, calibrated by the common tensor response. The linear equations are

$$
\mathcal E[v]_{\mu\nu}=T^g_{\mu\nu}/M_+^2,\qquad
\mathcal E[u]_{\mu\nu}+\frac{\mu^2}{2}(u_{\mu\nu}-\bar g_{\mu\nu}u_{\mathrm{tr}})
=T^g_{\mu\nu}/M^2.
$$

The Bianchi identity gives $\nabla^\mu u_{\mu\nu}=\nabla_\nu u_{\mathrm{tr}}$. The linearized scalar curvature then obeys $\delta R[u]=-3H^2 u_{\mathrm{tr}}$. Tracing the massive equation yields $u_{\mathrm{tr}}=-2T/[3M^2\delta_H]$. Substituting $\gamma_g=v+q^2u/(1+q^2)$ gives the calibrated observable

$$
\mathscr C_g\equiv-\frac{M_+^2\,\delta R_g}{T}
=
\begin{cases}
1 & \text{GR with matched background and conserved measured stress},\\
1-\dfrac{2q^2H^2}{\mu^2-2H^2} & \text{the proportional bimetric vacuum}.
\end{cases}
$$

The massive trace constraint agrees with the covariant Fierz–Pauli source calculation. The replay substitutes the result into both original metric trace equations. It is a local Ricci response, with no inference of the trace from the GR equation used to define the observable. [Conserved-source trace constraint](https://arxiv.org/abs/hep-th/0011152)

| Fixed action | $\mathscr C_g$ at $q=1/2$ | $\mathscr C_g$ at $q=2$ |
|---|---:|---:|
| Calibrated GR | 1 | 1 |
| Reference bimetric | $-5/6$ | $-85/3$ |
| Matched-curvature bimetric | $-35/12$ | $-185/3$ |

For the $q=2$ examples even the sign changes. A test would estimate the slope of independently reconstructed local Ricci scalar versus applied trace across weak source amplitudes, with a traceless modulation as a control. GR with positive $G$ and the same measured stress and geometric calibration cannot give that response. The comparison presumes fixed renormalized matter stress and controlled higher-derivative corrections in the low-energy GR baseline. Additional unmeasured stress would invalidate that calibration. The test is a prediction in the weak, unscreened linear de Sitter domain. Source preparation, achievable precision, cosmological viability and nonlinear Vainshtein screening are unresolved for these examples. The two actions with the same mass and tensor source residues give different trace responses.

## 5. Where GRUT differs from the baseline

For the operational theory with the same preparation $\rho_0$, evolved map $\mathcal U_j$ and physical instrument $\mathcal I_{r_j}$ as GR plus quantum mechanics, the record history probability is

$$
p(r_1,\ldots,r_n)=
\operatorname{tr}\big[\mathcal I_{r_n}\mathcal U_n\cdots
\mathcal I_{r_1}\mathcal U_1(\rho_0)\big].
$$

Both versions supply the same inputs and give identical history probabilities. The cold-bath record prediction and the exact battery ledger are consequences in this common class. A different measurement law, independently selected preparation, or new response to a physically calibrated source would alter terms in the history probability. The earlier wedge control supplies a constraint on such a change. States with different full wedge entropy have identical stress and identical responses for the specified reflection-symmetric geometric probes. Any new coupling to records needs to specify a physical observable that distinguishes the proposed sources. [Matched wedge control](https://github.com/ryangrvr/TestingGRUT/blob/54ebb38a08e3144907583067517135d0c0f2fe8e/research/reality_framework/grut_spacetime_checkpoint_20261206/HORIZON_THERMODYNAMICS.md)

The thermal comparison has a stricter null even when two static metrics are presumed. For equilibrium defined by a common Killing generator, the local bath lapse $N_s$ gives $\beta_s=N_s\beta_\xi$ and $Q_s=Q_\xi/N_s$. Their product is $\beta_\xi Q_\xi$ for each consistently calibrated bath. A $g$-clock reading multiplied by unconverted $f$-proper heat produces the factor $N_g/N_f$. On a proportional background $N_f/N_g=q$ is constant. A calibrated two-radius double ratio of the two clock frequencies is therefore one. Genuine relative clock redshift would require a physical variation of $N_f/N_g$ and access to both clocks. Tolman invariance alone does not test the presence of two metrics in the equilibrium construction. [Tolman–Ehrenfest equilibrium](https://doi.org/10.1103/PhysRev.36.1791) · [Closed record and energy replay](closed_record_replay.json)

The curvature test in Section 4 locates a physical departure from pure GR in the extra massive spin-two response. Standard Hassan–Rosen theory gives the same departure. Its helicity zero has a metric trace coupling fixed by Fierz–Pauli constraints. The prospective scalar–Gauss–Bonnet model instead supplies independent scalar fields coupled to Euler curvature. The bimetric law serves as a separate continuum comparator. The working Einstein–matter action still defines operational GRUT, and an action containing both extensions has yet to be specified or selected. In particular the thermodynamic agreement gives no independent value of the horizon entropy density $\eta$. A stronger GRUT claim requires an independently derived area coefficient, source coupling, or preparation rule that changes a fixed comparison. **Foundational standing B/C.**

## Replay

All seven new cases and 19 earlier record and gravity cases passed in the focused run. Continuing the broader suite with the two previously documented standalone scripts excluded gave 266 passes and the same 10 failures, one skip and two collection errors as before. The failure and collection identifiers match the preceding run. [Known repository collection and provenance issues](https://github.com/ryangrvr/TestingGRUT/blob/ec4c81ad3f3e276ab026b259a65d1380d3e1659e/research/reality_framework/grut_scalar_gauss_bonnet_candidate_20261206/THREE_TRACK_AUDIT.md#test-results)

Use Python 3.12, SymPy 1.14 and pytest 8.4. The replay uses exact rational vacuum coefficients, two independent FLRW gradient expressions and polynomial root isolation before rounding the transition table. The physical checks apply to the specified models and reference domains.

~~~sh
cd research/reality_framework/grut_operational_working_theory_20261207
python bimetric_scalar_audit.py
python -m pytest -q test_bimetric_scalar_audit.py test_working_theory.py
~~~

[Executable](bimetric_scalar_audit.py) · [Exact and numerical output](bimetric_scalar_audit.json) · [Regression tests](test_bimetric_scalar_audit.py)
