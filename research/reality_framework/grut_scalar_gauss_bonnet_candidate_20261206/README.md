# A fixed scalar–curvature candidate and one radio-timing test

6 December 2026. Adopt the existing shift-symmetric Einstein–scalar–Gauss–Bonnet law at one fixed coupling. The outcome is the corrected orbital-period derivative of a radio pulsar around an independently identified black hole. The additional field carries a flux fixed by the action. The coupling remains an independent input. [Frozen timing comparison](TIMING_SPEC.md)

## Law and GR limit

Use $G=c=1$ in the action with signature $(-+++)$:
$$
S=\frac{1}{16\pi}\int d^4x\,\sqrt{-g}
\left[R-2\Lambda-2\nabla_\mu\phi\nabla^\mu\phi
+\lambda^2\phi\,\mathcal G\right]+S_m[g,\psi],
\qquad \lambda=0.50\ {\rm km},
$$
where $\mathcal G=R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma}-4R_{\mu\nu}R^{\mu\nu}+R^2$. Matter couples minimally to the metric. The cosmological constant and matter parameters retain their conventional matching. The scalar is massless and satisfies $\Box\phi=-\lambda^2\mathcal G/4$. For the binary we take a constant asymptotic scalar and no incoming scalar waves in the local flat-space approximation, on scales small compared with the cosmological curvature radius. Its constant can be set to zero since shifting $\phi$ adds a four-dimensional topological term. Here $\lambda$ is the length defined by the coefficient of $\phi\mathcal G$ in the displayed action. LVK instead expands its $f(\phi)=2\phi+\cdots$, so $\ell_{\rm LVK}=\lambda/\sqrt2=0.3536$ km and $\sqrt{\alpha_{\rm GB}}=\ell_{\rm LVK}/(2\pi^{1/4})=0.1328$ km. The archived specifications use $\ell_{\rm GB}$ for the length in the written action. The strain specification initially labeled it as the LVK length. The conversion here preserves the frozen action and predictions. This is below the published bounds of about $0.26$–$0.28$ km from GW230529 under the compact-object identification and matching used there. [LVK action and normalization](https://arxiv.org/html/2406.03568v3#S5) · [LVK bounds](https://doi.org/10.1103/r43k-51yq) · [Independent waveform analysis](https://doi.org/10.1103/PhysRevD.110.044022)

Use the perturbative branch connected to GR. If curvature and its variation are on scale $L$, the scalar sourced by a GR background is of order $\lambda^2/L^2$ and its backreaction enters at order $\lambda^4/L^4$ in that expansion. At zero coupling the constant-scalar branch gives exactly GR. In the finite-coupling domain use small $\lambda/L$, an adiabatic slow orbit and leading radiation, with a separate flux comparison because the dipole fraction can increase at low orbital velocity. The benchmark has $\lambda/m_{\rm BH}=0.0677$ with mass in length units and $v/c=0.00282$. No extrapolation through a merger is needed. [Strong-field evolution and domain caveats](https://doi.org/10.1103/p4mp-66xv)

## The excess period decay

At leading order around Schwarzschild, $\mathcal G=48m^2/r^6$. The static scalar equation gives $r^2(1-2m/r)\phi'=4\lambda^2m^2/r^3-\lambda^2/(2m)$, where the constant is fixed by horizon regularity. The $1/r$ charge is $Q_{\rm BH}=\lambda^2/(2m_{\rm BH})$. A regular stationary neutron star in the same shifted law has zero isolated scalar monopole. The horizon-charge theorem relates the black-hole charge to the surface gravity and Euler characteristic. At fixed mass the leading Kerr result changes the squared dipole by at most about two percent over $|\chi|\le0.2$. This is a leading isolated-body matching calculation. [Horizon charge theorem](https://arxiv.org/abs/1805.02668) · [Horizonless-star result](https://arxiv.org/abs/1510.02152)

Set $M=m_{\rm BH}+m_{\rm PSR}$, $\eta=m_{\rm BH}m_{\rm PSR}/M^2$, $v=(2\pi M/P_b)^{1/3}$ and $d=Q_{\rm BH}/m_{\rm BH}-Q_{\rm PSR}/m_{\rm PSR}$. The scalar dipole moment is $\mathbf D=\eta M d\,\mathbf r$ in the Newtonian center-of-mass frame. Its radiation field is $\mathbf n\cdot\dot{\mathbf D}/r$ in the dipole part. Integrating the stress from the action over directions gives luminosity $\langle|\ddot{\mathbf D}|^2\rangle/3$. The orbital average of $r^{-4}$, evaluated using the eccentric anomaly, gives the first eccentricity factor below. Use the ordinary GR quadrupole for the second:
$$
g_D=\frac{1+e^2/2}{(1-e^2)^{5/2}},\qquad
g_Q=\frac{1+73e^2/24+37e^4/96}{(1-e^2)^{7/2}} .
$$
The fluxes are $\mathcal F_D=\eta^2d^2v^8g_D/3$ and $\mathcal F_Q=(32/5)\eta^2v^{10}g_Q$. The binding energy is $E=-\eta Mv^2/2$. Energy balance and $P_b=2\pi M/v^3$ give
$$
\dot P_b=-\frac{192\pi}{5}\eta v^5\left[g_Q+\frac{5d^2}{96v^2}g_D\right].
$$
The same conservative orbit enters the GR comparison. The positive flux fixes the sign of the excess. [GR eccentric luminosity](https://doi.org/10.1103/PhysRev.131.435) · [Pulsar dipole radiation](https://arxiv.org/abs/2402.06305)

| Fixed benchmark | Value |
|---|---:|
| Black hole and pulsar masses | $5.0,\ 1.4\,M_\odot$ |
| Period and eccentricity | $2.45$ h, $0.088$ |
| GR intrinsic $\dot P_b$ | $-3.87607\times10^{-12}\ \mathrm{s/s}$ |
| Candidate intrinsic $\dot P_b$ | $-4.00586\times10^{-12}\ \mathrm{s/s}$ |
| Candidate minus GR | $-1.29789\times10^{-13}\ \mathrm{s/s}$, or $3.348\%$ faster decay |

The direct numerical eccentric-orbit average and the binding-energy balance reproduce the result. In ten years this excess gives an edge-on Rømer-delay scale of about $1.6$ ms at the most sensitive orbital phase before ephemeris refitting.

## Matched conventional comparison

Use a full GR timing model with the same orbit, propagation, noise and independently measured conservative masses. Fit the mass function, Shapiro delay and where applicable periastron advance without using $\dot P_b$. The one quantity to score is
$$
\mathcal R=\dot P_b^{\rm obs}-\dot P_b^{\rm kin}
-\dot P_b^{\rm matter}-\dot P_b^{\rm GR}(m_{\rm BH},m_{\rm PSR},e,P_b).
$$
The kinematic correction includes Galactic acceleration, the proper-motion contribution and any tertiary acceleration. Timing and environment data must bound matter effects and secular drift independently of the scored decay. [Pulsar timing corrections](https://doi.org/10.1007/s41114-024-00051-y)

| Conventional mimic | Required for the full central excess |
|---|---|
| Mass change | A chirp mass $2.00\%$ larger at fixed period and eccentricity. |
| Unmodeled line-of-sight acceleration | $-4.41\times10^{-9}\ {\rm m\,s^{-2}}$. This has exactly the same effect on the single derivative. A hidden tertiary can invalidate this comparison. |
| Ordinary electric dipole | A dimensionless charge-per-mass difference $1.62\times10^{-3}$, or $1.39\times10^{18}$ C if on the hole alone. |
| Environmental orbital loss | Additional energy extraction $7.63\times10^{24}$ W for the matched orbit. |

The electric mimic has the same leading phase or period-decay dependence. In SI put $q_{\rm el}=Q/(\sqrt{4\pi\epsilon_0G}\,m)$. Its dipole luminosity in geometric units is $(2/3)\eta^2(\Delta q_{\rm el})^2v^8g_D$, so it would need $|\Delta q_{\rm el}|=|d|/\sqrt2$. The required electric field on the nonspinning black hole alone is about 43 times the Schwinger field. Even splitting the charge with opposite signs, a star of radius at most 14 km and this hole would need at least one exterior radial field above ten times that scale. If ordinary QED discharge and the environment limit both exterior fields to the Schwinger scale, their electric dipole is below one percent of the predicted excess. This tests ordinary long-lived charges in a detached binary. A freely supplied dipole channel remains degenerate with the scalar coefficient. [Electric-charge comparison](https://doi.org/10.1103/PhysRevD.110.044022) · [Pair production and compact-object charge](https://doi.org/10.1088/1475-7516/2016/05/054)

Qualify the benchmark observation with combined statistical error at most $10^{-14}$ in $\mathcal R$ and conventional systematic half-width at most $2\times10^{-14}$. A separate five-percent allowance on the predicted excess is a design requirement for the candidate modeling error. For illustration, independent errors of $5\times10^{-15}$ in timing, $0.1\%$ in chirp mass, and $10^{-4}$ in eccentricity give a combined statistical error of $8.18\times10^{-15}$. Residual acceleration uncertainty $3\times10^{-10}\ {\rm m\,s^{-2}}$ contributes $8.83\times10^{-15}$ to the systematic allowance. Use the actual covariance and coverage in a data analysis.

Under those limits the predicted means are separated by at least $8.33\times10^{-14}$ after both conventional allowances and the candidate allowance. This is 8.33 times the planned statistical error. With calibrated Gaussian-equivalent tails, $\mathcal R<-7.0\times10^{-14}$ rejects the matched GR prediction at the five-standard-deviation threshold. A residual near zero at the same precision rejects this fixed coupling point. The double pulsar achieved $0.013\%$ corrected damping precision on a different system. The benchmark still requires a suitable pulsar–black-hole binary and an independently verified acceleration budget. The mass-gap companion in J0514−4002E illustrates why companion classification and cluster acceleration matter. [Precision precedent](https://doi.org/10.1103/PhysRevX.11.041050) · [J0514−4002E discovery](https://arxiv.org/abs/2401.09872) · [2026 treatment of the candidate](https://arxiv.org/abs/2611.24949)

## Replay and status

Run the timing calculation with Python 3.12.
~~~sh
python replay.py
~~~
The [stored outputs](data/results.json) also include an [exploratory strain check](STRAIN_SCREEN.md) that motivated choosing timing. To replay it, pass the pinned Cosmic Explorer spectrum through the curve option of the script and use NumPy. The replay checks the source's Git blob hash. [Pinned spectrum](https://raw.githubusercontent.com/CosmoStatGW/gwfast/8f2194ee11d0c35ccc8dd32e4012c246c64/psds/ce_strain/cosmic_explorer.txt)

This candidate supplies extra physical stress and radiation through a specified scalar–curvature interaction. The coupling and Einstein term remain independent inputs. The A01–A41 line retains its effective scope and the foundational verdict remains B/C. The radio comparison is a forward prediction and a prospective rejection test using standard measurement methods.
