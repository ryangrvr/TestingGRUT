# Qualifying a pulsar binary for the fixed-coupling test

6 December 2026. Hold the specified scalar–Gauss–Bonnet action, coupling and primary timing protocol fixed. This note checks the source requirements and gives a separate, prospective one-sided rejection test built from the same orbital decay and the pulsar spin period. The pinned candidate and GR calculations reproduce all 33 timing fields exactly. [Pinned prediction and results](https://github.com/ryangrvr/TestingGRUT/tree/80348bacd3adfad8620d40bed25572c421c24d0e/research/reality_framework/grut_scalar_gauss_bonnet_candidate_20261206) · [Primary benchmark](TIMING_SPEC.md)

## Spin and the rejection window

At matched mass, the leading Kerr charge has the ratio $Q(\chi)/Q(0)=2s/(1+s)$ with $s=\sqrt{1-\chi^2}$. The scalar dipole rate is multiplied by $F_\chi=[2s/(1+s)]^2$. This uses the horizon surface gravity on the perturbative Kerr background. The formal Kerr factor tends to zero at extremality. The comparison here uses nonextremal holes within the domain of the small-coupling approximation. [Horizon charge and Kerr result](https://arxiv.org/abs/1805.02668)

| Black-hole spin magnitude | Remaining dipole fraction | Excess decay over matched GR |
|---|---:|---:|
| 0 | 1 | 3.348% |
| 0.20 | 0.97969 | 3.280% |
| 0.80 | 0.56250 | 1.884% |

The original benchmark uses the nonspinning central signal and its model allowance with $|\chi|\le0.20$. Its signed residual is $\mathcal{R}=\dot P_b^{\mathrm{obs}}-\dot P_b^{\mathrm{kin}}-\dot P_b^{\mathrm{matter}}-\dot P_b^{\mathrm{GR}}$. On the negative side of the GR comparison, $\mathcal{R}<-7.00\times10^{-14}$ s/s rejects GR at the planned five-standard-deviation threshold. On the near-GR side of the candidate comparison, $\mathcal{R}>-5.3299\times10^{-14}$ s/s rejects the fixed benchmark. Between the thresholds neither is excluded by those one-sided decisions.

For perspective, recentering the prediction at independently measured $|\chi|=0.80$ and applying the same statistical and conventional allowances with five percent of the smaller signal moves the candidate's near-GR rejection boundary to $+6.44\times10^{-16}$ s/s. Exact zero would then fall short of five standard deviations. The corresponding leading-order spin limit for rejecting at zero under this recentered error model is about $0.797$. The frozen qualification uses the slow-spin interval. A limit on $|\chi|$ needs the full spin–orbit timing geometry. A small projected nodal effect alone could reflect alignment or an unfavorable view. The spin fit and conservative mass fit must stand without the scored $\dot P_b$. [Spin and timing geometry](https://arxiv.org/abs/1409.3882)

## The acceleration budget

Use positive acceleration for increasing recession. A missing acceleration $\delta a_\parallel$ gives $\delta\dot P_b=P_b\delta a_\parallel/c$. The candidate's central excess is equivalent to $-4.4115\times10^{-9}$ m/s$^2$. Even if acceleration gets the entire systematic allowance of $2\times10^{-14}$ s/s, its uncertainty must be at most $6.7980\times10^{-10}$ m/s$^2$. Any other systematic consumes part of that allowance.

For scale, Gaia measured the Solar System barycentre's Galactic acceleration as $(2.32\pm0.16)\times10^{-10}$ m/s$^2$. That magnitude is about nineteen times smaller than the complete mimic. The correction for a particular field system is the relative acceleration projected along its line of sight, with separately constrained proper motion and distance. The Shklovskii acceleration $\mu^2d$ is positive. Leaving it uncorrected shifts the period derivative toward less decay, which can mask the signal. Subtracting an overestimate instead creates a spurious negative residual. At 1 kpc and proper motion 10 mas/year, the term adds $2.14\times10^{-15}$ s/s to the 2.45-hour benchmark. [Gaia Galactic acceleration](https://arxiv.org/abs/2012.02036) · [Pulsar timing and Shklovskii corrections](https://doi.org/10.1007/s41114-024-00051-y)

A field location still leaves the possibility of a tertiary. A circular companion with mass $M_\odot$ at 1,159 AU produces the full acceleration mimic at edge-on conjunction, with no instantaneous line-of-sight jerk or transverse acceleration there. Its period is about 14,513 years. For a uniform ten-year span centered on conjunction, let $\Omega$ be this outer angular frequency and $a_0$ the required acceleration magnitude. The line-of-sight displacement starts with a quadratic and contains the time-delay quartic $a_0\Omega^2t^4/(24c)$ in magnitude. After fitting through degree two, its leading endpoint residual is $a_0\Omega^2T^4/(1680c)$, or about 16 ns. The leading sky residual after fitting position and proper motion at 1 kpc is about $1.06\times10^{-4}$ microarcseconds. These are the leading terms from projecting $t^4$ and $t^3$ onto Legendre polynomials over the stated span. This example quantifies the near-degeneracy of a wide companion. Limits on astrometric curvature or on a single jerk coefficient must be interpreted with their geometry and sensitivity. The primary comparison requires the total radial acceleration uncertainty, including any allowed companions, rather than just the smooth Galactic term.

The eccentricity drift gives a direct but much weaker check. Averaging the scalar angular momentum flux, proportional to the orbit average of $r^{-3}$, and using the scalar energy flux yields
$$
\delta\dot e=-\frac{\eta d^2 v^6 e}{2M(1-e^2)^{3/2}}
=-6.3998\times10^{-19}\ \mathrm{s^{-1}},
$$
with the same dimensionless scalar charge difference $d$ as in the flux calculation. The Newtonian angular momentum relation is $\dot e\,e/(1-e^2)=\dot a/(2a)-\dot J/J$. The leading edge-on second-harmonic Rømer-delay scale from $|\delta e|$ after ten years is $x|\delta e|/2=0.312$ ns, where $x$ is the pulsar's projected semimajor axis in light seconds. A common Doppler drift leaves the intrinsic eccentricity change untouched. The computed scale supports using independent acceleration information for the primary test. [Fixed flux calculation](README.md#the-excess-period-decay)

## A one-sided rejection using the spin and orbital clocks

A common Doppler factor multiplies the pulsar spin period $P_s$ and binary period $P_b$. Its logarithmic derivative cancels in the difference of the two fractional drifts. Croker and collaborators used this cancellation and the sign of intrinsic spin-down in their 2026 study of a different proposed orbital effect. Apply the same measured combination to the fixed negative scalar excess here. Express all quantities in a consistent timing frame and define
$$
X=\dot P_b^{\mathrm{obs}}-\dot P_b^{\mathrm{GR}}-\dot P_b^{\mathrm{other}}
-P_b^{\mathrm{obs}}\frac{\dot P_s^{\mathrm{obs}}}{P_s^{\mathrm{obs}}} .
$$
The non-Doppler term $\dot P_b^{\mathrm{other}}$ includes conventional changes to the orbit. Write $s_{\mathrm{int}}=\dot P_s^{\mathrm{int}}/P_s^{\mathrm{int}}$ in the intrinsic time convention. At matched conservative masses and orbit, the common time dilation cancels from the drifts and gives $X=\Delta\dot P_b-P_b^{\mathrm{int}}s_{\mathrm{int}}$. If a detached, stable pulsar has $s_{\mathrm{int}}\ge0$ after modeled glitches and other intrinsic changes, the candidate implies $X\le\Delta\dot P_b$. A larger spin-down pushes $X$ more negative, leaving this upper bound valid. [Common Doppler cancellation and the spin-down sign](https://arxiv.org/html/2611.24949v1)

One can also retain the spin-down mass loss in this equation. With adiabatic isotropic mass loss and moment of inertia $I$ fixed to leading order, the orbital fractional drift due to spin loss is $+\epsilon_s s_{\mathrm{int}}$ with $\epsilon_s=2 I\Omega_s^2/(Mc^2)$. Thus the subtraction still gives $X=\Delta\dot P_b-(1-\epsilon_s)P_b^{\mathrm{int}}s_{\mathrm{int}}$. At 5 ms with $I=10^{38}$ kg m$^2$ and the benchmark total mass the coefficient $\epsilon_s$ is $2.76\times10^{-4}$. Other matter terms and any allowed intrinsic spin-up need their own error account.

Use combined uncertainty $\sigma_X\le10^{-14}$ s/s, allow non-Doppler residual systematics of at most $2\times10^{-14}$ s/s, and allow five percent on the slow-spin candidate excess. With the declared one-sided Gaussian-equivalent coverage, $X>-5.3299\times10^{-14}$ s/s rejects the frozen coupling point without an external estimate of the common acceleration. The same nominal threshold comes from the existing error allowances applied to a different statistic. Under GR, an intrinsic fractional spin-down below $6.04\times10^{-18}$ s$^{-1}$ would place the expected central $X$ above that threshold. That corresponds to $\dot P_s^{\mathrm{int}}<3.02\times10^{-20}$ s/s for a 5 ms pulsar. This is a prospective sensitivity scale. Recycled pulsars with slower spin-down exist, for example the published intrinsic value for J0437−4715 is about $10^{-20}$ s/s at 5.76 ms. [Measured example of low intrinsic spin-down](https://doi.org/10.1088/0004-637X/762/2/96)

This comparison can exclude the extra decay on the near-GR side. A more negative $X$ can arise from an unknown larger intrinsic spin-down under GR. A positive identification of scalar radiation still requires independent acceleration or intrinsic spin-down information, together with the other source qualifications. The covariance of the two period derivatives, the conservative masses, the classification, the spin bound and the physical sign premise all enter an actual test. This derivation precedes discovery of a qualifying source and uses the specified synthetic benchmark.

## Source availability

No qualifying radio-timed black-hole binary was identified in the published source review. This is a literature and named-system screen. The live HEASARC query returned no rows through the available interface. The results below describe the published evidence for the named sources. [HEASARC catalog description](https://heasarc.gsfc.nasa.gov/w3browse/all/atnfpulsar.html)

| Published system | Qualification status |
|---|---|
| J0514−4002E | In NGC 1851, orbital period 7.45 days and eccentricity 0.708. The companion interval is $2.09$–$2.71\,M_\odot$ at 95% credibility and remains consistent with either a heavy neutron star or light black hole. The discovery analysis estimated $+(8.4\pm2.6)\times10^{-9}$ m/s$^2$ by attributing the observed orbital derivative mainly to the cluster. That gives the scale of the nuisance but is circular as an independent calibration of the same derivative. The November 2026 study still treats the companion as a black-hole candidate. [Discovery and timing](https://arxiv.org/html/2401.09872v1) · [2026 candidate analysis](https://arxiv.org/abs/2611.24949) |
| J0514−4002A | Another NGC 1851 system. Updated timing favors a massive white-dwarf companion and reveals an ongoing third-body encounter. [Published timing revision](https://cris.unibo.it/handle/11585/1045771) |
| J1740−3052 | The near-infrared counterpart is consistent with a main-sequence companion. [Companion identification](https://academic.oup.com/mnrasl/article/412/1/L63/1008442) |
| J0737−3039A/B | The 2.45-hour, $e=0.088$ double pulsar gives a precision precedent. Both constituents are neutron stars. [Double-pulsar timing](https://doi.org/10.1103/PhysRevX.11.041050) |

The primary test is ready for an independently identified compact field binary with credible conservative masses, a slow-spin bound and a sufficient total acceleration account. The separate spin-period comparison can support a one-sided rejection when the same binary qualifies on identity, conservative dynamics, spin and non-Doppler effects. The fixed coupling and both rejection procedures are prospective inputs to the observational test.

Replay the 33 timing fields and these checks with Python 3.12.
~~~sh
python qualification_check.py
~~~
[Stored arithmetic](data/qualification.json)
