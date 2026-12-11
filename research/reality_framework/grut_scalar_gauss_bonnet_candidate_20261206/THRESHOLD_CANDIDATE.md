# A second curvature response with a fixed radiation threshold

6 December 2026. This exploratory gravity law adds a second physical way for curvature to store and radiate energy. The extra response turns on at a fixed frequency. In the leading dipole calculation, a binary's normalized excess is 1 below the new threshold and 1.6495 at twice the threshold. A single scalar with freely chosen mass and coupling cannot fit the predicted dipole strengths at three specified frequencies to within 20.39 percent of the low-frequency excess. The separate strain screen shows that this difference is too small for the benchmark event once ordinary phase freedom is included.

## Candidate law and its GR regime

Use metric signature $(-+++)$ and $G=c=1$. With minimally coupled ordinary matter, take the displayed terms as the leading classical action,
$$
S=\frac{1}{16\pi}\int d^4x\sqrt{-g}
\left[
 R-2\Lambda-2(\nabla\phi)^2-2(\nabla\sigma)^2-2\mu^2\sigma^2
 +\lambda^2(\phi+\sigma)\mathcal G
\right]+S_m[g,\psi].
$$
Fix $\lambda=0.50$ km in this convention and choose $\hbar c\mu=2.06783\times10^{-14}$ eV. This corresponds to a five-hertz rest frequency, $c\mu/(2\pi)=5$ Hz. The coupling is inherited from the timing benchmark. The mass gap is an explicit hypothesis chosen to place the dipole threshold in the low-frequency ground-based band. Neither scale has been derived from GRUT's organizational results. The action uses one shared curvature coefficient and a single soft interchange-breaking mass. When $\mu=0$ the displayed scalar sector is symmetric under $\phi\leftrightarrow\sigma$. Equal coefficients at the matching scale are an input of this benchmark. The massive field has positive free energy with these kinetic and mass signs.

The equations are $\Box\phi=-\lambda^2\mathcal G/4$ and $(\Box-\mu^2)\sigma=-\lambda^2\mathcal G/4$. Use a constant asymptotic massless field, a vanishing asymptotic massive field and the retarded branch with no incoming scalar waves. At $\lambda=0$ that empty scalar branch gives GR. At finite coupling work in the small-curvature, small-coupling derivative expansion and adiabatic inspiral. The two scalar fields are sourced by the curvature at order $\lambda^2$ and act back on the orbit and metric at order $\lambda^4$. The inverse curvature length and local excitation wave numbers must lie well below the actual EFT cutoff. This calculation uses the exterior low-energy regime of the earlier matching, with an additional degree of freedom well below the inverse action length. [EFT regime and field normalization](EFT_MATCHING.md)

The massive field is a retarded integral of the earlier curvature against the massive wave Green function. That Green function has causal support inside the light cone as well as on its front. In this law a change in curvature can leave an excitation whose subsequent propagation depends on the frequency content of the history. This is a concrete modification of gravitational response, with the gap and coupling specified in the action.

## Matching and the measurable prediction

Use a quasi-circular, nonspinning $5+10\,M_\odot$ black-hole binary. Call $f$ the source-frame frequency of the leading tensor wave, whose angular frequency is twice the orbital angular frequency. The massless charge-per-mass values are $q_A=\lambda^2/(2m_A^2)$. The massive field sees the same leading monopole in the overlap region $r_H\ll r\ll\mu^{-1}$ around each isolated hole.

The massive matching has a simple static check. For the Schwarzschild lapse $B=1-r_H/r$, the regular radial equation integrates to
$$
r^2 B\sigma'=-Q[1-(r_H/r)^3]+\mu^2\int_{r_H}^r u^2\sigma(u)\,du,\qquad
Q=\lambda^2/(2m).
$$
With both scalars vanishing at infinity, the maximum principle gives $0\le\sigma(r)\le\phi(r)\le(11/6)Q/r$ on this background. The mass contribution to the current at a finite matching radius is thus at most $(11/12)(\mu r)^2Q$. The deviation of $-r^2 B\sigma'/Q$ from unity is bounded by $(r_H/r)^3+(11/12)(\mu r)^2$. Optimizing this bound gives $7.89\times10^{-4}$ and $1.81\times10^{-3}$ respectively in the two buffer regions. These are static current checks for isolated Schwarzschild holes and the strain calculation uses their leading matched charges. Binary dynamics, spin and further matching corrections require their own error estimates. [Massive single-scalar matching](https://arxiv.org/abs/2611.14934)

For a scalar wave of angular frequency $\omega$, the emitted power in multipole $\ell$ acquires a factor $(k/\omega)^{2\ell+1}$ at fixed source multipole, where $k=\sqrt{\omega^2-\mu^2}$ in units $c=1$. The $\ell$ derivatives of the source moment give the factor $k^{2\ell}$ in power, and the outward energy flux provides the remaining factor $k/\omega$. The leading total scalar dipole flux is therefore
$$
\mathcal{F}_{\mathrm{dip}}
=\frac{\eta^2 d^2v^8}{3}\left[
 1+\Theta(f-f_*)\left(1-\frac{f_*^2}{f^2}\right)^{3/2}\right],
 \qquad f_*=10.0\ \mathrm{Hz},\qquad d=q_1-q_2 .
$$
The source-frame threshold appears at $f_* /(1+z)$ in the detector. The two terms have equal asymptotic strengths after removing the common $v^8$ factor and group-velocity suppression. The same massive field has a scalar quadrupole threshold at $f_*/2$ and exponent $5/2$. These relations follow from one mass gap and the two specified couplings. The threshold formula uses a periodic orbit or the adiabatic limit away from the narrow edge of a chirp. [Massive dipole searches](https://doi.org/10.1103/PhysRevLett.134.191402) · [Distinct dipole and quadrupole thresholds](https://arxiv.org/abs/2611.14934)

The tensor chirp encodes this loss through $\dot f=-\mathcal{F}/(dE/df)$ and $\Psi''(f)=2\pi/\dot f$, using the same frequency frame on both sides. To isolate the proposed radiation channel, an inference needs the conservative energy slope, tensor radiation and other scalar multipoles from the matched comparison. The following strengths are for the leading dipole alone, normalized by the low-frequency massless strength of the fixed law.

| Source-frame tensor frequency | Fixed two-field prediction | Best fitted single-scalar values across these frequencies |
|---|---:|---:|
| 5 Hz | 1.0000 | 0.7961 |
| 8 Hz | 1.0000 | 1.2039 |
| 20 Hz | 1.6495 | 1.4456 |

For the single-field control, allow any nonnegative common dipole amplitude and any threshold $\tau\ge0$, including the massless case. At frequency $f_i$ write $w_i=[1-(\tau/f_i)^2]_+^{3/2}$ and let $y_i$ be the reference table entry. If the common amplitude is $a$, the feasibility condition $|aw_i-y_i|\le E$ defines an interval for $a$. For $\tau<5$ Hz their intersection first exists at
$$
E=\max_{i,j}\frac{|y_iw_j-y_jw_i|}{w_i+w_j}.
$$
The bound from the 5 and 8 Hz bins increases with $\tau$. The relevant signed gap from the 8 and 20 Hz bins decreases until the two bounds cross. Their crossing at 2.9263 Hz also satisfies the 5 and 20 Hz constraint, certifying the minimum $E=0.203884$. Thresholds at or above 5 Hz miss the first bin by 1. GR has zero scalar dipole, and a single ordinary massless sGB field has frequency-independent reduced dipole strength at this order. A generic model with two independent radiation fields can reproduce these strengths by assigning the corresponding masses and charges. The present law supplies their common curvature coefficient in advance, together with the linked quadrupole threshold.

## Strain sensitivity and conventional freedom

For an illustrative forecast also include the leading binding-energy and tensor-flux changes at fixed orbital frequency from the scalar interaction between massive charges. The Yukawa potential is $-\eta M^2 q_1q_2 e^{-\mu r}/r$ in geometric units. At fixed frequency let $s=\mu r_{\mathrm{GR}}$ with $r_{\mathrm{GR}}=M/v^2$. The combined first-order shift of the tensor chirp from the extra Yukawa interaction is
$$
\frac{\delta\dot f}{\dot f_{\mathrm{GR}}}=\frac{2q_1q_2}{3}(1+s+2s^2)e^{-s}.
$$
This follows from the change in the circular radius, $\delta r/r=q_1q_2(1+s)e^{-s}/3$, the shift in the binding energy at fixed frequency, and the $r^4\Omega^6$ tensor luminosity. The massive scalar quadrupole contributes $\overline q^{\,2}[1-(f_*/2f)^2]_+^{5/2}/6$ relative to the leading tensor luminosity, with $\overline q=(m_2q_1+m_1q_2)/M$. These terms and the massive dipole enter $\delta\Psi''=-2\pi(\delta\dot f/\dot f_{\mathrm{GR}})/\dot f_{\mathrm{GR}}$. The already matched massless sector is common to the target and to the massless comparison. The massive dipole contribution to the raw phase reaches $-0.00307$ rad at 20 Hz in the source frame when anchored to zero phase and slope at threshold. The estimated edge width $\sqrt{\dot f/(2\pi)}$ is about 0.09 Hz in the detector frame at the stated chirp.

Use the same pinned public 40 km Cosmic Explorer amplitude spectrum as the earlier strain comparison, with effective distance 50 Mpc, redshift 0.01, and detector band 5–80 Hz. Use a leading stationary-phase amplitude, stationary Gaussian design noise, and linearized phase projection. The numbers are signal norms in this calculation. The broader span allows independent circular PN terms, tides, leading eccentricity and acceleration. [Cosmic Explorer design sensitivity](https://dcc.cosmicexplorer.org/CE-T2000017/public) · [Earlier comparison](STRAIN_SCREEN.md)

| Fit freedom | Residual phase norm |
|---|---:|
| Arrival time and phase only, with other parameters fixed | 19.37 |
| Also vary the leading chirp mass term and a massless dipole | 0.804 |
| Enlarged conventional phase span with independent coefficients | 0.0142 |

The enlarged fit is deliberately permissive. A tighter singular-value cutoff gives 0.0122. Refining the frequency quadrature changes the stated 0.0142 by about $8\times10^{-9}$ at the original cutoff. Even the narrower fitted comparison falls below unit norm for this source and these inputs. The forecast uses leading radiation and idealized noise. A measured-strain comparison would need the full waveform, physical-parameter likelihood and detector calibration. The signal shape gives a concrete test, and the benchmark sensitivity is adverse.

Existing searches for massive dipoles and estimates from black-hole superradiance motivate an observational consistency check on this specific two-field law. At the proposed rest mass, $G M\mu/c^2=0.1$–$0.3$ corresponds to holes of roughly $650$–$1{,}940\,M_\odot$. Applying spin-population exclusions there would require suitable measured masses, spins and ages. Existing single-field waveform bounds cannot be transferred by treating the two fluxes as one. The numerical results above use a synthetic inspiral and a design curve. [Published massive-field waveform constraints](https://doi.org/10.1103/PhysRevLett.134.191402) · [Published superradiance population constraints](https://arxiv.org/abs/2507.20979)

The scientific result is a specified departure from GR and from the single-channel benchmark, with a coherent low-energy radiation calculation and an adverse detector forecast. The choice of a second curvature field and its gap are physical hypotheses. A foundational change would need independent grounds for them or an observation that resolves the predicted response against matched alternatives.

## Replay

Use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The script checks the amplitude spectrum against the original pinned Git blob. Compare its output with the [stored result](data/threshold.json).

~~~sh
python threshold_check.py
~~~
