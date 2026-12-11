# Testing one scalar against two across the same inspiral

6 December 2026. Hold the action length at $0.50$ km, the two curvature couplings equal, and the source-frame dipole threshold at $10$ Hz. The original $5+10\,M_\odot$ forecast remains the reference. A lighter black hole and a neutron star increase the signal, but a free one-scalar alternative can still fit the ground-band waveform when it is allowed small eccentricity. Observing the same inspiral below 1 Hz supplies an independent measurement of its low-frequency dipole. In the design calculation, that improves separation against one field even when its gap and strength are refitted. [Fixed action and reference](THRESHOLD_CANDIDATE.md)

## What the field basis fixes

For $\Phi_\pm=(\phi\pm\sigma)/\sqrt2$, the Euler density couples to $\sqrt2\lambda^2\Phi_+$. The mass term is $-\mu^2(\Phi_+-\Phi_-)^2$ in the normalization with kinetic coefficients $-2$. The mass matrix is therefore rank one, with its massive direction along $(1,-1)/\sqrt2$. Its null direction carries the exact constant shift of the massless field. The equal canonical pole strengths follow from the 45-degree angle between the curvature source and the massive direction in the chosen kinetic metric.

Interchange symmetry in the zero-gap theory also permits the kinetic term $-4\kappa\nabla\phi\cdot\nabla\sigma$, as the independent audit pointed out. For $|\kappa|<1$, canonical variables are $\varphi=\phi+\kappa\sigma$ and $\zeta=\sqrt{1-\kappa^2}\,\sigma$. Set the bare mass to $\mu\sqrt{1-\kappa^2}$ to hold the physical gap fixed. Then
$$
\lambda^2(\phi+\sigma)\mathcal{G}
=\lambda^2\left(\varphi+\sqrt{\frac{1-\kappa}{1+\kappa}}\,\zeta\right)\mathcal{G}.
$$
The massive-to-massless pole strength is $R=(1-\kappa)/(1+\kappa)$. Thus $\kappa=-1/3,0,+1/3$ give $R=2,1,1/2$ at the same gap and the same low-frequency strength. Their normalized dipoles at 20 Hz are 2.2990, 1.6495 and 1.3248. A generalized eigenvalue replay checks both pole locations and residues. A microscopic derivation needs to determine the direction in the canonically normalized kinetic metric, as well as the gap and coupling scale. [Fixed-gap pole replay](data/threshold_multiband.json)

The fixed rest energy $2.068\times10^{-14}$ eV lies below the lower endpoint of the scalar mass interval disfavored in the Aswathi et al. spin study for ages above $10^5$ years. The reported lower endpoint $5.5\times10^{-14}$ eV maps to a source-frame dipole threshold of $26.6$ Hz. That is a bound for a finite mass interval with specified age, spin and boson assumptions. The benchmark's status remains conditional on the astrophysical and field assumptions. [Aswathi et al.](https://arxiv.org/abs/2507.20979) · [LVK O4b/O4c bounds](https://doi.org/10.1103/dgjv-chmt)

## Lighter binaries in the ground band

Use the pinned CE40 noise curve, effective distance 50 Mpc, redshift 0.01 and a nonspinning circular injection. The baseline uses leading tensor amplitude and a TaylorF2 phase with 3.5PN point-mass and spin-orbit terms, quadratic spin through 3PN and 5PN and 6PN tides. The additional scalar phase includes the leading dipole and quadrupole thresholds and the Yukawa-orbit correction. The $3.6+1.4\,M_\odot$ example uses the published central GW230529-like masses in a synthetic observation. [Mass precedent and measured-source qualifications](https://doi.org/10.1103/r43k-51yq) · [Post-Newtonian spin coefficients](https://arxiv.org/abs/1303.7412) · [Tidal phase](https://arxiv.org/abs/1402.5156) · [CE40 design curve](https://dcc.cosmicexplorer.org/CE-T2000017/public)

The isolated neutron-star monopole vanishes for the exact massless shift symmetry. The finite mass changes the static matching. In spherical symmetry, a regular star gives
$$
r^2\sqrt{AB}\,\sigma'
=-\lambda^2(B-1)\sqrt{B/A}\,A'
+\mu^2\int_0^r u^2\sqrt{A(u)/B(u)}\,\sigma(u)\,du
$$
for metric coefficients $g_{tt}=-A$ and $g_{rr}=1/B$. The last term allows a finite-mass monopole in the overlap solution. Leading forecasts set that monopole to zero. As a sensitivity check, allowing a stellar charge of either sign at one percent of the hole's charge moves the $3.6+1.4\,M_\odot$ projected norms by about two percent. This is a stress test on the matched charge. A precise finite-mass calculation would depend on the stellar equation of state and the fields in the binary. [Horizonless-star theorem](https://arxiv.org/abs/1510.02152) · [Massive compact-object matching](https://arxiv.org/abs/2611.14934)

| Source masses in $M_\odot$ | Leading mass and massless dipole fit, 5–80 Hz | Physical TaylorF2 parameters and a massless dipole, 5–80 Hz | Original enlarged phase span, 5–80 Hz |
|---|---:|---:|---:|
| $5+10$ | 0.804 | 0.173 | 0.0142 |
| $5+1.4$ | 5.727 | 0.773 | 0.103 |
| $3.6+1.4$ | 28.421 | 3.844 | 0.513 |
| $3+1.4$ | 68.831 | 9.315 | 1.242 |

All entries are noise-weighted phase norms in the design calculation. The massive dipole changes the adiabatic chirp locally as $(f-f_*)_+^{3/2}$. Integrating the phase curvature twice gives $(f-f_*)_+^{7/2}$, which is smooth through three phase derivatives. An observed chirp also rounds the immediate edge. The original decline from 0.804 to 0.014 corresponds to removing 98.2 percent of the residual norm, or 99.97 percent of its squared norm. It comes from the deliberately enlarged phase span. The physical-parameter result is the middle numerical column in the table.

A single scalar with adjustable gap and nonnegative strength is the stronger comparison. It gets one shared amplitude for the dipole, quadrupole and conservative effects. A numerical grid and local refinement cover thresholds from zero to twice the highest detector frequency. The rescaled masses and intrinsic parameters are then refitted with a nonlinear phase model for the two lighter systems. The following are attained waveform distances in 5–200 Hz using the exact complex difference at matched leading amplitudes. Require $100\le\Lambda_{\mathrm{NS}}\le1500$, $|\chi_{\mathrm{BH}}|\le0.20$ and $|\chi_{\mathrm{NS}}|\le0.05$ in these examples. The stellar spin quadrupole uses a representative coefficient of four. These are declared fit ranges for the forecast. The eccentric fit uses $0\le e\le0.05$ at the detector threshold and allows a constant acceleration when specified. [Low-eccentricity phasing](https://arxiv.org/abs/1605.00304) · [Acceleration phase](https://arxiv.org/abs/2401.04175) · [Fitted parameters](data/threshold_review.json)

| One-scalar fit at 50 Mpc | $3.6+1.4\,M_\odot$ | $3+1.4\,M_\odot$ |
|---|---:|---:|
| Free gap, with circularity and zero acceleration fixed | 8.15 | 21.03 |
| Free gap, fitted eccentricity and zero acceleration | 0.596 | 1.96 |
| Free gap, fitted eccentricity and $|a_\parallel|\le1$ m/s$^2$ | 0.501 | 1.76 |
| Massless scalar, fitted eccentricity and $|a_\parallel|\le1$ m/s$^2$ | 17.70 | 46.51 |

In the zero-acceleration fit, an eccentricity of about 0.0016 or 0.0024 at 9.90 Hz already suffices to bring the free-gap competitor below the design threshold. The one field chooses nearly the same gap as the second field of the injection. Changes in orbital and structure parameters absorb much of the missing massless signal in the ground band. Fit results above five are attainable distances from particular fitted alternatives, with the other restrictions shown in the table. A certified minimum would require a wider nonlinear search.

## One inspiral in two detectors

An earlier observation of the same chirp can measure the massless dipole while the massive radiation is closed. Use the public B-DECIGO design PSD of Isoyama, Nakano and Nakamura, Eq. (20), for a four-year Newtonian frequency interval ending at 1 Hz. The start is 0.09165 Hz for $3.6+1.4\,M_\odot$ and 0.09657 Hz for $3+1.4\,M_\odot$. The times to the end of that band are used to set its start. Add the same CE40 ground band as above. Each band is allowed its own affine phase and two conventional environmental phase directions. Share the masses, spins, tidal deformability, gap and scalar amplitude. This check can work without counting phase cycles across the gap between instruments. [B-DECIGO design](https://academic.oup.com/ptep/article/2018/7/073E01/5061518) · [Multiband massive-field precedent](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.110.064018)

For each trial gap, project the source phase and the trial single-scalar phase against the shared physical parameters and the independent per-band nuisance terms. Fit a nonnegative amplitude in the projected space and minimize over the gap. The tied result is a design forecast in the unwrapped phase approximation. One adverse screen floats ground-only $f\log f$ and the powers $f^{4/3},f^{5/3},f^2,f^{7/3}$ to represent selected 4PN–6PN uncertainty. The other repeats the earlier independent low-order circular, dipole and tidal terms in the ground band. [Multiband numerical replay](data/threshold_multiband.json)

| Binary masses in $M_\odot$ | Ground band | Shared physical waveform, free one-scalar gap | Also free selected ground terms from 4PN through 6PN | Broad independent ground phase |
|---|---:|---:|---:|---:|
| $3.6+1.4$ | 5–80 Hz | 6.27 | 3.73 | 0.513 |
| $3.6+1.4$ | 5–200 Hz | 19.29 | 4.69 | 1.014 |
| $3+1.4$ | 5–80 Hz | 15.14 | 8.98 | 1.242 |
| $3+1.4$ | 5–200 Hz | 46.35 | 11.23 | 2.456 |

With both independent ground phase spans allowed together in the 5–200 Hz comparison, the residuals fall to 0.716 and 1.734. Halving the quadrature grid changes the 11.23 result by $4.1\times10^{-5}$. Tightening the relative singular-value cutoff from $10^{-12}$ to $10^{-14}$ leaves its reported digits stable.

The four-year early-band design gives tensor norms of 452 and 421. Under the local phase model its marginalized one-standard-deviation errors on the massless dipole amplitude, in units of the predicted amplitude, are 0.067 and 0.035. The freely fitted single scalar chooses a gap close to zero in the combined 5–200 Hz comparison. Its massless response explains the early band, after which it lacks the later threshold. This is why the shared-parameter comparison improves. Absolute phase uncertainties in two bands and the scope of the admissible comparison determine the gain. A nonlinear replay resums the leading balance-law factor $1/(1+\delta)$, with $\delta$ the fractional scalar chirp contribution. Its near-zero-gap fits in the extended ground band attain waveform norms of 82.3 and 206.7 and touch the adopted spin and tidal bounds. Those constrained local fits and the unbounded shared-parameter projection give different results. The conclusions in the table use the stated projections, with no claim of a global nonlinear minimum.

A detector-independent implication follows if a calibrated inference can establish the reduced dipole at detector frequencies $f_a=0.2$ and $f_b=0.6$ Hz. If both strengths are between 0.95 and 1.05 in the predicted low-frequency units, a single scalar of threshold $\tau$ must be active at both frequencies. With $r=(0.95/1.05)^{2/3}$, the two measurements require
$$
\tau^2\le \frac{1-r}{f_a^{-2}-r f_b^{-2}} .
$$
Thus $\tau\le0.054$ Hz and its common strength $A$ is at most 1.063. Such a field has a reduced dipole at most 1.063 throughout the ground band. The fixed law predicts 1.6495 at source-frame 20 Hz. The amplitude errors above are for a single low-band amplitude under the declared phase model. The two separately calibrated 5 percent flux measurements in this implication are an illustrative sufficient condition.

## Evidence for reopening

The strongest result here is a conditional way to distinguish the fixed law from a free single scalar. A $3+1.4\,M_\odot$ source at the benchmark distance clears the comparison norm of five even when selected ground-band 4PN through 6PN shapes are free. With a broad independent phase span the same source falls below five. If a full detector and waveform calibration could bound the net modeling displacement below about 6.2 noise-weighted units in the first comparison, a true separation of 11.23 would still leave five. This follows by the triangle inequality and specifies the required calibration. The calculation uses a design study, leading scalar radiation and model-dependent phase projections. The available comparison uses synthetic detector data.

A data comparison can reopen the empirical branch if the early dipole and the later extra loss agree with the one action and the matched one-field model fails after independently bounded waveform and detector systematics. The fixed equal residues must also predict the later amplitude when the early result determines the overall strength. Another theory with the same two poles and matched charges predicts the same comparison at this order. A microscopic result can independently reopen the law-selection branch by fixing the pole gap and relative residue and excluding the kinetic-mixing family. The present numerical and structural checks leave those evidence requirements open.

Run the ground and multiband replays using Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. Both check the SHA of the original CE40 design spectrum. Threaded arithmetic or optimizer versions may change the last reported digits of the best fit.

~~~sh
OPENBLAS_NUM_THREADS=1 python threshold_review.py
OPENBLAS_NUM_THREADS=1 python threshold_multiband.py
~~~
