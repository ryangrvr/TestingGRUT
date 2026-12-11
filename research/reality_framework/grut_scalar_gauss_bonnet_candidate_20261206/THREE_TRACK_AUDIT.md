# Three-track audit of the fixed two-channel gravity benchmark

**Verdict B/C.** The reported multiband separation reproduces. With ET-LF and the higher harmonic included, the broad-phase single-scalar fit leaves a separation of 2.654, below the design norm of five. The GRUT-RAI checks reproduce their finite-system results and leave the curvature coupling, mass gap and canonical residues open.

The audit starts from PR #35 revision [`4f09fe6`](https://github.com/ryangrvr/TestingGRUT/tree/4f09fe61e864c2f3622cbe47b31a44af46aee964). The nonspinning, circular $3.0+1.4\,M_\odot$ injection has effective distance 50 Mpc and redshift $z=0.01$. Each scalar has action length $\lambda=0.50$ km. The source-frame quadrupolar tensor frequency at massive dipole onset is $f_0=10$ Hz, so $m_sc^2=hf_0/2=2.067833848\times10^{-14}$ eV. The detector-frame onset is $9.90099010$ Hz. The equal-residue injection has $R=1$. The $R=0.5,2$ controls hold the light-channel coupling and the physical gap fixed. The GR-connected, weak-curvature adiabatic inspiral still uses the matched leading black-hole charge, with zero neutron-star monopole in the forecast. A finite massive-field stellar monopole and the full binary EFT error remain matching questions. The separate prospective radio test retains its source qualifications. [Multiband baseline](MULTIBAND_THRESHOLD.md) · [EFT matching](EFT_MATCHING.md) · [Radio source qualification](SOURCE_QUALIFICATION.md)

| Track | Pass | Fail or open |
|---|---|---|
| 1. Separation and variance | Reproduced both endpoints. The selected phase model clears five with B-DECIGO + CE and with ET-LF added. | Broad ground phase freedom leaves every network below five. Independent waveform calibration to the required mismatch is open. |
| 2. Coupling ratio | Fixed- and free-gap Fisher estimates reproduce. Both ratio controls clear five against one scalar in the selected B-DECIGO + CE fit and lie below the published GW230529 comparison scales. | Both controls fall below five under broad ground phase freedom. The GW230529 calculation is a leading scale check. |
| 3. Microscopic matching | The diagonal-kinetic $S_N$ portal gives $R=N-1$ in the declared EFT. The solver and capacity replays pass within their own models. | $S_N$ and the common shift allow kinetic mixing. The reviewed GRUT-RAI calculations supply no continuum matching for the doublet or triplet. |

## 1. What absorbs the multiband difference

The B-DECIGO design observes the Newtonian four-year approach from 0.09657 to 1 Hz. CE40 spans 5–200 Hz. The vector norm of the projected residual uses $4|\tilde h|^2/S_n$ as the phase weight. The competitor is one scalar with a common nonnegative flux strength and a detector-frame dipole threshold searched on $[0,400]$ Hz with grid and local refinement. It shares the physical TaylorF2 mass, aligned-spin and stellar-tidal coordinates across bands. Each detector has its own epoch and phase. The baseline also projects independent leading eccentricity and line-of-sight acceleration directions in each band, which gives the competing phase model additional freedom. Scalar emission includes the leading quadrupole channel at half the dipole onset in tensor frequency. [B-DECIGO PSD, Eq. (20)](https://doi.org/10.1093/ptep/pty078) · [CE40 ASD](https://dcc.cosmicexplorer.org/CE-T2000017/public)

In the selected fit, the independent CE shapes represent 4PN log, 4.5PN, 5PN tidal, 5.5PN and 6PN. The broad fit adds the CE dipole shape and independent point-mass phase shapes through 3.5PN. The detailed decomposition uses $x=f/f_{*,\mathrm{det}}$ and a zero-gap comparator with refitted strength. This puts the subsets on one set of rank-24 resolved directions from 27 normalized columns. In the ordered column, the starting design is the selected fit. The order-averaged column is a Shapley allocation across all 128 subsets starting with the selected design after removing its independent 5PN shape. The shared physical tide is still fitted in that starting design. The allocations are in squared noise-weighted phase norm.

| Added CE freedom | Phase shape | Absorbed in listed order | Power remaining in listed order | Order-averaged absorption |
|---|---|---:|---:|---:|
| Independent dipole, 0PN, 1PN | $x^{-7/3}, x^{-5/3}, x^{-1}$ | 112.40208140 | 13.73989462 | 51.53448018 |
| 1.5PN | $x^{-2/3}$ | 0.00005901 | 13.73983562 | 13.11922263 |
| 2PN | $x^{-1/3}$ | 5.56971708 | 8.17011854 | 11.94002446 |
| 2.5PN | $\log x$ after phase-offset projection | 5.16349989 | 3.00661865 | 10.94085933 |
| 3PN | $x^{1/3}, x^{1/3}\log x$ | 0 | 3.00661865 | 24.79162137 |
| 3.5PN | $x^{2/3}$ | 0 | 3.00661865 | 9.69537324 |
| 5PN ground tidal shape | $x^{5/3}$, corresponding to extra freedom in $\widetilde\Lambda$ | 0 | 3.00661865 | 6.33440531 |
| Total | | 123.13535737 | 3.00661865 | 128.35598652 |

The fully gap-profiled loss is $11.231284^2-1.733960^2=123.13512163$, or 97.62% of the selected residual power. The fixed-gap endpoints used for attribution are 11.23129449 and 1.73396040. The Shapley seed has power 131.36260517. The zero sequential 5PN entry follows from its existing presence in the selected fit. The 3PN and 3.5PN rows illustrate overlapping directions. An attribution depends on which coefficients are varied together and the rank resolved by the declared projection. The half-grid controls yield 11.23132549 and 1.73394709 at zero gap. At the relative singular-value cutoff $10^{-14}$ instead of $10^{-12}$, the zero-gap selected norm is 11.23128408 and the broad norm is 1.30635393. The broad failure is robust to these two cutoffs. Its precise value is sensitive to the admitted nearly collinear directions.

### Physical parameters, higher harmonic and ET-LF

The physical-parameter runs share both masses, both aligned spins and the neutron-star tidal parameter. Their circular, zero-acceleration case floats these parameters and the epoch and phase. A separate control restores the environmental phase directions. Use a local slope $\Lambda_{\rm NS}=\Lambda_{1.4}(1.4M_\odot/m_{\rm NS})^6$ in the EOS prior. The Gaussian width is $237.88/1.64485363=144.620771$ from the upper interval of an external GW170817 and NICER inference. For this forecast its center is the injected $\Lambda_{1.4}=400$. This Asimov prior approximates the uncertainty of the external information and assumes consistency with the injected star. [Independent tidal inference](https://arxiv.org/abs/2505.14822)

For $q=0.466667$ and inclination $60^\circ$, the CE (3,3) mode uses a leading stationary-phase amplitude with polarization-summed angular weights. At the same orbital frequency the (3,3)-to-(2,2) Fourier amplitude ratio is $(9/8)\sqrt{1-4\eta}\,v\,\sin\iota\sqrt{2/3}$, where $v=(\pi GM_zf_{22}/c^3)^{1/3}$. The phase responds as $(3/2)\Psi_{22}(2f/3)$, with the same CE epoch, orbital phase and fitted phase coefficients. The threshold is at $15$ Hz for (3,3) in the source frame and $14.851485$ Hz at the detector. The mode has design norm 163.148408 at the adopted orientation and vanishes face-on. This calculation uses the leading orthogonal-harmonic approximation at fixed effective (2,2) distance. It leaves coherent mode cross terms, detector antenna inference and amplitude re-fitting open. [Leading harmonic amplitude, Eq. (82)](https://arxiv.org/abs/0710.0614)

ET-LF uses the public ET2026a 10 km L-shaped low-frequency interferometer curve for incidence $15^\circ$ off zenith. Use only 2–10 Hz with its own epoch, phase, eccentricity and acceleration projection. Its tensor norm in this design is 767.718968. The local curve contains the bracketed nodes of upstream columns one and three and uses log interpolation of the strain ASD. [Exact ET upstream revision and table](https://gitlab.et-gw.eu/pub/et-sensitivity-curves/-/blob/22c490213505adcfa5c66d1bc15f4b676fcbc6d9/ET2026a/10_km/LF/data/total.txt) · [Local numerical excerpt](data/ETLF_2026a_10km_2-10Hz_ASD.txt)

| B-DECIGO + CE configuration | Tensor norm $\rho$ | Separation $D$ | Exact phase exponential at that fit | $M_{\rm sys}$ below $D$ | $M_{\rm sys}$ retaining five |
|---|---:|---:|---:|---:|---:|
| Original selected ground PN | 3130.020276 | 11.231284 | 11.231013 | $6.437756\times10^{-6}$ | $1.981668\times10^{-6}$ |
| Original broad ground PN | 3130.020276 | 1.733960 | 1.733960 | $1.534455\times10^{-7}$ | No allowance |
| Physical circular, (2,2) only | 3130.020276 | 149.084916 | 148.527505 | $1.134340\times10^{-3}$ | $1.059529\times10^{-3}$ |
| Physical circular, CE (3,3) and EOS prior | 3134.269345 | 151.642629 | 150.783012 | $1.170415\times10^{-3}$ | $1.094505\times10^{-3}$ |
| Physical with environment, CE (3,3) and EOS prior | 3134.269345 | 80.160185 | 79.840192 | $3.270505\times10^{-4}$ | $2.875233\times10^{-4}$ |
| ET-LF, selected ground PN | 3222.796820 | 14.526279 | 14.525176 | $1.015811\times10^{-5}$ | $4.368685\times10^{-6}$ |
| ET-LF, broad ground PN | 3222.796820 | 1.734007 | 1.734007 | $1.447458\times10^{-7}$ | No allowance |
| ET-LF, CE (3,3) and EOS prior, selected ground PN | 3226.923727 | 23.873571 | 22.837647 | $2.736701\times10^{-5}$ | $1.710412\times10^{-5}$ |
| ET-LF, CE (3,3) and EOS prior, broad ground PN | 3226.923727 | 2.654122 | 2.654080 | $3.382473\times10^{-7}$ | No allowance |

For nearby equal-norm strain models, a mismatch $M$ corresponds to a noise-weighted displacement $\rho\sqrt{2M}$. The table requires that the total model and calibration displacement be below $D$, or below $D-5$ to preserve the five-unit margin by the triangle inequality. Both columns use the projected design $D$ and include the common EOS-information coordinate where present. They are requirements for an external calibration at those forecast separations. If the exponentiated distance 22.837647 replaces 23.873571 in the combined selected row, the margin ceiling is $1.528\times10^{-5}$.

The exact-phase column evaluates $2w\sin(\Delta\Psi/2)$ at the same fitted coefficients and keeps the Gaussian prior contribution. A new search in complex strain, with full intrinsic waveforms and detector response, can further reduce the distance. The large physical-only values are sensitive to restrictions on conventional physics. Adding (3,3) and the EOS prior to the circular physical fit increases its projected norm by 1.72%. Restoring the environment directions lowers it to 80.160185, with a 17.29-standard-deviation EOS pull at the linearized single-scalar fit. The large pull identifies a regime where this linear optimum needs a bounded nonlinear analysis. In the combined selected row the phase residual reaches 4.99 rad in some bins. The exact-phase evaluation quantifies the effect at that fit. Every broad result remains below five in the two evaluations. [Archived fit parameters and controls](data/three_track_audit.json)

Moving the Gaussian EOS center to the reported 265.18 while keeping the same injection gives a one-field norm of 151.599974 for the circular physical fit. The best fixed two-channel residual from this EOS offset is 0.466480, after the same physical directions are fitted. For the extended broad comparison the one-field norm is 2.654122, the fixed-law residual is $8.36\times10^{-5}$ and the difference in residual squares is 7.044364. The adverse broad result survives this choice of prior center.

## 2. Ratio precision and alternative ratios

In the benchmark mass basis write the scalar phase as $A[\psi_0+R\psi_m(f_0)]$. Its fiducial has $A=1$. The main Fisher calculation fits a common $A$ to assess the precision when the source strength is calibrated by the data. A separate Fisher control fixes $A=1$. Marginalize the same physical, detector and PN directions as in Track 1. For a free threshold the projected derivative is $AR\,\partial_{f_0}\psi_m$. An analytic derivative and a central difference with step 0.001 Hz agree to $1.20\times10^{-5}$ in relative norm. Here $f_0$ and its error are in the source frame. With $\kappa=(1-R)/(1+R)$, the linear conversion is $\sigma_\kappa=2\sigma_R/(1+R)^2=\sigma_R/2$ at $\kappa=0$.

| Network and phase freedom | $f_0$ | $\sigma_R$, fitted $A$ | $\sigma_\kappa$, fitted $A$ | $\sigma_{f_0}$ in Hz, fitted $A$ | $\sigma_R$, fixed $A$ | $\sigma_\kappa$, fixed $A$ |
|---|---|---:|---:|---:|---:|---:|
| B-DECIGO + CE, selected PN | Fixed | 0.091280 | 0.045640 | — | 0.077444 | 0.038722 |
| B-DECIGO + CE, selected PN | Free | 0.091759 | 0.045879 | 0.155751 | 0.086765 | 0.043383 |
| B-DECIGO + CE, broad ground PN | Fixed | 0.577784 | 0.288892 | — | 0.576714 | 0.288357 |
| Added ET-LF, CE (3,3) and EOS prior, selected PN | Fixed | 0.041922 | 0.020961 | — | 0.041842 | 0.020921 |
| Added ET-LF, CE (3,3) and EOS prior, selected PN | Free | 0.041926 | 0.020963 | 0.076089 | 0.041896 | 0.020948 |
| Added ET-LF, CE (3,3) and EOS prior, broad ground PN | Fixed | 0.376786 | 0.188393 | — | 0.376750 | 0.188375 |

These are local Gaussian errors at the fixed injection with the declared forward waveform and design noise. The broad covariance gives a weak local ratio measurement, and Gaussian tails can extend beyond the positive-strength domain. A physical posterior would include that domain, waveform errors and selection effects. At fixed gap the ratio excursions from one in units of the local $\sigma_R$ are 5.48 and 10.96 for $R=0.5$ and $R=2$ with selected PN freedom, and 0.87 and 1.73 with broad ground freedom. The following separate statistic profiles a **one-scalar** alternative.

| Injected $R$ | Benchmark $\kappa$ | B-DECIGO + CE selected separation | Broad separation | GW230529 $|\delta\hat\varphi_{-2}|$ scale | Fraction of $8\times10^{-5}$ | Equivalent upper $\sqrt{\alpha_{\rm GB}}$ in km |
|---|---:|---:|---:|---:|---:|---:|
| 0.5 | $+1/3$ | 5.615642 | 0.866980 | $8.735366\times10^{-7}$ | 1.0919% | 0.146947 |
| 1 | 0 | 11.231284 | 1.733960 | $1.164715\times10^{-6}$ | 1.4559% | 0.157905 |
| 2 | $-1/3$ | 22.462568 | 3.467921 | $1.747073\times10^{-6}$ | 2.1838% | 0.174750 |

The GW230529 scale comparison uses the paper's central $3.6+1.4\,M_\odot$ source, a nonspinning hole and zero leading NS charge. The published likelihood uses 20–1792 Hz. At leading order the asymptotic phase coefficient has magnitude $(5/168)(Q_{\rm BH}/m_{\rm BH})^2(1+R)$, from the dipole flux and the two phase integrations. Switching off massive-field phase-space suppression gives the asymptotic coefficient in the table. The corresponding effective action length is $\lambda(1+R)^{1/4}$ before conversion to the published convention. Both scales lie below the published one-shape $-1$PN bound and the specific single-scalar $\sqrt{\alpha_{\rm GB}}\lesssim0.28$ km limit. Those are comparison scales. Reanalyzing the event with this frequency-dependent phase, spin and mass posteriors would be required for a two-channel exclusion. The event's low-frequency likelihood edge also precludes sampling the 10 Hz onset directly. [GW230529 GR tests, Secs. II, IV and V](https://arxiv.org/html/2406.03568v3)

## 3. What the GRUT-RAI checks imply for the soft portal

For $N$ sectors let $P_s=\mathbf1\mathbf1^\top/N$ and $P_t=I-P_s$. Interpret the proposed mass matrix as $m_0^2P_t$, or $V=(m_0^2/2)\sum_a(\Phi_a-\bar\Phi)^2$ in canonical quadratic conventions. It preserves $\Phi\mapsto\Phi+c\mathbf1$ exactly and softly breaks the $N-1$ independent relative shifts. This distinction supplies the massless pole. With a single-sector source $g e_A\mathcal G$, a common shift of the source term is an Euler boundary or topology contribution. A fixed $A$ singles out a sector. Permuting it along with the fields gives a covariant source family.

The $S_N$-invariant kinetic matrix $K=(1-\epsilon)I+\epsilon\mathbf1\mathbf1^\top$ is positive for $-1/(N-1)<\epsilon<1$. Its eigenvalues are $k_s=1+(N-1)\epsilon$ and $k_t=1-\epsilon$. Canonical normalization gives the residues and mass

$$
Z_s=\frac{g^2}{Nk_s},\qquad
Z_t=\frac{g^2(N-1)}{Nk_t},\qquad
m_s^2=\frac{m_0^2}{k_t},\qquad
R=\frac{Z_t}{Z_s}=(N-1)\frac{k_s}{k_t}.
$$

Setting $m_0=m_s\sqrt{k_t}$ and $g=\lambda^2\sqrt{Nk_s}$ keeps the physical gap and massless strength fixed as $\epsilon$ varies, in the same scalar normalization. A generalized Hermitian eigensystem verifies the residues for $N=2,3,4$ and $\epsilon=-0.1,0,0.1$. The sector-basis $\epsilon$ and the two-pole parameter $\kappa=(1-R)/(1+R)$ are different coordinates. They have opposite signs for this $N=2$ construction. An orthogonal triplet is the $R=2$ case. With exactly degenerate heavy states this observable measures their summed residue $Z_t$ and cannot count the heavy modes.

| Sectors | $R$ at $\epsilon=-0.10$ | $R$ at $\epsilon=0$ | $R$ at $\epsilon=+0.10$ |
|---|---:|---:|---:|
| 2 | 0.81818182 | 1 | 1.22222222 |
| 3 | 1.45454545 | 2 | 2.66666667 |
| 4 | 1.90909091 | 3 | 4.33333333 |

| Condition | Continuum algebra | Evidence from GRUT-RAI |
|---|---|---|
| Canonical equal kinetic weights in the chosen sector basis | Pass at $\epsilon=0$. Permutation symmetry allows $\epsilon\ne0$. | **Open.** The finite capacity transfer matrix and its link amplitude supply no continuum kinetic two-point function or bound on $\kappa_{AB}$. |
| Soft relative shifts and an exact common shift | Pass for $m_0^2P_t$. Breaking the diagonal shift instead fails to explain that protected zero eigenvalue. | **Open.** The capacity law conserves discrete endpoint occupations. D11's $g_p\Phi^2|\vec\Phi|^2$ is a different scalar–vector portal and fails the common constant-shift check. |
| Local $\Phi_A\mathcal G$ on one sector | Pass when the source vector is supplied as $e_A$. | **Open.** The Weyl deployment enumerates a possible $f(\Phi)\mathcal G$ of a scalar trace with a new coefficient. It supplies no matching of that trace to one canonically normalized capacity sector. |

The released solver checks decoherence and sector dynamics at version 1.0, revision [`a6a653a`](https://github.com/ryangrvr/GRUT-RAI/tree/a6a653a852d324b5267a7f602743bef2ad0d1642). The exact D11 calculation uses a declared radial source and a fixed portal. The Weyl deployment keeps the Gauss–Bonnet family as a candidate completion. The later relational capacity replay at [`e07acb8`](https://github.com/ryangrvr/GRUT-RAI/tree/e07acb805f8b953eca0ac3ceb3f28d4f99e22113/program/relational_capacity_20261130) gives the ten-state singlet–doublet splitting $7.49924965178048\times10^{-9}$ at link amplitude 0.01, with scaled splitting 0.749924965178. Its 3,507-host transport control and 120 legal-toggle counts also reproduce. This splitting is a dimensionless eigenvalue difference between finite graph configurations. A continuum density of states, unit conversion, and a covariant coupling to curvature would be necessary to infer a propagating scalar mass or residue. [Solver scope](https://github.com/ryangrvr/GRUT-RAI/blob/a6a653a852d324b5267a7f602743bef2ad0d1642/grut_solver/IDENTITY.md) · [D11 operator](https://github.com/ryangrvr/GRUT-RAI/blob/a6a653a852d324b5267a7f602743bef2ad0d1642/grut/exact_two_field_closure.py#L32) · [Gauss–Bonnet completion entry](https://github.com/ryangrvr/GRUT-RAI/blob/a6a653a852d324b5267a7f602743bef2ad0d1642/grut/weyl_coupling_vector_deployment.py#L624)

| Quantity | Result of the matching audit |
|---|---|
| $\kappa_{AB}$ | **Open.** A permutation-symmetric kinetic matrix can move the ratio at fixed light-channel coupling and gap. |
| $\lambda=0.50$ km | **Open.** The curvature strength is a fixed benchmark input. The reviewed solver has no dimensionful matching of the local scalar–Euler vertex. |
| $m_s c^2=2.07\times10^{-14}$ eV | **Open.** The gap follows from the chosen threshold. The finite capacity splitting has no mapping to this rest energy. |
| $\ell_{\rm EFT}\gtrsim0.50$ km | **Open from GRUT-RAI.** Eikonal causality in the adopted scalar–Gauss–Bonnet EFT gives a parametric lower length of order the curvature coupling length under its stated assumptions. For two light canonical fields in that calculation the coupled direction is set by the norm of the curvature-source vector. This is a conditional EFT estimate with normalization and infrared qualifications. The cutoff and its UV degrees of freedom remain to be matched. |

[Existing EFT domain](EFT_MATCHING.md#local-vacuum-action-and-domain) · [Eikonal causality calculation](https://doi.org/10.1007/JHEP08(2022)157)

The projected detector gain supplies a calibration requirement for a possible test of the fixed EFT. The broad phase control and the allowed kinetic matrices leave both the empirical and microscopic reopening criteria unmet. **B/C remains the foundational verdict.**

## Reproduce the checks

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and pytest 8.4.2. The audit reads the two local strain-ASD tables, verifies their hashes and reuses the candidate directory's phase and source routines. It requires no network access for the waveform and portal calculations. The JSON includes the complete fits, both SVD and quadrature controls, Fisher correlations and eigensystem checks.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd research/reality_framework/grut_scalar_gauss_bonnet_candidate_20261206
python three_track_audit.py
python -m pytest -q test_three_track_audit.py
python eft_check.py
python qualification_check.py
python threshold_check.py
python threshold_multiband.py
~~~

From the GRUT-RAI solver checkout at a6a653a852d324b5267a7f602743bef2ad0d1642, run the following with the checked-out packages on the Python path. Run the capacity replay from e07acb805f8b953eca0ac3ceb3f28d4f99e22113.

~~~sh
python -m grut_solver.self_test
python -m grut_solver.self_test_extended
python -m pytest -q tests/test_grut_solver.py tests/sectors tests/test_exact_two_field_closure.py tests/test_weyl_coupling_vector_deployment.py
python program/relational_capacity_20261130/relational_capacity.py
~~~

### Test results

| Check | Outcome |
|---|---|
| Six audit regression tests | **Pass.** Recomputed the forecasts, allocations, adverse controls and portal spectra against the archived output. |
| Pinned EFT, source qualification, threshold and multiband replays | **Pass.** The EFT, qualification and multiband JSON match byte for byte. The three threshold-only differences are floating-point roundoff below $2\times10^{-16}$. |
| TestingGRUT root `python -m pytest -q` | **Collection blocked.** The pre-existing standalone `PHYSICS_LEDGER/wall_d2_span_test.py` calls `sys.exit(0)` at import, which pytest reports as an internal error. The standalone `calc/t3_05h_frame_test.py` also exits at import and gives 4/5 checks when executed separately. |
| TestingGRUT with collection continued and both standalone scripts skipped | **246 passed, 10 failed, 1 skipped, 2 collection errors.** The clean pinned base has the same failure and error IDs, with 240 passes. Nine failures are in provenance and one is in an archived result identity check. The archived imports of `kms` and `corpus_validate` fail. |
| GRUT-RAI solver, sectors, D11 and Weyl packet tests | **268 passed.** Both solver self-test protocols also exited successfully. |
| GRUT-RAI capacity replay | **Pass.** The archived numerical and verdict fields match exactly. The recorded Python patch version differs. |
| GRUT-RAI root `python -m pytest -q` | **Collection blocked.** A top-level f-string in `grut/program_j_j3_tautology_test.py` raises an invalid numeric format-specifier error. |
| GRUT-RAI full `tests/` directory | **10,426 passed, 2 failed, 3 skipped.** The failures are the Grutipedia seed topics test and the UI title/header test on the pinned solver revision. |

To reproduce the TestingGRUT continuation after root collection fails, run the following at the repository root.

~~~sh
python -m pytest -q --continue-on-collection-errors \
  --ignore=PHYSICS_LEDGER/wall_d2_span_test.py --ignore=calc/t3_05h_frame_test.py
~~~

[Audit script](three_track_audit.py) · [Replay tests](test_three_track_audit.py) · [Full values](data/three_track_audit.json)
