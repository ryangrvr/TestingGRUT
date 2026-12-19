# Determinant optics, coarse winding, and the photon window

The determinant passes the shared optical-front test and fails the earlier requirement of one geometry for the relaxed carrier and the independent neutral ruler. The finite-frequency poles split. The original $\mathbb Z_{16}$ target gives a Coulomb-like charge response at $L=8$ after its sampling barriers are addressed. The 2:1 vacuum test survives in a definite rate and shape comparison at matched static scale and vacuum gap. [Comparison protocol](PROTOCOL.md)

## 1. Which geometry the determinant supplies

Keep the magnetic preparation, the formed graph supports and the neutral ruler coupling. Match the Born–Infeld scale $b_{\rm BI}$ and the vacuum gap $\Omega$. For a pure induction of magnitude $B$, let $p=\sqrt{1+(B/b_{\rm BI})^2}$ and let $P_\parallel,P_\perp$ project along and perpendicular to $\mathbf B$. In the homogeneous equilibrium with constant record, principal front propagation and the neutral ruler see

$$
C_{\rm front}=P_\parallel+p^{-1}P_\perp .
$$

The relaxed carrier sees $C_{\rm BI}=P_\parallel+p^{-2}P_\perp$ at leading long wavelength. The former follows from the symmetric inverse of the determinant matrix. The latter follows by eliminating the live record from the quadratic carrier system. At $B/b_{\rm BI}=1$ their transverse squared speeds are $1/\sqrt2$ and $1/2$. The two photon polarizations agree at leading order in both limits. At finite frequency they have different spectra.

### Impulse poles

Use the same transverse momentum kick and normalized coordinate response as the split-law comparison. Write $x=k^2/p$, $E_*=(1+p)/2$ and use determinant units $b=I=1$, so the applied induction is $B=1/\sqrt2$ at matched unit flux. The two quadratic eigenvalue polynomials take the form

$$
(\lambda-x)(\lambda-x-m_j^2)-d_j k^2=0,\qquad
(m_\perp^2,m_\parallel^2)=\left(\frac{\sqrt p}{E_*},\frac{E_*}{\sqrt p}\right),\qquad
(d_\perp,d_\parallel)=\left(\frac{B^2}{p^{3/2}E_*^2},\frac{B^2}{p^{5/2}}\right).
$$

For both polarization labels $j$, $d_j/m_j^2=(p-1)/p^2$. This yields the same $k^2/p^2$ light pole at leading order, with a difference beginning at order $k^4$ in squared frequency. At large $k$, all four poles have $\lambda/k^2\to1/p$. The exact open metric is also the principal symbol of the regular covariant determinant. Equality of the characteristic speeds therefore coexists with finite-frequency birefringence. [Determinant principal proof](../microscopic_closure/REPORT.md#1-diagnose-and-repair-the-magnetic-pressure-limit)

For an oblique wave, set $K_\parallel=k_\parallel$, $K_\perp=k_\perp/\sqrt p$ and $D_j=p d_j$. The same polynomials use $x=|\mathbf K|^2$ and mixing $D_j K_\perp^2$. If $S=\sqrt{m_j^4+4D_jK_\perp^2}$ and $w=m_j^2/S$, the exact velocity inequality follows from

$$
\lambda_\pm-\big|\nabla_{\mathbf K}\lambda_\pm/2\big|^2
=(1\pm w)\left[\frac{m_j^2}{2}-\frac{D_j}{4}(1\mp w)\right]\ge0 .
$$

Here $D_j/m_j^2=(p-1)/p<1$. Thus both group velocities of each polarization also lie in the shared front cone for homogeneous pure magnetic equilibria. The replay checks the oblique canonical blocks and this identity for 240 cases. [Oblique wave replay](optics_results.json)

| Transverse electric polarization at $k=\Omega$ | Lower $\omega/\Omega$ | Upper $\omega/\Omega$ | Upper coordinate impulse weight |
|---|---:|---:|---:|
| Perpendicular to the applied induction | 0.728940314 | 1.366759310 | 13.1485% |
| In the plane of the applied induction | 0.728470149 | 1.377895704 | 34.6319% |

The pole weights come from the spectral projectors of the canonical generator, and direct time evolution reproduces the resulting impulse traces. Direct finite differences of the full magnetic Hamiltonian give an absolute Hessian defect below $1.62\times10^{-8}$ at $k=\Omega$. The split poles were $0.780015\Omega$ and $1.675050\Omega$ for both polarizations, with upper weights 17.82% and 50.00%. The optical pulse weights refer to the forced response in background flux. The two-photon residues in §3 refer to vacuum scattering. [Polarization and graph replay](optics_results.json)

### Central loop and held-out shear

On the original cubical supports, rebuild the induction from the compact vector potential using the formed face incidence. Minimize the corner energy at each vertex over its shared record. Apply the electric and magnetic Hessians on formed ports with a clamped record or with its exact local Schur complement. The neutral ruler comes independently from the second variation with respect to its own gradient. These are instantaneous profiles. They use the limit of slow background variation on the record length scale, so background record derivatives are omitted. The clamped carrier samples wavelengths short compared with the record scale and resolved by the graph. The relaxed carrier uses wavelengths long compared with the record scale. The held-out diagonal calculation retains the full live linearized record and its gradient term at constant tilted flux.

| Formed records | Clamped carrier turn | Neutral ruler turn | Relaxed carrier turn in its own Born–Infeld frame | Independent Born–Infeld turn |
|---:|---:|---:|---:|---:|
| 4,096 | $-0.01091521$ | $-0.02288402$ | $-0.00978593$ | $-0.04104043$ |
| 32,768 | $-0.01069121$ | $-0.01064539$ | $-0.02123756$ | $-0.02133950$ |
| 262,144 | $-0.003012038$ | $-0.003011695$ | $-0.006008000$ | $-0.006026950$ |

Angles are in radians. The fine clamped error is 0.0114% against the independent ruler. The fine relaxed error is 0.314% against the separate Born–Infeld prediction. Its turn in the independent ruler's frame is $-0.006008020$ radians, a 99.49% mismatch against the ruler. The homogeneous held-out tilt gives a relaxed carrier diagonal shear of $-0.249992$ at $k/\Omega=0.025$ in each polarization, versus $-0.133944$ from the neutral ruler stencil. The continuum targets are $-0.25$ and $1/\sqrt{4/3}-1=-0.133974596$. At $k/\Omega=1$ the two fine-grid carrier shears are $-0.238946$ and $-0.238899$. The derivative row at its worst is $2.19\times10^{-16}$ at equilibrium, and the electric solve and Gauss checks remain below $2\times10^{-13}$. 

The shared-front comparison passes. The relaxed common-ruler gate fails by a continuum-sized amount. The determinant is a causal candidate on its regular branch with distinct optical and neutral ruler predictions. The original split law supplies the previously calibrated relaxed geometry on its admitted pressure domain. [Original graph preparation](../TRANSPORT_PROTOCOL.md) · [New stencil and readouts](optics_results.json)

## 2. The sixteen-state winding barrier

The original periodic target uses links $a_e\in\mathbb Z_N$ and lifts $f=da\bmod N$, with the integer branch sums weighted by the Villain Gaussian at $\beta=1.6$. A globally uniform flux increment fits the link alphabet only when the area $A$ divides $N$. At $L=8$ the temporal area is 128. The earlier large-box $\mathbb Z_{16}$ mismatch contained over 40% principal-image weight in monopole-free, wound configurations from the random start. Their equilibrium conditional weight is bounded above by $8.32\times10^{-7}$. That made sampling failure visible directly in the old data. [Original lift audit](../microscopic_closure/REPORT.md#diagnose-the-original-sixteen-state-sampler)

### A winding move that retains the target

For an oriented plane choose a closed integer representative $g$ with column sum $N$ per two-torus. Place its entries by consecutive differences of $\lfloor jN/A\rfloor$. Its compact link increment is the row prefix on the second link direction, with a compensating boundary link on the first. Its curl is exactly $g\bmod N$. Write $h=N/A$ for the uniform part and $r=g-h$ for the exact zero-mean part. Along auxiliary levels $\lambda$ between 0 and 1, score the action with $f+\theta h+\lambda r$ on this orientation, where $\theta$ is the external twist in flux quanta. Other orientations keep their existing offsets. The local link and lifted monopole kernels use the same shifted action. At level 0 the action is exactly the physical target.

The seam from $\lambda=1$ to $\lambda=0$ applies $f\mapsto f+g$ with its compact link shift. The exact part stays the same and the harmonic part increases by one quantum. For mean winding $m$ the seam action change is $2\pi^2\beta V[1+2(m+\theta)]/A^2$, and the reverse uses the same formula with the sign of $m+\theta$ reversed. Direct plaquette sums check both directions. The auxiliary levels are never scored.

The original local moves of this lifted chain have nonzero probability for every link increment and for every separate finite-action plaquette branch change. Link increments reach any prescribed compact link configuration. The difference from a target lift at that configuration is an integer multiple of $N$ on each plaquette, reachable by branch changes. This gives irreducibility at finite volume. The observed trapping comes from very small transition probabilities, and the auxiliary cycle changes those probabilities while preserving the target action.

In each excursion the direction is sampled uniformly at the target. The main replay retains it after an accepted step and flips it after rejection. Incoming probability along one direction balances the outgoing acceptance flux after weighting by the target action. The complementary rejection flux comes from the opposite direction at the same state. Thus the lifted chain preserves the shifted-action distribution with a uniform direction conditional on state. Its first-return chain to $\lambda=0$ preserves the original Villain target. Selecting an orientation anew at the target mixes these invariant kernels. Short compensated sheets and wrapped ribbons separately change the monopole currents, with their state-dependent proposal corrections. [Sampler](coarse_winding.cpp) · [Sheet and ribbon acceptance construction](../microscopic_closure/REPORT.md#exact-harmonic-heat-bath-in-a-compatible-finite-group)

| $L=8$ link group | Recorded half-twist changes in two 1,600-point chains | Unfiltered zero-twist Coulomb coefficient | Unfiltered zero-twist helicity |
|---|---:|---:|---:|
| $\mathbb Z_{16}$ | 69, 76 | $0.62440\pm0.00471$ | $1.5999623\pm0.0000074$ |
| $\mathbb Z_{32}$ | 137, 133 | $0.62689\pm0.00607$ | $1.5999658\pm0.0000064$ |
| $\mathbb Z_{64}$ | 250, 279 | $0.62791\pm0.00623$ | $1.5999806\pm0.0000073$ |
| $\mathbb Z_{1152}$, earlier reference | 575–596 in 1,200-point chains | $0.62240\pm0.00252$ | $1.5999739\pm0.0000040$ |

Changes run both ways in every tempering chain. The coarse ablation stays in its respective initial winding under half flux from either start. Counts are from saved target observations with different algorithms and strides. They give a mixing diagnostic, rather than a physical winding-change rate or a direct CPU-efficiency comparison. At zero twist the five $\mathbb Z_{16}$ runs include cold, two random, two units of temporal winding, and two units of spatial winding. They agree on helicity and monopole-free fraction at the original margins, and their largest Coulomb coefficient discrepancy is 2.30 combined blocked errors. All 3,000 samples enter the pooled coefficient. Its periodic Coulomb residual is $1.38\times10^{-4}$ against $6.05\times10^{-3}$ for a linear potential on the same offsets. The initial scan's transverse frequency estimates are more sensitive to the runs. The cold and first random estimates, $0.7864\pm0.0163$ and $0.6887\pm0.0125$, differ by 4.75 combined blocked errors. The pooled $0.7356\pm0.0092$ is descriptive given that discrepancy. The free lattice frequency is 0.74782. [Complete unfiltered capacity scan](winding_capacity_results.json)

Fitting an intercept, the periodic Green function and a linear term together changes the $\mathbb Z_{16}$ Coulomb coefficient to $0.61692\pm0.00623$ and gives a linear coefficient $0.000177\pm0.000188$. This measures a linear component over the registered offsets. It leaves the asymptotic string tension open.

The short symmetric-direction pilot gave only one and four saved half-twist transitions. Its rough zero-twist seeds retained monopoles even after the sampled temporal winding was zero. In the independent 2,400-point spectrum comparison, a rough seed stayed at a current count of at least 32 through the first eight tenths of its scored window. Its first scored monopole-free configuration occurred at sweep 79,459. The full contaminated window gives helicity 0.49479 with a monopole-free fraction of 0.14958, compared with 1.59996 and 0.98125 on the new cold start. The magnetic frequency estimates $0.76990\pm0.01488$ and $0.76259\pm0.01212$ happen to agree across these windows. That agreement alone would give a false equilibrium verdict. Winding motion and monopole relaxation require separate checks. [Short pilot](winding_pilot_results.json) · [Long spectrum comparison with all states](winding_spectrum_results.json)

The same rough seed was scored in a fresh fixed window after 90,000 sweeps. Its first canonical score was at sweep 91,611. Across 1,600 unfiltered observations the monopole-free fraction recovered to 0.98813, the helicity to $1.5999756\pm0.0000100$, and the Coulomb coefficient to $0.63777\pm0.00854$. Its transverse frequency $0.73561\pm0.01384$ and the independent longer cold estimate $0.76259\pm0.01212$ are separated by 1.47 combined blocked errors. The helicities are separated by 0.98 combined blocked errors. This recovery uses the identical finite alphabet and action and preserves the adverse earlier window as a separate result. [Unfiltered same-seed recovery](winding_recovery_results.json)

| Spatial size at fixed $\mathbb Z_{16}$ | Zero-twist Coulomb coefficient | Effective transverse frequency | Free lattice frequency |
|---:|---:|---:|---:|
| 4 | $0.60046\pm0.01303$ | $1.32596\pm0.04693$ | 1.31696 |
| 6 | $0.62802\pm0.00662$ | $1.00496\pm0.02154$ | 0.96242 |
| 8, main scan | $0.62440\pm0.00471$ | $0.73559\pm0.00922$ | 0.74782 |
| 10 | $0.62008\pm0.00508$ | $0.60078\pm0.00685$ | 0.60860 |

Each additional size uses 1,800 unfiltered observations pooled across the cold, rough and temporal-winding starts at $T=2L$. The rough $L=10$ start still has monopoles in 20.8% of its first scored block. Across the full $L=10$ window it has helicity 1.58537, versus 1.59999 from the cold start. The total frequency and charge fits are compatible at these sizes with the periodic Coulomb response and a falling finite-box photon frequency. Early relaxation at $L=10$ and the initial $L=8$ spectrum discrepancy limit the interpretation as equilibrium spectroscopy. [Fixed-capacity volume scan](winding_volume_results.json)

### A finite-volume bound independent of sampling

Label a sector by the integer two-cochain $n$ up to integer exact shifts. Its sector includes the monopole current and the integer flux choices. Both continuous Villain links and the finite links admit every such sector. In physical units the lifted field in a sector can be written $2\pi n+X$ with $X$ an exact two-form. The finite link measure sums $X$ on the lattice $\Lambda=(2\pi/N)d\mathbb Z^{E}$, while the continuous measure integrates over the exact subspace. Link multiplicities cancel in relative weights. Orthogonally separate the quadratic action into its exact and perpendicular parts. Poisson summation of the translated Gaussian on $\Lambda$ gives the ratio to the continuous sector weight, up to a sector-independent constant,

$$
\Theta_n
=1+\sum_{j\ne0} \exp\left[-\frac{N^2}{2\beta}\|Y_j\|^2\right]e^{i\phi_n(j)},\qquad
d^\dagger Y_j=j,\quad Y_j\in\operatorname{im}d.
$$

Here $j$ is an integer divergence-free link current in the image of $d^\dagger$, and $\phi_n(j)$ is a real sector phase. The maximum Fourier eigenvalue of the four-dimensional lattice Laplacian is 16, so $\|Y_j\|^2\ge\|j\|_2^2/16$. A divergence-free integer current is a collection of directed unit loops, with a total length at most $\|j\|_2^2$. Choose a canonical such decomposition and dominate the weighted sum by the product of geometric series over all simple directed loops. At even $L>4$ there are $12V$ directed length-four loops. For $\ell\ge6$ there are at most $8V\,7^{\ell-1}/\ell$ length-$\ell$ loops. The $L=4$ bound includes its straight wraps. This bounds $|\Theta_n-1|$ uniformly in the sector and twist. For $N=16$, $L=8$, it is at most $2.19861\times10^{-4}$. Normalizing gives total variation at most $2.19909\times10^{-4}$ for the full sector distribution versus the continuous Villain reference.

A neutral pair of Polyakov loops inserts integer current $J$ of magnitude at most one on each link. The corresponding Fourier sum has exponent $-\|NY_j-Y_J\|^2/(2\beta)$. Its nonzero terms obey the same loop bound with per-link exponent $N^2/(32\beta)-N/(16\beta)$. The resulting conservative absolute correlator bound is 0.003651 at $N=16,L=8$. Transferring the previously measured fine-group correlators gives a Coulomb RMS upper sensitivity of 0.001979 and a linear RMS lower sensitivity of 0.004178, treating their fitted reference means as inputs. Adding four blocked errors to every reference correlator still separates those two residual intervals, at 0.002929 and 0.003228. This last comparison is a sensitivity check using measured reference errors. The sector bound is analytic.

The original discrepancy at $L=8$ is a kinetic sampling problem, and the restored charge fit and analytic bound exclude a finite-volume capacity failure of that interpretation. The bound grows with volume. Fixed-capacity masslessness in the thermodynamic limit and a Coulomb limit of the native integer CP-12 law remain open. [Bounds and transfer calculation](winding_capacity_results.json) · [Four-dimensional Villain phase context](https://doi.org/10.1103/PhysRevD.21.1013)

## 3. A real photon comparison

At matched $b_{\rm BI}$ and $\Omega$, define $M_{\rm BI}=\sqrt{b_{\rm BI}}$. For each vacuum parity channel the split coupling is $g_s=\Omega/M_{\rm BI}^2$, and the determinant coupling is $g_s/\sqrt2$. The two-photon partial width is $g^2\Omega^3/(64\pi)$. This halves both the pole residue and photon partial width. For narrow, unresolved parities with photon branching fraction one, a prompt yield is proportional to $g^2$ after integration over the line. The determinant-to-split ratio is $1/2$ with common channel acceptances across the two models. The height of an unsmeared pure elastic line at its center depends on the ratio of partial to total widths. A factor of two in residue need not make a factor of two at line center.

### Existing limits at an independently matched scale

Let $g_{\rm lim}(\Omega)$ be the published bound for one pseudoscalar. If the even and odd channels give equal fiducial events per unit $g^2$, the inferred separation interval is

$$
\sqrt{\Omega/g_{\rm lim}}<M_{\rm BI}<2^{1/4}\sqrt{\Omega/g_{\rm lim}} .
$$

Inside this interval the single published prompt limit, transferred to an unresolved pair, excludes the split prediction and allows the determinant prediction at that independently known scale. Below the lower edge it excludes both, and above the higher edge it allows both. For an even-to-odd fiducial response ratio $\rho$, multiply both edges by $[(1+\rho)/2]^{1/4}$. The comparison assumes narrow signal templates with negligible integrated interference, photon branching fraction one, and a known scale. Without an external scale or a separate shape observable, a single yield can be reproduced by changing $M_{\rm BI}$.

| Collaboration | Gap (GeV) | Observed one-state limit (GeV$^{-1}$) | Conditional separation interval for $M_{\rm BI}$ (GeV) |
|---|---:|---:|---:|
| Belle II, Figure 3 | 0.30 | $\simeq8.34\times10^{-5}$ | 60.0–71.3 |
| Belle II, Figure 3 | 1.00 | $\simeq2.02\times10^{-4}$ | 70.4–83.7 |
| CMS PbPb, HEPData | 9.00 | $8.10\times10^{-5}$ | 333.3–396.4 |
| CMS PbPb, HEPData | 16.00 | $7.70\times10^{-5}$ | 455.8–542.1 |
| CMS PbPb, HEPData | 30.00 | $9.60\times10^{-5}$ | 559.0–664.8 |

CMS covers 5–100 GeV. The numbers here use the observed HEPData limit line, dropping the two vertices that close the filled polygon. Belle II's 408 fb$^{-1}$ result covers 0.17–9.80 GeV with mass vetoes, and the numbers here are digitized from its observed vector plot. The Belle II equal-response assumption follows at tree level for unpolarized photon-mediated $e^+e^-\to\gamma\,({\rm spin}\,0)$ after summing the real-photon polarizations. In the CM frame the CP-even coupling contracts the spatial current with the real photon's transverse polarization. The CP-odd coupling rotates that polarization by 90 degrees about its momentum and gives the same sum. For PbPb the scalar-to-pseudoscalar photon luminosity and acceptance should be evaluated in the actual cuts. Near the low end of Belle II the predicted flight can be millimetres or centimetres, and yield transfer there needs the prompt efficiency. Published null results and the transfer assumptions are recorded separately in the data. [CMS paper and fiducial cuts](https://cms-results.web.cern.ch/cms-results/public-results/publications/HIN-21-015/index.html) · [CMS table](https://doi.org/10.17182/hepdata.155674.v2/t9) · [Belle II paper and observed contour](https://arxiv.org/abs/2607.07800) · [Calculated intervals](photon_results.json)

The earlier 10 GeV benchmark has $M_{\rm BI}=707.1$ GeV and split/determinant widths 1.989/0.995 eV per parity. At the observed coupling limit interpolated locally between the CMS 9 and 11 GeV points, its two prompt yields are about 10.4% and 5.2% of the limiting yield under the equal-response assumptions. These widths are far smaller than reconstructed diphoton widths. The laboratory unit-flux counterpart at that scale would require about $2.56\times10^{21}$ tesla. The vacuum scattering test avoids that field preparation. A limit inferred from a contact-only fit requires sub-gap photons throughout its scoring window. A finite-gap analysis with different kinematics must keep the propagator.

### A shape test and the role of lifetime

In the helicity-preserving $++\to++$ amplitude, scalar and pseudoscalar pole terms add, and crossed pairs of unlike outgoing helicity drop out. Subtract the Standard Model amplitude and divide by the matched static new-physics amplitude proportional to $s^2$, with $s=m_{\gamma\gamma}^2$. At tree level away from the width scale, with $x=s/\Omega^2$, the two predictions are

$$
\widehat{\mathcal M}_{s}=\frac{1}{1-x},\qquad
\widehat{\mathcal M}_{\rm det}=\frac12+\frac{1}{2(1-x)} .
$$

This is the same pole split stated in terms of measured shape. It gives 2 and 1.5 at $x=1/2$, with an exactly matched static normalization. In the convention with static helicity amplitude of magnitude $s^2/(2M_{\rm BI}^4)$, the absolute new-physics amplitude difference at $\Omega=9$ GeV, $M_{\rm BI}=360$ GeV and $x=1/2$ is $2.44\times10^{-8}$. The shape test needs sensitivity to this amplitude and its interference. A rate analysis would fit the full amplitude in bins. The formula presumes degenerate parity gaps and both matched widths small compared with $|\Omega^2-s|/\Omega$. Identifying a continuum amplitude or an independent $M_{\rm BI}$ is a genuine measurement requirement. For scale uncertainty alone the factor of two at 3 standard deviations in log rate would require $\Delta M_{\rm BI}/M_{\rm BI}<5.78\%$. Counting, acceptance and background uncertainty tighten that requirement. In an ideal bin with known background 10 events, the fixed-prediction likelihood gives a 3 standard deviation median difference at about 19.4 determinant signal events if it is true, or 34.1 split events if that law is true. These are counting benchmarks.

For a displaced detector a parity with momentum $p_{\rm lab}$ and total width $\Gamma$ has $\ell=p_{\rm lab}\hbar c/(\Omega\Gamma)$. The term inside the production integral is $g^2{\rm Br}_{\gamma\gamma}[\exp(-L_{\rm in}/\ell)-\exp(-L_{\rm out}/\ell)]$. For fixed photon branching and a photon width controlling the lifetime, the determinant gives a quarter of the split yield in the long-lived limit. Near the entrance survival threshold it can give a larger yield. A 0.1 GeV state with momentum 100 GeV and split coupling $2\times10^{-5}$ GeV$^{-1}$ gives lengths 99.2 and 198.4 m and a yield ratio 2.82 for a 480–481.5 m interval at that momentum. The example uses FASER's scale of flight geometry. A bound there needs the actual production spectrum, production locations and detector efficiency for the photon-only model. [FASER geometry](https://faser.web.cern.ch/about-the-experiment/) · [Photon-channel search](https://arxiv.org/abs/2410.10363)

![Conditional static-scale intervals from photon searches and the matched off-pole amplitude curves](photon_window.svg)

The connected points on the left guide the eye between the sampled masses. The shaded regions use the equal-response prompt transfer described above.

## 4. What a physical witness would have to change

The operational labels $2\to3\to1\to4$ refer to readable alternatives, a minimum-size reversible write, a parity boundary and four independently addressable preparations. The counts depend on the construction and leave geometric dimension and internal transport representations open. The peer condition $m=d-1$ selects a dimension conditional on the independence criterion and the specified renewal and geometric model. The clock algebra yields its gravity result conditional on the metric phase space and generator assumptions. The tensor modes and their normalization require their own dynamical derivation.

Under the transformation $X\mapsto SXS^\dagger$, the Hermitian $2\times2$ record is invariant under $S\mapsto-S$. Any local Lorentz-equivariant map from a tuple of these center-invariant records to a spinor amplitude must vanish. Evaluating equivariance at $S=-1$ gives $f(X)=-f(X)$. Adding time labels that are invariant under this same central element leaves the conclusion in place. The replay explicitly gives a spinor amplitude sign at a $2\pi$ turn and the same recorded matrix. Seeing the spinor sign requires an amplitude reference or a physical lift of the records. The calculation concerns local readout maps. Fermionic exchange statistics, chiral dynamics, and a non-Abelian multiplet have additional selection requirements. A preparation square can transport noncommuting matrices once an internal representation and link law are supplied. Its two independent updates can carry matrices $U,V$ on the internal state and give $UVU^{-1}V^{-1}$ around the square. The same preparation graph allows a trivial transport with $U=V=1$.

Sharp witnessed parity admits a precise interference control. Prepare a coherent sum of the two encoded parity states, write parity reversibly into a blank witness, then undo that write. With no physical loss of coherence the plus-state readout returns with probability one. A rule attaching a real coherence multiplier $\eta$ to the witnessed alternatives gives $P_+=(1+\eta)/2$ after the same reversal. Complete parity dephasing gives a probability of $1/2$, while both models give a definite parity on each direct read and return the witness to blank under reversal. The individual constituents cannot distinguish the two basis parity labels. Each can distinguish the plus and minus superpositions in this particular encoding, so the privacy result concerns the classical parity label in its stated basis.

An ordinary unobserved environment with record overlap $\eta$ reproduces the same echo. Physical realization would require a rule specifying the trigger and its coherence change at matched interactions and environmental records. Ordinary blind quantum measurement already makes single readouts, supports bounded resources and prevents copying arbitrary unknown states. Those constraints apply equally to an interior interpretation with the same instruments. The parity echo gives an equation an additional principle would have to alter. [Parity, echo, and spinor replays](witness_results.json) · [Bounded witness construction](../live_closure/FOUNDATION.md)

## Reproduce

The reference environment uses Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, PyMuPDF 1.26.6 and GCC 14.2. Run the following from this directory. The experimental inputs are public source files identified by hash in the result.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B determinant_optics.py --output optics_results.json
python -B winding_capacity.py --study pilot --raw raw_pilot --replay --output winding_pilot_results.json
python -B winding_capacity.py --study scan --raw raw_scan --replay --output winding_capacity_results.json
python -B winding_capacity.py --study volume --raw raw_volume --replay --output winding_volume_results.json
python -B winding_capacity.py --study spectrum --raw raw_spectrum --replay --output winding_spectrum_results.json
python -B winding_capacity.py --study recovery --raw raw_recovery --replay --output winding_recovery_results.json
curl -fLsS 'https://www.hepdata.net/download/table/ins2861858/Figure%209/2/json' -o cms_table.json
curl -fLsS 'https://arxiv.org/pdf/2607.07800v1' -o belle2026.pdf
python -B photon_window.py --cms-table cms_table.json --belle-paper belle2026.pdf --output photon_results.json --plot photon_window.svg
python -B witness_coherence.py --output witness_results.json
```

The winding archives contain a digest of every raw chain and preserve the coarse controls. An output with only summary calculations can be reproduced from the same raw directory by omitting the replay flag.

The full optical and parity outputs reproduced byte for byte. The photon calculation and plot reproduced from the version-pinned inputs. The winding summaries reproduced from the saved traces, and a fresh $L=4$ raw trace and the minus-one-sector half-flux ablation control reproduced byte for byte. The default $\mathbb Z_{1152}$ sampler also matched the pinned implementation in a separate fixed-seed comparison.
