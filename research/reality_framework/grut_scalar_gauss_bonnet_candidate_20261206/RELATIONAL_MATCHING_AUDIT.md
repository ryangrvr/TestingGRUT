# Can conserved link capacity determine the two-channel gravity law?

**The direct matching fails.** The GRUT-RAI link Hamiltonian produces a calculable soft doublet of rearrangements. Its physical link records have a rank-two low-energy response and no common massless pole. The latter obstruction survives an exact size-uniform bound in the controlled near-saturation regime. The curvature coupling and physical scales still require matching. **Foundational verdict B/C.**

The audit uses the fixed two-channel benchmark of [TestingGRUT at d43af2d](https://github.com/ryangrvr/TestingGRUT/tree/d43af2d9e87429b31ad4257ca28736f1b14bad59) and the conserved-capacity Hamiltonian of [GRUT-RAI at e07acb8](https://github.com/ryangrvr/GRUT-RAI/tree/e07acb805f8b953eca0ac3ceb3f28d4f99e22113/program/relational_capacity_20261130). It tests the existing link law in its $C_i=1$ sector. The physical sources are incident link occupations and completed matching records. The ground state is determined by that law. The scalar benchmark uses the same $0.50$ km action length and $10$ Hz source-frame onset as the three-track run. [Frozen portal and observational checks](THREE_TRACK_AUDIT.md)

## The response of actual link records

In the archived control each free unit costs $\Delta>0$. An allowed addition or removal of a single link has matrix element $-\kappa_{\mathrm{link}}$. The basis is the empty configuration, six one-link configurations and three saturated two-link matchings. Use the three occupation probes $O_a=n_{0a}$ at vertex zero, $a=1,2,3$. A separate calculation uses the three projectors onto the corresponding fully saturated matchings. These probes refer to physical records already in the capacity model. Treating their span as the source basis tests the literal matching proposed for the multiplet.

For each pairing, form the even and odd combinations of its two complementary one-link states. The odd states have energy $2\Delta$. The three even states couple to their respective saturated matchings with matrix element $-\sqrt2\kappa_{\mathrm{link}}$. Only the uniform combination of even states couples to the empty state, with matrix element $-\sqrt6\kappa_{\mathrm{link}}$. In the uniform sector and either of the two orthogonal relative directions the blocks are

$$
H_s=\begin{pmatrix}
0&-\sqrt2\kappa_{\rm link}&0\\
-\sqrt2\kappa_{\rm link}&2\Delta&-\sqrt6\kappa_{\rm link}\\
0&-\sqrt6\kappa_{\rm link}&4\Delta
\end{pmatrix},
\qquad
H_t=\begin{pmatrix}0&-\sqrt2\kappa_{\rm link}\\-\sqrt2\kappa_{\rm link}&2\Delta\end{pmatrix}.
$$

The relative excitation has energy $E_t^-=\Delta-\sqrt{\Delta^2+2\kappa_{\rm link}^2}$ before subtracting the ground energy. The relative excitation above ground has gap

$$
g_t=\frac{3\kappa_{\rm link}^4}{4\Delta^3}
+O(\kappa_{\rm link}^6/\Delta^5).
$$

The first fully invariant excitation costs about $2\Delta$. At four vertices it is also the first excitation invariant under permutations fixing vertex zero. The archived spectra at all four tested link amplitudes agree with the independent reconstruction to an absolute tolerance $2\times10^{-14}\Delta$.

For $g_n=E_n-E_0>0$ and $v_{an}=\langle n|O_a|0\rangle$, the real connected Euclidean response is

$$
C_{ab}(\nu)=2\sum_{n>0}\frac{g_n v_{an}v_{bn}}{g_n^2+\nu^2}.
$$

Here $\nu$ has energy units. The omitted ground expectation is static. Permutations of the three partners act on the probe labels, so the summed transition weight to the soft doublet is $W=w(I-\mathbf1\mathbf1^\top/3)$ for either probe set with $w>0$. The common vector projects out both soft states, and $W_{ab}/W_{aa}=-1/2$ for $a\ne b$. In the exactly saturated subspace the sum of the three incident registers is the identity. The same is true of the sum of the three matching projectors there.

The occupation probes satisfy an independent microscopic orthogonality check. A single elementary change flips at most one of their indicators, so $[O_a,[H,O_b]]=0$ for $a\ne b$. The corresponding first spectral moment is diagonal for the full system. At $\kappa_{\rm link}/\Delta=0.01$, the low doublet contributes $-1.66642\times10^{-9}\Delta$ to each off-diagonal first moment. The other transitions cancel it.

With the higher excitations included, a temporal kinetic diagnostic in this fixed probe basis is $K_E=\partial_{\nu^2}C^{-1}|_0$. For channel $j=s,t$ with spectral weights $w_{jn}\ge0$ it has eigenvalue

$$
(K_E)_j=\frac{2\sum_n w_{jn}/g_n^3}{(2\sum_n w_{jn}/g_n)^2},
\qquad
\frac{(K_E)_{ab}}{(K_E)_{aa}}=\frac{(K_E)_s-(K_E)_t}{(K_E)_s+2(K_E)_t}\quad(a\ne b).
$$

The derivative is taken at fixed finite size. The symmetry-forbidden common weight at the soft pole is projected out before evaluating its inverse-cube moment. The raw numerical leakage is recorded in the replay. This inverse-response slope quantifies temporal mixing for the calibrated records. A continuum $\kappa_{AB}$ would also require a spatial kernel and a physical map from these sources to propagating fields.

| $\kappa_{\rm link}/\Delta$ | Relative gap $g_t/\Delta$ | First common gap $g_s/\Delta$ | Off-diagonal / diagonal of $K_E$, incident links | Same ratio, matching records |
|---:|---:|---:|---:|---:|
| 0.08 | $3.05244069\times10^{-5}$ | 1.993771445 | −0.49292444 | −0.49643892 |
| 0.04 | $1.91693199\times10^{-6}$ | 1.998410838 | −0.49820788 | −0.49910245 |
| 0.02 | $1.19952016\times10^{-7}$ | 1.999600679 | −0.49955049 | −0.49977515 |
| 0.01 | $7.49924969\times10^{-9}$ | 1.999900042 | −0.49988753 | −0.49994376 |

The singlet and relative representations diagonalize the response with different slopes. The common pole is absent from the low-energy spectral matrix in every basis. A curvature response identifying a normalized sector would have to be derived along with that basis. The number of vertices and the number of proposed continuum field sectors play different roles.

## The common gap survives near-saturation scaling

For $V=2m$ vertices in the same capacity-one law, let $r=m-k$ count missing bonds from a matching of size $k$. The potential is $2\Delta r$. Each size has a single fully permutation-invariant configuration class. From shell $r$, removal has $m-r$ choices. The reverse addition at shell $r+1$ has $\binom{2r+2}{2}$ choices. The bipartite incidence block thus has operator norm

$$
b_r=\sqrt{(m-r)\binom{2r+2}{2}}\le\sqrt V(r+1).
$$

The norm follows from the two uniform singular vectors and the row-sum and column-sum bound. It is also the magnitude of the hopping between the uniform shell states before the factor $\kappa_{\rm link}$. For a state with shell amplitudes $x_r$, bound the adjacent cross terms using $2\|x_r\|\|x_{r+1}\|\le \|x_r\|^2+\|x_{r+1}\|^2$. With $\beta=\kappa_{\rm link}\sqrt V/\Delta$, this gives the form inequality

$$
H\ \ge\ 2\Delta(1-\beta)\widehat r-\Delta\beta I.
$$

The ground state is unique for positive link amplitude because the configuration graph is connected by deletions and additions and the off-diagonal matrix elements have one sign. It is permutation-invariant and has energy $E_0\le0$ by the saturated trial state. For the fully invariant subspace, and for the invariant subspace of permutations fixing a single vertex, the saturated shell has dimension one. Both groups act transitively on its perfect matchings. In either invariant subspace the first excited energy is at least $(2-3\beta)\Delta$ by the min–max principle applied off the uniform saturated state. Hence for $0<\beta<2/3$ the common spectral gap is at least $(2-3\beta)\Delta$. The ground-state probability of a missing bond is bounded by $\beta/[2(1-\beta)]$ using the same form bound. The fixed-vertex result covers the common occupation probe $\sum_{a\ne 0}n_{0a}$, including unsaturated states.

With the reference $\beta=0.02$, the analytical lower gap is $1.94\Delta$ for every even $V$. This scaling keeps the elementary pair amplitude no larger than the original control and retains a near-saturated ground state. The numerical checks use the exact permutation blocks, including the separate classes for a bound or unbound addressed vertex. Both invariant blocks have the same first gap to the precision shown for these sizes.

| Vertices $V$ | Fully invariant block dimension | Fixed-vertex block dimension | Fixed-vertex common gap divided by $\Delta$ | Ground-state probability of a missing bond |
|---:|---:|---:|---:|---:|
| 4 | 3 | 4 | 1.999900042 | 0.0000500019 |
| 8 | 5 | 8 | 1.999750018 | 0.0000500066 |
| 16 | 9 | 16 | 1.999674993 | 0.0000500089 |
| 64 | 33 | 64 | 1.999618719 | 0.0000500107 |
| 256 | 129 | 256 | 1.999604650 | 0.0000500111 |
| 1,024 | 513 | 1,024 | 1.999601132 | 0.0000500112 |

This bound rules out a closing gap in the specified common response as $V$ grows at fixed positive $\Delta$ and fixed $\beta<2/3$. It says nothing about an alternative phase outside the controlled scaling, different local operators with spatial dependence, or matter dynamics added to this capacity control. The graph labels supply no physical wavelength or Lorentzian dispersion in this model.

## The four matching questions

| Quantity | What the dynamics determines | Matching outcome |
|---|---|---|
| Kinetic orthogonality $\kappa_{AB}$ | An exactly diagonal full first moment and a correlated low-frequency response of equal incident-link probes. | **Fails for the direct record basis.** The measured off-diagonal slope ratio is about −0.500 at the reference point. The continuum field metric remains open. |
| $m_sc^2=2.06783\times10^{-14}$ eV and the companion massless mode | A finite rearrangement gap in units of the vacancy cost. The common excitation remains at the vacancy scale. | **Fails as the required pair of poles.** The physical mass scale is open. Rescaling $\Delta$ and $\kappa_{\rm link}$ together rescales all energies while preserving the dimensionless capacity dynamics at rescaled times. |
| $\lambda=0.50$ km | The link model has physical sources for occupation and no metric response. | **Open.** In a proposed continuum completion with a supplied $\Phi_A$ dictionary and background metric, a term $g\Phi_A\mathcal G$ vanishes on the fixed flat background for any $g$. The checked response is independent of its coefficient. Curvature and tensor response data are necessary to select the vertex. |
| $\ell_{\rm EFT}\gtrsim0.50$ km | The ratio $g_t/g_s$ is dimensionless and independent of the time-unit calibration. | **Conditional identification fails.** If $g_t$ sets the fixed rest energy and $g_s$ sets the sole cutoff, the reference ratio $3.74981\times10^{-9}$ falls far below the required scale ratio $5.23961\times10^{-5}$. The physical cutoff remains open. |

The last comparison uses the conservative order-of-magnitude cutoff guideline $\hbar c/(0.50\,\mathrm{km})=3.94654\times10^{-10}$ eV from the adopted curvature EFT. Matching the smaller gap gives the first common excitation an energy $5.51450\times10^{-6}$ eV and inverse-energy length $3.57833$ cm at speed $c$. This is a factor $1.3973\times10^4$ above the cutoff energy guideline if the first common excitation is identified with that cutoff. An independent earlier ultraviolet scale could change the identification and would require its own mechanism. The calculation gives no cutoff for the link Hamiltonian itself. [Existing EFT domain](EFT_MATCHING.md#local-vacuum-action-and-domain) · [Causality analysis and its domain](https://doi.org/10.1007/JHEP08(2022)157)

## The structural requirement for gravity

This result adds a spectral obstruction to the existing GRUT-RAI dependency verdict. The GR-2 program already found stress coupling, spin, universal reach and a shared cone unselected by its earned response criteria. The independent replay of its GR2-d2 control reproduced all nine gates. The two seven-site quantum sectors have different fronts and both pass the earned tests. The measured slope ratio is 1.5111 and the radius-five arrival gap is 0.95 against a threshold of 0.70. These results constrain what temporal responses and finite locality can establish. [GR-2 synthesis](https://github.com/ryangrvr/GRUT-RAI/blob/e07acb805f8b953eca0ac3ceb3f28d4f99e22113/GR2_CAMPAIGN_SYNTHESIS_01.md) · [Recorded two-cone result](https://github.com/ryangrvr/GRUT-RAI/blob/e07acb805f8b953eca0ac3ceb3f28d4f99e22113/GR2D2_QCONE_RESULT.json)

For this route, the next independent input or derivation must concern a common metric and its coupling to conserved stress. Begin with two independently calibrated matter probes. A common causal geometry requires physically defined wavelengths and clock readings. Its candidate tensor response should then show a shared low-momentum massless helicity-two pole and a consistent normalization for both probes. In a Lorentz-invariant scattering regime the leading soft-graviton factor gives an exact coupling test. If species $A$ and $B$ exchange nonzero momentum $q^\mu$, decoupling a pure-gauge soft polarization requires

$$
\sum_i\eta_i g_i p_i^\mu=(g_A-g_B)q^\mu=0.
$$

Here $\eta_i$ changes sign between incoming and outgoing legs. Universal coupling follows once the massless tensor pole, stress momentum and gauge decoupling are obtained. Testing whether GRUT determines those premises is the structural task. An independent metric and tensor source also let the scalar proposal address a concrete matching question. Does the momentum-resolved response carry one common massless scalar and one gapped scalar, with a curvature vertex selecting their normalized residues? Tuning a finite rearrangement splitting cannot supply that response. The two-channel waveform remains an effective benchmark with a separate observational test. [Soft-graviton universality under stated premises](https://doi.org/10.1103/PhysRev.135.B1049)

## Replay

Use Python 3.12 with NumPy 2.3.5 and SciPy 1.17.0. The executable builds the ten-state operator independently. The optional local RAI source is verified by its Git blob hash and compared with both the original executable and its archived data. The response and scale calculations require no network access. The unit tests also compare the exact group reductions with explicit four- and six-vertex link-flip matrices.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd research/reality_framework/grut_scalar_gauss_bonnet_candidate_20261206
python relational_matching_audit.py
python -m pytest -q test_relational_matching_audit.py test_three_track_audit.py
~~~

To compare with GRUT-RAI, pass the path to the checked-out e07acb8 file `program/relational_capacity_20261130/relational_capacity.py` with `--rai-capacity-source`. The separate cone check uses `python -B calc/gr2d2_qcone.py` from that same RAI revision. Its summary and scientific gate outcomes reproduce with floating-point and run-metadata differences.

[Executable](relational_matching_audit.py) · [Regression tests](test_relational_matching_audit.py) · [Numerical replay](data/relational_matching_audit.json)
