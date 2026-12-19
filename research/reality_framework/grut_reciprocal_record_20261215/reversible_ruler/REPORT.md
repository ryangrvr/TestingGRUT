# GRUT relaxed rulers and the vacuum tensor test

19 December 2026. This calculation extends the [determinant optics and flux replays](../observational_checks/REPORT.md) at the same magnetic preparations and ruler normalization. The determinant admits a third covariant action with exact relaxed light–ruler equivalence and a causal principal symbol on its regular branch. A second version also shares the determinant's high-frequency cone in the unloaded probe regime. The vacuum calculation identifies which clock and link records could supply the two polarizations of an independent metric.

## 1. Recovering one relaxed metric

Let $g$ have signature $(-+++)$, $F=dA$, $b_{\rm BI}=b/\sqrt2$, and $S^{\mu\nu}=[(g+F/b_{\rm BI})^{-1}]^{(\mu\nu)}$. Write $\Delta=\det(g+F/b_{\rm BI})/\det g>0$ on the Born–Infeld branch connected to the vacuum. The record's algebraic stationary response gives the previously derived relaxed determinant density. In the absence of record derivatives, with $h=g+dZ\,dZ/b^2$ for a neutral ruler $Z$, it is

$$
{\cal L}_{\rm ad}
=-\frac{b^2}{2}\big[\sqrt{-h}+\sqrt{-\det(h+F/b_{\rm BI})}\big]+b^2\sqrt{-g}.
$$

Varying $dZ$ independently at $Z=0$ gives the quadratic term $-\frac12\sqrt{-g}\,Q_D^{\mu\nu}\partial_\mu Z\partial_\nu Z$ with $Q_D=(g^{-1}+\sqrt\Delta S)/2$. The relaxed photon characteristics are those of $S$. An unloaded, reflection-even ruler in a first-derivative action has its own frequency-independent quadratic block on a constant background. With the original field inventory it cannot match the different relaxed and clamped cones at the same time. This obstruction concerns that restricted inventory. [Born–Infeld characteristics](https://doi.org/10.1103/PhysRevD.63.064006)

Add a neutral Proca field $Y$ with mass $m>0$, field strength $H=dY$, and $\gamma=m/b$. Its additional action density is

$$
\frac{\Delta{\cal L}}{\sqrt{-g}}
=-\frac14 H_{\mu\nu}H^{\mu\nu}-\frac{m^2}{2}Y_\mu Y^\mu
+\gamma Y_\mu\,{}^\star_gF^{\mu\nu}\partial_\nu Z .
$$

The interaction is proportional to $Y\wedge F\wedge dZ$ up to orientation convention. Its variations contain exterior products of first derivatives. The source $J^\mu={}^\star_gF^{\mu\nu}\partial_\nu Z$ has identically zero divergence. The Proca constraint and reduced wave symbol therefore use $g$. The determinant's gauge, record and ruler characteristic block is unchanged, even on a loaded background. Where that block gives a regular causal Cauchy problem, the extension preserves its principal hyperbolicity and all characteristics lie on or inside the $g$ cone. The previous highly excited magnetic solution remains a solution with $Y=Z=0$.

At wavelengths and periods long compared with both gaps, solving for $Y$ gives $Y^\mu=\gamma J^\mu/m^2$ at leading derivative order. Its contribution to the ruler's action is $J_\mu J^\mu/(2b^2)$. In four dimensions,

$$
g^{\mu\nu}
-\frac1{b_{\rm BI}^2}({}^\star_gF)^{\alpha\mu}g_{\alpha\beta}({}^\star_gF)^{\beta\nu}
=\Delta S^{\mu\nu}.
$$

For a non-null two-form, use a Lorentz frame in which $E\parallel B$ and check the time–parallel and two transverse blocks. The identity extends to null fields by continuity. It follows that

$$
Q_{\rm relaxed}=\frac{\sqrt\Delta(1+\sqrt\Delta)}2\,S .
$$

The density multiplying $S$ is positive. The same relation $\gamma/m=1/b$ works at every regular constant $F$. No flux-by-flux calibration enters. A direct numerical stationary solve of the original determinant at fixed $F$ checks the independent ruler variation in 32 field and frame combinations. The maximum relative tensor discrepancy for the dressed ruler is $7.57\times10^{-15}$. The graph test below checks the slowly varying leading derivative approximation.

The reference-metric partner adds a front on $g$ with nonzero neutral impulse weight at nonzero magnetic flux. A second action instead puts that partner on the determinant's open metric on unloaded backgrounds. Let $\widehat h$ be the full induced metric of the determinant including scalar and record gradients, $\alpha=u/T$, and

$$
O=\widehat h-\alpha F\widehat h^{-1}F,\qquad
P=(\widehat h^{-1}O)^{-1/2}.
$$

Use the branch of the square root connected to the identity. In the added action, contract the kinetic and mass terms of $Y$ with $O^{-1}$ and replace the current by $J_O^\mu=P^\mu{}_\nu\,{}^\star_{\widehat h}F^{\nu\rho}\partial_\rho Z$. Keep the common density $\sqrt{-g}$. In aligned frames $P$ rescales the two invariant planes of $F$ independently. It obeys $P^T O P=\widehat h$ and $P\,{}^\star_{\widehat h}F$ is antisymmetric. The identity also holds for the null continuation and is checked by the boosted field replay. For unloaded stationary records $\widehat h=g$, so eliminating $Y$ again gives the same $J_\mu J^\mu/(2b^2)$. When $Y=Z=0$ the determinant principal block remains unchanged. The Proca vector and its longitudinal Stueckelberg scalar then have principal cone $O$. The quadratic coupling with two scalar derivatives in the Stueckelberg description contracts an antisymmetric tensor, so it makes no second-order principal term even if its background coefficient varies. Higher-order terms can change the principal symbol when $Y$ carries a finite load.

### Stability, poles and a limit on extending the common front

For a stationary non-null field use the aligned frame. Let $p=\sqrt{(1+B^2/b_{\rm BI}^2)/(1-E^2/b_{\rm BI}^2)}$, $A=(1+p)/2$, $C=(1+1/p)/2$, $a=B^2/b^2$, and $s=E^2/b^2$. For $x=k_\perp^2$ and $z=\omega^2-k_\parallel^2$, the mixed poles of the reference-metric partner satisfy

$$
(m^2+x-z)(Cx-Az)-m^2(az+sx)=0 .
$$

The open-metric partner replaces $m^2+x-z$ in this formula by $m^2+(x/p-z)/c_E$, where $c_E=1-\alpha E^2>0$ and $c_B=1+\alpha B^2=pc_E$. The uncoupled Proca polarizations obey their respective massive wave equation. The neutral static stiffness has $C-s=(1-E^2/b_{\rm BI}^2+1/p)/2>0$, and $(C-s)/(A+a)=p^{-2}$. At arbitrary oblique $k$ the dispersion depends on $\omega$ and $k_\parallel$ through $z$ because the aligned state preserves boosts along the field. The parallel speed at high frequency is one. The reference-metric partner gives transverse squared front speeds $1/p$ and $1$. The two open-metric partner branches both approach $1/p$.

The stationary quadratic Hamiltonian has the positive ruler momentum square $(p_Z+\gamma BY_\parallel)^2/(2A)$. Eliminating $Y_0$ gives a positive Gauss square. Completing the spatial $Y$ square with the $E$ coupling leaves the positive $C-s$ transverse stiffness and the $A$ parallel stiffness. The open-metric frame rescales this argument by positive coefficients. A nonzero null background can be boosted to arbitrarily small amplitude, where the neutral Hamiltonian is positive by continuity. This establishes a stable stationary probe sector. The tests of either dispersion law use an independent canonical evolution and a normalized ruler momentum impulse.

The mass $m$ is new. Set $m=\Omega$ for the numerical benchmark. At $B/b_{\rm BI}=1$ and $k=\Omega$ perpendicular to the field, the two normalized ruler frequencies and the upper-frequency fraction of its impulse are

| Partner | $\omega_-/\Omega$ | $\omega_+/\Omega$ | Upper impulse weight |
|---|---:|---:|---:|
| Reference metric | 0.74161564 | 1.60353565 | 0.28264845 |
| Open metric | 0.72371821 | 1.51811036 | 0.33553558 |

The soft transverse squared speed is $1/2$ in both. The stationary photon poles and the vacuum two-photon tree residue come from the original determinant on $Y=Z=0$. In particular, the determinant's finite-$k$ polarization split remains a physical prediction of these actions. Pure photon tree graphs cannot contain vertices with the new fields when there are no external $Y,Z$ legs. The benchmark $m=\Omega$ closes on-shell channels containing $Y$ for a single record at its vacuum gap. Collider rate interpretations still require the original assumptions on prompt decays, widths and branching fractions.

The open-metric action has a sharp nonlinear limit even at $F=0$. Load a homogeneous space-like $Y_\parallel=y$ at a turning point with $H=0$, while keeping the record and ruler at vacuum. Expanding the mass term in $F$ gives a coefficient $1-m^2 y^2/b^2$ for the photon electric kinetic term along $Y$ and the corresponding transverse magnetic stiffness. It vanishes at $m^2 y^2=b^2$ and changes sign across that point. Finite differences of the full local density resolve this boundary.

Changing only its potential to $-V(s_Y)$, with $s_Y=Y_\mu O^{\mu\nu}Y_\nu$ where $O^{\mu\nu}$ denotes the inverse metric, cannot make this choice good for all space-like loads. The corresponding photon coefficient is $1-2s_Y V'(s_Y)/b^2$. The longitudinal vector at $F=0$ requires $V'>0$ and $V'+2s_Y V''>0$. Thus $\sqrt{s_Y}V'$ is increasing, and $s_YV'$ eventually exceeds any finite bound if the longitudinal condition holds all the way to infinite load. The square-root potential crosses the photon kinetic boundary. The tested bounded exponential potential instead crosses the longitudinal boundary. This restricts repairs that change only $V$. The reference-metric action avoids this conflict and provides the nonlinear material candidate on the original regular determinant branch, with the additional $g$ front.

### Formed support

The carrier comes from the existing electric and magnetic Hessians with the gapped record eliminated. The new ruler comes from the separate $Z,Y$ variation on the same formed corners and their fixed magnetic preparation. The turn uses the previous oriented central loop. The diagonal test uses the previous homogeneous tilted induction. The calculation uses the adiabatic local stencil for the neutral exchange. It tests neither propagation at arbitrary $k/m$ through the defect nor equality of metric amplitudes.

| Formed records | Relaxed carrier turn, rad | Dressed ruler turn, rad | Relative turn discrepancy | Dressed ruler diagonal split |
|---:|---:|---:|---:|---:|
| 4,096 | −0.00978590 | −0.05040075 | 80.584% | −0.24884473 |
| 32,768 | −0.02123756 | −0.02146800 | 1.0734% | −0.24978749 |
| 262,144 | −0.00600800 | −0.00603791 | 0.49534% | −0.24994285 |

The undressed fine ruler turned by $-0.00301170$ rad. The held-out fine relaxed carrier split is $-0.24999157$, $-0.24999153$ for the two polarizations at the archived small wave number. The measured ruler–carrier split discrepancy is $4.87\times10^{-5}$. The loop's physical size changes with resolution because it is the same central cell observable. [Replay and result data](matched_ruler.py) · [Numeric results](matched_ruler_results.json)

## 2. What contributes an independent spin-2 mode

### The clock-only construction has zero linear tensor rank

Consider an unstrained isotropic vacuum reconstructed from smooth clock and ruler scalars, with one triplet of material coordinates $X^a=x^a+\xi^a$ and any number of rotation scalars. A Gram coframe at linear order gives

$$
\delta q_{ij}=c_1(\partial_i\xi_j+\partial_j\xi_i)+\delta_{ij}(c_2\,\partial\cdot\xi+c_3\,\delta s)
$$

for a representative scalar $\delta s$. Its TT projection is exactly zero at every nonzero $k$. More generally any differentiable rotation-equivariant linear reconstruction at an isotropic vacuum preserves helicity around $\boldsymbol k$. Scalar and vector inputs carry only helicities $0,\pm1$. The TT outputs carry $\pm2$. Additional derivatives at fixed $\boldsymbol k$ leave the selection rule unchanged. The unfluxed determinant and both added ruler partners have only the lower-helicity one-particle fields. The ruler metric response to flux starts quadratically. A background flux or a physically independent shear field changes the assumptions of this argument.

I applied the coframe map to the actual formed-neighbor derivatives, including nonaxial probes. The exact interior derivative symbol is $\widehat k_i=\sin(k_i h)/h$. On 232,842 full-neighbor sites of the 262,144-record support, the largest normalized TT signal is $4.67\times10^{-15}$ with the consistent projector. Using the continuum $k$ in that same finite-grid measurement gives up to $3.44\times10^{-4}$ apparent tensor strain. The apparent signal decreases under mesh refinement.

A separate continuum counterexample makes the role of clock algebra precise. Parametrize a scalar theory on flat target spacetime with dynamical embeddings $X^A(\sigma)$. Its spatial geometry $q_{ij}=\eta_{AB}\partial_i X^A\partial_j X^B$ generally varies with the slice. The normal and shift constraints are $P_A n^A+{\cal H}_\perp^{m}$ and $P_A\partial_iX^A+{\cal H}_i^m$. Two normal deformations have a tangential commutator with structure function $q^{ij}$. Four first-class constraints remove the four embedding pairs. No metric pairs remain. This is a counterexample to inferring propagation from the structure function alone. The flat target inner product of this control is supplied. [Parametrized field evolution](https://arxiv.org/abs/hep-th/9811222)

The Weinberg–Witten restriction concerns massless helicity greater than one carrying the energy–momentum of an exactly Lorentz-covariant conserved tensor under the theorem's assumptions. It is separate from the linear helicity calculation here. Relaxing a hypothesis of that theorem gives no numerical prediction for Lorentz violation or equivalence splits. [Weinberg–Witten](https://doi.org/10.1016/0370-2693(80)90212-9)

### A shear continuum can look like a tensor mode

The unfluxed Maxwell sector does carry anisotropic stress. In the free-field limit its TT vacuum spectral weight is a two-photon continuum. Fix total $\boldsymbol k$ along $z$, take a symmetric TT unit tensor $t$ and ordered pair momenta $p,q$ with $p+q=k$. Let $e_p^a$ be orthonormal transverse electric polarizations and $b_p^a=\widehat p\times e_p^a$. The replay sums the following weights in a periodic box of volume $V$.

$$
w_{pq}=\frac{|p||q|}{V}
\sum_{ab}\left|t_{ij}(e^a_{p,i}e^b_{q,j}+b^a_{p,i}b^b_{q,j})\right|^2 .
$$

At $\omega=|\boldsymbol k|$ all nonzero contributing momenta would have to be co-propagating. Rotation by $\pi/2$ of both polarization vectors negates their spin-two shear projection. The electric and magnetic amplitudes therefore cancel. There are 63 such ordered pairs in the finest box and exactly zero light-cone weight for both shear probes. In the rest frame of a timelike pair the angular polarization average of the squared tensor factor is $8/5$. With the declared ordered normalization the continuum density is $(\omega^2-k^2)^2/(40\pi^2)$ above threshold, by the two-body phase space and the invariance of the transverse components under a boost along $k$. The finest-box integrals differ from this prediction by at most 1.08% over the tested windows. This is a control for the Gaussian photon vacuum. It leaves open a collective pole in a different interacting or ordered phase.

### A local route to the missing tensor stiffness

An independent coframe $e_{ia}$ on links has both a spatial index and an internal frame index. Around an aligned reference coframe it need not be a gradient of positions. Define the linear torsion $T_{aij}=\partial_i e_{ja}-\partial_j e_{ia}$ and $h_{ij}=e_{ij}+e_{ji}$. The invariance of the integrated two-derivative quadratic energy under local antisymmetric shifts of $e$ fixes the relative coefficients of the three parity-even spatial torsion invariants to

$$
{\cal T}=\tfrac14 T_{aij}T_{aij}+\tfrac12 T_{aij}T_{jia}-T_{iij}T_{kkj}.
$$

Indeed the bilinear contractions with any antisymmetric perturbation yield two independent relations among the three coefficients. With periodic or decaying fields $2\int{\cal T}=\int h_{ij}G^{(1)}_{ij}(h)$, where $G^{(1)}$ is the linear spatial Einstein tensor. The replay finds the coefficient ratio from those contractions and checks the identity on generic nonaxial modes. Thus the two-derivative tensor stiffness can be constructed at linear order from coframe rotation redundancy, if the link coframe is independent and non-integrable. Gradient coframes have zero torsion.

To test what even an independent tensor would establish, use the linear constraints $C_i=\partial_j\pi_{ij}$ and $C=\partial_i\partial_j h_{ij}-\nabla^2 h_{ii}$ with the same kinetic form $\pi:\pi/2-(\operatorname{tr}\pi)^2/4$. The constraints are first class and leave two canonical TT pairs. The torsion energy gives $\omega^2=k^2$ in the chosen units. A distinct positive TT control using $2\int G^{(1)}:G^{(1)}$ preserves the same linear constraints and gives $\omega^2=k^4$. For example halving the wave number multiplies the static TT response by four in the former and sixteen in the latter. An independent pole, linear speed and common stress residue must be earned separately. These are linear controls with supplied canonical pairs and constraints. They give neither nonlinear constraint closure nor a Newton coupling.

There is also a compactness obstruction to a direct promotion of the symmetric tensor control. Take a compact symmetric angle $h_{ij}$ with exact shifts $h_{ij}\mapsto h_{ij}+D_i\xi_j+D_j\xi_i$ and a finite-range periodic potential of $h$ alone. Each gauge-invariant Fourier character has a symmetric finite-support coefficient $f_{ij}$ satisfying $D_i^\dagger f_{ij}=0$. In momentum space the constant Taylor term of $f_{ij}$ vanishes by contraction with every $k_i$. Its linear coefficient $B_{ij\ell}$ is symmetric in $i,j$ and antisymmetric in $i,\ell$ from the next order of the divergence equation. Those two symmetries imply $B=0$ by permuting the three indices. Every allowed character is therefore of order $k^2$ in its linear coupling to a smooth tensor. Its quadratic potential has order $k^4$ or higher. With an ordinary nonsingular local quadratic kinetic term the corresponding Gaussian tensor cannot have $\omega^2\propto k^2$. This proof is about the indicated compact symmetric variables with exact shift symmetry. Independent coframe and connection variables, noncompact effective responses or nonlocal collective kernels change its hypotheses. The linear torsion energy uses continuous coframes and is invariant as an integrated energy.

For GRUT the tangible missing input is a microscopic stress response with two independent shear polarizations, a light-cone pole of finite calibrated residue, and a shared backreaction dictionary. A clock commutator, an optical turn, a cutoff-dependent apparent TT response or a finite-volume accumulation of two-photon states supplies a separate test. [Tensor replay](clock_spin2.py) · [Numeric results](clock_spin2_results.json)

## 3. Consequences for the other two walls

For fixed witness number $m=2$, the divergent peer-calibration regime $m>d-1$ applies to $d<3$. Candidate $d>3$ is on the restoring-drag side. A cost argument based on the divergent regime cannot prune the extra directions as proposed. Requiring persistence of distinct affine frames remains a conditional selection test. The earlier finite-box modular Coulomb replay still has a different Hamiltonian from the native integer CP-12 model.

The current action uses realization as ontology, with unitary matter and witness dynamics. The three prepared four-qubit circuits implement a full reversal, a retained pointer and an eraser with an accessible pointer measured in the complementary basis. The retained pointer produces raw restoration of $1/2$. With the complementary measurement, the scoring rule accepts all four-bit outcomes with $q_2=0$ and $q_0=q_1=q_3$. Here $q_2$ is the witness and $q_3$ is the pointer. The corrected restoration is one across all trials. This distinguishes reversible access to phase from simply ignoring a pointer. A finite set of incomplete erasures remains compatible with ordinary environmental leakage. The circuits are statevector checked and ready to import as OpenQASM 2. No hardware trials have been collected. [Circuit program](witness_circuits.py) · [Ideal outcomes](witness_circuit_results.json) · [Qiskit importer](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qasm2)

For a finite system with fixed $H$, unital Markov dephasing by Hermitian operators $L_a$ with positive rates preserves energy in every state only if each $[L_a,H]=0$. Multiply $\sum_a[L_a,[L_a,H]]=0$ by $H$ and trace to obtain a sum of nonnegative commutator norms. During an active write, this constrains any proposed dephasing threshold at the witness independently of the readout basis. No such dynamical threshold is used in the present candidate.

## Reproduction

From this directory use Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 on the TestingGRUT checkout.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B matched_ruler.py --output matched_ruler_results.json
python3 -B clock_spin2.py --output clock_spin2_results.json
python3 -B witness_circuits.py --output-directory .
~~~
