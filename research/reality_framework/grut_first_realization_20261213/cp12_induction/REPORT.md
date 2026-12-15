# Native virtual couplings and the common-metric gate

The unchanged CP-12 operators generate a conditional electric corner interaction and a magnetic hinge shift in a controlled held-graph expansion. The electric quadratic corner term cancels after imposing neutral Gauss through fourth order. The magnetic coupling starts with the longer outer loop. A separate homogenization experiment shows that diagonal microscopic weights can yield a mixed optical tensor. The prepared matched laminate passes the two-polarization test. Two uniform-weight deletion patterns develop mixed electric responses and fail the common-metric gate in different ways.

The native results use the heavy mass controls and the unchanged spinless hopping and electric leg law. The effective-medium controls supply their layer or deletion patterns. The large grown-support run measures the electric corrector. The independently paired electric and magnetic cell problems and the direct wave replay are periodic. [Frozen native and cell tests](https://github.com/ryangrvr/TestingGRUT/tree/e93b1d2a743e2307243c8053b3c47a19920a223d/research/reality_framework/grut_first_realization_20261213/cp12_induction) · [Frozen wave follow-up](https://github.com/ryangrvr/TestingGRUT/tree/2cf81595a047e9ec7427240d3b042ecb827934d0/research/reality_framework/grut_first_realization_20261213/cp12_induction)

## 1. Native electric response through fourth order

Hold a simple graph and work in the sector with all bond fermions filled and no occupied vertex mode. On an oriented through edge the two electric legs carry opposite integers. Their signed incident values obey $\sum_{e\ni v}E_{ve}=0$ at each vertex. A first native hop opens a hole in its bond, occupies its vertex and raises that leg. For a leg $\ell=(v,e)$ its excitation energy is
$$
 \Delta_\ell=d+\epsilon_E E_{ve},\qquad d=2m+\epsilon_E/2 .
$$
Use reference sectors with strictly positive individual gaps. In a two-hop path to the neutral space the particle must refill exactly that hole. The exact second coefficient is $-t^2\sum_\ell\Delta_\ell^{-1}$. Thus there is no neutral two-hop corner term.

At fourth order two virtual electron-hole excitations can coexist when they have distinct vertices and distinct edge holes. Their even fermion hop products commute and their excitation energy is additive. The four resolvent paths through that doubly excited state cancel the disconnected normalization term for this pair. When two excitations compete for a vertex or a hole, Pauli forbids the double excitation. Its normalization term survives. The diagonal coefficient is
$$
 t^4\left[
 \sum_\ell\Delta_\ell^{-3}
 +\sum_{\substack{\ell<f\\ \text{shared vertex or edge}}}
 \frac{\Delta_\ell+\Delta_f}{\Delta_\ell^2\Delta_f^2}
 \right].
$$
No two different neutral flow states are connected at this order on a fixed simple graph because changing circulation requires at least a triangle.

The pair with a common vertex has a term proportional to $E_{ve}E_{vf}$ before projection. The quadratic part of the vertex-pair sum reduces by
$$
 2\sum_{e<f\ni v} E_{ve}E_{vf}
 =-\sum_{e\ni v}E_{ve}^2 .
$$
Writing $r_v$ for the vertex degree, the projected quadratic corrections in through-edge variables are
$$
 -\frac{2t^2\epsilon_E^2}{d^3}\sum_e E_e^2
 +\frac{4t^4\epsilon_E^2}{d^5}
   \sum_{e=(v,w)}(r_v+r_w+1)E_e^2 .
$$
They alter the diagonal stiffness, including its degree dependence. This reduction is about the zero-field quadratic term in the neutral fixed-graph expansion. At higher powers of the background electric fields a Pauli corner has a genuinely connected term.

Two squares that meet at one vertex make the distinction measurable. The incident values at the common vertex are $(x,-x,y,-y)$, for two separately conserved loop fluxes. Subtract the fourth-order energy of $(x,0)$ and $(0,y)$ and add back $(0,0)$. The leading small-field term is $24t^4\epsilon_E^4 x^2y^2/d^7$. The fourth-order integer-sector value at $(1,1)$ is $4.0207280\times10^{-8}$ at mass 4 and $3.3094180\times10^{-10}$ at mass 8. The exact formula is even under reversal of either loop. The mixed finite difference from $(1,1)$ to $(2,2)$ is nonzero at both masses. This supplies a background-dependent electric corner response without an imposed electric cross term. Reflection-preserving preparations and the small-field limit sharply restrict its use.

An independent solver explicitly applies the pinned leg hops and fermion signs to all first- and second-step charged intermediates. Its exact rational resolvent coefficients agree in all 32 scored sectors of the two motifs and masses. The quadratic expansion of the conflict sum agrees exactly with the Gauss-reduced edge diagonal. On a two-square hinge the cycles share an edge, so even an edge-diagonal stiffness can have a cross term in those cycle coordinates. The calculations compare in the through-edge basis before drawing a conclusion about a corner coefficient. No finite electric truncation enters these minimum-order paths. [Pinned native Hamiltonian](https://github.com/ryangrvr/TestingGRUT/blob/7be83fc1f3d6a5799f11a587d3df5abc023dda4f/research/constructive_physics/attempt12/model.py)

## 2. Native magnetic response on an actual hinge

A hop changes one electric leg by one unit. A completed neutral through-edge shift changes its two legs in opposite directions. Every expansion term for a neutral flux shift $f$ therefore uses at least $2\sum_e |f_e|$ leg hops. A single square contributes at eighth order. On two perpendicular squares sharing a link, orient both boundary cycles so that the shared link cancels in the sum. The combined outer boundary is a six-link cycle. Its first connected Wilson-shift coefficient occurs at twelfth order. The combination that reinforces the shared link needs at least sixteen hops. With the initial square phases referenced near $\pi$, the outer cycle contributes a magnetic mixed derivative in the leading frozen-angle branch.

At zero electric coefficient the matter spectrum at fixed angles follows from its spinless bipartite block. If $T$ is the signed incidence hopping matrix, the bond-filled branch energy is $\operatorname{tr}[mI-\sqrt{m^2I+TT^\dagger}]$. Expanding the square root gives the coefficient per oriented simple cycle shift
$$
 J_\ell=\ell\left|{1/2\choose\ell}\right|\frac{t^{2\ell}}{m^{2\ell-1}},
 \qquad J_4=\frac{5t^8}{32m^7},\quad J_6=\frac{63t^{12}}{512m^{11}} .
$$
The cosine coefficient is $2J_\ell$. A dynamic sum over compatible subsets of the actual leg hops recovers both $J_4$ and $J_6$ exactly in the static control. Retaining the electric denominators yields the following minimum-order reference-resolvent values at the vacuum energy. They are separate from the exact zero-electric fixed-angle band and from a nonperturbative effective Hamiltonian. [Previously derived loop-length law](https://github.com/ryangrvr/TestingGRUT/blob/edf8aae4d4f3044d867bebfa7ca61ae9f03935b9/research/reality_framework/constructive_sprint_20261015/induced_gauge/DERIVATION.md#3-general-loop-length-law-in-the-controlled-staticheavy-matter-regime)

| Mass | Connected fourth-order electric response at (1,1) | Square shift, electric denominators | Outer hinge shift, electric denominators | Hinge / square |
|---:|---:|---:|---:|---:|
| 4 | 4.020728e-8 | 7.201274e-6 | 1.674799e-8 | 0.23257% |
| 8 | 3.309418e-10 | 6.459047e-8 | 1.074725e-11 | 0.01664% |

The exact zero-electric fixed-angle branch's Fourier coefficient for $\cos(\Phi_1+\Phi_2)$, divided by two to retain the shift convention, is $1.41803\times10^{-8}$ at mass 4. The coefficient for the opposite combination is $3.39637\times10^{-11}$. At mass 8 the former is $1.17834\times10^{-11}$. This provides a genuine native source for a magnetic cross interaction. In the controlled weak-hopping regime its relative scale is small and the electric corner obeys a different selection rule. Identifying a reciprocal tensor pair in the metric model still requires an effective response at common scales. Extending these coefficients to the light-matter phase, moving graphs or a self-organized stressed state requires another calculation.

## 3. A precise two-polarization gate

Use canonical electric and magnetic flux variables with reciprocal, positive, instantaneous energies $\tfrac12D^TA D+\tfrac12B^T K B$ and no magnetoelectric term, where $A=\varepsilon^{-1}$ and $K=\mu^{-1}$. In the unit-lapse metric normalization $\varepsilon=\mu=\sqrt{\det q}\,q^{-1}$, so the two inverse energy weights coincide. More generally the shape gate is $K=c A$ with $c>0$. A scalar $c$ changes the impedance and cone scale while preserving the local twofold characteristic.

Let $C(k)=[k]_\times$, so the positive wave symbol is
$$
 A^{1/2}C(k)^T K C(k) A^{1/2}
 =(\det A)\,C(A^{-1/2}k)^T G C(A^{-1/2}k),\qquad G=A^{-1/2}KA^{-1/2}.
$$
The identity follows from $S C(k) S^T=(\det S) C(S^{-T}k)$. If the whitened wave direction is one eigenaxis of $G$, the two transverse squared speeds, up to their shared direction factor, are the other two eigenvalues of $G$. Equal transverse speeds in all directions therefore require $G=cI$, and that condition is sufficient. For general directions the two values are the eigenvalues of the restriction of $G$ to the transverse plane, rotated by the cross product. The maximal ratio is exposed with the middle whitened eigenaxis as the direction. The optical inverse metric in the scalar-proportional case is $c\det(A)A^{-1}$. The proof assumes local positive reciprocal responses of the stated form. The spectral extremum was also checked on forty noncommuting positive tensor pairs. The gate targets this reciprocal sector. Dispersion, magnetoelectric terms and the constitutive selection of the coefficients require independent tests. [More general nonbirefringence and impedance freedom](https://arxiv.org/abs/1601.00320)

## 4. What diagonal links generate after homogenization

Solve separate static periodic cell problems. For each uniform electric direction minimize the energy of its affine gradient plus a periodic vertex gradient. For each uniform magnetic dual-area flux minimize the energy of its face components plus a periodic curl. The resulting two matrices are $\varepsilon_{\rm eff}$ and $K_{B,\rm eff}$. The curl uses only closed faces that remain after a link deletion. Solving the two problems independently keeps the matching test external to either fit. Translation along $(1,-1,0)$ reduces the problems to residue and height. Group averaging preserves the minimum since the energies are convex.

The prepared matched laminate uses equal oblique layers normal to $(1,1,0)$ with $\varepsilon=\mu=s$ pointwise. For $s=c\sqrt{2\pm\sqrt3}$ and $c=\sqrt{4/3}$, denote its arithmetic and harmonic means by $s_a,s_h$. The electric tensor has tangential entries $s_a$ and normal entry $s_h$. The magnetic inverse corrector recovers its inverse. The same proportionality is observed in the independently assembled period-8 and period-32 discrete correctors. The common optical inverse metric is
$$
 B_{\rm opt}=
 \begin{pmatrix}0.625&-0.125&0\\-0.125&0.625&0\\0&0&0.75\end{pmatrix}.
$$
The layer contrast and common scale were chosen to match the desired planar mixed coefficient and mean. This is a different effective metric from the full affine-shear reference. The control establishes how diagonal microscopic operators can yield a mixed positive metric without a microscopic corner term. The same-local-speed unmatched arm uses $\varepsilon=s^2,\mu=1$. Its local squared speed $1/s^2$ is identical in both arms. After homogenization its two vertical squared speeds are $0.375$ and $1.5$. Along the oblique normal they are equal, so a single propagation direction would miss that failure.

The columnar deletion keeps both planar links in half the layers, only the $x$ link in one quarter and only the $y$ link in the last quarter. Vertical links all survive. The effective electric matrix in the plane has diagonal $7/12$ and mixed term $+1/12$. The magnetic plane has diagonal $7/12$ and mixed term $-1/12$. The periodic magnetic weight in the vertical direction vanishes because the missing links interrupt the face winding that would constrain that flux. Keeping all links on alternating height layers removes this rank failure. The resulting staggered arm has a positive magnetic tensor, unequal whitened magnetic eigenvalues and measurable birefringence.

The independent Bloch replay phases the translated edge and face operators at finite wave number, eliminates only the electric-gradient (gauge) subspace and retains the nongradient zero modes. The full undeleted media agree with their static predictions within $1.2\times10^{-4}$ relative error at the smallest wave number. The two vertical levels in the matched arm differ by about $3.5\times10^{-11}$ in squared speed there. The two smallest levels of the columnar arm in the oblique-normal direction are a zero mode and a propagating level near $2/3$. Keeping that zero is material to the result. In the staggered arm the two vertical branches converge to distinct positive values.

| Period-8 control | Effective electric $\varepsilon^{xy}$ | Whitened magnetic spectrum | Vertical squared speeds at wave number 0.0075 | Extra zero in the oblique-normal probe |
|---|---:|---:|---:|---:|
| Uniform | 0 | 1.000000, 1.000000, 1.000000 | 0.999995, 0.999995 | 0 |
| Matched oblique layer | -0.235702 | 1.000000, 1.000000, 1.000000 | 0.749937, 0.749937 | 0 |
| Same-speed unmatched layer | -1.000000 | 0.666667, 2.666667, 2.666667 | 0.374986, 1.499827 | 0 |
| Columnar deletion | 0.083333 | 0, 0.333333, 0.333333 | 0.999995, 0.999995 | 1 |
| Staggered deletion | 0.021455 | 0.425486, 0.538708, 0.583333 | 0.618742, 0.783407 | 0 |

The finite electric experiment uses all available volume cubes on the pinned **262,144-record** graph, with affine boundary data and free vertices incident on eight cubes. The unit control recovers identity exactly. The matched material at layer periods four and eight recovers electric off-diagonal entries $-0.218523$ and $-0.211903$, compared with the periodic value $-0.235702$. The columnar and staggered equal-weight deletions at period four give $+0.077104$ and $+0.024423$. These finite cells demonstrate that organized availability can produce a mixed electric tensor on the grown support. Magnetic matching was scored on the periodic cells with their actual remaining faces. Preparing the structured absence of interior links is an additional input. The monotone grown downset satisfies the stronger neighboring-link completion rule before these imposed deletions. [Formed link assumptions](../metric_one_form/REPORT.md)

**B/C status.** The tested native virtual processes are real and include higher-order interactions between orthogonal regions. The matched material test supplies a constructive route from organized diagonal coefficients to an optical tensor. Both microscopic induction and coarse-graining also have explicit ways to miss the two-polarization gate. The remaining selection problem is a CP-12 state and regime that generates the required reciprocal effective weights and the organized support together. An argument at fixed coupling must also establish the relevant gauge phase. These tests constrain that derivation within their declared sectors.

## Reproduce

Use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The native program reads the archived CP-12 blob and applies its hop signs. The growth and cell programs use the pinned repository fixtures. The three retained archives reproduce byte for byte. The finite solver import and the chart conversion for the whitened diagnostic direction were corrected before those retained comparisons.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B native_corners.py --cp12-model /path/to/pinned/model.py --output native_replayed.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B effective_tensor.py --output medium_replayed.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B bloch_wave.py --output bloch_replayed.json
cmp native_results.json native_replayed.json
cmp medium_results.json medium_replayed.json
cmp bloch_results.json bloch_replayed.json
```

[Native coefficients](native_results.json) · [Electric and magnetic correctors](medium_results.json) · [Wave spectra](bloch_results.json)
