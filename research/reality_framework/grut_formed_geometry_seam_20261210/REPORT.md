# GRUT — The seam between formed organization and dynamical geometry

10 December 2026 · Research path · Follow-up to the formation packet and internal-clock closure

**Result.** A localized energy-bearing change of transport availability on an actually grown graph produces a transferable optical tensor, nonzero curvature of its optical metric, deflection in two unlike finite-band probes, and reciprocal response to a material gradient load. This is a closed **classical canonical response law on formed support**, not a derivation of that law from the parent quantum material records. With the supplied common gradient coupling, the normal–normal bracket approaches the same shift for all three fields. The independent normal–shift (shear) bracket retains a finite residual. A scalar availability coordinate is not the missing dynamical spatial tensor.

The parent recorded-growth unitary also has a substantially improved finite-resource theorem. Its required number of record modes per material record is sufficient at order $N^{5/3}\log(N/\varepsilon)$ for formation and retention alone, or $N^{8/3}\log(N/\varepsilon)/\varepsilon$ for the original joint growing-bulk event, with the corresponding prescribed small steps. Neither is an asymptotic fixed-step estimate or a lower bound. The earlier sufficient $N^6$ estimate was overly conservative.

**Foundational verdict B/C retained.** These results tie formation, optical response, local stress response, and an exact algebraic obstruction together. They do not select three relationship types, derive quantum microscopic fields, or obtain the full spacetime constraint algebra.

The [frozen comparison](PROTOCOL.md) was written before the new runs (SHA-256 recorded in both result files). All earlier registered failures remain. The new response extension introduces canonical fields and a two-channel overlap law, explicitly as premises. The prior graph generation, energy/record growth rules, and fixed quantum growth parameters are unchanged.

## 1. Buffer scaling under the unaltered quantum growth law

### 1.1 Exact extension to seven stock sizes

Use the same $U=S e^{-i\delta H}$, $\delta=1/4$, 1,025 record modes and ticks 0–1,024. The original shape symmetry reduction is exact before wrap, since old activation ages prevent their removal and the recorded ages distinguish different boundary histories. Restrict the graph generator to extensions of each old shape. The new code enumerates those extensions by actual graph paths and evaluates the same coherent step matrix as the parent. It uses the exact star formula for one remaining inactive record. The kernel at $N=6$ agrees with the parent's full independently constructed kernel to $3.33\times10^{-16}$; all sampled parent checkpoint probabilities at $N=8,12$ agree to $3.11\times10^{-15}$.

Here $f_t$ is the unconditional probability of full stock. First-passage ticks in the table are the first *readout probability* crossings, not a repeated-measurement-conditioned stopping time.

| $N$ | Reduced dimension | $1-f_{512}$ | $1-f_{1024}$ | First .90 | First .99 | First .9999 |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 23 | $3.1230\,10^{-11}$ | roundoff | 65 | 108 | 199 |
| 6 | 95 | $2.0976\,10^{-8}$ | roundoff | 96 | 153 | 269 |
| 8 | 341 | $4.4276\,10^{-7}$ | $9.7844\,10^{-13}$ | 124 | 191 | 332 |
| 10 | 1,123 | $4.6263\,10^{-6}$ | $1.0739\,10^{-10}$ | 148 | 224 | 389 |
| 12 | 3,461 | $1.5521\,10^{-5}$ | $2.9165\,10^{-10}$ | 170 | 253 | 433 |
| 14 | 10,113 | $4.3615\,10^{-5}$ | $2.1136\,10^{-9}$ | 190 | 279 | 474 |
| 16 | 28,289 | $9.9364\,10^{-5}$ | $1.5078\,10^{-8}$ | 209 | 304 | 512 |

All seven sizes pass the original .90 formation gate at 512 and .90 retention gate for all ticks 512–1,024. No wrap occurs in this window. The growth kernel is monotone; the minimum retention is the probability at 512 itself. The near-unity complements at 1,024 for $N=4,6$ are at numerical normalization precision, not inferred physical error rates. At $N=8\to12$ the exact tick-512 infidelity ratio is about 35.06, rather than an extrapolation from rounded numbers.

The transient kernel (nonfull shapes) is triangular under size ordering. Its largest eigenvalue in magnitude is the largest no-growth diagonal entry. In all seven runs this entry is attained at size $N-1$ with exactly three distinct addable corners. At these late ticks almost every remaining failure is a one-record-short state; at $N=16$, tick 512, the mass of size-15 states is $9.91922\times10^{-5}$ of the total $9.93637\times10^{-5}$ infidelity.

A shape with $c$ available corners and one remaining label has a star Hamiltonian with edge amplitudes $1/\sqrt N$. Its only coupled bright amplitude has frequency $\sqrt{c/N}$, hence a no-grow diagonal entry $\cos^2(\delta\sqrt{c/N})$. At fixed $\delta$, the worst three-corner final attachment gives

$$
p_{\mathrm{last}}=\sin^2(\delta\sqrt{3/N}),\qquad
-\log(1-p_{\mathrm{last}})\sim3\delta^2/N .
$$

For $N=4,6,8,10,12,14,16$ the measured largest transient eigenvalues indeed equal these three-corner values (at $N=16$, $0.9883269549014533$). This identifies the final addition as the slow tail in this finite comparison. Conditional on reaching such a one-short state, its failure after $T$ further pre-wrap ticks is exactly $(1-p_{\mathrm{last}})^T$. The slow conditional requirement is of order $N\log(1/\varepsilon)/\delta^2$. It is not a lower bound on every trajectory from the seed (multi-addition steps can skip that state). At fixed tick horizon infidelity is in $[0,1]$ and need not follow any unbounded asymptotic polynomial or exponential law in $N$. The mechanism and the sufficient scaling theorem are more informative than fitting two points.

### 1.2 Bound the number of corners instead of the global many-body norm

Let $m_c=\lceil N^{1/3}\rceil$ and $C_N=m_c^2+3\lceil N/m_c\rceil$. Any nonterminal finite downset has at least three distinct addable points (one extension on each axis) and at most $C_N$. To prove the latter, the addable points form an antichain in coordinatewise order. Those with all coordinates less than $m_c$ project injectively onto two coordinates and number at most $m_c^2$. For each direction with coordinate at least $m_c$, the addable points have disjoint predecessor columns, each with at least $m_c$ occupied points. There are at most $N/m_c$ such columns per direction. The sum bound overcounts multiply eligible directions but is valid. Thus $C_N=O(N^{2/3})$.

Fix an old shape $C$ of size $k<N$. In its extension space the level is the number of new points beyond $C$. The source state $|s\rangle$ is the only level-zero state. Write $H_C=H$, $c$ for the number of its corners, $w=(N-k)/N$, and $M_j=\langle s|H^j|s\rangle$. The compressed couplings are the parent values. In particular

$$
M_2=cw,\qquad M_4\le3C_N M_2,\qquad
\|H^3|s\rangle\|\le6C_N\sqrt{M_2}.
$$

For the fourth moment, $H^2|s\rangle$ has level-zero amplitude $M_2$. Each level-two graph can be reached by at most two distinct orders of those two births. If their count is $m_z\le2$, then $\sum_z m_z^2\le2c C_N$. The sum of level-two squared amplitudes is at most $2c C_N w(w-1/N)$ (zero if only one record remains). Adding $M_2^2$ proves the bound. For the third-power norm, the raising block from level $\ell$ to $\ell+1$ has column sum at most $C_N$, row sum at most $\ell+1$, and nonnegative entries at most one; its spectral norm is at most $\sqrt{C_N(\ell+1)}$. On level support 0–2, raising plus lowering therefore has norm at most $(\sqrt3+\sqrt2)\sqrt{C_N}$. Apply this to $H^2|s\rangle$ and use the fourth-moment bound.

These identities were checked for every nonterminal shape through stock eight, including exact growth probability and ideal one-birth comparison at $z=\delta^2 C_N=.4$ for the bound test (not the fixed parameter run). At $N=8$ all 181 nonterminal shapes pass; maximum observed ratios $M_4/(C_N M_2)$ and $\|H^3s\|/(C_N\|Hs\|)$ are .433594 and .491908, respectively, far below their sufficient bounds.

### 1.3 Monotonicity and parity give a stronger joint theorem

The compressed generator is bipartite by birth-number parity. Let $Q$ project off the initial shape and write the unnormalized successful state as its odd and positive-even parts. The first-order vector is $|b\rangle=-i\delta H|s\rangle$. From the sine and cosine spectral Taylor inequalities,

$$
\begin{aligned}
v_o&=-i\sin(\delta H)|s\rangle,&
\|v_o-b\|&\le z\|b\|,\\
v_e&=Q[\cos(\delta H)-I]|s\rangle,&
\|v_e\|^2&\le(3/4)z\|b\|^2,\qquad z=\delta^2 C_N .
\end{aligned}
$$

Here each fixed old assignment has a unique zero-birth configuration in its reduced extension block. Both vectors retain *all* coherent paths within the graph step. If $z\le1/2$, then the growth probability is at least

$$
p_{\mathrm{grow}}\ge\frac{\delta^2 c (N-k)}{4N}
\ge\frac{3\delta^2 (N-k)}{4N}.
$$

Normalization of the odd vector adds at most its relative error again, so its normalized measurement distribution is within TV $2z$ of the first-order one. The conditional even mass is at most $(3/4)z/(1-z)^2\le3z$. Thus the full conditional next-shape distribution differs from a uniform choice of distinct single-birth corner by TV at most $5z$. Importantly the parity separation makes the bound quadratic in the small step rather than linear.

Let $M_t$ count missing material records at the step boundary, treated as a random readout in the recorded histories. A successful tick removes at least one missing record, and the hazard lower bound gives

$$
\mathbb E[M_{t+1}\mid C_t]\le
\left(1-\frac{3\delta^2}{4N}\right)M_t .
$$

So before any wrap,

$$
1-f_t\le\mathbb E M_t\le(N-1)e^{-3\delta^2 t/(4N)}.
$$

This is an all-tick bound on formation infidelity, not an extrapolated power law. For formation and retention alone choose $\delta^2=1/(2C_N)$, $T=\lceil (4N/(3\delta^2))\log[(N-1)/\varepsilon]\rceil$, and $L\ge2T+1$. The sufficient record length per site for probability at least $1-\varepsilon$ of full formation by $T$ and retention through $2T$ is $O(N^{5/3}\log(N/\varepsilon))$.

For the joint geometry event, at most $N-1$ successful growth steps occur. A telescoping coupling to the ideal uniform-corner process has TV at most $5(N-1)z$; the old nonzero ages cannot affect a transition until wrap. Choose

$$
0<\delta^2\le\frac{\varepsilon}{5(N-1)C_N},
\quad T=\left\lceil\frac{4N}{3\delta^2}\log\frac{N-1}{\varepsilon}\right\rceil,
\quad L\ge2T+1 .
$$

The sequence discrepancy is at most $\varepsilon$ and the formation error is at most $\varepsilon$. The parent's rate-one distinct-corner simplex bound is unchanged: with $m=\lfloor N^{1/3}\rfloor$, $R=\lfloor m/180\rfloor$, $r=\lfloor R/4\rfloor$, all three events—full by $T$, a complete induced cubic ball of radius $r$, and retention through $2T$—have joint probability at least

$$
\boxed{1-2\varepsilon-(0.3e^{0.9})^m-(6e^{-3})^R.}
$$

At the largest allowed step the sufficient record length scales as

$$
\boxed{L=O\!\left(\frac{N^{8/3}}{\varepsilon}\log\frac{N}{\varepsilon}\right).}
$$

There are $N-1$ activation excitations and $NL$ available record modes. This retains the earlier $\Omega(N^{1/3})$ radius and $\Omega(N)$ bulk-volume guarantee while improving the expensive sufficient $N^6$ record-length bound. Neither bound is claimed optimal. The shift must occur more frequently as permitted graph-step duration decreases; no physical construction of such a clock or fixed-rate large-system limit is implied. At a fixed step of .25 the large-size behavior is not certified by the sufficient moment condition.

## 2. Formed support at another octave

This comparison uses the parent trial-zero embedded law and its announced seeds, not an imposed cubic array. Two sizes replay the parent history exactly, including instruction ticks and boundary-radius result. The same rule, with no history discarded, completes the larger $64^3$ stock.

| $N$ | Radius of largest complete cubic ball | Ball size | Sites with six neighbors | Ideal same-volume cube fraction (benchmark only) |
|---:|---:|---:|---:|---:|
| 4,096 | 6 | 377 | .610596 | .669922 |
| 32,768 | 14 | 4,089 | .784332 | .823975 |
| 262,144 | 27 | 27,775 | .888222 | .909149 |

The ideal cubes in the last column are comparison geometries, not proved global ceilings on interior fraction for arbitrary downsets. At the new size the raw instruction draw consumes 430,320,152 ticks of the declared 277,832,485,386,012-capacity tape, and releases one activation quantum per non-seed record. The code verifies every acquired parent and coordinate-predecessor relation. The bulk center is selected by graph distance from the missing-neighbor boundary, breaking ties by the least material label. The diagnostic chart is then reconstructed from the formed colored paths and rescaled so the certified complete-ball radius is one. Its mesh spacing is $h=1/r$. This is a continuum **comparison scale**, not a derivation of a physical length unit or a fixed microscopic rate continuum limit.

## 3. A localized capacity-coordinate response law

### 3.1 The physical coupling and energy account

Keep the actual grown links during the record-retention window. Introduce three real canonical fields $F_A=(u,v,\chi)$ with momenta $P_A$, brackets $\{F_{iA},P_{jB}\}=\delta_{ij}\delta_{AB}/h^3$, and squared masses $(0,1,1)$ in the comparison units. The extra availability coordinate $\chi$ is an energy-bearing local field. Two equal reference gradient channels are supplied; one stays open and the fractional transmission of the second is the physical two-mode overlap $\cos^2\chi$. The response coefficient is

$$
a(\chi)=\frac{1+\cos^2\chi}{2},
\qquad a'(\chi)=-\frac{\sin(2\chi)}2 ,
\qquad \tfrac12\le a\le1.
$$

Average this response at the two endpoints of a formed bond, $a_e=(a_i+a_j)/2$. Let $c_e=1$ for the resource-native law, or $c_e=a_e$ in the separate common-response control. The stationary canonical energy generator is

$$
H[N]=\frac{h^3}{2}\sum_{i,A}N_i(P_{iA}^2+m_A^2 F_{iA}^2)
+\frac{h^3}{2}\sum_{e=(i,j)}\frac{N_i+N_j}{2h^2}
\left[a_e((\Delta_e u)^2+(\Delta_e v)^2)+c_e(\Delta_e\chi)^2\right],
$$

where $\Delta_e F=F_j-F_i$. Actual evolution uses $N=1$ with no explicit time dependence. The local gradient couplings are bounded and positive, and the total energy is conserved. The proposed local-clock generators weight on-site energy by the local lapse and edge energy by the arithmetic endpoint mean; they are a dictionary to be tested, not a derivation of physical clocks. The canonical masses, inertia, two-channel availability rule and profile preparation are new premises. In particular $\chi$ is not the actual occupation of the parent's activation excitation, and this test does not simulate the joint formation of its classical fields and the memory registers.

Prepare $\chi(x)=\theta b(|x|^2/R_d^2)$ with $\theta=\pi/3$, $R_d=.45$, and $b(y)=\exp[-y/(1-y)]$ on $0\le y<1$ and zero otherwise. It is a localized smooth energy-bearing defect in the grown coordinates. No edges are inserted or removed by this experiment, so the original graph-distance metric is still rigid. The candidate response arises through a modified **physical transmissivity**.

### 3.2 What is calibrated independently of the bracket

With the resource snapshot held fixed and initially vanishing probe backgrounds, the two linearized wave equations are $\ddot F_A=-[L_a+m_A^2 I]F_A$ (for $A=0,1$), where $L_a$ is the weighted graph Laplacian with each coefficient $a_e/h^2$. A unit displacement at a source gives cross-acceleration $a_e/h^2$ at its neighboring record. The replay constructs the two matter generators and reads their off-diagonal coefficients, and independently reads the direct initial accelerations in the full force law at the center. Their link readings agree exactly to numerical precision. They were chosen to share their gradient channels, so that agreement is a check of transfer, not a derivation of universality.

The local isotropic coefficient estimate on six-neighbor vertices is the mean of those six readings, $\widehat a_i=(a_i+\overline a_{\partial i})/2$, with smooth error $O(h^2)$ near the center. In continuum diagnostic coordinates the characteristic tensor inferred from either wave is $B^{ij}=a\delta^{ij}$, and we name its inverse the **optical spatial metric**, $q^{\mathrm{opt}}_{ij}=a^{-1}\delta_{ij}$, using the calibrated coordinate time. This defines the travel-time geometry, not automatically the ADM spatial metric; see Sec. 6.

For $q^{\mathrm{opt}}=e^{2\sigma}\delta$, $\sigma=-\frac12\log a$, its scalar curvature in three dimensions is

$$
R_{\mathrm{opt}}=e^{-2\sigma}[-4\nabla^2\sigma-2|\nabla\sigma|^2].
$$

At the radial center $\nabla a=0$ and the exact smooth value is $2\nabla^2a=-12\theta a'(\theta)/R_d^2=26.8711016923588$ in inverse comparison-length squared. This is independently predicted from the smooth profile, not used to fit $a$ or the clock bracket. Compute the discrete curvature with centered differences of the impulse-inferred coefficients.

| $N$ | $h$ | Central impulse estimate | Reconstructed $R_{\mathrm{opt}}$ | Relative error |
|---:|---:|---:|---:|---:|
| 4,096 | 1/6 | .660740438 | 32.740654002 | .218434 |
| 32,768 | 1/14 | .630871425 | 28.580822127 | .063627 |
| 262,144 | 1/27 | .626547337 | 27.339145060 | .017418 |

The true central site coefficient is $5/8$. The no-defect optical curvature is exactly zero in the diagnostic. Both independent matter impulses and the finer curvature gate pass. The comparison supports curvature of a continuum travel-time metric on the locally formed cubic bulk. Such acoustic/optical metrics can occur in conventional many-body media; they do not necessarily obey Einstein's equations (see the analogue-gravity context in Sec. 8).

### 3.3 Bending without silently identifying propagation with spacetime

To separate ray geometry from a short-distance material law, compare the canonical massless wave with the native weighted Laplacian hopping carrier on the same frozen defect and the same grown graph. Both launch an offset packet with wave number $k=18$, center $(-.55,.15,0)$ and Gaussian widths .13 longitudinal and .105 transverse. For the hopping carrier the reference continuum kinetic coefficient is $1/(2k)$, so the two principal continuum group speeds agree in the exterior at the nominal carrier momentum; it is held fixed across sizes and defect comparisons. The wave velocity preparation uses the constant-coefficient lattice dispersion in the exterior, including its group speed for the envelope. We integrate the wave with velocity Verlet (step at most $h/40$) using the entire grown graph, and apply the sparse matrix exponential for hopping. Compare with the same initial packets on that graph at $a=1$, at $t=.85$. The wave centroid is energy-weighted, the hopping centroid probability-weighted.

| $N$ | Probe | Defect-minus-flat longitudinal shift | Defect-minus-flat transverse shift (toward center negative) | Relative conservation error in defect arm |
|---:|---|---:|---:|---:|
| 32,768 | Wave | -.03803539 | -.01104620 | $2.453\,10^{-5}$ |
| 32,768 | Hopping | -.04408834 | -.01173097 | $1.899\,10^{-14}$ |
| 262,144 | Wave | -.03607520 | -.02076227 | $6.705\,10^{-6}$ |
| 262,144 | Hopping | -.03248037 | -.02797650 | $1.021\,10^{-14}$ |

All observed shifts along the launch direction are smaller than in the flat control; all transverse shifts are toward the defect. The frozen finest-graph deflection and conservation gates pass. These are finite-band centroid shifts, not arrival times of ideal null rays. At $N=262144$ the final fractions outside the certified bulk ball are .06264/.05470 (flat/defect wave) and .23263/.14220 (flat/defect hopping). Thus the hopping packet in particular samples a nonnegligible part of the irregular outer graph. The paired control retains the same outer support, but no claim of a boundary-independent quantitative eikonal limit is made.

The separate smooth ray with the same launch position and momentum has $\Delta x=-.09459393$, $\Delta y=-.07143767$ at $.85$; frequency is conserved to $4.8\times10^{-14}$. Its stronger deviation is not a fitted target for the packet, whose wavelength, envelope, lattice dispersion and finite support are not negligible. In fact spatial ray agreement is expected even between these *different* dynamical laws in their continuum principal-symbol approximation:

$$
E_{\mathrm{wave}}=\sqrt{a\,p^2},
\qquad E_{\mathrm{hop}}=\frac{a\,p^2}{2k}.
$$

The latter Hamiltonian is the square of the former divided by $2k$. Their Hamiltonian vector fields are proportional on each surface of conserved wave energy; on the nominal $E_{\mathrm{wave}}=k$ ray they have identical time parametrization. At a different momentum the proportionality changes. Thus even identical unparametrized rays for unlike probes would not certify a universal local clock or relativistic energy law.

## 4. Reciprocal geometry response under the same canonical energy

In the native and common-response branches do not freeze the availability field. Compare a common $\chi$ preparation with no matter to a unit-slope $u$ or $v$ load near the center, all momenta initially zero. The direct discrete equation following from the same smeared generator at $N=1$ gives the extra availability acceleration

$$
\Delta\ddot\chi_i
=-\frac{a'(\chi_i)}{4h^2}
\sum_{j\sim i}\left[(u_j-u_i)^2+(v_j-v_i)^2\right].
$$

The dependence of the $\chi$ field's own gradient coefficient, if common, is identical in the initial states and cancels in the load contrast. The calibrated local coefficient derivative from the two $\chi=\theta\pm10^{-5}$ preparations is $-.4330127018670$; the regression independently measures the derivative by actual cross-accelerations. For a unit gradient supported across both opposing links at the center,

$$
\Delta\ddot\chi=\frac{\sqrt3}{8}=.2165063509461,\qquad
\Delta\ddot a=a'(\theta)\Delta\ddot\chi=-\frac{3}{32}=-.09375.
$$

The second equality holds for the contrast at initially zero availability momentum. Hence the wave load locally lowers its own transport coefficient under one reciprocal energy law. This is a geometric response in the optical tensor's specified physical meaning, not evidence yet of a universal gravitational attraction for all stress components. A zero-gradient massive oscillator, for example, has no direct $\chi$-force here.

Propagate the full coupled Hamiltonian using 64 reversible velocity-Verlet steps over $t=h/20$ and measure $2(\chi_{\mathrm{loaded}}-\chi_{\mathrm{empty}})/t^2$. Both masses and all geometry parameters are unchanged.

| $N$ | $\chi$ stiffness | Massless gradient acceleration | Massive gradient acceleration | Maximum relative force error (these loads) |
|---:|---|---:|---:|---:|
| 4,096 | Native | .216603739 | .216601232 | .000450 |
| 4,096 | Common | .216593488 | .216590981 | .000403 |
| 32,768 | Native | .216524934 | .216524474 | .0000859 |
| 32,768 | Common | .216522047 | .216521587 | .0000725 |
| 262,144 | Native | .216511339 | .216511216 | .0000231 |
| 262,144 | Common | .216510522 | .216510398 | .0000193 |

At the finest size the measured extra $a$ accelerations lie between -.093758113 and -.093755543. All declared force and energy gates pass; maximum sampled relative energy drift in these full evolutions is $6.48\times10^{-9}$. The result tests a short-time acceleration under the common energy, not equilibrium or long-time stability of a localized gravity source. The $\chi$ background and localized load were independently prepared. The native and common branches are different generators with the same initial fields, never mixed within a run.

## 5. The algebra that distinguishes response from gravity

### 5.1 Exact lattice normal bracket and smooth limit

Write $W_{ij}=N_iM_j-N_jM_i$, $G_{N,iA}=h^{-3}\partial H[N]/\partial F_{iA}$, and $k_{eA}=(a_e,a_e,c_e)$. The direct canonical bracket used in the replay is

$$
C(N,M)=\{H[N],H[M]\}
=h^3\sum_{i,A} P_{iA}(M_i G_{N,iA}-N_i G_{M,iA}).
$$

It is evaluated on the full canonical fields, not on a matter-projected sector with the resource derivative discarded. Splitting into bonds gives the independent exact formula

$$
C(N,M)=h^3\sum_{e=(i,j)}\frac{W_{ij}}{2h^2}
\sum_A k_{eA}(F_{jA}-F_{iA})(P_{iA}+P_{jA})
+h^3\sum_{e=(i,j)}\frac{W_{ij}}{8h^2}
(a'_j P_{j\chi}-a'_i P_{i\chi})\!\sum_{A\in I} (F_{jA}-F_{iA})^2.
$$

Here $I=\{u,v\}$ in the native branch and $I=\{u,v,\chi\}$ in the common branch. All point-potential terms cancel. Direct force differentiation and this edge expression agree on random nonuniform field states and clock weights in the regression. For smooth fields and lapse profiles compactly supported in a complete interior, the second term is $O(h^2)$: $W_{ij}=O(h)$, the difference of $a'P_\chi$ is $O(h)$, and the squared field differences are $O(h^2)$. The leading term uses midpoint differences and converges to

$$
C(N,M)=\int d^3x\; w_i
\left[a(\chi)(P_u\partial_i u+P_v\partial_i v)
+c(\chi)P_\chi\partial_i\chi\right],
\qquad w_i=N\partial_i M-M\partial_i N .
$$

The smooth errors on these compact test classes vanish with resolution. The result has the following implication in the declared local canonical gradient class: defining $D[V]=\int P_A V^i\partial_i F_A$, all three probes can use the matter-inferred $B^{ij}=a\delta^{ij}$ in the normal bracket for arbitrary configurations **only if** $c=a$. Setting the matter momenta to zero tests precisely the remaining coefficient. This is a conditional coupling restriction from clock agreement; the resource-native positive stationary Hamiltonian does not obey it. The common-response control imposes the restriction as a law and checks that the necessary condition is sufficient for this one bracket in the smooth class. It is not supplied by merely sharing a relationship topology.

The canonical identity also has an operator version for a separate standard quantization of these fields: on a common smooth oscillator domain with $[\widehat F_{iA},\widehat P_{jB}]=i\hbar\delta_{ij}\delta_{AB}/h^3$, the exact commutator divided by $i\hbar$ is the above direct canonical expression with each product $P_{iA}(M_i G_{N,iA}-N_i G_{M,iA})$ replaced by its symmetrized product. This follows from $[V(F),P_i]=i\hbar h^{-3}\partial_i V$ and the quadratic kinetic term, not by assuming a small commutator. It does not establish this oscillator canonical algebra as a subalgebra of the original finite material-record system, a uniform operator-norm continuum bound, or a quantum geometry phase.

### 5.2 Measured normal bracket across three independent configurations

Use the response tensor from Sec. 3, not a tensor fitted to the bracket. The finite comparison uses centered $\nabla_h$ and $D_h[V]=h^3\sum P_A V^i\nabla_{h,i}F_A$. A diagnostic coefficient $\beta$ is the observed bracket divided by the independently inferred shift. The specified smearing pairs use $N=b(|x|^2/.46^2)$ and $M=Nq$ with respectively $q=x+.5y^2$, $q=y+.3z^2$, and $q=|x|^2$. On their compact momentum supports the fields are $u=x+.3y^2$, $v=1.1y+.2xz$, and the prepared $\chi$; in turn only the corresponding momentum is populated. The code sets its smooth cutoff and amplitude before evaluation. The held-out continuum derivatives and shift are also evaluated independently of the normal bracket. These comparisons use interior profiles, not arbitrary UV probes or generator equality on the full microscopic state algebra.

| $N$ | Branch | $\beta_u$ | $\beta_v$ | $\beta_\chi$ |
|---:|---|---:|---:|---:|
| 4,096 | Native | .98110983 | .97852995 | 1.98429275 |
| 4,096 | Common | .98110983 | .97852995 | 1.47138463 |
| 32,768 | Native | .99740053 | .99677757 | 1.48011126 |
| 32,768 | Common | .99740053 | .99677757 | 1.09118637 |
| 262,144 | Native | .99934048 | .99916862 | 1.39591829 |
| 262,144 | Common | .99934048 | .99916862 | 1.02470643 |

At the finest mesh the two matter readings agree with the unit-coefficient independently calibrated shift within .0660% and .0831%, respectively. The native resource violates it by 39.5918%; using the first matter reading as a fitted coefficient still misses the resource by 39.6578% of its reference shift. These are measured relative errors in the declared finite-difference target. The native bracket converges to its own continuum expression with $c=1$, whose coefficient differs from $a$; this discrepancy is not a mere finite-resolution shift that can be removed by refining the graph. The common branch passes all three finest-mesh .05 relative-error normal gates (resource residual .02470643). Clock smearing pairs with disjoint support separated by more than one edge have exactly zero bracket in both branches on all three graphs. The local law avoids the particular distant-clock pathology of the previously archived unrestricted edge switches.

### 5.3 An independent shear test rules out the scalar-availability cure

The normal bracket alone does not establish hypersurface-deformation closure. The mixed normal–spatial bracket must also agree. A true metric must transform under a common spatial relabeling, and so must its volume. On the grown diagnostic graph there remain fixed colored reference directions and a fixed reference integration density. In the smooth canonical class let

$$
h_{\mathrm{loc}}=\tfrac12\sum_A P_A^2+
\tfrac12\sum_A k_A(F)|\nabla F_A|^2+V(F),
\quad H[N]=\int N h_{\mathrm{loc}},\quad
D[V^i]=\int P_A V^i\partial_i F_A .
$$

Under this shift, $\delta F_A=V^i\partial_i F_A$ and $\delta P_A=\partial_i(V^iP_A)$. Differentiating the full energy with respect to the canonical transformation, including the scalar-field variation of every $k_A$, and integrating by parts gives the exact smooth identity

$$
\begin{split}
\mathcal A[N,V]&=\{H[N],D[V]\}+H[V^i\partial_iN]\\
&=\int d^3x\,N\left[
\left(\sum_A P_A^2-h_{\mathrm{loc}}\right)\partial_i V^i
+\sum_A k_A(F)\,\partial_i F_A\,\partial_j F_A\,\partial_i V^j
\right].
\end{split}
$$

This is the response to the fixed reference tensor and density, not a numerical difference between two estimates of $\beta$. For a divergence-free shear $V=y\,e_x$ on the support of $N$, take $u=x+y$, other matter zero, all momenta zero and the same availability defect. Subtract the no-$u$-load test (same $\chi,N,V$) to cancel the resource contribution. The smooth residual is **exactly** $\int N a>0$, irrespective of whether the resource itself has the common stiffness. The covariant shift target would give zero. Smooth compact cutoffs preserve this identity by setting the prescribed linear fields and shear on the entire lapse support.

Compute the actual finite canonical bracket with $D_h$ on the formed supports, and perform this background subtraction. The normalized results are:

| $N$ | Native $\mathcal A_{\mathrm{load-empty}}/\int Na$ | Common response $\mathcal A_{\mathrm{load-empty}}/\int Na$ |
|---:|---:|---:|
| 4,096 | 1.061869895 | 1.061869895 |
| 32,768 | 1.011290944 | 1.011290944 |
| 262,144 | 1.003003158 | 1.003003158 |

At the finest size, the nonzero subtracted residual is .009801137526 on the predeclared profile, and $\int Na$ is .009771791289. The ratio approaches **one, not zero**. Neither fitting $\beta$ in the normal bracket nor increasing the memory bank repairs this independent gate. The common-response normal bracket passes, yet its normal–shift gate fails.

This provides a necessary tensor-content restriction on the microscopic dictionary. A family $B^{ij}=a(\chi)\delta^{ij}$ with only scalar availability records and fixed color axes transforms by scalar advection under $D[V]$. A contravariant tensor must also have the two derivative-of-shift terms $-B^{ik}\partial_k V^j-B^{jk}\partial_k V^i$. A shear can change its off-diagonal components even where it is initially isotropic. Changing three scalar diagonal directional coefficients alone still cannot span arbitrary off-diagonal variations in a fixed chart. An independent response of the relative directions and volume, with a physical generator of that response, is needed for this full covariance test. Local cross-direction correlations could supply such data, but a freely assigned metric or coordinate-dependent constitutive tensor would simply move the missing premise. An exact unit coefficient in the normal-normal bracket is not a derivation of the full algebra or a claim of anomaly freedom.

## 6. Which relativistic structure the common-clock condition actually selects

### 6.1 Carrier dispersion law from agreement with the observed tensor

There is a constructive restriction beyond the specific acoustic extension. Consider a semiclassical positive-energy carrier in a fixed smooth patch of one organized history. Assume canonical local phase space $(x,p)$, an independently calibrated spatial shift on a scalar amplitude, with passive-shift symbol $D[V]=-V^ip_i$ as in the ring audit, no background drift, and leading local normal Hamiltonian $N(x)E(x,p)$ (the declared class excludes additional lapse-derivative couplings or independent internal generators). In the bracket of two such symbols the terms involving the spatial variation of $E$ cancel. With the canonical bracket $\{x^i,p_j\}=\delta^i_j$, the two Hamiltonian symbols give $-w_i E\,\partial E/\partial p_i$; this matches the negative shift symbol precisely when its coefficient agrees with the metric tensor. Requiring agreement for all locally accessible momenta with the matter-inferred symmetric positive tensor $B^{ij}$ gives

$$
E\,\frac{\partial E}{\partial p_i}=B^{ij}p_j,
\qquad
\boxed{E^2=m_{\mathrm{coord}}^2(x)+B^{ij}(x)p_i p_j}.
$$

Integrate the first equation in momentum at fixed physical patch. The additive integration constant is the squared coordinate rest energy. The positive branch is the local relativistic dispersion; the rest energy, lapse and field content are not determined by the condition. This derivation is independent of the particular form of a microscopic carrier's Hamiltonian beyond the stated symbol and full-momentum agreement hypothesis. It recovers a familiar mass shell conditionally, not a new empirically established law.

For native hopping with energy $E=a p^2/(2k)$ the coefficient relative to $B^{ij}=a\delta^{ij}$ is $a p^2/(2k^2)$. Even in the flat exterior where $a=1$, measurements at momentum magnitudes $k/2,k,2k$ give $1/8,1/2,2$. A common calibration multiplying the middle to one leaves $.25,1,4$. Equality of the nominal rays in Sec. 3 does not repair this. Supplying a standard rest-energy coupling restores a leading nonrelativistic comparison as previously demonstrated on the ring, but an exact all-momentum common clock requires the squared dispersion to be quadratic within this class. This is a link from the earlier clock principle to the actually formed transport tensor, and a restriction on what a matter completion would have to do.

### 6.2 Optical ambiguity and an independently accessible rest frequency

The two canonical wave equations at frozen availability have kinetic coefficient $W=1$ and gradient coefficient $K^{ij}=a\delta^{ij}$ in their action in the calibrated chart. If a minimally coupled scalar action with a metric spatial tensor $q_{ij}$ and base lapse $n_g$ is to reproduce the *full fixed physical field normalization* of the massless wave, its coefficients must satisfy

$$
W=\frac{\sqrt q}{n_g}=1,\qquad
K^{ij}=n_g\sqrt q\,q^{ij}=a\delta^{ij}.
$$

In three dimensions this fixes $n_g=a^{3/4}$ and $q_{ij}=a^{1/2}\delta_{ij}$ in that chart and mapping. Its optical tensor is indeed $q_{ij}/n_g^2=a^{-1}\delta_{ij}$. The base lapse times an additional smearing gives precisely the ambiguity in interpreting the normal bracket as the spatial tensor rather than its squared-lapse-weighted coefficient.

The massive physical wave also has the same $W,K$ but its local constant-gradient-zero coordinate rest frequency is one: the graph Laplacian annihilates a uniform scalar displacement at any defect. This is an exact independent homogeneous/zero-mode frequency control, and the sparse implementation's row sums are checked. For a unit-mass minimal scalar in the above mapped metric the local coordinate rest frequency in a homogeneous patch would be $n_g$. At the center $a=5/8$ this is $0.702926656488$, not one. One common minimal metric with fixed physical field normalization and the same constant rest mass does not fit both the canonical coefficients and the actual mass term. A different description with a position-dependent scalar density coupling or mass and a different lapse can reproduce the travel time and rest frequency, so the optical observations alone cannot choose it. For example lapse one, $q_{ij}=a^{-1}\delta_{ij}$ and an extra action multiplier $a^{3/2}$ yield the same scalar coefficients and rest term. These are alternative dictionaries, not derived spacetime.

### 6.3 Why reciprocal response still fails the gravitational constraint

A second exact obstruction is visible even without the mixed bracket. In both initial states of Sec. 4 the availability coordinate and its initial momentum are identical. Any metric slaved algebraically only to this scalar background has identical spatial geometry and extrinsic curvature initially (zero velocity of the background). But adding the gradient load changes the positive material energy. In GR the Hamiltonian constraint on a spacelike slice contains $R^{(3)}+K^2-K_{ij}K^{ij}=16\pi G\rho+2\Lambda$ in units $c=1$. The two freely admissible preparations here cannot both satisfy that equation for one $G\ne0$ if the same inferred metric, its momentum and other source terms are retained. To reproduce GR one needs physical compensating geometric degrees of freedom or a consistent microscopic constraint restricting the allowed joint preparations and readouts. Local force feedback after the load is not a substitute for that initial constraint. This is scoped to the declared map and energy interpretation; it is not a general impossibility theorem for relational gravity.

## 7. Result and next foundation-level requirement

| Registered gate | Result |
|---|---|
| Parent quantum growth checkpoints and additional stock sizes at the same step and buffer | PASS |
| Full-stock and retention gates through $N=16$ | PASS |
| Low-moment and parity bounds checked through all nonterminal shapes of stock eight | PASS; stronger analytic storage theorem |
| Formed bulk on all three declared trial-zero histories | PASS |
| Two matter impulse readings and finest optical curvature | PASS |
| Both packet deflections, finest size, with conserved evolution and matched no-defect controls | PASS, finite bandwidth and boundary limitations |
| Both gradient loads predict availability acceleration in the live canonical law | PASS |
| Distant disjoint normal clocks | PASS, exact zero for tested separation |
| Same normal-normal tensor for native matter and resource | **FAIL**, 39.59% resource mismatch at finest |
| Common-response control, normal-normal bracket | PASS at finest; coupling restriction is supplied |
| Common-response control, independent normal–shift bracket | **FAIL**, normalized residual 1.003; analytic nonzero continuum limit |
| Derive a common minimal metric including rest energy, stress and constraints from the original material records | Not obtained |

The direction of the physical explanation is improved. The parent developmental grammar produces finite spatial neighborhoods rather than requiring prepared positions. A physical availability coordinate can change the signal tensor, and the signal's gradient energy can drive that coordinate reciprocally. Common clock-order agreement can conditionally constrain matter's kinetic response and relativistic dispersion. Yet these are not equivalent to changing geometry itself in a way that all relational rulers can re-describe covariantly. The new proof and adverse shear comparison identify a concrete requirement for a microscopic theory: actual local cross-direction and volume records with a joint response sufficient to transform as a spatial tensor under internal relabelings, and with constraints accounting for their contribution to the total stress.

The dimension and fixed reference axes still enter through the parent grammar. No canonical quantum clock algebra or classical fields were derived from the discrete record transport. The low-entropy seed, stock access, finite storage and timing assumptions remain. There is no claim that two masses automatically imply equivalence-principle universality, that ray bending derives Einstein dynamics, or that a conventional acoustic medium is a differential prediction of GRUT. The two-channel scalar–Gauss–Bonnet forecast, previously audited continuum closure, and other negative results retain their standing. **B/C retained:** effective constructive progress with a sharper tensor/gauge target, not an empirical modification of GR.

## 8. Reproduction and comparison context

The familiar interpretation of acoustic responses by effective Lorentzian metrics, without Einstein dynamics, is exemplified by [Barcelo, Liberati, Sonego and Visser, Causal structure of acoustic spacetimes](https://arxiv.org/abs/gr-qc/0408022) and [Visser, acoustic horizons](https://arxiv.org/abs/gr-qc/9712010). The need to distinguish the matter symbol from the full set of canonical gravity constraints is also explicit in the parent [HKT analysis at fc0d745](https://github.com/ryangrvr/TestingGRUT/blob/fc0d74500bf36d2ea2e882880daa4bc6e7dde5f0/research/reality_framework/grut_internal_clock_closure_20261207/REPORT.md) and its [distant-bracket audit](https://github.com/ryangrvr/TestingGRUT/blob/566d2057bcbeaa1e9ca15565434ec0305c623cf4/research/reality_framework/grut_pivot_clock_audit_20261207/REPORT.md). The present conclusions concern the specified new law and conditions, not claims that the analogue or the mass shell relation are new fundamental physics.

Run on Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pytest 8.4.2. From this directory, which imports the unchanged parent replay implementations:

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
python scaling.py --output "$work/scaling_results.json"
python seam.py --output "$work/seam_results.json"
python -m pytest -q test_formed_seam.py
~~~

Compare the numerical arrays with [full quantum scaling results](scaling_results.json) and [formed graph response and adverse controls](seam_results.json). The large seam replay actually grows the 262,144-record labeled graph; no periodic or cubic array is substituted. Roundoff in the last digits can vary with sparse and numerical stacks. The exact symbolic restrictions and resource inequalities above do not depend on fitting the numerical results. New regression suite: 9 passed. Combined targeted suite (new seam, prior growth, reciprocal response, clock closure, pivot audit, spectral response, operational theory and scalar–Gauss–Bonnet): 73 passed. Broad repository replay with the same two legacy standalone scripts excluded and collection continued despite errors: 313 passed, 10 failed, 1 skipped and 2 collection errors; the failing/error test names are identical to the preceding head baseline. These are not hidden green results. This is an in-house reproduction and derivation; no external replication is claimed.
