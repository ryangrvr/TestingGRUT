# Spacetime from agreement between internal clocks

7 December 2026 · TestingGRUT PR #35 · Foundational verdict B/C

The previous shared-response construction supplied a spacetime kinetic term or the covariant Einstein action. This comparison begins with dynamics of spatial configurations and asks whether two ways to use internal clocks can describe the same physical history. It derives the Lorentzian Einstein–matter law in a local canonical class, gives a coupled counterexample to a stronger claim of unique matter propagation, and identifies an obstruction to obtaining exact continuous relabeling on a finite quantum record system.

The working claim is that shared time and space, if they arise, must be reconstructed from the consistency of local changes of clock. For a realized continuum phase, the commutator of two such changes gives the physical conversion between a relative clock displacement and a spatial relabeling. This makes the conversion a quantity to derive in the microscopic theory.

## What two clock descriptions must agree on

Take internal spatial records that can be described in local charts and can change. The candidate canonical variables are a positive symmetric tensor $q_{ij}$, its momentum density $p^{ij}$, and scalar records $\phi^A$ with momenta $\pi_A$. There is no fixed metric or external physical time. The canonical bracket, local charts of dimension $d\ge 2$, a smooth spatial description, dynamical tensor field and spatial relabeling are premises. Local evolution is represented with an arbitrary normal displacement $N(x)$ and vector relabeling $v^i(x)$. The parameter used to compose operations has no physical significance by itself. Compare smooth fields on a compact region without boundary or with smearing supported away from the boundary.

Two choices of local clock update for one history must agree after comparing the same physical records. Use the following precise, strong version as a proposed continuum condition. The difference between the two orders of infinitesimal normal updates is a spatial relabeling. It is the same relabeling for every field, and its vector is determined by the configurations and the local clock smearings. Require the Poisson identity before imposing constraints,

$$
\{H[N],H[M]\}=D[\mathcal B^{ij}(N\partial_jM-M\partial_jN)] .
$$

$D[v]$ moves all the spatial labels together. $\mathcal B^{ij}$ is allowed to depend locally on undifferentiated canonical variables and is unknown. This is an assumption about the composition of gauge descriptions, rather than an instruction to perform different physical interventions and equate their signals. The right side is possible because the endpoints of two local normal displacements can have different spatial coordinates. A freely chosen local clock cannot change an invariant outcome after the compensating relabeling. The identity asserts an off-shell closure and excludes extra temporal or spatial constraints in this comparison. Terms quadratic in the first gradients of the smearing or higher smearing derivatives in the shift are outside it.

In particular, with $w_j=N\partial_jM-M\partial_jN$, the bracket acts on a scalar as $\mathcal B^{ij}w_j\partial_i\phi^A$ on the constraint surface. Ordered paths with opposite clock choices distinguish the sign of this scalar variation. A set of independent scalar rulers and independent $w$ profiles can infer the map $\mathcal B$ up to the same coordinate and clock calibrations. The rank is the number of resolved spatial directions in this phase. The assumption of such records and relabelings at large scales is exactly what a microscopic GRUT law must earn.

For the kinematic reconstruction, use one constant clock smearing and one scalar ruler profile $f$. Freeze its values as the second smearing at the comparison configuration. Reading the displacement of another ruler $g$ then gives the local bilinear form $\Gamma(f,g)=\mathcal B^{ij}\partial_i f\,\partial_j g$. Test its product rule, symmetry, positivity and rank on independently calibrated records. In local coordinates built from $d$ independent rulers the matrix of these displacements supplies the inverse spatial metric, up to the fixed clock normalization. This reconstruction needs a smooth, nondegenerate record class. Neither the existence of this class nor its dimension follows from merely having two perspectives.

## Local closure selects an Einstein generator

Within the leading local class, take a gravitational kinetic term quadratic and ultralocal in momenta, allow arbitrary trace coefficient $w$, and keep spatial curvature through two derivatives. Interchanging the two named scalar sectors is allowed. Their initial kinetic and gradient matrices need only be separately positive. Write

$$
\begin{aligned}
\mathcal H_g&=\frac{a}{\sqrt q}(p^{ij}p_{ij}-w p^2)-b\sqrt q(R[q]-2\Lambda),\\
\mathcal H_m&=\frac{\pi^{\mathsf T}K(\phi)\pi}{2\sqrt q}
+\frac{\sqrt q}{2}q^{ij}\partial_i\phi^{\mathsf T}A(\phi)\partial_j\phi+\sqrt q V(\phi),\\
\mathcal D_i&=-2q_{ij}\nabla_kp^{jk}+\pi_A\partial_i\phi^A .
\end{aligned}
$$

Here $p=q_{ij}p^{ij}$, $a>0$, and $K,A$ are symmetric positive matrices in the physical field basis. The positivity of $a$ is the physical tensor kinetic sign in dimensions with local tensor modes. The coefficient $b$ can have either sign before closure. This ansatz uses one spatial tensor to contract spatial indices and leaves the propagation coefficient of each independent mode free. A gravity time–space metric, curvature action in spacetime, prescribed hypersurface structure function and equality of matter and tensor speeds have yet to be established.

Only terms with a derivative on $N$ or $M$ survive antisymmetrization. In particular, varying the spatial curvature with respect to $q_{ij}$ gives a lapse-Hessian term $b\sqrt q(-\nabla^i\nabla^j N+q^{ij}\nabla^2 N)$. Its contraction with $2a(p_{ij}-wq_{ij}p)/\sqrt q$ and integration by parts give

$$
\begin{aligned}
\{H_g[N],H_g[M]\}
&=ab\,D_g[q^{ij}w_j]
 +2ab[1-(d-1)w]\int d^dx\, w_j q^{ij}\nabla_i p,\\
\{H_m[N],H_m[M]\}
&=\int d^dx\, w_i q^{ij}\pi^{\mathsf T}KA\,\partial_j\phi .
\end{aligned}
$$

Mixed terms cancel because the relevant variation of the matter Hamiltonian with respect to $q$ is local in the lapse and there is no $p$ in $\mathcal H_m$. The density weights in the bracket are those in $\mathcal D_i$. The brackets with $D$ implement ordinary spatial covariance.

The trace-gradient term is independent of the divergence in $\mathcal D_i$. A flat-patch example has only $p^{22}$ varying in $x^1$, so its divergence vanishes and the trace still varies. The normalized torus witness uses $p^{22}=\sin x^1$, $N=1$, $M=\sin x^1$. The ordinary shift gives zero and the actual gravity bracket gives $ab[1-(d-1)w]$. The witness can be implemented by differences of positive lapse smearings by linearity.

The local coefficients in the bracket identity can be compared pointwise. One can take $M=Nf$ with $f$ of constant gradient on the support of $N$, so the test vector is $N^2\partial_j f$. Set the matter gradients to zero and vary the divergence and trace-gradient jets independently while holding the undifferentiated fields fixed. If $ab\ne 0$, the identity first requires $w=1/(d-1)$ and then $\mathcal B^{ij}=ab\,q^{ij}$. Vary the scalar gradients and momenta independently. The matter bracket then requires $KA=ab\,I$. If $ab=0$, independent gravity divergence jets require $\mathcal B=0$, which contradicts the positive propagating clocks. Since $KA$ is similar to the positive matrix $K^{1/2}AK^{1/2}$, the surviving branch has $ab>0$. The incompatible sign and ultralocal choices are excluded by propagation and positivity within this class.

Let $c_*=\sqrt{ab}$ and set $N_{\mathrm{phys}}=c_*N$. The normal-update bracket now has structure function $q^{ij}$. With the reconstructed line element

$$
ds^2=-N_{\mathrm{phys}}^2 d\lambda^2
+q_{ij}(dx^i+v^i d\lambda)(dx^j+v^j d\lambda),
$$

the Legendre transform of the selected Hamiltonian is the Einstein action with $16\pi G=a/c_*$ and scalar field-space metric $A/c_*=c_*K^{-1}$. The trace term gives the extrinsic kinetic combination $K_{ij}K^{ij}-K^2$ of that metric. The scalar potential has normalization $V/c_*$. Thus one Einstein geometry and the signal speed of the two-derivative quadratic clock fields follow from the proposed local closure plus positive propagation within the declared class. The result is in the family of canonical rigidity and constraint-propagation results. The clock comparison and independent finite-observer tests here specify the physical use of that recovery. [Barbour, Foster and Ó Murchadha, *Relativity without relativity*](https://arxiv.org/abs/gr-qc/0012089) · [Gomes and Shyam, *Extending the rigidity of general relativity*](https://arxiv.org/abs/1608.08236)

The off-diagonal kinetic term is not fixed. In a physical source basis, $K_{11}=K_{22}=1$, $K_{12}=2/5$ and $A=K^{-1}$ give two unit speeds and exact closure at $ab=1$. If the same kinetic matrix is given $A=I$, the speeds squared are $3/5$ and $7/5$ and the common clock bracket fails. The fixing of $KA$ does not pick a physical curvature vertex or scalar doublet ratio. $G$, $\Lambda$, the matter content and the dimension $d$ also remain free in the rank and closure calculations.

## Two compatible laws with identical gravity and different signals

The common slicing algebra need not determine the propagation of interacting clocks beyond the quadratic class. For any first-derivative matter action $P(X_\theta,X_\chi,Y,\theta,\chi)$ of two scalar fields minimally coupled to the same Einstein metric, let

$$
X_\theta=-\tfrac12 g^{\mu\nu}\partial_\mu\theta\partial_\nu\theta,\qquad
X_\chi=-\tfrac12 g^{\mu\nu}\partial_\mu\chi\partial_\nu\chi,\qquad
Y=-g^{\mu\nu}\partial_\mu\theta\partial_\nu\chi.
$$

The lapse-normal velocities $u^A$ give $\pi_A=\sqrt q\,C_{AB}u^B$, where $C$ is the symmetric matrix with diagonal $P_{X_\theta},P_{X_\chi}$ and cross entry $P_Y$. On a regular Legendre branch,

$$
\frac{\partial\mathcal H_m}{\partial\pi_A}
\frac{\partial\mathcal H_m}{\partial(\partial_i\phi^A)}
=u^A\sqrt q\,q^{ij}C_{AB}\partial_j\phi^B
=q^{ij}\pi_B\partial_j\phi^B .
$$

The scalar bracket therefore keeps the same structure function even with nonlinear kinetics. First-derivative scalar sound cones can differ from the metric cone. Testing both polarizations on independently tilted clocks adds information. [Garriga and Mukhanov, *Perturbations in k-inflation*](https://arxiv.org/abs/hep-th/9904176) · [TestingGRUT F3 principal-symbol result](https://github.com/ryangrvr/TestingGRUT/blob/54ef3edfc186dcaa86307e3b91fd59220e302a0d/research/reality_framework/grut_f3_coupled_consistency_20261126/CONE_OBSTRUCTION.md)

The following comparison gives F3 an exact coupled history and a receiver arrival time. In four spacetime dimensions, use $8\pi G=1$, a reference time $t_0=1$ and the indicated dimensionless field units. Define

$$
P_0=X_\theta+X_\chi-V(\theta),\qquad
P_1=P_0+\eta (X_\theta X_\chi-Y^2/4)^2Y^2 .
$$

The fields that mark the two clocks can be $\phi_{A,B}=(\theta\pm\chi)/\sqrt{2}$, with $\chi\mapsto-\chi$ implementing their interchange. The added operator has zero value and zero quadratic variation on all collinear derivative backgrounds. The Gram determinant $\mathfrak D=X_\theta X_\chi-Y^2/4$ is zero there and its first variation is zero, including metric variations. Thus even two rolling collinear clocks miss this operator at both the background and linear levels.

For $0<r<1$, both whole sets of Einstein and matter equations admit

$$
\begin{aligned}
ds^2&=-dt^2+t^2dx^2+t^{2r}(dy^2+dz^2),\\
\theta&=\sqrt{2r}\ln t,\qquad \chi=\sqrt{2r(1-r)}\,x,\\
V(\theta)&=2r^2 e^{-2\theta/\sqrt{2r}} .
\end{aligned}
$$

The solution is local or on a flat spatial torus with a compact winding $\chi$. The scalar gradients are orthogonal, $Y=0$, for the entire history. The added term and its first derivatives vanish along it, so its stress and field-equation contributions vanish identically. For $P_0$ the trace-reversed Einstein equation is $R_{\mu\nu}=\partial_\mu\theta\partial_\nu\theta+\partial_\mu\chi\partial_\nu\chi+Vg_{\mu\nu}$. Its mixed Ricci diagonal times $t^2$ is $(2r(r-1),2r,2r^2,2r^2)$, and direct substitution also solves both scalar equations. Although $\chi$ itself has a spacelike gradient, $\phi_A$ and $\phi_B$ both have timelike gradients with squared norm $-r^2/t^2$.

At one point of the matched history, let $u=\dot\theta$, $s=\partial_{\hat x}\chi$ be the orthonormal-frame gradients and put $\beta=2\eta\mathfrak D^2$. The difference in the quadratic principal Lagrangians is $\frac12\beta(u\,\partial_t\delta\chi-s\,\partial_{\hat x}\delta\theta)^2$. The scalar symbol is a rank-one deformation of $(\omega^2-|\mathbf k|^2)I$. The two mode conditions are

$$
\omega^2=|\mathbf k|^2,\qquad
(1+\beta u^2)\omega^2=|\mathbf k|^2-\beta s^2 k_{\hat x}^2.
$$

The metric tensor principal waves are unchanged. The coupled principal comparison is valid since the matter stress contains first derivatives and the scalar connection terms contain first derivatives of the metric. For $r=1/2$, $\eta=8$ and $t\ge 1$, the time matrices are positive and the spatial gradient term is positive because $\beta s^2=1/(8t^{10})<1$. Both modes admit the same local Cauchy slices, with real characteristic frequencies. At $t=1$ the modified squared speed is $4/5$ transversely and $7/10$ along the winding. For a scalar characteristic ray in that branch emitted at $t=1$ and detected at comoving $x=\ln 2$, the coordinate speed along the winding is

$$
\frac{dx}{dt}=\frac{1}{t}
\sqrt{\frac{1-1/(8t^{10})}{1+1/(4t^{10})}} .
$$

A light ray and the canonical scalar reach the receiver at proper time $2$. This polarization arrives at $2.035204279146395$ in the eikonal limit. This is a receiver clock reading on the same exact coupled geometry, not a gauge-dependent comparison of one arbitrarily chosen coordinate time. It checks a fixed illustrative pair of laws and requires physical probes that can emit and collect the two polarizations. An extension into the early interval $t^{10}<1/8$ has a gradient instability, so the illustration's healthy regime starts after that boundary. No empirical detection or ultraviolet control is assigned to this example.

## Can a finite quantum record system implement the premise?

There is an obstruction even before seeking specific gravitational dynamics. On $n$ sharp commuting records with pointwise product, an infinitesimal reversible relabeling must be a derivation. If $e_j$ is a single-record indicator, $D(e_j^2)=2e_jD(e_j)$ implies $D(e_j)=0$ and hence $D=0$. For a real linear candidate with $D1=0$, choose a sign-valued record $f$ that achieves the induced sup norm of $D$. Then $f^2=1$ and

$$
\|D(f^2)-2fDf\|_\infty=2\|D\|_{\infty\to\infty}.
$$

Uniform relative accuracy across all sharp records cannot be recovered by increasing $n$. For smooth restricted records the centered difference $D_h$ satisfies

$$
\|D_h(fg)-(D_hf)g-fD_hg\|_\infty
\leq \frac{h^2}{2}\big(\|f'\|_\infty\|g''\|_\infty+\|f''\|_\infty\|g'\|_\infty\big).
$$

This follows by subtracting the forward and backward product increments. The replay also evaluates a finite canonical scalar bracket and its proposed relabeling on a periodic row. Its smooth bracket-density defect falls as $h^2$ while the sharp normalized defect stays at two. This is a controlled coarse limit, with its lattice and smoothness supplied. Related product-rule obstructions are known from lattice symmetry. [Kato, Sakamoto and So, lattice Leibniz-rule analyses](https://arxiv.org/abs/1212.1533)

The finite quantum obstruction also applies to a noncommuting algebra if continuous spatial relabelings on a circle must act unitarily and nontrivially on the whole observable algebra. Already the global subalgebra of local periodic shifts has generators $L_0=L_0^\dagger$ and $B=L_1$, $B^\dagger=L_{-1}$, in units where

$$
[L_0,B]=-B,\qquad [B,B^\dagger]=2L_0.
$$

These are the first Fourier modes of the vector-field bracket. Scalar central terms act trivially on the records and can be removed from the finite generators using their traces. In finite dimension trace cyclicity gives

$$
2\operatorname{Tr}L_0^2=\operatorname{Tr}(L_0[B,B^\dagger])
=\operatorname{Tr}([L_0,B]B^\dagger)=-\operatorname{Tr}BB^\dagger .
$$

Both generators must vanish. This is a statement about implementing a noncompact relabeling on the full finite quantum algebra. Gauge constraints acting trivially on physical observables are outside it. The same proof for traceless representatives and defects $E=[L_0,B]+B$, $F=[B,B^\dagger]-2L_0$ yields

$$
2\|L_0\|_2^2+\|B\|_2^2
\leq \|E\|_2\|B\|_2+\|F\|_2\|L_0\|_2 .
$$

The norm is Hilbert–Schmidt, with the same trace convention in every term. Uniformly small relative defects in this global norm cannot support nontrivial generators even at large finite size. The physical record access and state class matter.

There is a controlled way a finite system can pass a restricted comparison. Take states $|n\rangle$, $n=0,\ldots,L-1$, with $L_0|n\rangle=(n+1/2)|n\rangle$ and $B|n\rangle=n|n-1\rangle$. The exact defect in $[B,B^\dagger]-2L_0$ is $-L^2|L-1\rangle\langle L-1|$. Low-level matrix elements can obey the algebra while the top level fails. Under the unitary generated by $(B^\dagger-B)/2$ for operation parameter $\tau$ starting at $|0\rangle$, the infinite ladder has amplitudes $c_n=\operatorname{sech}(\tau/2)\tanh^n(\tau/2)$, verified by substitution into the first-order recurrence. If $z=\tanh(|\tau|/2)$, the missing probability above the cutoff is $z^{2L}$. The sole missing term in the projected evolution is $(L/2)c_L$ at the top, so the norm error of the finite state with respect to the infinite state is at most $(1+L|\tau|/2)z^L$. The finite matrix replay verifies this bound for the declared operation. This reconstructs just one subalgebra under restricted access and a finite preparation. It demonstrates why large operator error on an unvisited sector can coexist with usable observer agreement. The ladder structure is supplied to the check. [Positive discrete series and coherent-state construction](https://arxiv.org/abs/2012.02993)

## What this determines

| Requirement | Result |
|---|---|
| Recover a gravitational law without inserting the spacetime Einstein action | Pass within the stated local canonical class. Positive independently propagating clocks and common relabeling select the Lorentzian Einstein generator. |
| Obtain the clock fields' kinetic orthogonality from the comparison | Fail. The product $KA$ is fixed and admissible nonzero mixing remains. |
| Determine all matter cones from agreement of local clocks | Fail. A positive nonlinear control has the same full expanding background and constraint algebra, plus a resolvable conditional signal delay. |
| Exact, nontrivial relabeling on the full finite record algebra | Fail for the stated commuting or continuous unitary implementations. |
| Controlled relabeling on an accessible class | Pass for smooth finite differences and the restricted quantum subalgebra. Their geometry or generator is supplied. |
| Derive the observed dimension, matter content, couplings and clock algebra from an autonomous microscopic law | Open. Foundational verdict B/C. |

The result identifies a concrete change to the GRUT program. A microscopic theory must produce an observable class on which independent local clock changes yield the same nonzero $\mathcal B^{ij}$ for propagation and stress, with controlled errors and access. A falsifying comparison can estimate $\mathcal B$ from one set of calibrated rulers and then test its prediction on held-out moving records and stress loads. Quantify the closure residual uniformly on the declared accessible states and effects as the resolution and size change. Zero $\mathcal B$ is a null result. A field-dependent discrepancy persisting in this limit rejects common closure. Once closure has passed, clock propagation must still be tested with independent gradients, because the same spacetime and gauge structure permit inequivalent physical histories. Choosing the Einstein action, a background cone, or a specially prepared ladder leaves the microscopic origin open.

## Replay

From the repository root, with Python 3.12, NumPy 2.3.5, SymPy 1.14.0 and SciPy 1.17.0,

```sh
python research/reality_framework/grut_internal_clock_closure_20261207/clock_closure.py \
  --output research/reality_framework/grut_internal_clock_closure_20261207/results.json
python -m unittest discover -s research/reality_framework/grut_internal_clock_closure_20261207 -v
```

The replay computes the lapse-Hessian witness, the kinetic-mixing control, the general nonlinear matter bracket, the coupled Ricci and scalar residuals, the characteristic symbol, the ray travel time and the two finite-record checks. [Exact and numerical outputs](results.json)
