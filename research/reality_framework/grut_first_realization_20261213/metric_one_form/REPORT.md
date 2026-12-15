# A common-metric link and plaquette wave test

A single supplied ruler metric determines the electric and magnetic edge/face weights on the grown graph. Its polarization transport turns in the same sense and by the same leading coefficient as the independent rulers. Its mixed response also resolves the held-out diagonal waves. Both recur in a strictly local compact Hamiltonian on the same links and plaquettes. The construction tests a constitutive extension of the native graph and compact flux variables. The metric and the cross-coupling weights are physical inputs to this test.

The replay uses the same 4,096-, 32,768- and 262,144-record supports, the same optical defect and the same central crossing plaquette as the scalar-marker comparison. The largest complex contains 767,318 edges, 748,529 actual formed faces and 243,354 full cubes. The incidence identities hold exactly. Boundary records remain in the complex. On that support 284 vertex, 565 edge and 281 face mass rows with no complete-cube contribution use the declared lower-dimensional diagonal fallback. The central loop and the plane-wave symbol readouts use the formed interior. [Frozen metric protocol](https://github.com/ryangrvr/TestingGRUT/tree/9896a843ade8452272287158878949709f393d3b/research/reality_framework/grut_first_realization_20261213/metric_one_form) · [Frozen compact follow-up](https://github.com/ryangrvr/TestingGRUT/tree/cff2e46dda38f65d694d78c448cf6b7eb462104b/research/reality_framework/grut_first_realization_20261213/metric_one_form)

## 1. One metric and an exact gauge complex

Use the ruler coframe $J^A{}_i$ and scalar optical response $a$. Set
$$
 q=a^{-1}J^T J,\qquad
 C_0=\sqrt{\det q},\quad
 C_1=\sqrt{\det q}\,q^{-1},\quad
 C_2=q/\sqrt{\det q}.
$$
The last weight uses dual area coordinates $(dy\wedge dz,dz\wedge dx,dx\wedge dy)$. The scalar coefficient is reconstructed from the independent massive and massless normal generators with the exterior homogeneous anchor. No polarization angle or diagonal split is used in that reconstruction. The electric and magnetic weights are matched to the metric, with no independent impedance function.

The lowest-order cubical form samples at a cube corner are the vertex value, the three incident oriented edge components and the three incident oriented face components. Their positive local quadratic forms, summed with one eighth of the cell weight per corner, give the mass matrices $M_0,M_1,M_2$. This is a lumped cubical cochain discretization. The distinct positive face area orientation is used consistently in all operators. The physical fields are dimensioned as average components, so the integer incidence matrices $D_\ell$ carry $1/h$ when used for derivatives $d_\ell$. On the actual formed support $D_1D_0=D_2D_1=0$. [Cubical differential form subcomplexes](https://arxiv.org/abs/1204.2595)

The linear gauge potential has electric term $\tfrac12\|\dot A-d_0\Phi\|_{M_1}^{2}$ and magnetic term $\tfrac12\|d_1A\|_{M_2}^{2}$. Their difference is invariant under $A\mapsto A+d_0\lambda$ and $\Phi\mapsto\Phi+\dot\lambda$. Varying $\Phi$ imposes $d_0^TM_1 E=0$. Curl dynamics preserves this constraint because $d_1d_0=0$. The Hodge completion acting on one-forms is
$$
 L=\delta_2d_1+d_0\delta_1,\quad
 \delta_2=M_1^{-1}d_1^TM_2,\quad
 \delta_1=M_0^{-1}d_0^TM_1.
$$
Its $d_0\delta_1$ part vanishes on a physical co-closed marker. Both the coexact markers and their curl accelerations are tested against the Gauss constraint on the formed complex. In the nonuniform sheared case at the finest support their respective relative defects are $4.42\times10^{-14}$ and $9.57\times10^{-17}$.

## 2. Extracting the connection from the wave operator

For the smooth Hodge Laplacian on one-forms the connection Laplacian carries the first derivative of a local orthonormal frame. Curvature multiplication has zero commutator with a coordinate. In particular the product rule gives
$$
 [L,x^r]\alpha=(L_0x^r)\alpha-2q^{rj}\nabla_j\alpha,\qquad
 [[L,x^r],x^s]\alpha=-2q^{rs}\alpha .
$$
Act on each orthonormal coframe column with constant coefficient. The scalar term drops out of the skew readout. If $\omega_j$ is the connection matrix in that frame, the measured skew is $-2q^{rj}\omega_j$. Contracting with $q_{jr}/2$ recovers the parallel transport generator $-\omega_j$. The double commutator reads the inverse metric through its scalar part independently of that skew. The discrete calculation applies these products to the actual wave matrix with affine envelopes at the edge centers, then reads the three components at the four vertices. It specifies no link rotation.

In the optical chart the recovered continuum target is $\sigma=-\tfrac12\log a$. Along a ruler direction a unit polarization turns with the skew proportional to $\nabla_\perp\sigma$ in the orthonormal frame. For geometrical optics under the gauge constraint this connection transports transverse polarization along rays. The central square test integrates the recovered local rotation around a prescribed path. This measures the connection identified by the operator. A freely propagated ray follows its own characteristic. [Polarization in Maxwell geometrical optics](https://arxiv.org/abs/1806.08617)

| Grown records | Recovered optical angle | Discrete ruler | Smooth ruler | Recovered sheared optical angle | Sheared ruler | Recovered $B^{xy}$ with optical defect |
|---:|---:|---:|---:|---:|---:|---:|
| 4,096 | 0.18759375 | 0.19424464 | 0.23483808 | 0.18553146 | 0.19475702 | -0.12017963 |
| 32,768 | 0.03972589 | 0.03959053 | 0.03829893 | 0.04064634 | 0.04049307 | -0.12398176 |
| 262,144 | 0.01008174 | 0.01006982 | 0.00995960 | 0.01029635 | 0.01028067 | -0.12473848 |

The flat control gives zero loop angle. The finest optical loop gives $+0.0100817442$ radians against the independently measured ruler angle $+0.0100698226$. The smooth value is $+0.0099595999$. This is the opposite sense from the earlier port-dipole marker. On the **same nonuniform sheared branch**, the combined loop gives $+0.0102963531$ radians and the central mixed coefficient is $-0.1247384822$. Its smooth ruler inputs give $+0.0101685082$ and $-0.125$, respectively. The finest within-5% gates pass. The coarsest optical angles have roughly 20% to 23% discretization error against the smooth ruler because the plaquette spans a significant part of the defect.

## 3. Polarization branches and the mixed-shear response

The independent frozen simple ruler shear is $X=x+sy$, $Y=y$, $Z=z$, with $s=0.2$ and $a_0=0.625$. The inverse metric is the same one used in the two form weights. At wave number 3 the optical-moment targets are $4.61250000$ and $6.86250000$ for the two opposite signed diagonal directions. The prepared scalar axial generator gave both probes $5.73454922$ at the finest resolution. The form replay reads the electric and magnetic symbol matrices from the assembled central edge rows, solves the physical polarization eigenvalues, and checks the longitudinal null and Gauss projection.

For this shear there is an analytic finite-grid check. Put $\kappa_i=2\sin(k_i h/2)/h$ and $c=\cos(k_xh/2)\cos(k_yh/2)$. In the interior the corner-coupled cross entries carry the factor $c$. With $k_z=0$ define
$$
 F=a_0\big[(1+s^2)\kappa_x^2+\kappa_y^2-2sc\,\kappa_x\kappa_y\big].
$$
The electric out-of-plane mode has squared frequency $F$. The in-plane transverse mode of the lumped Hodge action has squared frequency $F/[1+s^2(1-c^2)]$. The ordinary mixed corner-stencil term is recovered because $c\,\kappa_x\kappa_y=\sin(k_xh)\sin(k_yh)/h^2$. The two polarizations' small difference at finite spacing is determined by this mass/curl discretization and shrinks on refinement. The closed formula agrees with all twelve diagonal-direction transverse eigenvalues in the three meshes to $8.0\times10^{-14}$.

| Finest-support operator | Positive-sign diagonal, two transverse values | Negative-sign diagonal, two transverse values |
|---|---:|---:|
| Lumped Hodge action | 4.61129356, 4.61186213 | 6.85639093, 6.85723631 |
| Local compact harmonic law | 4.61186213, 4.61186213 | 6.85723631, 6.85723631 |
| Smooth ruler | 4.61250000, 4.61250000 | 6.86250000, 6.86250000 |

The shear changes the off-diagonal form weights while keeping the gradient and curl incidence fixed. No physical diagonal bond is added. As a separate finite variation, use the same moving coframe to feed the mixed scalar energy into the archived loaded normal–shift protocol. The energy variant is matched to the archived scalar energy at the calibration coframe. It inserts the volume-corner sum of the difference of the full $q^{-1}$ and the reference diagonal tensor with the prepared coordinate-density convention. Its finite derivative contributes $-1.000000000002$ in the original normalization, leaving $0.003003158427$ from $1.003003158429$.

The one-form itself has a magnetic normal–shift check at zero electric momentum. On the loaded patch use $A_z=x+y$ and $\xi^x=y$. The dual-area magnetic components are $(1,-1,0)$ and their first variation is $(1,0,0)$. The carried coframe sends the varied components back to $(1,-1,0)$ through $J$ in the energy contraction. This cancels the shear variation and leaves the scalar advection paired with the lapse variation. In the actual finite replay the normalized residual is $1.000000000000$ with fixed coframe and magnitude $1.19\times10^{-12}$ with the carried coframe. These are matter-generator shift checks for the declared loads and supplied ruler motion. The joint dynamics and full constraint algebra of the metric and clocks are further physical requirements. [Original transverse marker and shear control](../native_marker/REPORT.md)

## 4. A local compact implementation on the same support

The Hodge action has sparse mass matrices. Its electric kinetic operator in canonical momentum variables involves the inverse electric mass. A complementary compact Hamiltonian avoids that spatial inverse in its actual dynamics. Let $W$ be the diagonal edge coverage weight and let $M_{e}[C_2]$ mean the same corner sampling of $C_2$ on edge slots. Use
$$
 K_E=W^{-1}M_e[C_2]W^{-1},\quad
 \Theta=D_1\vartheta,\quad
 H=\tfrac12 P^TK_EP+\frac{V(\Theta)}{h^2},
$$
where each $\vartheta_e$ is an angle. The magnetic potential is
$$
 V(\Theta)=\tfrac12\sin(\Theta)^T M_2 \sin(\Theta)
          +\tfrac12\sum_p (M_2)_{pp}(1-\cos\Theta_p)^2 .
$$
Both energies are nonnegative, the plaquette law is periodic, and the Hessian of $V$ at zero is $M_2$. Each electric off-diagonal pair shares a vertex and each magnetic off-diagonal pair shares an edge. The lattice gradient symmetry is exact. Electric momentum updates always lie in the image of $D_1^T$, so $D_0^TP$ is conserved. The canonical continuum limit has the same metric weights. The compact follow-up applies the inverse of $K_E$ only when inferring the gauge-completed connection, while time evolution uses sparse $K_E$ directly.

In the uniform bulk the electric and magnetic symbol matrices of this compact implementation have the same corner factors. On the local Fourier block put $K=K_E(k)=M_2(k)$ and write the curl as $i[\boldsymbol\kappa]_\times$. The sandwich $K^{1/2}[\boldsymbol\kappa]_\times K^{1/2}$ is itself a cross-product matrix. Its square has a twofold transverse eigenvalue. The compact branch therefore gives the two identical values in each diagonal column of the table, within the numerical eigensolver precision.

On the actual nonuniform sheared support the local compact operator gives a loop angle $+0.0102977139$ and mixed coefficient $-0.1246123542$. Its shear splitting uses the same plaquettes and the same ruler field. The classical compact evolution starts at maximum plaquette angle $0.3$ with a divergence-free electric kick. The measured normalized Gauss defect stays below $2.0\times10^{-15}$. Halving the step lowers the maximum relative energy error from $1.67054\times10^{-3}$ to $4.17609\times10^{-4}$. All compact gates pass. This evolution tests the nonlinear periodic law with real classical fields. Its quadratic approximation supplies the wave calculations.

For held CP-12 edges in the neutral pure-gauge comparison, the signed through-edge electric number and its conjugate compact angle already provide the kinematics for this construction. Adjacent plaquette products can realize the magnetic cross term. In operator notation the needed $\sin\Theta_p\sin\Theta_q$ is half the difference between the cosine of the difference and the cosine of the sum of the two Wilson phases. Electric cross terms pair the fluxes meeting at a corner. The compact extension specifies the required coefficients. Deriving $K_E$, the mixed plaquette coefficients and the ruler coframe $J$ from the pinned microscopic hopping and electric terms is the open B/C requirement.

## Reproduce

Use Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The two operators reproduce their respective results byte for byte. The replay initially needed Python scalars for the sparse nonzero counts and gate flags at JSON export. The frozen numerical methods and gates stayed the same.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B metric_one_form.py --output replayed.json
cmp results.json replayed.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B compact_wave.py --output compact_replayed.json
cmp compact_results.json compact_replayed.json
```

[Hodge replay](metric_one_form.py) · [Main results](results.json) · [Compact replay](compact_wave.py) · [Compact results](compact_results.json)
