# Native charge transport, spatial markers and the ruler shear test

The native CP-12 leg law determines a dressed charge transfer and a relative compact phase. The bare grown graph carries its port dipoles with identity orientation. Giving those dipoles the strongest available scalar response, the archived availability-weighted wave law, makes them turn with a measurable orientation. The turn disagrees with the optical rulers and the same axial coupling fails the independent shear comparison.

CP-12 and the grown-support wave model are tested in their own declared regimes. The optical scalar weighting was supplied in the earlier formed-support work. The marker uses existing scalar modes in that model. It uses the existing scalar amplitudes at neighboring ports. A rotation is extracted from the measured short-time transfer after accounting for its gains. [Frozen protocol and replay source](https://github.com/ryangrvr/TestingGRUT/tree/0e780b2f07a9d149f6a2e46d7d49b0300a65ff60/research/reality_framework/grut_first_realization_20261213/native_marker)

## 1. What transports on a CP-12 link

Let $e=(i,j)$ be an active held edge with endpoint sign factors $t_{ie}$ and $t_{je}$, of opposite sign. Write $c_e$ for its internal spinless matter mode and $U_{ie}$ for the unit increase of electric flux on leg $ie$. The leg terms include
$$
 t_{ie}\,c_i^\dagger c_e U_{ie}+\mathrm{h.c.}
 \quad\text{and}\quad
 t_{je}\,c_j^\dagger c_e U_{je}+\mathrm{h.c.}
$$
Project $H^2$ onto transfer of a charge $i\to j$ with the other occupations fixed. The two operator products have factors $1-n_e$ and $-n_e$. For empty $e$ the source enters first. For filled $e$ the bond fermion hops to the receiver first and opens a vacancy, and the fermionic product carries the opposite sign. Their sum gives exactly
$$
 T_{j\leftarrow i}^{(2)}
 =t_{ie}t_{je}\,c_j^\dagger(1-2n_e)c_i U_{je}U_{ie}^\dagger .
$$
The leading propagator block is $-t^2T^{(2)}/2$. Its two leg shifts preserve Gauss law and keep their sum fixed. Under endpoint gauge phases the rotor product and the charge bilinear acquire inverse factors, so the hop is gauge invariant. One link has a single matter amplitude and a compact phase factor, with no geometrical orientation variable of its own. To compare an open-path phase a relative preparation or a second path is needed. [Pinned CP-12 source](https://github.com/ryangrvr/TestingGRUT/blob/7be83fc1f3d6a5799f11a587d3df5abc023dda4f/research/constructive_physics/attempt12/model.py)

The replay checked every eligible directed two-hop charge transfer in the held cells at the two regulator values. On the square with pendant it checked 2,370 coefficients at cutoff 2 and 5,170 at cutoff 4. Each matched exactly. The isolated edge has three physical states. If $d$ is the vertex-level energy and $c$ the intermediate edge energy, the dark state stays at $d$. The bright block has off-diagonal coupling $\sqrt{2}\,t_{\rm hop}$ and frequency $\sqrt{(d-c)^2/4+2t_{\rm hop}^2}$. At time one the measured charge arrival probability is $0.13704054$. The exact complex transfer from that block agrees with the full three-level matrix to $1.8\times10^{-16}$.

On the square with pendant, put the compensating hole on the pendant and keep the square bond modes occupied initially. An opposite-vertex transition takes four native leg hops. Each path contributes five allowable hop orderings. The occupation precedence on a path is that its first bond must vacate into the intermediate site, and its second bond must vacate into the receiver, before the intermediate site can enter the second bond. The first bond must also vacate before the source can enter it. The five orderings carry the same fermion sign. With unit hopping the projected $H^4$ coefficient is five times the sum of the two dressed path shifts $T_P,T_Q$. The relative operator $T_Q^\dagger T_P$ is the inverse oriented Wilson shift in the archival sign convention.

For the preparations $(|E\rangle+e^{\pm i\pi/3}W|E\rangle)/\sqrt2$, the actual projected path overlap is $1/4\pm i\sqrt3/4$. The leading charge arrival is the same in both, with probability coefficient $0.1085069444\,t^8$. The relative phase quadrature changes sign. The full native $H^4$ check agrees with the two-path formula within $9\times10^{-16}$, at both regulator values. The two source states are complex conjugates in the real electric basis. Any real symmetric instantaneous operator has equal expectation in them. A compact phase marker thus has a native physical role and is independently variable at fixed real static readouts. A physical identification of that phase with spatial frame transport would require an additional coupling or constraint.

## 2. A spatial marker from the actual port excitations

Let $r$ denote the direction of a held axial link $v\to w=v+h e_r$. At an interior vertex $v$ use the equal-norm antisymmetric dipole
$$
 d_b(v)=\big(|v+h e_b\rangle-|v-h e_b\rangle\big)/\sqrt2
$$
for a component of a marker. These are scalar excitations on the existing ports. Reading two such dipoles perpendicular to the link gives the transverse channels. Reading the third detects turning into the longitudinal channel and lets a common marker be compared around corners.

For the frozen wave equation $\ddot u=-L_a u$, write the transfer matrix between these port bases as
$$
 M_{ba}(w,v)=-h^2\,d_b(w)^T L_a d_a(v).
$$
It is the leading nonzero readout of a released displacement at zero initial velocity, with the factor $t^2/(2h^2)$ stripped off. The supports of neighboring stars are disjoint by lattice parity. Off-diagonal scalar edge accelerations give all of this block. In particular, a transverse diagonal is the mean of the two parallel bond coefficients. The longitudinal diagonal includes a negative central-bond contribution and equals half the homogeneous transverse gain. Unlike spatial components mix only through the unequal adjacent port weights. For $b\ne r$ these entries are exactly
$$
 M_{b r}=\tfrac12[a_{w,w+h e_b}-a_{w,w-h e_b}],\qquad
 M_{r b}=-\tfrac12[a_{v,v+h e_b}-a_{v,v-h e_b}].
$$
All remaining off-diagonal transverse entries vanish. The unit bare link has $M=\mathrm{diag}(1/2,1,1)$ in aligned port order and carries the transverse orientation with no rotation.

With the archive's averages $a_{vw}=(a_v+a_w)/2$, put the smooth coefficients at the midpoint. The full matrix has a positive symmetric leading gain and a first-order skew part,
$$
 M=a(I-\tfrac12 e_r e_r^{T})
   +\tfrac h2\big[(\nabla_\perp a)e_r^{T}-e_r(\nabla_\perp a)^T\big]
   +O(h^2).
$$
For $M=OS$, the infinitesimal rotation $\Omega$ at leading gain $S_0$ obeys $\Omega S_0+S_0\Omega=M-M^T$ at first order. Thus
$$
 \Omega_{br}=\tfrac23 h\,\partial_b\log a,\qquad b\ne r.
$$
Reversal transposes the transfer and inverts its orthogonal polar factor. The midpoint expansion of $\log O$ is odd in $h$, so the first-order connection converges under refinement of a plaquette. In the transported port chart this readout has the connection of the conformal factor $\sigma_{\rm mark}=(2/3)\log a$. This statement concerns the specified local marker and orientation test. Each polar factor strips the measured gains. Its loop is a composition of calibrated local maps. Free wave evolution around the graph also spreads amplitudes into other ports. [Polar derivative](https://doi.org/10.1137/16M108971X)

A manufactured affine link makes the comparison before any loop calculation. Along the $x$ link with $a=a_0+g y$, its measured $xy$ block is exactly
$$
 \begin{pmatrix}a_0/2&-hg/2\\hg/2&a_0\end{pmatrix}.
$$
The marker rotates by $\arctan(2hg/(3a_0))$. The optical ruler's orthonormal frame rotates by $-hg/(2a_0)$ along the same link. Positive diagonal gain calibration preserves the opposing signs in this test. A dense adjacency calculation on a separate small cubic cell verifies the block and angle.

## 3. Comparison with two ruler probes

The independent massless and massive normal-time generators give the same off-diagonal edge rates on the formed graph. Reconstruct the site coefficients from the measured edge averages and one calibrated homogeneous exterior site. The equation $a_j=2a_{ij}-a_i$ extends the calibration along neighbor paths. The underlying bipartite sign ambiguity in unanchored edge averages is fixed by the exterior value. The maximum disagreement around any reconstruction path is below $1.6\times10^{-15}$. The ruler fit uses no port-marker angle.

In the declared optical metric $q=a^{-1}I$, the orthonormal-frame connection has $\sigma_{\rm opt}=-\tfrac12\log a$. Its corresponding parallel-transport component along the $r$ link is $h\,\partial_b\sigma_{\rm opt}$. Thus the coefficient predicted from the scalar dipole and the optical ruler have opposite sign. Their plaquette angle ratio in the smooth limit is $-4/3$. The alternative spatial dictionary $q=a^{1/2}I$ gives $\sigma=\tfrac14\log a$. It has the same sign as the marker, with an angle smaller in magnitude by a limiting factor $8/3$. These are comparisons to two separately declared spatial dictionaries on the supplied wave law. [Optical and spacetime dictionaries](../../grut_formed_geometry_seam_20261210/REPORT.md)

At the central $xy$ crossing plaquette orient the loop as in the preceding optical comparison. Reconstruct its ruler connection only from the measured edge responses and the chart increments. Compare it independently with the smooth metric integral. Angles are in radians.

| Grown records | Complete crossing plaquettes | Marker angle | Independent ruler angle | Smooth reference angle | Marker / smooth |
|---:|---:|---:|---:|---:|---:|
| 4,096 | 334 | -0.24649544 | 0.19424464 | 0.23483808 | -1.049640 |
| 32,768 | 1,616 | -0.05241771 | 0.03959053 | 0.03829893 | -1.368647 |
| 262,144 | 7,060 | -0.01340360 | 0.01006982 | 0.00995960 | -1.345797 |

The finest replay tests 7,060 crossing plaquettes with complete port stars, out of 7,685 formed crossing plaquettes. All bare-link marker rotations are zero. The central marker is $-0.0134036015$ radians, and the ruler reconstructed from independent rate measurements is $+0.0100698226$ radians. The independent smooth-reference angle is $+0.0099595999$. The four central marker blocks agree with direct field acceleration to $3.4\times10^{-16}$ across the replays. The finite-time propagated markers tend to the same blocks. At $t/h=0.03$ on the finest mesh the reconstructed marker angle is $-0.0133959265$ radians. This discrepancy is a leading connection coefficient in the spatially varying scalar law.

## 4. Held-out shear comparison

Calibrate a simple ruler shear $X=x+s y$, $Y=y$, $Z=z$ at $s=0.2$. Its constant-volume inverse optical tensor at the center is
$$
 B=a_0\begin{pmatrix}1+s^2&-s&0\\-s&1&0\\0&0&1\end{pmatrix},\qquad a_0=0.625.
$$
Give the axial links the three coefficients read by the independent axis modes. The resulting values are $0.65,0.625,0.625$ on the finest mesh. Any such axis-only scalar generator has a symbol even under each separate momentum reflection. It therefore gives the same squared frequency for the two held-out diagonal probes $\mathbf p_\pm=p(\hat x\pm\hat y)/\sqrt2$. The full ruler tensor resolves their relative sign through $B^{xy}=-0.125$.

For $p=3$ the two calibrated axial predictions coincide at $5.73454922$. Holding those calibrations fixed and using the ruler's mixed derivative on the four two-step corners gives $4.61186213$ and $6.85723631$. The measured splitting on the discrete stencil recovers $B^{xy}=-0.125$ to numerical precision. The polar marker of the fitted axial generator has identity orientation here. Even freely rotating that calibrated diagonal tensor gives $|B^{xy}|\le(\lambda_{\max}-\lambda_{\min})/2=0.0125$. The bound follows by taking the difference of its quadratic forms on the two unit diagonals. A rotation alone cannot provide the missing first-order symmetric shear.

Using the slope $dB^{xy}/ds=-a_0$ from the ruler control in the archived normal–shift experiment adds the missing $-\int Na$ term when the independent load is $u=x+y$ and the shift is $y\,\hat x$. At 262,144 records the measured normalized residual moves from $1.00300316$ to $0.00300316$. The tensor control predicts that correction from the directional ruler reading. It inserts a constitutive datum absent from the native scalar spring matrix. This control leaves the construction of a coupled ruler Hamiltonian as a separate requirement.

The required first-order corrections are now distinct. Keeping the symmetric dipole gains in the port normalization, the optical transport would need a skew block correction $-\tfrac78 h[(\nabla_\perp a)e_r^T-e_r(\nabla_\perp a)^T]$ to change the polar coefficient from $2/3$ to $-1/2$. The ruler shear also requires a symmetric mixed term. The native models tested here leave this joint coupling to be derived. The tested equations delimit the B/C seam. A successful microscopic candidate must derive those physical responses in a common calibration, and preserve them under independent changes of the marker and the material loading.

## Reproduce

Use Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Provide the historical CP-12 source with Git blob c41b5d28485a2b962ccfa2c989ba3fccceb4918e. This is a pinned input from a separate revision. The formed replay uses the same growth, availability, and existing seam fixtures already in the branch. Two runs produced byte-identical JSON. [CP-12 source at 7be83fc](https://github.com/ryangrvr/TestingGRUT/blob/7be83fc1f3d6a5799f11a587d3df5abc023dda4f/research/constructive_physics/attempt12/model.py)

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B native_marker.py --cp12-model /path/to/pinned/model.py --output replayed.json
cmp results.json replayed.json
```

[Protocol](PROTOCOL.md) · [Replay](native_marker.py) · [Recorded output](results.json)
