# Which changes can a propagating field detect?

[Experiments and decisions](REPORT.md) · [Parent mechanics](../autonomous_emergence/RETURN.md)

## A measurable definition of replacement

Let $G$ be the oriented incidence matrix, with one row per bond. At the aligned half-filled equilibrium the original neutral linearization in $s=c_*(t-t_0)$, $c_*^2=1/486$, is

$$
Y=G^T\operatorname{diag}(b)G,\quad
X_{ii}=\frac{d_i}{6}\left(\frac{54}{60-d_i}\right)^2,\quad
d_i=\sum_{e\ni i}b_e,
\qquad
\eta'=Yp,\qquad p'=-X\eta.
$$

Here $p$ is a scaled phase, $\eta$ a density displacement, and $\chi=X^{-1}$ the susceptibility. The receiver reads $Yp$ on the original vertices. For prescribed positive weights the Hamiltonian is $(p^TYp+\eta^TX\eta)/2$. A time-dependent quadratic Hamiltonian remains symplectic. The explicit energy change in the doubled convention is

$$
W'=p^TY'p+\eta^TX'\eta.
$$

A sudden change of a spring can do work even with continuous phase and density. In the parent all stages of the ramp were already continuous. There is no independently reset link potential in this neutral problem. We record changes of coefficients at fixed field values, including the private paths. For the driven tests we also evaluate the two changes of phase due to the source at fixed coefficients each step. The symmetric half phase, full density, half phase integration uses midpoint coefficients. Numerical work residuals are sampled through the run. A small final net work below the residual cannot establish zero exchange.

On the fully coordinated part of the original chart, define $y$ as the mean of the two conductances on an axis, $x=X_{ii}/X_{ii}^{\rm full}$. At long wavelength on a uniform line, $p''=xy\partial_z^2p$ in normalized units. The ratio of phase rate to current magnitude for a traveling wave is proportional to $\sqrt{x/y}$. Our **effort over flow** convention gives

$$
c/c_0=\sqrt{xy},\qquad Z/Z_0=\sqrt{x/y}.
$$

The reciprocal defines an equally usable admittance. These local proxies omit mode conversion, input loading from neighboring axes and memory. We count $y=0$ separately and omit it from impedance RMS. At a fixed clock even perfect impedance matching can fail the waveform comparison. If $X=a(s)X_0$ and $Y=a(s)Y_0$, the state is the uninterrupted one at $\int a\,ds$. The observed current derivative acquires a further factor $a$.

To isolate the effects without arbitrary percentages, let $F$ be the frozen field, $U,V$ the fields with only $Y$ or only $X$ changing, and $N$ the native field. Form the three arrays

$$
e_1=U-F,\qquad e_2=V-F,\qquad e_3=N-U-V+F.
$$

The reported Gram matrix is $\langle e_i,e_j\rangle/\|N-F\|^2$. The sum of **all nine** entries is one. Their nonzero off-diagonal entries rule out treating the two responses and their interaction as independent errors. The error against the electromagnetic reference uses a different denominator.

## Parking, spring transfer and energy

Write $d_i^*$ for full coordination on the completed chart. During the mechanical ramp the occupation is $b_m=u(1+u)/2$, with $u$ increasing from zero to one or decreasing on the reverse trip. A proposed ledger fixes the free stock at $q_i=30-d_i^*/2$ and parks half of each unavailable bond at each endpoint. If $d_i$ here counts mechanical occupations, then

$$
q_i+d_i/2+(d_i^*-d_i)/2=30.
$$

The fixed background number of available places is $60-d_i^*$. Holding it alone leaves an on-site stiffness proportional to the **active** degree, as tested in the parking control. The replacement also retains the pressure of the missing channel. That is an extra constitutive assumption.

An absent parked unit must cost one energy unit, its fully engaged form one half. Then the sum of parked and engaged energies is $1-b_m/2$. The track has $K=1/16+b_m/2$, which keeps the total constant on the unperturbed branch, with the same reserve as the parent. Mechanical occupation, field weight and a parked stock are three different quantities. In particular, a weak standby connection does not create additional paid bonds in this ledger. Its physical hardware and stiffness are supplied. At nonzero wave amplitude, the derivative of the wave Hamiltonian with respect to track position would also enter the track force. Here the prescribed motion is valid to linear order about zero field. There is no finite-amplitude autonomous energy closure.

## Why adding conductance on existing paths fails

Suppose a removed fraction $h$ is split equally among $r$ paths. A series path of $l$ legs, each of conductance $lh/r$, has endpoint conductance $h/r$ when the intermediate vertices have no other ports and equilibrate instantly. For shared vertices,

$$
l\sum_{j=1}^l(\Delta_j p)^2 - \left(\sum_{j=1}^l\Delta_j p\right)^2
= l\sum_{j=1}^l (\Delta_j p-\overline{\Delta p})^2\ge 0.
$$

Equality requires every step along that path to have the same phase increment. Ordinary multiport waves violate this. There is also an exact obstruction for passive scalar weights on unchanged vertices. To match $Yp$ for every $p$, the matrix $Y$ must be identical. Its $(i,j)$ off-diagonal element is minus the total weight directly joining $i,j$. Removing that weight while changing only other off-diagonal entries cannot reproduce it. This argument is specific to the stated operator and class of replacements.

The massless private control eliminates its internal vertices by energy minimization. Interpolating linearly realizes equality, so the full Schur complement exactly restores the original operator. This is a useful code check. It assumes instantaneous internal equilibration.

## A finite line has a calculable error

We keep a single permanent route of length $l$ for each replaceable bond. Its interior ports carry independent phase and density pairs. The addresses follow the raw path, even where paths overlap. Along the ramp put

$$
b_d=\frac78\sin^2(\pi u/2),\qquad w=1-b_d.
$$

For the trials without standby the prefactor is one. The direct spring has strength $b_d$, each private leg $lw$, and each private site has inertia $\mu$, or $X_{jj}=1/\mu$. In series the static sum is exactly $b_d+w=1$. Both static directional proxies are therefore flat for the fixed-site version by construction. The finite response is frequency dependent.

### An exact work law for a moving finite replacement

For one path let $u=(p_i,p_j)$ be its endpoint phases, $z$ its $l-1$ internal phases, $F_j=(1-j/l,j/l)$ and $\xi=z-Fu$. Extend $\xi$ by zero at both ends. Define $D_1$ as $l$ times the fixed-end second-difference stiffness on the internal sites. The cross term between the constant slope and the successive differences of $\xi$ vanishes by telescoping. Consequently the doubled spring energy is exactly

$$
(1-w)(p_j-p_i)^2 + lw\sum_{j'=1}^l (p_{j'}-p_{j'-1})^2
=(p_j-p_i)^2+w\,\xi^T D_1\xi.
$$

Here the phases in the sum run along the path. This is an identity on the instantaneous state, with no slow-switch or equilibrium assumption. For fixed inertias the doubled mechanical work rate on the wave from a varying split is

$$
\boxed{W'_{\rm split}= w'\,\xi^T D_1\xi.}
$$

The exact finite coefficient update in the integrator has the same expression with $w'$ replaced by $\Delta w$. A direct and a series spring exert large opposing work contributions even on an undistorted line. Their **sum** couples only to the internal departure from linear interpolation. A uniform phase drop alone costs no switching work. The identity adds over independent paths even if they share endpoints.

The internal equation is $\mu\xi''+wD_1\xi=-\mu F u''$. Thus an initially interpolated phase can still develop a lag when the endpoints accelerate. Smoothness of $w$ alone cannot fix an arbitrary incident field. A completely unprepared kick starts with an additional homogeneous oscillation. In physical Hamiltonian normalization a track coordinate $a$ that selects the split must feel the force $-\tfrac12(\partial w/\partial a)\xi^TD_1\xi$ in wave units, with the appropriate energy and time conversion for the mechanical model. The measured schedule omits this quadratic force. This gives a specific term to test in a backreacting law.

### Terminal dynamics below the first internal pole

At fixed $w$, partition the direct-plus-line stiffness into endpoint and internal blocks $A,T,D$, with off-diagonal block $T$. Let $J$ be the unit two-end Laplacian and $F=-D^{-1}T^T$ the static linear lift. At frequencies below the first fixed-end pole,

$$
K_{\rm term}(\omega)=A-T(D-\mu\omega^2 I)^{-1}T^T
=J-\mu\omega^2 F^TF+O(\omega^4).
$$

For the row $F_j=(1-j/l,j/l)$, summing $j=1,\ldots,l-1$ gives

$$
F^TF=\frac{l-1}{2}I-\frac{l^2-1}{6l}J.
$$

There is also a finite error bound. For $0\le\omega<\omega_1$, diagonalize $D$ in the exact resolvent. With $D\succeq\mu\omega_1^2 I$,

$$
\mu\omega^2F^TF\ \preceq\ J-K_{\rm term}(\omega)
=\mu\omega^2F^T(I-\mu\omega^2 D^{-1})^{-1}F
\ \preceq\ \frac{\mu\omega^2}{1-(\omega/\omega_1)^2}F^TF.
$$

These inequalities compare quadratic forms at fixed coefficients. In particular the static term and the term of order $\omega^2$ agree for all positive splits with the same inertia. Dependence on the split first enters the **frozen** endpoint expansion at order $\omega^4$. Extending this power counting to arbitrary moving boundaries would require bounds on the driven internal state.

The leading added inertia is independent of $w$ for $w>0$. It is positive on a common displacement. A passive finite path in this class cannot copy a massless spring at every frequency with the same endpoint masses. Debiting $\mu(l-1)/2$ from each endpoint removes the uniform part. It leaves the gradient term and the poles. This calculation applies to frozen coefficients. It does not replace the integration during a switch. In particular the direct current on a measured vertex is still the force from its actual neighbors.

The isolated internal eigenfrequencies in $s$ are

$$
\omega_j=2\sqrt{lw/\mu}\sin(j\pi/(2l)),\qquad 1\le j<l.
$$

A repeated uniform line has maximum group speed $c_*\sqrt{lw/\mu}$ in service units. Setting $\mu=l/486$ limits this coefficient to $\sqrt{w}$. A finite segment, a loaded junction and a time-dependent network have different propagation questions. This condition is no theorem about a universal causal speed. With $l\le9$ and $w\ge1/8$, $\omega_1\ge 2.7069$. A unit-area raised cosine of duration $T$ has transform

$$
e^{-i\omega T/2}\frac{\sin(\omega T/2)}{\omega T/2}\frac{1}{1-(\omega T/2\pi)^2}.
$$

The apparent pole is removable. The first zero is at $4\pi/T$. This motivates a five-unit source. It does not bound the complete loaded response. The [drive calculation](drive.py) uses the exact transform for completed drives. The [longer calculation](band.py) integrates the partial envelope up to each reading and compares two quadrature orders.

## A charged field requires a memory of circulation

Use original raw and replaceable edge blocks $r,e$. Each column of $P$ is an oriented raw path such that $G_r^TP=G_e^T$. For potentials $A$ and electric displacements $D$ define

$$
\ell=A_e-P^TA_r,\qquad \Pi_r=D_r+P D_e.
$$

The loop coordinate is gauge invariant. On a square it is the signed magnetic circulation. Setting it to zero erases information in a magnetic field. The canonical form is $\Pi_r^T dA_r+D_e^T d\ell$. Add a spare pair $(q,p)$. Rotate $(\ell,q)$ and $(D_e,p)$ by the same two-dimensional rotation with first row $(\cos\theta,-\sin\theta)$ on each path. If $a,d$ denote the first rotated components, the visible fields are

$$
A'_e=P^T A_r+a,\qquad D'_e=d,\qquad D'_r=\Pi_r-Pd.
$$

Thus $G^TD'=G_r^T\Pi_r=G^TD$ exactly, also for overlapping paths. For a moving angle the extra one-form is $(\ell p-q D_e)d\theta$ per path. Shift its canonical momentum by $-(\ell p-qD_e)$, or use the chain rule if it is a function of the track. This term is needed even though one specially prepared spare state may give zero.

The [test](circulation.py) evolves the completed Maxwell Hamiltonian and applies this changing representation. With a time-dependent map $F_t$ the propagator is $F_t U(t)F_0^{-1}$. Equivalently the transformed generator must include the time derivative of the map. At full withdrawal the spare holds the loop and conjugate displacement for an initially empty spare. Decoding reconstructs the old flux, while a receiver reading only the visible curl can disagree substantially. This validates a reversible storage mechanism in a specified representation. Propagation using only local partially occupied plaquettes, a physical sensor of the encoded flux and payment for the extra pair remain open.
