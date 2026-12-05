# Physical access, compensation and the return spectrum

## Selection with physical false accepts

In preparation $j$ the apparatus evolves with $H_j=H_0+V_j$ from the same initial apparatus state as the incompatible reference. The marker is represented by a conserved physical setting. Its index is excluded from the initial apparatus and from direct readout. Allow any common time-dependent drive, and use a fixed family of output effects $E_j$ for the candidate outcomes. Write $p_j=\langle E_j\rangle_j$ and $q_j=\langle E_j\rangle_0$. Triangle inequalities on the individual outcome amplitudes and then on their direct sum give

$$
\sqrt{\sum_j p_j}\le
\sqrt{\sum_j q_j}+
\frac{1}{\hbar}\int_0^T
\sqrt{\sum_j\|V_j(t)\psi_0(t)\|^2}\,dt .
$$

The first triangle follows by applying $E_j^{1/2}$, a contraction, to the state difference. For the second, apply Duhamel in each arm and Minkowski to the vector of norms. The same argument works with a common purification of a mixed apparatus. For exclusive outputs $\sum_jq_j\le1$. If $\sum_j V_j^\dagger V_j\le rg_c^2 I$, then $M\overline p\le (\sqrt{\sum_j q_j}+g_cT\sqrt r/\hbar)^2$. The zero-reference case recovers the user's bound. Bare dock occupancy has a measured false-acceptance term. The finite hub's $M=32768$ compensated reference has total dock weight 0.0314767 at the declared time.

The strongest resource accounting here comes from the tunnel rather than from an arbitrarily large marker detuning. Let $D_j$ be the projector on dock sector $j$, $K_j$ the block from the entry configurations into that dock, and suppose that $H_0$ has no direct coupling of distinct dock sectors. A marker lowers the energy of its own dock by $\Delta$. The transformation $\phi_j(t)=e^{-i\Delta tD_j/\hbar}\psi_j(t)$ removes the marked diagonal, preserves the dock outcome and replaces $K_j$ by $e^{-i\Delta t/\hbar}K_j$. The difference operator obeys

$$
\widetilde V_j^\dagger\widetilde V_j
= |e^{-i\Delta t/\hbar}-1|^2 (K_j^\dagger K_j+K_jK_j^\dagger).
$$

For the mobile collision law these blocks are disjoint support projectors times $g^2$. For the hub, the shared entry has the sum of squared couplings $g^2$, and the outputs are disjoint. In both cases the operator sum is bounded by $4g^2 I$. The exact phase factor can also be integrated before taking this bound. This restriction pertains to a single physical excitation and one effective output per run. It applies regardless of how long a given configuration stays in contact. Physics exposing a marker directly from outside a dock would change the hypothesis.

At radius $L$ with $M\asymp L^d$, fixed permitted strength, and time $O(L)$, the bound requires simultaneous access weight growing at least as $L^{d-2}$ for positive target mean success when that exponent is positive. It constrains resource use in a given geometry. The Hamiltonian query argument and spatial-search limitations have established precedents. [Farhi and Gutmann](https://doi.org/10.1103/PhysRevA.57.2403) · [Yonge-Mallo](https://arxiv.org/abs/1108.2479) · [Childs and Goldstone](https://doi.org/10.1103/PhysRevA.70.022314)

## A symmetry can enforce compensation

Let $p_x$ be the free amplitude on a configuration that actually permits contact, and $d_x$ its dock amplitude. The term

$$
\Delta\left|d_x+(g/\Delta)p_x\right|^2
$$

has tunneling $g$, dock energy $\Delta$ and free diagonal $\gamma=g^2/\Delta$. It is invariant under the corresponding weighted common shift. This is a relative-displacement form, analogous to the use of translation invariance to constrain force constants in lattice mechanics. It supplies a physical reason to use the same coefficient for the shift and tunneling, conditional on the symmetry. Particle number allows an additional $p_x^*p_x$ term. The symmetry, physical normalization of the modes and permitted collision operator are inputs. [Lattice invariance conditions](https://doi.org/10.1038/s41524-022-00920-6)

For the hub, summing the local squares yields $C=g^2/\Delta$ with $g_j=g/\sqrt M$. In the absence of any marker the relative-displacement null mode has components proportional to $1,-g_j/\Delta$. Lowering just the marked dock's diagonal decouples near-resonantly in the limit. At the declared samples the reproduced probabilities approach $100/101$. The input degree and $M$-normalized rate still belong to that support.

For the mobile law the instantaneous access operator is determined by co-location. All move rates are fixed. Write $T_P$ for free motion, $T_j$ for motion within dock sector $j$, and $B_j$ for tunneling at co-location. The exact elimination of the unmarked docks at energy zero gives

$$
H_{\rm eff}(0) =
T_P+\sum_j B_j^\dagger\big[\Delta^{-1}I-(\Delta I+T_j)^{-1}\big]B_j .
$$

Every bracket is positive semidefinite. It annihilates the coherent constant dock vector because $T_j$ is a configuration-space Laplacian. The full unmarked state with free amplitude constant and dock amplitude $-g/\Delta$ times that constant has zero energy, including when the other peers move. The compensation protects this mode. The remaining dispersion is determined by the motions that create and dissolve co-location; the same symmetry leaves that spectrum free.

## An all-time and all-detuning obstruction without a hub

Consider one work particle and one peer hopping locally on a ring, with the dock available only at coincidence. At total momentum zero place the relative coordinate on an $L$-site ring. Let $T$ be its Laplacian of edge weight $J$, $|0\rangle$ the coincident free state, and $|d\rangle$ the dock. The compatible dock energy is allowed to be any real $\Omega$. The Hamiltonian and initial source state are

$$
H_\Omega=\begin{pmatrix}A&g|0\rangle\\g\langle0|&\Omega\end{pmatrix},
\quad A=T+\gamma|0\rangle\langle0|,
\quad |s\rangle=L^{-1/2}\sum_r|r\rangle .
$$

The mobile pair calculation is a relative-position search, even with one peer. It isolates the dilution and return spectrum of co-location from the abstract count of peers in the access theorem. Preparing the uniform relative start gives an answer-independent coherent state. The theorem below concerns that start, including detunings chosen separately for every $L$.

The matrix $A$ is positive definite and $\langle0|A^{-1}|0\rangle=1/\gamma$ by acting with $A$ on the constant vector. The Schur complement in $H_\Omega$ is $\Omega-\Delta$. For $\Omega<\Delta$ there is exactly one negative eigenvalue $-x$. Put $\alpha=1/\sqrt L$, $\Gamma=g/\Delta$, and $h=g(1-\Omega/\Delta)>0$. The state relation

$$
|s\rangle=\alpha(\Gamma I+hH_\Omega^{-1})|d\rangle
$$

follows by multiplying by $H_\Omega$. The coefficients of $\langle d|e^{-itH_\Omega/\hbar}|s\rangle$ over the positive spectrum are nonnegative at zero time, with one negative coefficient that cancels their sum. With $w$ the dock weight of the negative eigenvector, the all-time absolute sum yields

$$
\sup_t p_d(t)\le\frac4L w^2(h/x-\Gamma)^2 .
$$

The direct spectral envelope checked in the data equals the right side. The analytic constants below bound it without a numerical diagonalization or a fitted observation time.

For $\Omega\le0$, the two-dimensional compression onto $|0\rangle,|d\rangle$ has a negative eigenvalue at most $-\mu$, with $\mu=(\sqrt{(2J+\gamma)^2+4g^2}-(2J+\gamma))/2$. Also $x\ge-\Omega$ by the trial vector $|d\rangle$. Thus $h/x-\Gamma\le g/x$. For $\Omega>\Delta$, $H_\Omega$ is positive. The same state identity and $\langle d|H_\Omega^{-1}|d\rangle=1/(\Omega-\Delta)$ give $|\langle d|e^{-itH_\Omega/\hbar}|s\rangle|\le2\Gamma/\sqrt L$. At $\Omega=\Delta$, use the exact zero vector $|s\rangle-\alpha\Gamma|d\rangle$ to get the same bound.

For $0<\Omega<\Delta$ a fixed local gap estimate can vanish. Use the inverse local return function

$$
k(x)=\langle0|(T+xI)^{-1}|0\rangle^{-1}
=\sqrt{x(x+4J)}\tanh\big(L\,\operatorname{arcosh}(1+x/(2J))/2\big).
$$

The last equality follows by periodizing the infinite-line inverse kernel, which decays as $e^{-\operatorname{arcosh}(1+x/(2J))|r|}$ with prefactor $1/\sqrt{x(x+4J)}$. Thus $xk'(x)\ge k(x)/2$. The negative-energy Schur equation and normalization give

$$
\Omega+x=\frac{g^2}{\gamma+k},\qquad
w=\frac{1}{1+g^2 k'/(\gamma+k)^2},\qquad
h/x-\Gamma=\frac{gk}{x(\gamma+k)}.
$$

Since the diagonal blocks are positive for $\Omega\ge0$, $x\le g$. The ring formula also gives $k^2\le x(g+4J)$. Combining these gives

$$
w(h/x-\Gamma)\le
\frac{g(\gamma+k)}{g^2/2+k(\gamma+k)^2/(g+4J)}.
$$

For $k\le g$ this is at most $2(\gamma+g)/g$. For $k\ge g$ it is at most $\sqrt{(g+4J)/(2g)}$ by the arithmetic-geometric mean inequality on the denominator. At $g=1,J=1.5,\gamma=0.1$, the middle-detuning probability is therefore bounded by $19.36/L$. The lower-detuning bound can also use $x\ge0.5$ here. From $\Omega+x=g^2/(\gamma+k)$ and $k\le\sqrt{x(x+4J)}$, the case $\Omega\le0$ requires $x(\gamma+\sqrt{x(x+4J)})\ge g^2$. At $x=0.5$ the left side is smaller than one. The bound is then $16/L$ below zero and $0.04/L$ at or above $\Delta$. Together these prove

$$
\sup_{t,\,\Omega\in\mathbb R}p_{d,L}(t)\le\min(1,19.36/L)
$$

at the declared local rates. For example, this is 3.782% at $L=512$, uniformly over all times and detunings. At the actual mark $\Omega=0$ the computed spectral envelope is 1.15120% and the sampled probability is 0.19674%. A localized separated pair has a different initial state and only its sampled values are recorded. Multi-peer collision sectors have higher rank, so the relative-ring proof gives no multi-peer all-time bound. The mobile-line tests address those sectors at fixed samples. [Detuning audit](data/detuning.json) · [Mobile line](data/mobile_line.json)

This failure mechanism relates resonance to the inverse return spectrum of the physical encounters. A gap and a collective bright mode enable the hub transfer. On the local ring the mark produces a bound state and the distributed spectrum gives the above obstruction even with a tuned single scalar energy. A different dispersion, multiple physical charge channels, or an initial state with higher encounter weight changes the argument. The one-dimensional support was supplied.

## A held-out measurement from the same eliminated sector

Write $A=PHP$, $B=QHP$, and $D=QHQ$. Choose an energy origin with the eliminated block gapped, $D\succeq\Delta I>0$. The projected resolvent has inverse $K(z)=zI-A-B^\dagger(z-D)^{-1}B$. For $|z|<\Delta$ its constant, slope and curvature follow from

$$
K(z)=-A+C+z(I+Z)+z^2 W+\cdots,\quad
C=B^\dagger D^{-1}B,quad Z=B^\dagger D^{-2}B,\quad W=B^\dagger D^{-3}B.
$$

The shift $C$ and loading $Z$ use the same coupling and satisfy $\Delta Z\preceq C$ and $0\preceq W\preceq Z/\Delta$. The block matrix with rows $(C,Z),(Z,W)$ is positive as a Gram matrix of $D^{-1/2}B$ and $D^{-3/2}B$. Along a drive $u$ this implies $w_u\ge z_u^2/c_u$ for $c_u>0$. The symbols $c_u,z_u,w_u$ denote quadratic forms of the three matrices. The loading $z_u=\|D^{-1}Bu\|^2$ is the eliminated amplitude squared in the unnormalized zero-energy eigenvector when the retained vector is $u$. Normalized occupancy uses both components. This loading is a physical resource. Its detectability depends on where the receiver has access.

Use response measurements to match the static shift and the linear coefficient of the inverse response. Then leave a pair of test frequencies $\pm\omega$ held out. The even response is

$$
\frac{\langle u,[K(\omega)+K(-\omega)-2K(0)]u\rangle}{2\omega^2}
= \left\langle u,B^\dagger[D(D^2-\omega^2)]^{-1}Bu\right\rangle
\ge \frac{z_u^2}{c_u}.
$$

An instantaneous direct response matched through the slope yields zero at this test. It can have any time-local Hermitian generator and the constant drive and readout rescaling that matches $I+Z$. For a single pole with $g=1$, $\Delta=10$, drive amplitude one, and $\omega=5$, the predicted even response is $1/750=0.00133333\ldots$ in inverse energy. The unscaled even combination of inverse responses is $1/15$. A measurement would fix spectral calibration and the retained drive before the two test frequencies. A multimode readout needs the projected response matrix before taking its inverse. General conventional mediation permits this curvature. The comparison discriminates that mediation from the matched instantaneous description. [Single-pole and multimode cross-check](data/response.json)

Even the exact function $H_{\rm eff}(z)$ leaves the location of the hidden population underdetermined. Replace $(D,B)$ by $(U D U^\dagger,U B)$ within the eliminated sector. Every projected resolvent is identical. For two eliminated modes at the same energy, change the coupled mode from the receiver's accessible mode to the other one. With the receiver fixed, its number contrast can change from $4g^2/(\Delta+\gamma)^2$ to zero at $\pi\hbar/(\Delta+\gamma)$. Both cases share the full projected generator at every energy. This gives a separate held-out record measurement, and a concrete reason why selecting an effective generator alone cannot determine physical accessibility or causal geometry. A microscopic premise must also determine some of the physical receiver algebra. [Fixed-receiver comparison](data/response.json)
