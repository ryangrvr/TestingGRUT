# When does a grown interior behave like the ordered material?

20 December 2026 · [Results](REPORT.md) · [Finite Hamiltonian](../micro_to_mobile_continuum/REPORT.md) · [Working Theory](../../../../books/GRUT_WORKING_THEORY.md)

Here a vacuum means small oscillations of the model about an externally prepared material at rest. Three labeled port pairs, commuting translations on the admitted chart, the Hamiltonian, complex phases and a time variable are inputs. Constants and lengths are in the parent service and bond units. No statement here identifies a GRUT field with light in our world.

## 1. The two probes

For the oriented incidence gradient $G$, scalar Laplacian $L=G^TG$, circulation map $C$ and compliance incidence $U$, put

$$
V=C^T\,{\rm diag}[(U{\bf1})^{-1}]\,C,\qquad CG=0 .
$$

At zero field the physical electric momentum satisfies $\ddot E=-VE$ and $G^TE=0$. A completed square has weight one. An additional ring of length $l$ has weight $1/l$. The pressure and current blocks of the independent hopping model are

$$
Q=\tfrac12 {\rm diag}(\deg)+\chi L,\qquad T=\tau L,\qquad
\chi=\frac{(1-2f)^2}{8f(1-f)},\qquad \tau=\frac{2f(1-f)}{27^2}.
$$

Here $f=\nu/2=5/9$ and $\nu=10/9$. With scalar momentum $p=-27\theta$ and density deviation $q$, $\dot q=Tp$ and $\dot p=-Qq$. Thus the measured density rate in units of $\tau$ is $Lp$. The constant part of $p$ carries no signal. The time and spatial units are the same for the two probes.

On the filled cubic grid use $s=\sum_i4\sin^2(k_i/2)$. The transverse eigenvalue of $V$ is $s$, as follows by squaring the lattice curl on the space perpendicular to the gradient. The squared carrier frequency is $\tau s(3+\chi s)$. Consequently

$$
c_*=\sqrt{3\tau}=\frac{\sqrt{6f(1-f)}}{27}=0.04508005,\qquad
d=\chi/3=1/480 .
$$

Even perfect coordination with this hopping amplitude does not produce the original fluid example's speed $1/\sqrt2$. Choosing a different amplitude changes this conclusion. No universal speed follows.

### Predicting an entire field

Anchor the same compact function $F$ at each vertex for the phase, and at the base of the corresponding positive square for each of the three independent gauge launches. Let $C_a$ select the rows of $C$ of normal $a$, placing zeros for absent squares. Define

$$
D(t)=\tfrac12\sum_{a=1}^3 C_a\cos(t\sqrt V)C_a^T F .
$$

In Fourier space the half trace of the squared curl is $s$, and the adjoint curl is transverse. Therefore $D(t)=L\cos(t\sqrt L)F$ on the ordered infinite lattice. With zero initial density, the scalar reading is $Lp(t/c_*)=L\cos(t\sqrt{L(1+dL)})F$. Taylor expansion at fixed time gives

$$
Lp(t/c_*)=D(t)-\frac{dt}{2}D^{(3)}(t)+O(d^2).
$$

The sign follows from the positive third derivative of cosine with respect to time at phases where sine is positive. At fixed $s$ the remainder in the cosine factor is bounded by $d^2(t\ s^{5/2}+t^2s^3)/8$ for $t\ge0$, by bounding the second derivative in $d$. This approximation need not remain accurate at long time. A defect can invalidate even the leading identity. [Simulation](transfer.py) evaluates the third derivative as $-V\dot E$ before the readout. Its zero and reversed corrections have no fitted parameters.

A leaf illustrates a severe obstruction. The Gauss equation at a neutral leaf forces its only electric flux to vanish. The scalar hopping bond still acts. Moreover, an absent bond at the leaf cannot acquire two edge-disjoint routes of support, since every route must use its only existing edge. Induction over update rounds proves that this site remains a leaf under the first repair.

## 2. Why a finite signal can approach an ordered answer

**Interior estimate.** Suppose that the chart is a subset of the rank-three unit grid, all measured loops are ordinary squares, and each site owns at most one positive xy square. Use $A_y=Bx$, static source currents, uniform filling $\nu>0$, frozen shear and the stationary radial record of the finite model. The graph may have an irregular open boundary. Set $a_i=1$ if the xy square exists at site $i$ and zero otherwise. Other orientations carry zero background flux. The stationary equation is

$$
\sinh r_i+\sum_{j\sim i}\sinh(r_i-r_j)+a_i\frac{B^2}{2\nu}e^{r_i}=0.
$$

The record energy is strictly convex and coercive at fixed flux. Write $\mu=\sqrt{1+B^2/\nu}$, $M_0=\log\mu$ and $\bar r=-M_0$. A positive maximum makes the left side positive. At a minimum below $\bar r$ the onsite term is negative even for $a_i=1$, and every difference term is nonpositive. Hence $0\le\delta_i=r_i-\bar r\le M_0$. If $B=0$, all the records are zero.

For $B\ne0$ let $c=\sinh(M_0)/M_0$ and choose the positive $\lambda$ solving

$$
3[c(e^\lambda-1)+e^{-\lambda}-1]=\mu .
$$

If a site is $D$ hops from the nearest vertex of degree below six, then

$$
\boxed{\quad 0\le r_i-\bar r\le
 \min\{M_0,8M_0 e^{-\lambda(D-1)}\}.\quad}
$$

**Proof.** For $D\ge2$ the ball of taxicab radius $R=D-1$ about $i$ is complete. At each point strictly inside that ball, the forward xy square exists, including its opposite edges. The onsite term becomes $\mu\sinh\delta$. Write the equation as

$$
b_x\delta_x-\sum_{y\sim x}c_{xy}(\delta_y-\delta_x)=0
$$

with $b_x\ge\mu$ and $1\le c_{xy}\le c$, using the divided differences of sinh. At zero argument the quotient is one. Consider

$$
W(x)=M_0\sum_{\sigma\in\{-1,1\}^3}
               e^{\lambda(\sigma\cdot(x-i)-R)} .
$$

At radius $R$ at least one term is $M_0$. Each exponential has three increasing and three decreasing directions. Bounding the increasing conductances by $c$ and the decreasing ones below by one gives a supersolution by the defining equation for $\lambda$. A positive interior maximum of $\delta-W$ is impossible because $b_x>0$. Evaluate at the center. For $D\le1$ the global bound suffices. This argument specifically uses square-only compliance. Applying it where auxiliary rings still load the record would require another estimate.

The six reserved scaling charts had no extra rings after requalification. [Direct checks](screen.json) found $\lambda$ near 0.663. At depths 12 and 21 the respective bounds are below 0.00194 and 0.000005. Across all such sites the largest computed deviations were 0.000220 and 0.000000328 respectively. The uniform lower Hessian bound of one in the normalized stationary equation gives an infinity-norm correction bounded by the maximum normalized force residual, by the same maximum principle.

**Conditional local limit.** In a sequence of such interiors with $D\to\infty$ and fixed loading and filling, every fixed-time reading of the bounded local pulse protocol converges to its ordered-grid prediction, uniformly on bounded time intervals. For the sinusoidal input keep the local phase fixed, or compare at the same phase. To see this, use the parent quadratic Hamiltonian with coordinate block $K$ and momentum block $M$. From zero coordinate displacement and momentum pulse $p_0$ the constitutive field is read from

$$
M p(t)=\sum_{j\ge0}\frac{(-1)^jt^{2j}}{(2j)!}\,M(KM)^j p_0 .
$$

The bounded degree, filling, background and record interval bound the maximum absolute row sums of $K$ and $M$ independently of size. At any fixed order, the products see only a finite neighborhood. The estimate just proved makes all the coefficients there approach the homogeneous ones. The tail is bounded uniformly by the corresponding scalar series with $\|M\|_\infty$, $\|K\|_\infty$ and $\|p_0\|_\infty$ in place of the operators. First bound that tail, then take large depth. The normalized detector requires an initial reading bounded away from zero. This proves a conditional finite-time limit. Neither arbitrarily long observations nor a growing fraction of deep sites are covered. The numerical depths 12 and 21 came from the first eight coverage charts. The bound does not select either cutoff.

## 3. A local test of the extra response

In a uniform region and for axial wave number $k$ put $h=2\sin(k/2)$ and $u=1/\mu$. The ordered radial squared-frequency matrix is

$$
H=\begin{pmatrix}h^2&a&0\\ a&h^2+1/u&b_1\\ 0&b_1&\tau (3+\chi h^2)h^2\end{pmatrix},
\quad
a=h\sqrt{1/u-u},\qquad
b_1=h\sqrt{\tau}\frac{u-1/u}{2\sqrt\nu}.
$$

The fixed-population arm uses the leading two rows and columns. For the orthogonal impulse use that two-mode block with the weights multiplied by the eigenvalue divided by $h^2$. [Periodic control](controls.py) builds the real invariant chain of the original finite Hessian, applies the pulse, checks the frequencies and residues, and verifies the full annihilating polynomial. The ordered model is a positive control with a supplied grid.

For a normalized local electric reading $y$, set $m_j=(-1)^j y^{(2j)}(0)$. Any sum of two cosines gives a matrix $(m_{i+j})_{0\le i,j\le2}$ of rank at most two, since it is a sum of two outer products. In the ordered radial model the same matrix is the Gram matrix of $e_1,H e_1,H^2e_1$. Its determinant is $a^4 b_1^2$. This tests whether exactly two cosines could suffice. Many additional weak frequencies can also give a nonzero determinant.

A second identity holds on the irregular graph. Let $S$ be the change of $M$ when the hopping current is released. Its only nonzero block is the density inverse mass $T$. With a pure gauge impulse and gauge detector, two $K$ operations are needed to reach density from either end, since gauge couples to the radial record and that record to density. Thus the fixed and mobile $m_0,\ldots,m_3$ agree. In $m_4$ there is just one possible insertion of $S$. Let $D_B$ be the edge electric block of $M$, $F$ the gauge–record block of $K$, $J$ the record–density block and $e$ the chosen edge readout. Then

$$
\Delta m_4=
\frac{e^TD_B F J T J^T F^T D_B p_0}
     {\nu^2\,e^TD_B p_0},\qquad
\Delta\det=(m_0m_2-m_1^2)\Delta m_4.
$$

Consequently the paired electric difference begins at order $t^8$ when this coefficient is nonzero. The earlier $t^5$ result measures density, before the return through the record to the electric field. Neither exponent guarantees nonzero coupling on a given graph. The [direct comparison](depth.json) used 107,961 eligible antinodes, two orientations and six graphs. Maximum absolute error in the eighth-order moment identity was below $1.4\times10^{-12}$.

## 4. Why a whole-sample spectrum is harder

Here is a separate **sufficient condition** for concentration in zero field. On a square-only chart of $N$ sites let $D_0$ count degree-deficient vertices. Fix $0<k<\pi$ away from the endpoints. Let $u$ be a y-directed cosine plane impulse before projection and $P$ the orthogonal projector onto $\ker G^T$. With $p=Pu$, $V=C^TC$ and $h=2\sin(k/2)$,

$$
(V-h^2)p=P(V-h^2)u .
$$

At edges whose endpoints and immediate neighbors are fully coordinated the standard curl calculation gives $(V-h^2)u=0$. At most $42D_0$ edges can fail that local condition. Every row sum in absolute value is bounded by 16 for $V$. Thus the residual norm is $O(\sqrt{D_0})$. For a lower bound on $\|p\|$, form $z$ by the adjoint square curl of the face sine divided by $h$ as in [the detector protocol](LOCAL.md). The vector $z$ is divergence free, coincides with $u$ away from those edges and is bounded at fixed $k$. So $\|(I-P)u\|\le\|u-z\|=O_k(\sqrt{D_0})$.

Each x chain ends at a deficient site. Summing the oscillatory part of $\cos^2$ down each chain costs at most $1/|\sin k|$ per chain by the geometric sum. Missing y edges cost at most $D_0$ further terms. Therefore $\|u\|^2=N/2+O_k(D_0)$. The same holds for sine. If $D_0/N\to0$, the normalized spectral mass outside any fixed window in squared frequency is at most

$$
\Pr_p(|\omega^2-h^2|>\eta)
\le \frac{\|(V-h^2)p\|^2}{\eta^2\|p\|^2}
=O_k\left(\frac{D_0}{N\eta^2}\right).
$$

The constants are not uniform as $k\to0$. The [finite bounds](bulk.json) use the actual residual and $\|p\|\ge |u^Tz|/\|z\|$ at $\pi/4$. The upper bound on RMS error in squared frequency moved from about 0.394 to 0.300 for y. The conservative mass bound at 10% is still one. It does not certify a narrow band.

**Finite retry obstruction.** Under the ideal independent trial distribution, write $q$ for the probability that an 18-trial ballot gets fewer than five marks. Couple each distinct failed growth bond to eight independent prospective repair ballots, including unused ones. With probability $q^8$ all would fail. That port remains incomplete, even if the far site later exists and its partner can be verified. Mirror failures have no new trial and are counted only once.

On an indefinitely growing realization of the ideal reference process, the number of genuine initial failures per successful admission converges almost surely to $q/(1-q)$, by the strong law on the sequence of first ballots. At least $N-1$ successes are needed. Each blocked first attempt has an existing endpoint and at most six can be charged to one site. With independent repair draws the resulting asymptotic lower bound on the fraction of deficient sites is $q^9/[6(1-q)]$ (in probability for independently re-sampled terminal repairs). At this setting $q=0.15782528$ and the bound is approximately $1.20\times10^{-8}$.

This statement assumes an unbounded run, fresh independent draws and irreversible rejection after eight retries. It concerns an idealized extension, beyond the finite scheduler and its 16-bit offsets. It rules out using the vanishing-defect sufficient condition as a proof for that extension. It does not rule out propagation or homogenization at nonzero defect density. The measured fractions near 10.4%, 8.2% and 6.6% are much larger than this floor.
