# Exchange, retention and predictive closure

## Exchange on fixed and live graphs

Set $x=Jt/\hbar$. On the fixed zero-flux six-cycle the periodic one-body matrix elements at distances zero and three are
$$
a=\frac{\cos 2x+2\cos x}{3},\qquad
b=\frac{i(2\sin x-\sin 2x)}{3}.
$$
The two-fermion return amplitude is the Slater determinant $a^2-b^2=(5+4\cos 3x)/9$. For two hard-core bosons, the cyclic ordering map to fermions changes the sign of one boundary bond. The antipodal matrix element vanishes since the shifted momenta pair with opposite antipodal phases. The on-site matrix element is $(1+2\cos(\sqrt{3}\,x))/3$. The determinant is its square. Squaring the two determinants gives the stated probabilities. The same map explains equality of occupation statistics on the cut path and why a common boundary flux of $\pi$ interchanges the zero-flux probabilities.

For unequal edge magnitudes $J_e$, a common flux $\Phi$, shared diagonal energies and the same antipodal preparation, no exchange can contribute to the first five moments. Six hops can permute the particles only if both go in the same direction. There are $\binom63-2=18$ valid interleavings per direction. The excluded two would bring a particle to the other's still occupied starting site. The walk product is $\exp(\pm i\Phi)\prod_e J_e$ in the two directions, with opposite statistics sign in the two models. A diagonal matrix element uses up a hop without moving a particle and cannot contribute at this order. Thus
$$
M_{6,\mathrm B}-M_{6,\mathrm F}=72\cos\Phi\prod_e J_e,\qquad
P_{\mathrm F}(t)-P_{\mathrm B}(t)
=\frac{\cos\Phi}{5}\left(\prod_e J_e\right)(t/\hbar)^6+O(t^8).
$$
The return amplitude at one state has real spectral weights, so the fixed probability is even in time even with flux. The independent weighted test gave $54.4887620657545$ for the moment difference and $54.4887620657546$ for the product formula.

For the live model put $a_0=g/\sqrt{2}$. The first differing moment from the native apex pair to the apex pair of either joined matching has order seven. Six matter hops are required to swap the two particles and one clasp move is required to cross. The first cross bond cannot be used before that move. For each orientation there are 18 valid interleavings with the clasp before all hops, 18 with it after the first hop, and 12 with it after one hop by each particle. Their matter signs give a boson-minus-fermion moment difference $192 a_0 J^6$ for each matching. Interference with the common amplitude $-ia_0 t/\hbar$, summed over both matchings, gives
$$
P_{\mathrm{joint,F}}(t)-P_{\mathrm{joint,B}}(t)
=\frac8{105}g^2J^6(t/\hbar)^8+O(t^{10}).
$$
Here the matrix is real symmetric, so probabilities for the selected transitions are even in time. Counting paths fixes the leading coefficient. It does not bound the sign at the later revival time.

## A boundary for reversing a contact

In the storage law let $P_N$ project onto the native graph and $P_0$ onto both joined sectors with work address zero. For a normalized pure state, write $\psi_N$ for its native matter vector and $\psi_{\mu,0}$ for its matched matter vector on the return site of matching $\mu$. All occupied-graph matter terms preserve $P_N$. The only transitions across this boundary connect the two joined return sites to the native address. In particular $\lVert P_NHP_0\rVert=g$ and
$$
\frac{d}{dt}p_N
=\frac{2a_0}{\hbar}\operatorname{Im}\left\langle\psi_N,\psi_{1,0}+\psi_{2,0}\right\rangle,\qquad
|\dot p_N|\le\frac{2g}{\hbar}\sqrt{p_N p_0}.
$$
The amplitude equation in the interaction picture of $P_NHP_N$ also gives
$$
\sqrt{p_N(t)}\le \sqrt{p_N(t_a)}
+\frac{g}{\hbar}\int_{t_a}^{t}\sqrt{p_0(s)}\,ds .
$$
The bound holds for mixed states by purifying with an untouched reference. It quantifies how record occupation affects a physical capability at fixed microscopic rates. Protection lasts while access to the return site is suppressed. An excitation can return from the finite bank later.

## When the effective state is insufficient

For a physical history $h$ let $x(h)$ be its retained effective state. On a specified set $\mathcal T$ of common continuations and instruments, define the predictive diameter of that state description as in the physical-organization synthesis,
$$
\varepsilon
=\sup_{x(h)=x(h')}\sup_{\alpha\in\mathcal T}
D_{\rm TV}\big(p(\cdot\mid h,\alpha),p(\cdot\mid h',\alpha)\big).
$$
Using one representative history per effective state gives error at most $\varepsilon$ on the same test class. For any two matched histories and one test with difference $d$, the triangle inequality gives a worst-case error at least $d/2$ for every shared prediction. The diameter addresses the information the effective description needs. The production and survival probabilities are separate conditions on its operation.

In the frozen continuation test the two depth-selected branches are produced with nonzero probability from the same initial state and stationary evolution. At depth $k$, $k$ bank hops and one clasp transition are required to reach $N$. At the first possible order the path is unique and has no matter hops. For either matched apex state, the leading transition probability is
$$
p_N(t)=
\frac{g^2\kappa^{2k}}{2[(k+1)!]^2}(t/\hbar)^{2(k+1)}
+O(t^{2k+4}).
$$
At $k=1$ and $k=4$, the separately conditioned states give $p_N=0.2027429337$ and $0.0015433234$ after $\pi\hbar/(2\kappa)$. They share zero mean energy and variance $132J^2$. The total variation of the binary predictions is $0.2011996102$. Omitting the physical record address from a graph, matter and resource-count description forces worst-case error at least $0.1005998051$ on this pair.

Even retaining all population data may lose useful information if coherent preparations belong to the domain. Consider the separately specified inputs $(|N;X\rangle\pm i|M_1,0;X\rangle)/\sqrt2$ with $X$ the apex pair. Their populations match in the complete occupation basis. Because the declared $H$ is real, the inputs are complex conjugates with identical energy-measurement distributions. Their initial time derivatives of $p_N$ are $\pm g/(\sqrt2\hbar)$ by the boundary formula. This is a property of the permitted coherent state vectors. The frozen depth experiment obtains its two branches by conditioning, and does not use these phase-controlled inputs.

For a sequence of physical operations, write each instrument as a trace-preserving quantum channel on the retained port whose output includes its classical outcome. If the exact and effective channels at step $j$ differ by at most $\eta_j$ in half diamond norm on this common port with its reference, replacing the channels one at a time bounds the total variation of the joint outcome distribution by $\min(1,\sum_j\eta_j)$. This uses contractivity through the remaining channels and the final measurement. The port must include the memory needed to justify the same channel bounds across the allowed history branches. Single-time outcome fits do not establish that requirement. The formal setting for testing multi-time quantum memory is described by [Pollock et al., Operational Markov condition for quantum processes](https://arxiv.org/abs/1801.09811).

## Interval reporting

For each final projector $E$, the slope of its expectation is bounded by $\lVert[H,E]\rVert/\hbar$. The spectral norm is at most the largest absolute row sum because $i[H,E]$ is Hermitian. The slope bound for a signed species difference is the sum of its two bounds. From the minimum mesh value subtract this bound times half the time spacing, plus the declared numerical allowance. A sample already below a threshold demonstrates failure of that requirement even without interpolation. See the [frozen test](TEST_SPEC.md) and [recorded samples](data/sensors.json).
