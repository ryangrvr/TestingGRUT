# Carrier mobilization and loop transport at the formed interface

Completed local comparisons can fund a later interface by releasing and routing unused stock. The interface starts without an allocation. On the 262,144-record support all 3,928 comparisons become fundable from the formed interior. Geography affects the cost of routing. Clock qualification still leaves transverse frame transport free. The original collinear qualifier gives zero boost rotation on every crossing plaquette. A controlled transverse twist changes the loop readout while preserving the qualifier data.

The grown support, frame pattern, prepared stocks, transport ports and receipt guards are inputs to these experiments. The pledge of carriers, finite communication schedule and independent loop tests are explicit. [Frozen tree and loop protocol](https://github.com/ryangrvr/TestingGRUT/tree/9fab68b659242552257ce6444308905196dfb500/research/reality_framework/grut_first_realization_20261213/seam_transport) · [Frozen distributed follow-up](https://github.com/ryangrvr/TestingGRUT/tree/80e667941406035f13ba29f34debe49ae8667afe/research/reality_framework/grut_first_realization_20261213/seam_transport)

## 1. What the critical exponent costs

Let $b=m-(d-1)$, $D_n$ be the relative rapidity, $\Gamma_n=\cosh D_n$, and $a_b(\beta)$ be the outward mean cosine under the stationary endpoint angular law. The earlier ray law gives $e^{\eta_n}=\tau_{n+1}/\tau_n$ for each endpoint's step. At repulsive $b>0$, $a_b(1)=b/m$ by the beta integral and $D_n-(2b/m)\log(\tau_n/\tau_0)$ has a finite limit. The exact unthrottled minimum hazard is
$$
q_\ast(D)=(1+e^{2D})^{-m}.
$$
Use a joint error proportional to $n^{-\nu}$ with $\nu>1$. The worst-case two-endpoint deadline satisfies
$$
T_n=\left\lceil \frac{\log(1-\sqrt{1-\epsilon_n})}{\log(1-q_\ast(D_n))}\right\rceil .
$$
As $D_n\to\infty$, the coefficient of $\log n$ in the deadline is asymptotic to $\nu\,4^m\Gamma_n^{2m}$. The repulsive phase has a finite positive pathwise limit for $T_n/[(\tau_n/\tau_0)^{4b}\log n]$. This is an asymptotic scaling within the stationarity or summably accurate clocks used in the theorem. [Peer phase and deadline](../link_access/REPORT.md)

The same powers control the expectation. Put $A=\max(b/m,0)$ and $X_n=\Gamma_{n+1}/\Gamma_n$. The ratio is in $[e^{-2\eta_n},e^{2\eta_n}]$. Its exact conditional mean differs from $1+2\eta_n a_b(\tanh D_n)\tanh D_n$ by $O(\eta_n^2)$. The product involving $a_b$ is at most $A$. The finite-clock coupling adds $O(\eta_n\epsilon_n)$ to this bound. A Taylor expansion on the bounded ratio interval gives, for any fixed $p>0$,
$$
\mathbb E[X_n^p\mid\mathcal F_n]\ \le\ 1+2pA\eta_n+O_p(\eta_n^2+\eta_n\epsilon_n).
$$
After division by $(\tau_n/\tau_0)^{2pA}$, the remaining multiplicative errors are summable. Thus $\sup_n\mathbb E[\Gamma_n^p/(\tau_n/\tau_0)^{2pA}]$ is finite. Using a larger moment makes the normalized deadlines uniformly integrable. For $b>0$, their means divided by $(\tau_n/\tau_0)^{4b}\log n$ converge to the finite positive mean of the pathwise limit. For $b\le0$, the means scale as $\log n$, with the limiting coefficient determined by the finite limiting $\Gamma$. The critical point is the distinct-frame regime with logarithmic mean per-stage demand in this qualifier family. Accumulating the expected budgets through stage $n$ gives order $n\log n$ for $b\le0$ and $n^{4b+1}\log n$ for $b>0$. Sustaining either sequence requires sources and delivery.

## 2. Opening the interface with released stock

The same-side comparisons need 19 ticks at each endpoint. The interface at prepared relative rapidity 1.3 needs 1,106 per endpoint at joint tolerance .01. Every local same-side link touching an interface vertex has exactly its comparison cost allocated. A link fully off the interface has a bank of 32 or 96 per endpoint. Every crossing starts with zero. Completion receipts release the unused allocation from the funded interior links. One tick unit represents two carrier slots at one endpoint. Both transport policies use the same released units.

The resident surplus $s_v$ and the desired crossing charge $d_v$ at a vertex obey the local conservation rule. For either side, every policy using these ports needs at least $\sum_v d_v$ usable units before it can fund all its crossing windows. This follows by summing the per-vertex ledger with closed crossing ports. A more local bound for any set $A$ is
$$
 B_{\mathrm{port}}\,|\partial A|\,t+\sum_{v\in A}s_v\ \ge\ \sum_{v\in A}d_v
$$
if it funds the requests in $t$ payload slots with per-edge capacity $B_{\mathrm{port}}$. The replay uses $B_{\mathrm{port}}=256$ tick units per port packet. The matched arm with stock held at the release sites funds zero crossings.

One constructive route sums signed balances along a same-side tree. For a child vertex $v$, let $S_v=\sum_{w\text{ in subtree }v}(s_w-d_w)$. A negative $S_v$ is its minimum import and a positive $S_v$ its maximum export. At the root take net export zero. Each vertex calls for all deficit-child imports and enough available-child exports to cover its own budget and assigned transfer. Feasibility follows from the subtree recursion $S_v=s_v-d_v+\sum_cS_c$. The two sweeps execute positive transfers upward and negative transfers downward. After both sweeps every retained allocation satisfies its own comparison charge. The schedule leaves unused stock where it remains available, and counts each edge's payload hops and packet actions. It concentrates traffic near the root.

The follow-up lets all interface sites with outstanding balances request stock. Each other vertex takes one nearest live request and records its predecessor using the already qualified ports. The basin requests only its actual grant and sends it inward. The delivered stock is held in escrow at the interface while unfilled sites issue the next request. When a side has enough aggregate stock, at least one request there is fully covered in each wave. If every basin held less than its outstanding request, the total would be too small on that side. The forest partitions requests, so no unit can be granted twice. This policy supplies a finite schedule from local advertisements, balance messages and transfers. Both policies have explicit staged payload counts. They have additional control, clock, transport and preparation costs.

The smaller stocked interior cannot pay the full interface on the first two supports. Both policies are subject to the same stock ceiling. The tree protocol defers the all-links attempt in those arms. The limits below are upper bounds when the full cut is short of stock. For the feasible arms the replay funds every crossing.

| Records | Crossings | 32-tick bank ceiling | 96-tick bank ceiling |
|---:|---:|---:|---:|
| 4,096 | 256 | 98 | 256 |
| 32,768 | 997 | 884 | 997 |
| 262,144 | 3,928 | 3,928 | 3,928 |

| Records | Interior bank | Tree payload slots | Request payload slots | Request waves | Request stock hops | Stock hop lower bound |
|---:|---:|---:|---:|---:|---:|---:|
| 4,096 | 96 | 12,395 | 460 | 9 | 1,403,472 | 1,144,500 |
| 32,768 | 96 | 93,133 | 1,121 | 15 | 5,182,142 | 4,279,835 |
| 262,144 | 32 | 742,858 | 19,643 | 66 | 96,598,790 | 71,273,983 |
| 262,144 | 96 | 586,873 | 815 | 9 | 18,028,521 | 16,610,377 |

The large support with the 32-bank setup drops from 611,889,036 tick-unit hops in the tree schedule to 96,598,790 in the request schedule. Its first distributed wave funds both ends of 2,663 crossings. At the larger bank the first wave funds 3,672 and nine waves fund all 3,928. Its total payload hop count is 8.54 percent above the closest-source lower bound. These are payload counts. The 66 request waves in the smaller bank arm also have 17,264,575 tree edges across the inventory and grant message passes, and the larger bank arm has 2,350,673. A full relay clock needs the solicitation and control operations as well as the payload slots.

The largest support starts with no dedicated interface units. In its 32-bank comparison, the released bulk stock is 10,460,580 units on one side and 8,783,684 on the other. Funding both ends of all 3,928 interface links delivers 8,688,736 units, the allocation for 17,377,472 carriers. The before-and-after ledger closes exactly. The post-delivery inventory pays each deadline if the crossing windows are run. Frames are frozen in these funding experiments. The movable unit is transferable preparation capacity. Its local conversion to two correctly prepared carriers and the relay actuator are supplied. The record sequence is local completion, returned allocation, delivered balance and available crossing comparison. Distinct gates explain how the latter becomes possible. A comparison's receipt number does not encode the many transport events that funded it.

## 3. The seam leaves transverse transport free

Use the Minkowski inner product with signature $+---$, and write $u^\flat$ for the covector of $u$. A standard pair boost taking $u$ to $v$ and fixing their common orthogonal space is
$$
 L(v,u)=I+2vu^\flat-\frac{(u+v)(u+v)^\flat}{1+u\cdot v}.
$$
It is the composition of the Lorentz reflections with timelike normals $u$ and $u+v$. For a plaquette $0\to1\to2\to3\to0$, form $H=L_{03}L_{32}L_{21}L_{10}$. It fixes $U_0$ and acts as a spatial rotation in the starting rest frame. A change of local frames conjugates $H$ at the starting node. This makes the rotation angle an invariant of the supplied maps.

There are 7,685 actual crossing plaquettes on the largest support. In the original prepared state all boosts lie on one axis. Transport out of and back into a side cancels, and every loop closes. In a control with noncollinear clock directions on the upper face, 3,841 plaquettes acquire the same $0.4481570133$-radian rotation and the other transverse family closes. The pair boost transports the tangent plane along a hyperbolic geodesic in response-velocity space. The noncollinear loop lies on a unit hyperbolic triangle with two equal rapidity sides 1.3 and included angle $\pi/6$. Its area gives the Thomas–Wigner angle. The matrix and the area agree within $1.6\times10^{-15}$ radians. The control has the same cross-interface deadlines and needs up to 222 ticks per same-side window. Its loop comparison uses the supplied marker transport at these frames. [Rapidity-space area and Wigner rotation](https://arxiv.org/abs/gr-qc/0501070)

On those same noncollinear endpoints use instead $L_{ji}=F_jF_i^{-1}$, where $F_i e_0=U_i$. Every closed-loop product telescopes to identity. That control provides an exact check against interpreting the boosts as a uniquely selected geometric connection. The qualifier depends on the endpoint clocks and the scalar projection of a ray. Full frame transport requires more than those observations.

An even tighter control keeps the original collinear states and both endpoint axes. Compose the central crossing's boost with a $0.125$-radian rotation in the common transverse plane and use the inverse going back. The twist fixes $U_i$, $U_j$ and the longitudinal axis. Hence $U_i\cdot K$ and $U_j\cdot K$ are invariant for every ray under that twist, the isotropic proposal and scalar hazard have the same meaning, and the qualification costs agree exactly. Four plaquettes sharing that link read $0.125$ radians. All other crossing plaquettes close. In general, an arbitrary rotation fixing the two clock vectors is invisible to those two scalar projections. The data therefore leave a transverse connection degree of freedom even with longitudinal calibration.

An internal readout for that freedom can carry a transverse marker and compare it with its initial orientation after the loop. For example, a calibrated qubit with transverse Bloch vector and a spin rotation by $\alpha$ about the longitudinal axis would flip the original transverse test with probability $\sin^2(\alpha/2)$. The twisted control gives $0.00390117$ on this specified readout. Realizing those link rotations from native interactions is a separate task. The replay evaluates the map and its required readout contrast.

## 4. Cross-check with an independently specified optical geometry

The earlier optical control supplies the spatial metric $q_{ij}=a(\chi)^{-1}\delta_{ij}$ in the reconstructed chart. At its central symmetry plane, reflection keeps a particular family of crossing plaquettes inside a totally geodesic plane. Write $\phi=-\tfrac12\log a(\chi)$. Parallel transport in that plane acquires the angle
$$
 \oint_{\partial P}(\partial_y\phi\,dx-\partial_x\phi\,dy)
 =-\int_P\Delta_{xy}\phi\,dx\,dy .
$$
The central plaquette on the finest support has angle $0.009959600$ radians under this connection. Its angle per coordinate area is $7.26055$, approaching the analytic central $7.16563$ as the chart spacing shrinks. The values on the two coarser supports are $8.45417$ and $7.50659$. Switching on this known optical connection is compatible with keeping the collinear clock frames, whose pair-boost holonomy stays zero. The noncollinear velocity control obtains a rotation on the native flat chart, even in the absence of the optical defect. These independently variable readouts distinguish frame transport in velocity space from curvature of the calibrated optical metric. [Formed optical law](../../grut_formed_geometry_seam_20261210/REPORT.md)

**Foundational status.** Endogenous allocation after local receipts works within the supplied transport and inventory model. The loop tests identify precisely which comparison is missing. A native geometry claim requires the dynamics of transverse transport, a physical common marker, and a comparison with an independently calibrated ruler or shear response on the same formed support. The measured shear response requires its own constitutive dynamics and a physical comparison to the transport maps. The results constrain the remaining seam while the native derivation and gravitational metric selection remain B/C.

## Reproduce

Use Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 with the pinned repository dependencies. The independent replays compare original and checked JSON bytes. The additional verification tested 456 conserved-inventory cases and checked the angle against an independent disk-area formula.


```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B seam_transport.py --output replayed.json
cmp results.json replayed.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B distributed_supply.py --output distributed_replayed.json
cmp distributed_results.json distributed_replayed.json
```

[Tree routing and loop source](seam_transport.py) · [Tree and loop results](results.json) · [Request source](distributed_supply.py) · [Request results](distributed_results.json)
