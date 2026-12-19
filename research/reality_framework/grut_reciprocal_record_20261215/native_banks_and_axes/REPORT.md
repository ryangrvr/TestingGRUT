# Finite carrier banks, variable local rank and fixed-rate retention

19 December 2026. Four calculations follow the [cubic coframe and parallel-clock replay](../coframe_frontier/REPORT.md). The base revision is 5faaa2e205921570f6a595755711f957a5f4ce5b.

| Test | Result |
|---|---|
| Coherent banks | The finite witnesses supply an intensive spectral weight. Their inherited separation energy has positive uniform shear curvature at every tested pump size. The controlled gapless reduction requires a counterterm and the previously specified geometric constraints. |
| Discrete proposals | The two-probe zero-drag condition holds to linear order near zero boost in rank three. Its nonlinear continuation depends on the alphabet and its orientation. |
| Variable rank | Both seeds can form cubic patches with corner proposals and repeated attempts. Radius-two proposals produce larger rank-three patches from rank four and leave rank one stalled at the tested budget. |
| Rewiring | The growing coherent snapshot bound uses a vertex-local exit amplitude that falls as $N^{-1}$. A separate finite-range process with a specified record of every jump has a size-independent bulk lifetime in the large-volume limit. |

## 1. A finite witness bank has a local shear response

A pair of coherent witnesses carries two midpoint shape components and their conjugate differences. Use the [finite pump ladder](../viability/finite_carriers.py) at $\hbar=1$, fixed initial excess $s=31$ and phase area $\kappa=(s+1)/2=16$. The raising matrix element at rung $n$ of a witness with pump $P$ is
$$
 r_n=\frac{\sqrt{(n+1)(n+2\kappa)(P-2n)(P-2n-1)}}{P}.
$$
At the empty rung the relative symplectic coefficient is $z_b=r_0^2/(2\kappa)=1-1/P$. It follows from the operator commutator $[C,C^\dagger]$ of the truncated ladder. The coefficient is state dependent on higher rungs and has exactly zero trace over the pump block. The normalized canonical commutator $[Q,P_Q]=i\mathbf 1$ cannot hold on that finite block since every matrix commutator has zero trace. A collective infinite-volume limit is a separate possibility.

For witness quadratures $x_\pm$ with opposite symplectic orientations, take $Q=(x_++x_-)/2$ and $p=\kappa J(x_+-x_-)$, choosing the sign of the quarter-turn $J$ to give $\{Q_a,p_b\}=z_b\delta_{ab}$ at the empty rung. A small coherent amplitude $\alpha_\pm$ gives $x_\pm=(r_0/\kappa)\alpha_\pm$ to first order, identifying each complex amplitude with a real pair. The inherited separation lock contributes
$$
 H_{\rm sep}^{(2)}
 =K\left[\frac{|\alpha_+|^2+|\alpha_-|^2}{\kappa}-x_+\cdot x_-\right]
 =\frac{K}{P-1}|Q|^2+\frac{1+z_b^{-1}}{4I}|p|^2,
 \qquad I=\frac{\kappa^2}{K}.
$$
The test isolates the separation term by removing the absolute shape potential. Uniform shear has the Hessian $2K/(P-1)$ even when every plaquette has zero linearized torsion. The Hessian is independent of volume at fixed $P$.

The numerical calculation uses $I=1.7$, which fixes $K=150.5882353$, and five pumps from 32 to 512. For the exact pair we diagonalize each fixed $n_+-n_-$ sector of the separation operator, verify that the lowest state is neutral and use the midpoint readout into both unit angular-charge sectors. A supplied subtraction $-K(n_++n_-)/(\kappa P)$ cancels the coherent quadratic curvature. Rescaling the corrected coherent Hamiltonian by $1/z_b$ and $Q,p$ by $1/\sqrt{z_b}$ recovers the specified canonical inertia. At $P=128$ the two controls give the following.

| Quantity | Inherited separation lock | With curvature subtraction |
|---|---:|---:|
| Coherent uniform curvature | 2.371468 | 0 |
| Coherent uniform frequency | 1.174171 | 0 |
| Coherent energy-weighted sum per polarization | 0.290680 | 0.294118 |
| Exact pair first angular frequency | 4.237075 | 4.115929 |
| Exact pair energy-weighted midpoint sum | 0.287013 | 0.285837 |

The exact pair comparison uses the subtraction before the coherent inertia rescaling. The first angular frequency survives the tangent cancellation. The exact spectral calculation concerns one pair. The lattice calculation uses its coherent reduction.

### Plaquette stiffness and matter stress

With three directed witness pairs per cubic cell, place their six midpoint components into a symmetric Gram perturbation $h$. Assign to outgoing direction $i$ the pair $(h_{ii},\sqrt2 h_{i,i+1})$, with cyclic indices and the coherence calibration above. A local $SO(3)$ frame can represent $q=1+h$ by $q=e^\mathsf T e$ near an invertible reference. This is a local choice of readout on the supplied chart. The transverse rotation receipt alone specifies a map between frames and provides no extra canonical momenta.

A positive fixed-frame plaquette energy built solely from the curl of $h$ has transverse-traceless (TT) stiffness and no uniform stiffness. It fails the spatial shift constraint. For real staggered momentum $d_i=2\sin(k_i/2)$, define $F_{ija}=d_i h_{ja}-d_j h_{ia}$ at the flat connection. On a pure shift $h_{ij}=d_i\xi_j+d_j\xi_i$, its variation is $F_{ija}=d_a(d_i\xi_j-d_j\xi_i)$. The normalized curl-square spectrum at momentum along $z$ is $(0,\frac12,\frac12,1,1,1)$ in units $c_T^2\widehat k^2$. It gives a strictly positive energy to a transverse pure shift. If instead the connection varies freely with only a torsion penalty in the smooth nondegenerate sector, the torsion-free spin connection sets that penalty to zero for every coframe. Additional curvature dynamics or constraints are needed in that construction.

The calibrated chart arm uses the previous linearized Einstein spatial stencil, the DeWitt trace term and the scalar and shift constraints. The result is two TT modes with $\omega^2=c_T^2\widehat k^2$ and sum $1/(2I)=5/17$ for $L=4,8,16$. Leaving in the inherited finite-pump curvature lifts the uniform gap to 1.174171 at all three sizes. In the calibrated arm, fixed transverse magnetic winding of density 0.37 gives uniform shape curvature $0.8B_0^2/4=0.02738$ at fixed volume. The flux orientation perpendicular to the deformed plane gives zero. The flux calculation is for a prescribed load on the same torus.

The matter hopping arm uses $q^{-1/2}D_U$ and the Gaussian gauge arm uses $q/\sqrt{\det q}$, with the same $q$ for both. Variations of the two spectral responses match their separate stress calibrations to $6.77\times10^{-10}$. Purely axial matter hopping gives exactly zero linear cross-shear response in this test. The two loaded TT trajectories in the calibrated control reproduce the previous matter and gauge force law and conserve total energy within $2.26\times10^{-11}$ over 12 time units. These are checks with the common Gram and corner couplings in the Hamiltonian. The separation lock and rotation receipts do not produce those couplings.

[Bank spectra, curl test and loaded trajectories](native_coframe_results.json)

## 2. What changes when proposals are finite

Let $z=n\cdot\hat\beta$ be the proposal cosine in the peer chart. With independent two-probe erasure, the finite proposal is reweighted by $(1-\beta z)^{-2}$. Its home-chart cosine after transport is $u=(z-\beta)/(1-\beta z)$. For a symmetric alphabet with weights $w_z$ the outward drift is exactly
$$
 b(\beta)=
 \frac{\sum_z w_z(z-\beta)(1-\beta z)^{-3}}
      {\sum_z w_z(1-\beta z)^{-2}}.
$$
With the rank-$k$ second moment $1/k$, the linear term is $(3/k-1)\beta$. In rank three and with the boost along an alphabet axis, the next term is $+\frac43\beta^3$ for axial proposals and $-\frac89\beta^3$ for corner proposals. At $\beta=0.8$, the axis-aligned drifts are $+0.73328,-0.47681,+0.21703$ for axial, corner and radius-two proposals respectively. Reorienting to the body diagonal gives $-0.47681,+0.59433,-0.23504$. An exactly aligned ray dominates the finite stationary sum as $\beta\to1$. When every ray is separated from the boost axis, the limiting home cosine is $-1$ on each ray. The continuous spherical change of measure cannot give an exact rank-only finite-alphabet law.

The replay compares equally weighted axial rays, body diagonals and distinct directions reachable by one or two axial steps. The last set counts each ray once. A fourth proposal set mixes axial and corner rays with total weights $2/(k+2)$ and $k/(k+2)$. These weights give $\mathbb E n_i^4=3/[k(k+2)]$ and $\mathbb E n_i^2n_j^2=1/[k(k+2)]$ for $i\ne j$, exactly matching the spherical fourth moment. In rank three the linear and cubic terms vanish for every orientation. At $\beta=0.8$ this mixture gives $+0.27852$ on an axis and $+0.33514$ on the body diagonal.

Each history starts from coincident frames. Two independent draws are made at each stage from the conditional stationary laws and mapped home with the full relative Lorentz transformation. Each frame moves by its determined proper step. The finite directions travel with their frame. The separate aligned control resets the relative orientation at each stage.

For each primary case the replay evolves 768 histories to seam age 32,768, with the existing maturity of 8,192 stages, gain 12,288 and worst-direction paired-clock rule. The table scores a pass by $10^9$ paired ticks and within the simulated age. It uses the conditional mean $1-\exp(-gA)$, where $A$ is the billed exposure accumulated after maturity. The separate Bernoulli draws in the archive give simultaneous 99% intervals, expanded by the 0.01 coupling allowance for the finite renewal clock.

| Alphabet | Rank 2 | Rank 3 | Rank 4 |
|---|---:|---:|---:|
| Axial | 0.09821 | 0.16418 | 0.26397 |
| Corner | 0.10576 | 0.33555 | 0.25151 |
| Radius two | 0 observed | 0.36376 | 0.10617 |
| Fourth-moment mixture | 0 observed | 0.20514 | 0.10711 |

The rank-four axial estimate exceeds the rank-three axial estimate. Radius two orders the three ranks as desired within the readout window. Its adjusted rank-three interval is $[0.27178,0.41962]$ and its adjusted rank-four interval is $[0.05027,0.15002]$. The previous certified high-gain strip requires a larger rank-three pass rate and an all-time bound on the rank-four tail. Matching the fourth moment lowers the observed rank-three pass rate relative to radius two. The reset control changes even the relative order of ranks. For corner proposals, its rank-two estimate is 0.91648 and its rank-three estimate is 0.63856.

[Angular sums and finite-clock comparisons](discrete_sphere_results.json)

## 3. Growth from local rank, without a global chart

Each preparation has one root with one or four local port labels. At an existing patch, a new record is formed only if all required parent squares close on that same new record. A rank-change move attaches a connected fresh patch with one new port label or one fewer label. It keeps the already certified squares of the parent patch. Coordinates are reconstructed after the run to verify that each patch is an induced downset. No list of sites in an external lattice is consulted in growth.

The seam acceptance is drawn from the measured $10^9$-tick stationary calibration at the proposed local rank and uses the same gain and maturity across ranks. Each port may spend one attempt or eight independently paid attempts. The calculation resamples local outcomes under a uniform scheduler and uses 384 records and at most 2,048 local attempts per run. The kernel still assigns local axes a Euclidean/Lorentz direction algebra of the current rank. Growth supplies the port sets and their graph incidence. The comparison rule supplies their geometry.

| Proposal set | Seed rank | Attempts per port | Median total records | Median largest rank-three patch | Runs with a 64-record or larger rank-three patch and an interior six-neighbor star |
|---|---:|---:|---:|---:|---:|
| Axial | 1 | 8 | 1 | 0 | 0/48 |
| Axial | 4 | 8 | 384 | 11 | 0/48 |
| Corner | 1 | 8 | 1 | 0 | 10/48 |
| Corner | 4 | 8 | 384 | 45 | 9/48 |
| Radius two | 1 | 8 | 1 | 0 | 0/48 |
| Radius two | 4 | 8 | 384 | 119 | 40/48 |

All twelve one- and eight-attempt arms are archived. No one-attempt arm meets the rank-three bulk criterion. The rank-four radius-two arm reaches the record cap on all 48 eight-attempt runs, and its median fraction of all records in rank-three patches is 0.828. The largest rank-three patch has 276 records. The largest other-rank patch over those 48 runs has 51. Rank one stalls in all radius-two runs because its first rank-two seam has no passing samples within the assigned window.

The one-shot parent rule has a precise bottleneck. In a patch of finite rank, each pure-axis ray can extend only from its own previous record. A permanently failed receipt on that ray bounds the permitted coordinate along the entire downset. With independent pass probabilities bounded by any $p<1$, each ray almost surely encounters a failure. The patch then has finite volume because each coordinate has a finite ceiling. Repeated independent receipts at fixed maximum count $a$ have a failure probability of at least $(1-p)^a>0$ per extension. They raise the finite-window growth rate and leave the finite-volume conclusion for any single patch. The theorem concerns the stated parent rule, where all port directions share the same root and every next record needs all of its predecessors.

[Variable-rank outcomes and graph checks](endogenous_rank_results.json)

## 4. Local rewiring amplitude and all-time retention

With $N=L^3$, $Q=3N$, $S=\binom N2$, the native elementary coherent swap has magnitude $\gamma/S$. In the prepared neutral graph with empty matter and electric records, a vertex has six original links and each can be swapped into $S-Q$ vacant labels. These exits have distinct destinations. The norm for leaving the sector with all six originally incident links is
$$
 \Gamma_{\rm loc}=\frac{\gamma}{S}\sqrt{6(S-Q)}.
$$
A compatible matter preparation can forbid some of these moves. The expression is the exact empty-preparation short-time coefficient, with local loss probability $\Gamma_{\rm loc}^2t^2+o(t^2)$. For any change of the vertex star, include another $(Q-6)(N-7)$ destinations in the squared norm. That coefficient falls from $9.5120\times10^{-4}$ to $1.8688\times10^{-6}$ between $L=8$ and $64$. The corresponding whole-graph norm is $\eta=\gamma\sqrt{Q(S-Q)}/S$. At fixed $\gamma$, the two vertex coefficients scale as $N^{-1}$ and the graph coefficient as $N^{-1/2}$. The earlier arbitrary-matter time guarantee $\arcsin(0.1)/\eta$ grows because the local coherent exit amplitude decreases. Rescaling $\gamma$ to fix $\Gamma_{\rm loc}=0.1$ makes this particular snapshot guarantee shrink as $N^{-1/2}$. The rescaled law's actual lifetime depends on its quantum dynamics.

For a joint probability along a measured quantum history, a series of $m$ inspections of the original graph at equal intervals $\Delta=T/m$ gives a lower bound $\cos^{2m}(\eta\Delta)$ for the history of only successful inspections, when $\eta\Delta\le\pi/2$. After a success, the state still lies in the original graph sector and its matter state may differ. The product follows from the same norm bound each time. At the native single-snapshot 99% bound, 16 inspections give at least 0.999373 and 256 give at least 0.999961. These probabilities concern that particular monitoring procedure.

For a finite-range comparison, place one switch in each disjoint $4^3$ tile. A switch replaces two parallel original edges of one face with two diagonals, preserving degrees and destroying exactly seven original squares. The switch amplitude in the coherent product control is 0.1 per tile. Its instantaneous exact-adjacency survival is $\cos^{2m_{\rm tile}}(0.1t)$, with $m_{\rm tile}=N/64$. A separate recorded telegraph process flips each tile at actual rate $\lambda=0.1$. With $j$ flipped tiles, the birth and death rates are $\lambda(m_{\rm tile}-j)$ and $\lambda j$. Killing the generator above $j=\lfloor0.01(3N)/7\rfloor$ scores the path event of maintaining at least 99% of original squares at every time through $T$.

| Side | Native $\Gamma_{\rm loc}$ | Native 99% snapshot guarantee | Guarantee with fixed $\Gamma_{\rm loc}=0.1$ | Local coherent 99% exact-adjacency time | Local recorded 99% probability of all-time bulk retention through |
|---:|---:|---:|---:|---:|---:|
| 8 | $6.733\times10^{-4}$ | 9.299 | 0.06260 | 0.3544 | 0.6378 |
| 16 | $8.452\times10^{-5}$ | 26.188 | 0.02213 | 0.1253 | 1.9034 |
| 32 | $1.057\times10^{-5}$ | 74.030 | 0.00783 | 0.04431 | 3.0762 |
| 64 | $1.321\times10^{-6}$ | 209.375 | 0.00277 | 0.01566 | 3.6320 |

For independent recorded tiles the flipped fraction concentrates uniformly over a bounded time interval about $(1-e^{-2\lambda t})/2$. Uniform concentration follows by using a finite grid of times and bounding the fraction of tiles that flip anywhere within each grid interval. The all-time bulk threshold in the thermodynamic limit is therefore $T=-\log(1-2\times0.01\times3\times64/7)/(2\lambda)=3.97669$. At $L=64$ and $T=4$ the measured-process path survival is 0.43315 and the corresponding snapshot probability is 0.44159. This control tests the effect of holding a local rate fixed. Cubic stability for a native finite-range coupled law would require its own dynamical estimate.

[Rewiring bounds and recorded first-passage results](rewiring_trajectories_results.json)

## Reproduce

Use Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and g++ with C++17. Run from this directory in the repository. The replay uses no fitted rank-specific growth gains.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
replay=$(mktemp -d)
g++ -O3 -std=c++17 discrete_seam.cpp -o "$replay/discrete_seam"
for kind in axial corners radius2 moment_mix; do
  if [ "$kind" != moment_mix ]; then
    for rank in 1 5 6; do
      "$replay/discrete_seam" "$rank" "$kind" 256 32768 0 > "$replay/d${rank}_${kind}_transport.txt"
    done
  fi
  for rank in 2 3 4; do
    "$replay/discrete_seam" "$rank" "$kind" 768 32768 0 > "$replay/d${rank}_${kind}_transport.txt"
    "$replay/discrete_seam" "$rank" "$kind" 256 24576 1 > "$replay/d${rank}_${kind}_aligned.txt"
  done
done
python -B native_coframe.py --output "$replay/native_coframe_results.json"
python -B discrete_sphere_check.py --samples "$replay" --output "$replay/discrete_sphere_results.json"
python -B endogenous_rank.py --samples "$replay" --output "$replay/endogenous_rank_results.json"
python -B rewiring_trajectories.py --output "$replay/rewiring_trajectories_results.json"
for result in native_coframe discrete_sphere endogenous_rank rewiring_trajectories; do
  cmp "${result}_results.json" "$replay/${result}_results.json"
done
~~~

The four files reproduced byte for byte on a second execution. The bank and growth results are effective reductions of prepared sectors. The fixed-rate experiment specifies its jump records.
