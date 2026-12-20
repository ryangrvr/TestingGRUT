# Torsion, vacancy stitching and fixed-rate retention

19 December 2026. These calculations follow the [finite-bank and local-rank audit](../native_banks_and_axes/REPORT.md) at revision 4328fd51940acf031aea99fc544a9a0a392b968b.

| Test | Result |
|---|---|
| Weitzenböck coframe | The three-term spatial energy exactly supplies the held chart's linear vacuum stiffness. The finite bank still needs a physical source of local inertia and a symmetry for its uniform shape. |
| Tombstone stitching | Local connections can grow around a failed port. A uniform five-of-eighteen rule certifies rank selection on a graph with supplied vertex identity. A finite detour witness creates duplicate vertices in the local realization. |
| Fixed-rate metastability | An isolated barrier can protect a bulk density for an exponentially long time in an independent recorded model. Attractive defects invalidate that lifetime estimate. Finite paid repair delays growth of defects until stocks are spent. |

## 1. Spatial torsion and the finite bank

Use the sign convention in which the spatial Einstein energy is proportional to $-\int N\sqrt{q}\,{}^{(3)}R$. For a flat spin connection the torsion scalar is

$$
\mathbb{T}=\tfrac14 T_{aij}T^{aij}+\tfrac12T_{aij}T^{jia}-v_iv^i,
\qquad v_i=T^j{}_{ji}.
$$

With $e=\det e^a{}_i$, the continuum identity is $e\,{}^{(3)}R=-e\mathbb{T}+2\partial_i(e v^i)$. The connection has to be inertial in this identity. Local frame invariance of the constant-lapse pure-coframe action uses a boundary term. A covariant formulation transports the inertial connection as well. [Teleparallel identity and conventions](https://pmc.ncbi.nlm.nih.gov/articles/PMC5994224/) · [Covariant spin connection](https://arxiv.org/abs/1510.08432)

### Exact quadratic stencil on a held chart

At a flat background use $e^a{}_i=\delta^a_i+u^a{}_i$, $h=u+u^\mathsf T$, and the same staggered difference $\widehat k_i=2\sin(k_i/2)$ throughout. Polarizing the three torsion terms gives the metric stiffness of the existing linearized Einstein stencil while annihilating antisymmetric coframe rotations. Pure spatial relabeling in the symmetric description is a gradient plus a rotation. It is therefore null in the integrated quadratic form. The terms cancel in the Hessian, including mixed matrix elements against a rotation or relabeling. For $u_{12}=u_{21}=\phi(z)$ the coefficient is $+2|\Delta_z\phi|^2$. For $u=\phi\,\mathbf 1$ the coefficient is $-2|\Delta\phi|^2$ in three dimensions. The latter is the sign of the spatial *Hamiltonian* term $-e R$ with this convention and this coframe normalization.

| Side | Nonzero wave vectors | Maximum torsion versus Einstein Hessian defect | Lowest TT frequency in each polarization | Energy-weighted TT sum with local inertia |
|---:|---:|---:|---:|---:|
| 4 | 63 | $1.78\times10^{-15}$ | 1.414214 | 0.294118 |
| 8 | 511 | $3.55\times10^{-15}$ | 0.765367 | 0.294118 |
| 16 | 4,095 | $4.44\times10^{-15}$ | 0.390181 | 0.294118 |

The rotation and longitudinal and transverse relabeling nulls hold to $5.10\times10^{-15}$ or better on all modes. The curvature and shift constraints and their preservation hold to $6.79\times10^{-15}$ with the supplied DeWitt momentum form and scalar lapse term. These are linear periodic tests. A spatially varying lapse makes the divergence a bulk contribution, $2e v^i\partial_i N$. The conformal continuum control returns $-0.10908534$ for $-\langle Ne R\rangle$ and $-0.03283978$ for the bare $\langle Ne\mathbb T\rangle$. Adding the lapse-gradient term recovers the first number within $3\times10^{-17}$. Its linear piece supplies the scalar curvature constraint, since $\mathbb T$ itself begins at second order.

### Three meanings of relative bank locking

1. Keeping a local canonical momentum square $p^2/(2I)$ and using only the torsion scalar for shape stiffness gives a zero uniform harmonic curvature without subtracting a spring. The readout inertia $I=1.7$, scalar constraint, trace momentum correction and flat connection are inputs.
2. Differencing the entire separation lock removes its uniform momentum term as well as its spring. Then the inverse inertia has an extra $\widehat k^2$, and the energy-weighted sum is $\widehat k^2/(2I)$. At the lowest wave it falls from 0.588235 on side 4 to 0.044777 on side 16 and is zero at the uniform mode. Removing a gap this way loses the required long-wave residue.
3. Squaring finite witness momentum **operators** is a different model from squaring their coherent expectations. At pump 128 the literal local momentum square has coherent-product uniform curvature $-0.255906$ from quadrature variance. Its exact isolated-pair angular gap is 0.152112, its midpoint sum is 0.104045, and its neutral ground state uses half the pump. A literal relative coordinate square also measures neighbor variances: its unit-coefficient uniform product curvature is $-0.00169937$ at pump 128. In a separate exact two-site test, with site inertia 1.7, pump 12 and mismatch strength 1.7, a relative shape term shifts the uniform angular line from 1.128935 to 1.067699. The uniform spectral sum is 0.068634. The pair calculations concern the specified finite operators and their neutral-sector readout. The lattice result above concerns canonical tangent variables.

The relative lock also needs compatible transport. On a square with one fixed bank vector $v$, three links can be set to identity by gauge choice. The fourth then carries the loop rotation $U_\square$. The minimum over the intervening bank vectors of the sum of squared neighbor mismatches is $\lVert(1-U_\square)v\rVert^2/4$ by distributing the mismatch evenly along the four links. At rotation 0.125 the result is zero along the rotation axis and $0.00390117$ transverse to it. A full nondegenerate coframe covariantly constant around the loop would require $U_\square=1$. The observed transport holonomy and the flat inertial connection are physically distinct inputs in the tested construction.

[Held charts, lapse, holonomy and finite spectra](tegr_bank_coframe_results.json)

## 2. Vacancy bypass earns a connection and leaves vertex identity to be resolved

The signed port graph begins with a root and a local set of port pairs. An open receipt on one port may create a record. A rejected ballot stamps the port with a tombstone. A known square can certify the opposite endpoint through three existing edges. A surviving cube boundary can do the same through five existing edges. The algorithm mirrors known tombstones across a certified detour. When local certificates point to different endpoints it records the conflict. A rank change attaches a fresh signed-port patch, using an eight-try founding attempt at roots and occasional local proposals. Patch growth uses the stricter ballot below. Coordinates are entirely post-run measurements for the local arm. Different patches keep separate signed-port assignments.

The dedicated fixture reaches two steps down a nominal axis even after the first edge on the axis is blocked, by growing sideways and back. An independently prepared cube path closes a six-edge loop. A second fixture goes around a longer missing region. With the seven-edge existing path outside the five-edge witness limit, a proposal creates a new record for an address already occupied at the other end. Replacing this fixture by the perimeter of a sufficiently large rectangle puts the witness outside any fixed radius. This is an identity obstruction for a procedure which can see only bounded routes and creates a fresh vertex when it lacks a certificate. The percolation model with supplied identity applies once every unoriented bond has one shared receipt and equal endpoints are reliably identified.

### A common ballot for the three fixed ranks

Use corner proposals through rank two, so a rank-one seed can request its first rank-two extension. Use radius-two proposals above rank two. One attempt is the previously calibrated independent qualification within $10^9$ paired ticks. No angular resampling law is introduced. Given probability $p_k$ for a single qualification at rank $k$, use the same $b$ paid qualifications and the same minimum number $s$ of successes at every rank. The open probability is

$$
B_{b,s}(p_k)=\sum_{j=s}^b\binom bj p_k^j(1-p_k)^{b-j}.
$$

The calculations resample independent Bernoulli outcomes inside and across ballots. A hardware realization needs disjoint resources or an independence proof. The table propagates the archived simultaneous 99% sampling intervals with the finite-clock allowance through the binomial map.

| Ballot | Rank two | Rank three | Rank four |
|---|---:|---:|---:|
| Any of eight, point estimates | 0.59108 | 0.97315 | 0.59258 |
| Five of eighteen, point estimates | 0.03493 | 0.84217 | 0.03545 |
| Five of eighteen, conservative bounds | $\le0.15451$ | $\ge0.56612$ | $\le0.12061$ |

At the eight-try point estimates rank four percolates even within a square plane, as does rank two. Five of eighteen gives a selective operating point without requiring a numerical value for the cubic threshold. Rank three exceeds the square-plane bond threshold of $1/2$. Ranks two and four lie below $1/(2k-1)$, so a nonbacktracking path count gives exponential suppression by distance. The subcritical bound also applies to the new records in a fixed-rank port patch, since a birth leaves at most $2k-1$ new ports and a stitch creates no record. The infinite-cluster statement for rank three concerns the independent-bond graph with identified vertices. Supercritical independent bonds in that setting also give a positive-density infinite cluster and control of chemical distance. [Kesten's square-lattice result](https://sites.math.northwestern.edu/~auffing/papers/K12.pdf) · [Chemical distance in the supercritical model](https://www.stat.berkeley.edu/users/aldous/206-SNET/Papers/antal_pisztora.pdf)

### Box reference and genuinely local replay

With a supplied identity, all 24 rank-three five-of-eighteen histories reached a box face on each of sides 16, 32 and 64. No rank-two or rank-four history of that ballot reached a face. The eight-try rank-four runs at sides 32 and 64 hit the volume cap before the face, so their finite face count is censored. This behavior is consistent with the analytical result at the point probabilities.

For the local arm, side denotes the resource cap $L^3$ rather than an input lattice. The median fixed-rank-three graph at each cap contains these numbers of records and distinct audit addresses. The 3- and 5-edge witnesses produce the same kind of local bypass. The extra cube certificates reduce duplicate births on all three sizes.

| Resource cap $L^3$ | Median distinct addresses with square witnesses | Median distinct addresses with square and cube witnesses | Median duplicate addresses with square and cube witnesses |
|---:|---:|---:|---:|
| $16^3$ | 764.5 | 1,303 | 2,793 |
| $32^3$ | 1,535.5 | 3,036.5 | 29,731.5 |
| $64^3$ | 2,943.5 | 5,858 | 256,286 |

All 24 local fixed-rank-three histories hit the cap and all contain aliases. At the largest cap the variable-rank rule creates a rank-three patch with at least 64 distinct addresses and six-neighbor stars in 19 of 24 rank-one starts and 23 of 24 rank-four starts. These runs also carry aliases. A separate high-density control with open-port probability 0.97 leaves a median of 14,994.5 distinct addresses at the $64^3$ cap. All 12 controls have aliases at that probability. At probability 1, all 12 have 262,144 distinct addresses. High acceptance without identity resolution can multiply records mapped to the same address. Claims of indefinite cubic growth require coherence of the addresses as well as continuing birth.

[Tombstone fixtures, bond probabilities and rank-changing runs](tombstone_stitching_results.json)

## 3. A defect barrier changes the retention class of a specified dynamics

The motif is a degree-preserving swap of two original axial edges for two diagonals. Each independently controlled tile contains $4^3$ vertices and a switch spoils seven original squares. A box of $N$ vertices has $m=N/64$ tiles. The one-percent criterion allows $a=\lfloor 0.01(3N)/7\rfloor$ flips. All models here hold the base rate or Hamiltonian amplitude at $\gamma=0.1$ per tile.

### Coherent detuning and recorded independent dynamics

For one isolated Hamiltonian tile with a local energy difference $\Delta$, the maximum snapshot population of the defect is $4\gamma^2/(\Delta^2+4\gamma^2)$. Independent rotation gives a binomial count at each snapshot. For detuning above 0.32532 this upper bound is below the macroscopic allowance fraction $f=0.274286$. At $\Delta=0.5$ the tail bound on a snapshot violating the square criterion at side 64 is below $10^{-114}$. This is a statement about coherent snapshots. A measured trajectory requires an instrument or an explicit jump model.

In the recorded heat-bath model take $\beta_{\rm bath}=1$, uphill rate $b=\gamma e^{-\beta_{\rm bath}\Delta}$ and downward rate $d=\gamma+\gamma_{\rm heal}$. The larger downward rate consumes a separate supply when used. The stationary count is binomial with parameter $\pi=b/(b+d)$. If $\pi>f$, the large-volume crossing time is $-\log(1-f/\pi)/(b+d)$. If $\pi<f$, the recorded threshold time grows exponentially with tile count. Let $w_j$ denote the stationary binomial mass. A coupling that orders the clean initial state below a stationary state bounds the path probability of a threshold violation by

$$
\Pr_0(\tau\le T)\le \Pr_{\rm stat}(j>a) + T\,b(m-a)w_a .
$$

The first term accounts for a stationary start already over the threshold. The second counts recorded safe-to-unsafe crossings over the interval. An independent exact expression for the mean time from zero is

$$
\mathbb E_0\tau=\sum_{j=0}^a\frac{\sum_{i=0}^jw_i}{b(m-j)w_j}.
$$

These bounds give the common exponential rate $D(f\Vert\pi)$ per tile for the 99% path horizon by the binomial rate function. The calculation uses a killed generator to get the time directly near the crossover and evaluates large-time bounds in the logarithmic domain.

| Barrier at side 64, with passive independent tiles | Recorded path result |
|---:|---:|
| 0 | 99% horizon 3.63202 |
| 0.5 | 99% horizon 7.15880 |
| 1.0 | 99% horizon 22.37511 |
| 1.5 | 99% horizon exceeds $10^{43.04}$ |
| 2.0 | 99% horizon exceeds $10^{154.62}$ |

The exponential bound is for a fraction of independent switches. It requires a specified bath and recorded transitions.

### Interacting defects and paid repair

The independent switch model cannot describe cooperative folding. For a finite-range comparison, couple adjacent tile indicators via
$$
E=\Delta\sum_i s_i - J\sum_{\langle ij\rangle}s_i s_j,
\qquad J=\Delta/2 .
$$
A lone defect costs $\Delta$ and the entirely switched state has lower energy $\Delta-3J=-\Delta/2$ per tile. These switched motifs are a model of interacting defects. The fully switched state in this replay is defined by the tile variables. No identification with a native CP-12 hypercube chain is used.

The recorded Gillespie process uses a local Metropolis rate from the exact change in $E$ and adds finite-stock paid erasure at the stated rate. It checks the one-percent plaquette threshold immediately after every transition. A filled $2\times2\times2$ tile cluster is scored as a local droplet. It can still dissolve. At $\Delta=2$ a cube of switched tiles with edge length $l$ has energy $\Delta l^2(3-l)/2$ on the empty background. This makes the distinction between the single-defect cost and collective energetics explicit.

| Side 64, observation through 120 | Threshold violations | Median time among violations | Histories with a full eight-tile droplet |
|---|---:|---:|---:|
| $\Delta=0$, passive | 24/24 | 3.984 | 24/24 |
| $\Delta=1$, passive | 24/24 | 7.858 | 24/24 |
| $\Delta=2$, passive | 24/24 | 15.205 | 24/24 |
| $\Delta=4$, passive | 24/24 | 65.932 | 24/24 |
| $\Delta=6$, passive | 0/24 | — | 6/24 |
| $\Delta=2$, repair at 0.3 with four receipts per tile | 0/24 | — | 11/24 |

The last arm spent a median of 7,215 repair receipts and paid at least a median 216.5 energy units for uphill repairs. Lack of a threshold hit in 24 paths through 120 gives a finite observed window. It cannot certify a 99% horizon or a thermodynamic lifetime for this interacting law.

In the independent comparison, $\Delta=0.5$ and sustained healing at 0.3 give equilibrium defect fraction 0.1317. Limiting the local stock to 0, 1, 4 or 16 receipts gives large-volume crossing times of 8.07, 31.65, 111.60 and 424.70. These times come from a finite-state one-tile master equation and concentration of independent recorded paths. Each finite stock eventually runs out at positive defect creation rate, leaving the passive equilibrium fraction 0.3775. The resource and the interaction between defects are both material to any stability claim.

[Coherent, recorded and finite-stock results](fixed_rate_barrier_results.json)

## Replay

The archived runs use Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and g++ 14.2.0. The sparse first-passage roots are recorded to seven decimal places, within the resolution used in the tables. Run from this directory in the repository.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
trial=$(mktemp -d)
g++ -O3 -std=c++17 tombstone_stitching.cpp -o "$trial/stitch"
g++ -O3 -std=c++17 fixed_rate_barrier.cpp -o "$trial/barrier"
python -B tegr_bank_coframe.py --output "$trial/tegr_bank_coframe_results.json"
python -B tombstone_stitching.py --program "$trial/stitch" --output "$trial/tombstone_stitching_results.json"
python -B fixed_rate_barrier.py --program "$trial/barrier" --output "$trial/fixed_rate_barrier_results.json"
for result in tegr_bank_coframe tombstone_stitching fixed_rate_barrier; do
    cmp "${result}_results.json" "$trial/${result}_results.json"
done
~~~

The three archived result files reproduce byte for byte with this replay. The held-chart gravitational candidate, the selective independent-bond law, and the recorded defect models have explicit premises and measured adverse controls.
