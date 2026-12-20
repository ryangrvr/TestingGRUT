# GRUT on a common clock

20 December 2026 · [Working theory](THEORY.md) · [Mobile action](MOBILE.md) · [Prior handoff](../routed_metric/HANDOFF.md)

Read the [first protocol](https://github.com/ryangrvr/TestingGRUT/blob/c0257a14ee5b35c7a162918dd2b4dd2a5a9f3c0d/research/reality_framework/grut_reciprocal_record_20261215/common_clock/PROTOCOL.md) and the [subsequent ten-carrier test](https://github.com/ryangrvr/TestingGRUT/blob/cf42dc605095e8553fbbcce1199c9bd11a05681e/research/reality_framework/grut_reciprocal_record_20261215/common_clock/CONFIRMATION.md). The latter commit contains the exploratory loading results. The added loop response and mobile-density theory came after that test. All results here are internal computations. No laboratory measurements have been made.

## 1. Survival and the cost of finding an old record

The earlier batch model used a prescribed schedule. Here a request and its replies actually traverse the graph. A switched original link costs a diagonal and an intact side, each requiring successful service. The deadline is 100 million units except in the stopped control. A run reaches its cap when the final birth and its updates finish. The pending count is the number of unresolved ports at that prefix. It need not be zero. The system follows one transaction at a time.

We count a damaged face whenever any of its original edges is displaced. The denominator is the number of already formed squares. With fewer than 100 completed faces, losing even one violates the criterion. Score continuously at graph changes and at the start of the final interval. A fixed prefix is observed for another 108 units. The last window is short alongside growth. All runs below used the same rank, base rates and seed sequence. Reusing seeds makes these comparisons paired.

| First 12 histories at 4,096 | Median time to cap | Median flips | Passed growth | Passed final 108 | Passed both |
|---|---:|---:|---:|---:|---:|
| Fixed 9 | 2,015,688 | 325 | 5 | 12 | 5 |
| Fixed 6 | 3,016,973 | 38,574 | 0 | 12 | 0 |
| Fixed 3 | 6,029,778 | 2,619,715 | 0 | 11 | 0 |
| Independent occupancy at half, matched service | 2,015,691.5 | 2,757 | 0 | 12 | 0 |
| Fixed 9 with 50% service outages | 4,016,066.5 | 609 | 3 | 12 | 3 |

All reached the cap without a duplicate. Four-bit signed offsets admitting magnitudes through seven stalled in 12/12, at a median 567 records. Stopping service at the outset left a median three records at time 5,000. No stalled run counted as a success. The 4,096-record reference comparison independently checked all admitted endpoints and the previous archive's first twelve stream hashes. [Paths](rest.json)

**Exploration.** On the next twelve seeds, 9, 10, 11, 12, 13 and 14 carriers passed both windows in 5, 12, 12, 12, 12 and 12 cases. The respective flip totals were 3,836, 580, 62, 4, 0 and 0. Fourteen makes all redirects impossible under five-mark qualification. Thirteen still allows two five-mark links. Choosing ten trades a larger stock for improvement without freezing movement. [Loading sweep](loading.json)

**Prospective check.** A live pass requires completion, no alias, at least one accepted flip, at least 99% intact faces throughout growth and the same condition for 108 more units. Before evaluating these samples we required ten to beat nine at both sizes, with at least 58/64 and 7/8 live successes.

| Size | Nine | Ten | Median time at ten | Accepted flips at ten |
|---|---:|---:|---:|---:|
| 4,096 | 28/64 | 60/64 | 1,818,304 | 2,880 |
| 32,768 | 2/8 | 7/8 | 22,146,680 | 41,788 |

At the smaller size 33 pairs favored ten and one favored nine. At the larger size the corresponding counts were five and zero. Both sample gates were met. All losses at ten took place during growth. This is a finite sample on the square-only dynamics. It does not certify a 90% population success rate or identify a fundamental filling. [Data](confirmation.json)

## 2. A charged field on the moving support

In the first six 64-site histories per filling, at birth 61 inject a circulation of magnitude 0.18 on the first closed square and set its first edge potential to 0.095. Run to completion and 108 further units. Use RK4 with intervals at most 1/128, ending steps at graph events. Log the realized proposals, decisions and births. Replay with a fixed shear or fixed reciprocal record, and with 1/64 and 1/256 steps. A clamped replay compares field response along the same events. It does not resample acceptance.

| Filling | Flips after injection, total | Median peak nonuniform shear RMS | Median endpoint difference with shear fixed | With record fixed |
|---|---:|---:|---:|---:|
| 3 | 108 | 0.002198 | 0.1360 | 1.3479 |
| 6 | 0 | 0.001607 | 0.0901 | 0.7801 |
| 9 | 0 | 0.001430 | 0.0652 | 0.4106 |

The endpoint norm uses every $D,B$ component, divided by the alternative endpoint norm. Phase differences over long trajectories can exceed one by this measure. These figures are neither transmission probabilities nor observed detector contrasts. Shear RMS subtracts its spatial average. Every history added at least three bonds after injection.

The largest absolute Gauss residual was $7.56\times10^{-15}$ or less. Evaluating the old flux entries on the new incidence gave up to 0.216619 on the same trajectories. The largest sampled energy imbalance after charging growth and switch work was $2.96\times10^{-7}$ of injected energy. Refinement to 1/256 changed the endpoint by at most $8.96\times10^{-6}$. Central differences on deliberately switched graphs checked all components of the force, with maximum error below $1.82\times10^{-11}$. [Field histories](live.json) · [Exact inverse, charge, cycle and canonical tests](carrier.py)

## 3. What the exclusion assumption costs

[Explicit subset enumeration](carrier.json) checks the hard counts and the finite thermal penalty $\eta$ per occupied mark. Summing over $j$ occupied marked places gives

$$
P_n(\eta)=\binom{C}{M}^{-1}\sum_j\binom nj\binom{C-n}{M-j}e^{-\eta j}.
$$

For nine carriers and ten marks the hard prediction is zero. At penalties 2, 4 and 8 it becomes $4.3391\times10^{-4}, 6.7036\times10^{-6}, 6.9833\times10^{-8}$ per bank. The hard five-mark and nine-mark values are $1/68$ and $1/48620$. Comparing two five-mark with two nine-mark banks gives 511,225 versus 256 under independent occupancy and one for a constant barrier. The nine-mark double event is exceptionally rare. Changing one side from five to six is a more tractable test.

**Finite mixing.** For an ordinary bank exchange each pair of places at rate $\gamma/(C-1)$. The marked occupancy $j$ increases at $\gamma(n-j)(M-j)/(C-1)$ and decreases at $\gamma j(C-n-M+j)/(C-1)$. The stationary law is hypergeometric. The decay time of its mean is $\tau=(C-1)/(\gamma C)$.

Restore an isolated pair of five-mark banks from a redirect at half filling. They begin with $j=0$. Prevent another change, wait, then offer one attempt with energy price two. The acceptance probability falls from 0.135335 at release to 0.002007 at one $\tau$ and 0.000029268 at equilibrium, a factor 4,624 from start to finish. A memoryless fixed barrier has no such recovery curve. This conditional probe differs from continuously allowing attempts. In the latter experiment, kill the joint process at $(0,0)$ at rate $0.1e^{-2}$. From an equilibrium start, the mean waiting time exceeds the rapid-mixing estimate by 0.276% at $\gamma=1$ and 27.56% at $\gamma=0.01$. Rapid equilibration is a substantive approximation.

**Alternative response.** A reservoir with independent occupations and activity chosen to match the mean at the prepared field gives a shape free energy $-3C\log(1-\rho+\rho e^{-\epsilon_0 x})$ in unit thermal energy. Its curvature there is $-3C\epsilon_0^2 f(1-f)$. At nine carriers and unit field the two squared low-frequency speeds become 0.499180 and 0.500000. A freely equilibrating bath and a propagating conserved current are different experiments.

## 4. Restoring the missing loop comparisons

Fix the birth tree as a gauge choice. On a connected graph the cycle dimension is $E-N+1$. [Integer elimination](loops.py) computes the exact rank of oriented square rows restricted to chords. The difference counts zero-curl potentials modulo gauge. A single new chord always gives one triangular independent circulation through earlier edges. The shorter-path rule retains every additional ring from a non-square admission, even if a later square makes it redundant.

| Median over confirmed supports | 4,096 | 32,768 |
|---|---:|---:|
| Dimensions missed by squares | 602 | 4,839 |
| Fraction missed | 11.64% | 10.58% |
| Peak extra traversals on one link using a basis of original detours | 14 | 35 |
| Peak with all shorter routes, before switches | 6 | 6 |
| Peak upper bound including redirected paths | 7.5 | 9 |

All 72 charts attained full rank with the extra rings. The longest retained short circuit had 12 edges. Each reference traversal reserves one possible use, counting every traversal of either redirected bond again on its compensating side. This bounds simultaneous demand even if signed traversals cancel. The maximum bound was ten, reached in three graphs. One slot per traversal is a resource convention. The figure excludes phase precision, temporary query storage, field calculation, service contention and the cost of the ordinary squares. [Rank and loads](loops.json)

**Repriced extension.** Use already discovered five-step paths. For a tree fallback, carry out a breadth-first search through old bonds. Charge the trips out and back to each queued site, each neighbor probe and the registration round trip. Store the closing edge at creation. The C++ process independently reconstructs and compares every ring to the Python calculation. The extra search uses storage beyond the 16-bit displacement cap.

| Ten carriers, same samples | 4,096 | 32,768 |
|---|---:|---:|
| Live passes after new charges | 58/64 | 7/8 |
| Median extra traversals | 224,654 | 2,029,606 |
| Median time to cap | 2,224,179.5 | 25,727,152 |
| Median peak search queue | 99 | 136.5 |
| Total accepted flips | 3,536 | 47,616 |

This diagnostic uses the same samples after seeing the first result. The extra loop energy vanishes at rest. In the new pulse runs the extended energy is active. The six three-carrier trajectories saw 113 post-injection flips, the six ten-carrier trajectories saw zero. One three-carrier sample needs a conservative load allowance of six and therefore exceeds a three-slot interpretation. The low-filling runs stress the field transfer, with no claim of a fully funded three-carrier device. The largest Gauss residual was $5.61\times10^{-15}$ or less. The largest relative work residual was below $4.86\times10^{-7}$ and the largest refined endpoint change below $1.19\times10^{-5}$. Omitting the extra magnetic terms on the recorded histories gave median relative endpoint changes of 1.3362 and 1.2560. These finite differences compel a separate check of continuum matching. [Extended results](completion.json)

## 5. Replay

The packet uses the sibling files [grow.cpp](../routed_metric/grow.cpp), [results.json](../routed_metric/results.json) and [calibration](../torsion_stitching_retention/tombstone_stitching_results.json). The run environment had g++ 14.2.0, Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The programs compile into temporary directories with assertions enabled. From the repository root run

~~~sh
set -eu
cd research/reality_framework/grut_reciprocal_record_20261215/common_clock
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
trial=$(mktemp -d)
for task in rest live loading confirmation loops completion
do
  python -B "$task.py" --jobs 6 --output "$trial/$task.json"
  cmp "$task.json" "$trial/$task.json"
done
for task in carrier continuum
do
  python -B "$task.py" --output "$trial/$task.json"
  cmp "$task.json" "$trial/$task.json"
done
~~~

Replays matched the eight outputs byte for byte here. Cross-platform floating results may differ. The comparisons use the saved confirmation and loop files only after comparing their regenerated outputs. No independent group has replicated these runs in this work. The continuum checks test an independent mathematical description, without claiming a numerical continuum limit of the growing graph.

Background for the methods includes [discrete Maxwell geometry](https://arxiv.org/abs/0707.4470), [stochastic thermodynamics](https://doi.org/10.1088/0034-4885/75/12/126001) and [instantaneous nonlinear optics](https://doi.org/10.1007/JHEP01(2023)039). These sources provide context, not experimental evidence for the proposed carrier law.
