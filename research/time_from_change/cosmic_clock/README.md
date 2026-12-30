# What makes a record, and what ends the burst?

Research note for Ryan and Claude Code • 30 December 2026 • Independent branch

I audited [the proposed law](https://github.com/ryangrvr/TestingGRUT/blob/68059d70f37af3a9ee6d0a430b448272e3d1d545/research/reality_framework/zero_and_one_20261230/LAW.md) at [68059d70](https://github.com/ryangrvr/TestingGRUT/blob/68059d70f37af3a9ee6d0a430b448272e3d1d545/research/reality_framework/zero_and_one_20261230/OUTSIDE.md). I kept its original predictions intact. A pair can produce a difference. For that difference to count as a remembered fact, something in the world has to carry it forward. The rate depends on how often the carrier is available.

**The strongest result is about the next era.** Either proposed power can end acceleration. Neither can keep the expansion close to the radiation law for even 0.051 e-folds if it continues unchanged. A simple change makes an energy-conserving transition possible. A second construction produces the identical expansion with no radiation. This gives us a way to tell what the next calculation must measure.

## 1. Does a witness make it cubic?

Consider M slots with j already organized. Sample distinct slots uniformly in order. The first two have to be organized. The last slot can carry the answer. Count ordered assignments, then divide by M(M−1)(M−2).

| Which slot can hold the result? | Eligible triples | Leading probability for large M, f=j/M |
|---|---:|---:|
| Any third slot | j(j−1)(M−2) | f² |
| A blank slot | j(j−1)(M−j) | f²(1−f) |
| An already organized third slot | j(j−1)(j−2) | f³ |

Direct enumeration in [order.py](order.py) checks every occupancy at M=5, 8 and 12. With exactly two organized slots, a blank can receive a record while a third organized participant is impossible. Allowing either of the original two to store a change gives another possible quadratic rule.

Three functions can be involved with only two scarce inputs. If the witness has availability h(f), the encounter rate scales as f² h(f) in this mixing approximation. The local logarithmic slope is 2 + d ln h/d ln f. A blank that fills gives slower growth as order accumulates. In particular f′=g f²(1−f) takes infinitely many steps to reach 1 from inside (0,1). A finite-time runaway does not follow from the existence of pairs.

These are opportunity counts. We still need to say what a successful write changes, what it consumes and how long it persists. Converting fraction to total also matters. Two independent copies have twice as many writes. A universal rate gO² for the total gives four times as many unless the copies interact or g scales with capacity. Explain which volume or horizon the rate counts. An encounter rate per second also needs conversion to a rate per e-fold.

**A decisive small check.** Start with two organized slots, at least one blank, and no outside log. Compare two balanced histories with identical final values of the inputs, then try to distinguish them from the remaining internal state. Compare to a blocked receiver. At the same count of pairs vary receiver availability independently. Count retained records per opportunity and include failed writes. A retained distinction with just two active slots refutes a requirement for three independently organized ones. To infer a cosmological exponent also establish how mixing and capacity scale with expansion.

Both powers leave O=0 exactly fixed. An initial S₀ and an initial positive O are different assumptions. Neither 0=1−1 nor 1=1×1 supplies a seed or distinguishes the powers.

## 2. What the proposed horizon equations actually fix

Use N=ln a increasing and primes in N. Assume a flat Einstein background, reduced Planck mass M_P, c=ℏ=1, and

    S = 8π² M_P²/H² = S₀+O,      O′ = g Oᵖ,     p>1, g>0, S₀≥0.

The assignment of every new unit of organization to exactly one unit of horizon entropy is an additional equality. A second-law inequality alone cannot set it. The radius here is the flat apparent horizon 1/H. A future event horizon, when it exists, obeys dR/dt=HR−1. Substituting R=1/H over an interval would force constant H. The expanding horizon used here needs its own operational interpretation of “outside.” See [Faraoni](https://arxiv.org/abs/1106.4427).

For O>0 put x=N_pole−N, q=1/(p−1), B=[(p−1)g]^(−q) and s=S₀/B. Direct integration gives

    O = B x^(−q)
    ε = −H′/H = S′/(2S) = q/[2x(1+s x^q)]
    ε₂ = (ln ε)′ = (q+1)/x − 2ε.

In the quadratic s=1 case acceleration ends at ε=1, x=0.366025. Expansion passes through the radiation value ε=2 at x=0.207107. At the formal pole O diverges and H tends to zero. The law cannot give the subsequent hot era unchanged.

**Bound independent of the entropy floor.** Since 1/x ≥ 2ε/q, we have ε′ ≥ 2(p−1)ε². For any band 0<ε_a<ε_b, the time spent in it obeys

    ΔN ≤ (1/ε_a − 1/ε_b) / [2(p−1)].

For a 10% band around 2 the upper bound is 5/[99(p−1)]. With s=1 the actual durations are 0.03563 and 0.01723 e-folds for two and three. With s=0 equality holds. These results apply only while the stated equation continues. They leave an inflation-only proposal viable. [A possible transition and its control](TRANSFER.md) test the missing step.

## 3. Direct waves at the archived pivot

I kept the four pivot offsets from [law.json](https://github.com/ryangrvr/TestingGRUT/blob/68059d70f37af3a9ee6d0a430b448272e3d1d545/research/reality_framework/zero_and_one_20261230/law.json). In particular the offset is to the pole. Distance to the end of acceleration is smaller by x_end. The canonical completion assumes Einstein gravity, one adiabatic scalar, unit sound speed and initial positive-frequency waves. The fluctuation dynamics and the history between the end and the hot universe are additional physics. No reheating or sky fit was made here.

| p | s | Leading n_s | Direct n_s | Direct r | Running α_s | −α_s/(1−n_s)² |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 0.964220 | 0.964683 | 0.002450 | −0.000624 | 0.50004 |
| 3 | 1 | 0.973194 | 0.973510 | 0.008270 | −0.000468 | 0.66718 |
| 2 | 0 | 0.965455 | 0.965296 | 0.136421 | −0.000607 | 0.50425 |
| 3 | 0 | 0.973669 | 0.973742 | 0.069311 | −0.000462 | 0.66948 |

The wave equation for the curvature amplitude or a tensor amplitude u is

    u″ + (3−ε+δ)u′ + [k/(aH)]² u = 0,    δ=ε₂ for curvature, δ=0 for tensors.

I used H*=a*=1 for shapes and ratios. The absolute scalar normalization is free. [All powers and checks](order_results.json) use the [specified starts and spacings](ORDER_SPEC.md). Primary start 500, stop 10⁻⁶ in k/(aH), with a five-point log derivative at spacing 0.25. The largest change across the specified final start comparison is 7.58×10⁻⁷, across the spacing comparison 1.2×10⁻¹¹ or less. A constant ε=0.01 check gives n_s=0.97979798, r=0.16, running zero to within 2×10⁻¹². These are numerical checks, with no bound on the uncertainty of the model. See [numerical inflation methods](https://arxiv.org/abs/2212.00529).

At leading order 1−n_s ≈ (q+1)/x, α_s ≈ −(q+1)/x² and r≈16ε. Eliminating x gives the last column ≈ (p−1)/p. This suggests a separate check of the shape if the running becomes measurable with adequate precision. It is shared with other [large-N models](https://arxiv.org/abs/1402.2059). It does not identify a microscopic holder.

The cited [CMB analysis](https://arxiv.org/abs/2512.10613) quotes 0.9682±0.0032, shifting to 0.9728±0.0029 with DESI, and r<0.034 at 95%. The two s=0 cases here exceed that tensor bound. Extending this statement to all powers would overreach. For example the builder's leading p=20,s=0 row has r≈0.00757, though its tilt is high. The data were known before choosing these checks. No preference between microscopic rules is inferred.

## Reproduction and scope

Run the following in this directory with Python 3, NumPy and SciPy. Each prints JSON. The Git history preserves specifications, implementation and raw results before the interpretation. These are exploratory tests.

| Check | Specification | Program | Archived output |
|---|---|---|---|
| [Later expansion and size](BACKGROUND.md) | [TEST_SPEC.md](TEST_SPEC.md) | `python3 clock.py` | [results.json](results.json) |
| Holder counts and wave propagation | [ORDER_SPEC.md](ORDER_SPEC.md) | `python3 order.py` | [order_results.json](order_results.json) |
| [Transition and no-bath control](TRANSFER.md) | [TRANSFER_SPEC.md](TRANSFER_SPEC.md) | `python3 transfer.py` | [transfer_results.json](transfer_results.json) |

There is still no derivation of a light bath, a fixed global size or an observation unique to GRUT. The later expansion calculation uses separate inputs. The early and late solutions have not been joined into one physical history.
