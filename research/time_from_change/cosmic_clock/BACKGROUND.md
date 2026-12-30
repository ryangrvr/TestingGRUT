# A clock made of two contents of the world

30 December 2026 • [Specification](TEST_SPEC.md) / [Script](clock.py) / [Raw numbers](results.json)

This was the earlier calculation on this branch. The builder's [three-era description](https://github.com/ryangrvr/TestingGRUT/blob/68059d70f37af3a9ee6d0a430b448272e3d1d545/research/reality_framework/zero_and_one_20261230/THEORY.md) reaches the same internal clock. This is a consistency check and a separate, limited test of a proposed size. It does not derive the later universe from [the law for the burst](README.md).

## A closed update

In flat homogeneous Einstein cosmology take separately conserved radiation, pressureless matter and a positive constant vacuum density. With nonzero matter and radiation define

    x = ρ_m/ρ_r,     K = ρ_Λ ρ_r³ / ρ_m⁴.

Then x scales as a and K is constant. The normalized shares are proportional to (1,x,Kx⁴). This script's K is the square of the coefficient multiplying x² in the hyperbolic description. For a positive expansion factor b, multiply the shares by (1,b,b⁴) and normalize. Updates compose by multiplication, have inverses, and fix each pure state. For shares f_i and powers n=(0,1,4),

    df_i / d ln x = Σ_j (n_i−n_j) f_i f_j.

Each transfer in fraction space cancels its reverse. This sum concerns fractions rather than physical conversion of fluids. The all-zero vector has no normalization. The arithmetic identities alone also permit different powers.

Let Y=√K x²/√(1+x), X=√(1+Y²). Then X²−Y²=1. The variable θ=2 asinh Y satisfies

    cosh θ − 1 = 2Y²,     dθ/dt = H_Λ [3 + 1/(1+x)].

This retains the two sides throughout the three eras. Their rate now varies with the matter-to-radiation ratio. Neither the density dilution powers nor the flat gravity equation follows from the two identities. The mapping is reversible, so it has no built-in direction of memory.

## Comparison to distances

I used [Planck 2018 VI](https://arxiv.org/abs/1807.06209), rounded H₀=67.4 km/s/Mpc, Ω_m=0.315, z_eq=3402, z*=1089.92. Ideal radiation with Ω_r=Ω_m/3403 simplifies neutrinos. K=5.5174×10⁻¹¹. The acceleration transition at 2Kx⁴=x+2 occurs at redshift 0.63172, lookback 6.0975 Gyr. The age is 13.7907 Gyr. At that onset 2Y²=1.000479, so exact equality to one would neglect radiation.

Compare the dimensionless D_M/D_H = H(z) ∫₀ᶻ du/H(u) with all six anisotropic points in [DESI DR2 II, Table IV](https://arxiv.org/abs/2503.14738). The data were known. No parameters were fit to these points.

| Sample | Redshift | Reported | Calculated | Residual in reported σ |
|---|---:|---:|---:|---:|
| LRG1 | 0.51 | 0.622 ± 0.017 | 0.5937 | -1.667 |
| LRG2 | 0.706 | 0.892 ± 0.021 | 0.8776 | -0.688 |
| LRG3+ELG1 | 0.934 | 1.223 ± 0.019 | 1.2518 | 1.518 |
| ELG2 | 1.321 | 1.948 ± 0.045 | 1.9965 | 1.077 |
| QSO | 1.484 | 2.386 ± 0.136 | 2.3505 | -0.261 |
| Lya | 2.33 | 4.518 ± 0.097 | 4.5475 | 0.305 |

Changing just the exponent of the third weight to 3, 4 or 5 at the same present shares gives diagonal sums of squared standardized residuals 14.925, 6.877 and 14.163. These are descriptive and do not use a survey covariance or assess a likelihood. This exponent differs from the early order-law power. The internal checks in the script all agree to better than 3×10⁻¹⁵. The result for 4 is the conventional flat background in other variables.

## What size follows?

A flat cubic three-torus has a freely adjustable present comoving loop length L. Changing L leaves the preceding homogeneous ratios unchanged. Isolation, compact spatial topology and positive curvature are distinct claims.

I tested one extra hypothesis. Launch two opposite null fronts from one point along a shortest loop, extrapolating only the hot history back to a=0. Require first encounter at the transition to acceleration. This fixes L=2χ(hot origin to onset)=76.756 billion light-years. A single signal returning to its start would allow only half that. The distance to last scattering χ* is 45.218 billion light-years, giving L/(2χ*)=0.84873 and a predicted matching-circle radius of 31.93°. The 16 input corners specified beforehand give 0.84249–0.85497. A 10 billion light-year loop would give 0.11058.

For this shape [Planck XVIII](https://arxiv.org/abs/1502.01593) requires more than 0.97, or 87.72 billion light-years with this calibration. The [COMPACT](https://arxiv.org/abs/2211.02603) comparison at 0.985 gives 89.08. The earliest permitted encounter of the two fronts would be at most 2.10 or 1.51 Gyr ago respectively. With constant positive vacuum a front can cover only 62.81 billion light-years from the extrapolated hot origin to infinite future.

**Reject the proposed timing under this launch condition.** An earlier phase contributing another 5.48 or 6.16 billion comoving light-years per front would reach the respective thresholds. The new inflation proposal changes the travel history. These numbers do not exclude a compact universe or predict its size in that proposal.
