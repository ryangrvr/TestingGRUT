# Can a pair write into what is still available?

Exploratory extension • 30 December 2026 • [Specification](TRANSFER_SPEC.md) / [Script](transfer.py) / [Raw numbers](transfer_results.json)

The [original law](README.md) needs a change to produce a sustained radiation era. I tried one possible meaning of the third role. A pair can write if it draws from a resource that has yet to be converted. This is an explicit new assumption, chosen after seeing the problem.

## A smooth transfer with no new fitted constant

Take the quadratic s=1 example. Write z=O/S₀ with S₀=1/g. Here z is an order ratio, unrelated to cosmological redshift. Use primes in N=ln a. Treat the total energy as a vacuum-like component of pressure −ρ_v and radiation of pressure ρ_r/3. Suppose the probability of finding an available resource is the vacuum energy fraction 1−y. This sampling rule and the assignment to the two components need a microscopic explanation.

    y = ρ_r/(ρ_v+ρ_r)
    z′ = z² (1−y)
    ε = z′/[2(1+z)] = 2y

The first ε expression uses the horizon formula. The second uses the flat Friedmann and continuity equations. There is no external supply. The equations imply

    y = [z/(z+2)]²
    H²/H_i² = 1/(1+z) = T
    N − N_end = 1/z_end − 1/z + ln[(1+z)/(1+z_end)]/4
    z_end = 2+2√2.

For small positive z the gain approaches z². It is exactly zero at z=0. For large z the gain approaches 4z, and y approaches one. The divergence at finite N disappears. This model covers only the early transition. It lacks the later dust and accelerated eras.

Let v and r be the two densities divided by the initial limiting density 3 M_P² H_i². Then T=v+r, v=4T²/(1+T)². The exchange per e-fold is

    v′ = −Q,     r′ + 4r = Q,     Q = 8 v y/(1+T) ≥ 0.

This is a homogeneous energy ledger consistent with covariant conservation in an expanding background. It is not a claim of conserved total energy in a comoving box. After acceleration ends, y rises from one half to 0.99 in **1.26051 e-folds**, a factor of about 3.53 in scale. With a_end=1 the late comoving radiation energy divided by the end density tends to exp[2(√2−1)] ≈ 2.28971447. The normalization H_i still needs input. The number 4 is inherited from ordinary radiation. This is related to the established idea of a [decaying vacuum](https://arxiv.org/abs/1412.5196). No priority claim.

The first analytic inverse hit the solver iteration limit across 28 decades in z. Replacing the root variable with ln z retained the endpoints and tests. I integrated log densities from z=0.02 to 12 e-folds after the end and compared with the inverse at 1,302 points. Relative total error was below 4.8×10⁻¹³. The normalized continuity residual stayed below 9×10⁻¹⁶. No negative transfer was found. The late ratio agreed within 2.1×10⁻¹². This checks the background mathematics.

## Two ways this could fool us

**1. A single perfect fluid would be unstable.** If the pressure is purely a function of total density, then sound speed squared is

    dP/dρ = [1 − 32 T/(1+T)³]/3.

It is negative throughout acceleration, from T near one to T=3−2√2. A simple single barotropic fluid therefore has a short-wave gradient instability. This does not decide the behavior of two interacting components. Their momentum transfer and entropy fluctuations have yet to be defined.

**2. The identical expansion can occur without any radiation.** In reduced Planck units take a canonical scalar alone, u=z/(z+2), and

    φ = ln[z/(2√(1+z))],     φ′ = 2u,
    H(φ) = H_i exp[−asinh(exp φ)],
    U(φ) = H(φ)² [3 − 2 exp(2φ)/(1+exp(2φ))].

The energy equation and the scalar equation φ″+(3−ε)φ′+U_φ/H²=0 hold. A complex-step derivative checks the latter at all five prescribed points to within 10⁻¹⁵ in these units. It has a rolling field whose pressure approaches a third of its density. There are no radiation particles in this example. A hot bath cannot be inferred from the expansion or pressure alone.

## What would change the verdict

Specify what absorbs the energy and how momentum passes to it. Start with a positive seed of organization and give the energy carriers their own state. Calculate an actual radiation occupation and its approach to equilibrium independently of H. A definition y=ε/2 applied to the output would award the no-bath scalar exactly the same success. Require that control to fail. Check short-wavelength stability of the same equations. Only then transport the perturbations across the transition and recalculate the pivot. The frozen predictions from the original pure power are not predictions of this variant.
