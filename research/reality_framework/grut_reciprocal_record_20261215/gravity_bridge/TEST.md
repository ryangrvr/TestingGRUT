# Gravity bridge, gate 1: does the uniform shear cost energy?

22 December 2026. Written and pushed before the large pumps, the larger lattices and the converged eight-site check were computed.

## The question

A massless tensor wave needs two things from the grown network. Its long waves must keep a finite share of the response, and a uniform shear must cost nothing. The [last test](../torsion_stitching_retention/REPORT.md) found each alone. Local inertia with the three-term torsion energy kept the share, $5/17$ per polarization. The finite banks left a uniform gap, 1.17417 at pump 128. Differencing the bank lock removed the gap and the share together.

The proposal is to keep the torsion energy and the local inertia, and make the lock depend only on $g_+^{-1}g_-$, so that shearing both banks alike changes nothing. No counterterm is allowed.

## Three points settled before the test

1. **The recorded gap was not a truncation error.** The recorded pair calculation already used every state of the finite bank. A separate calculation here gives the same five gaps to six figures. There is no hidden basis error to find.
2. **The lock already has the proposed form.** With no pump limit it is an invariant of $SU(1,1)$, a function of $g_+^{-1}g_-$ alone, and equals the hyperbolic $K(\cosh d-1)$ of the working theory. Each pair is then a free particle on the hyperbolic plane, with energy $-K/\kappa+(\tfrac14+\rho^2)/2I$ for every $\rho\ge0$ and no gap. Only the finite pump breaks this.
3. **The lock is not the only thing that sees a uniform shear.** The torsion energy takes differences along fixed lattice axes. With a uniform metric $q$ both tensor waves have $\omega^2=q^{ij}d_id_j$, where $d_i=2\sin(k_i/2)$. Their zero-point energy per site,
$$\varepsilon(q)=\int\frac{d^3k}{(2\pi)^3}\sqrt{q^{ij}d_id_j},$$
changes when $q$ is sheared at fixed volume. An exactly invariant lock leaves this untouched, so it acts as a restoring force on the uniform shear. Earlier tests were harmonic about $q=1$ and could not see it.

## What was computed in development

Pumps up to 32,768; sides 4 and 8, where the floor in the table below came out at 0.4542 and 0.4574; and the eight-site check with two levels per wave pair, which gave 0.4134 against an estimate of 0.4124.

## Conditions

Units are $\hbar=c_T=$ spacing $=1$, with $I=1.7$ and $\kappa=16$ as before.

| Gate | Condition | Expected |
|---|---|---|
| **1a. Share kept** | The energy-weighted sum per polarization stays within 10% of $5/17$ for pumps 128 to $10^{15}$ and does not depend on side | pass |
| **1b. No uniform gap** | At pump $10^{15}$ and side 32, the bank part and the zero-point part combined are below 0.05 | **fail**, near 0.458 |

Gate 1 passes only if both do. These parts say why:

| Part | Condition | Expected |
|---|---|---|
| Banks close | The exact pair gap at pump $10^{15}$ is below 0.05 | pass |
| Banks close slowly | From $10^{12}$ the gap is within 10% of $\rho^2\arctan(2\rho)/\pi I$, and its local power falls from about $-0.30$ at pump 256 to between $-0.05$ and $-0.15$ | pass. No power law |
| Floor does not shrink | The zero-point gap at sides 16 and 32 is within 1% of the infinite lattice | pass |
| Floor is real | On eight sites the exact gap of the shear coupled to its 14 waves is within 5% of the estimate, and changes by under 0.5% from three to four levels | pass |
| Axes are the cause | Waves running at right angles to the sheared plane give zero, to $10^{-12}$ | pass |
| Speed law | $\omega^2=q^{ij}d_id_j$ from the full torsion energy, to $10^{-10}$ on 400 random shears | pass |
| Old failures return | The additive lock gives 0.152112 at pump 128. The differenced lock's share falls to 0.0448 at side 16 | pass |

The cross shear needs one more choice, how to average $d_xd_y$ onto common sites. Its floor is reported and not gated.

## Reading the result

If 1b fails because of the floor, bigger banks cannot help and a new form of the lock cannot either. Changing to connection variables on the same fixed axes would not by itself remove it, because the floor comes from the axes. Gates 2 to 4 are not started here. Gate 3 asks for a wave that stays massless at zero field, which this floor would already rule out for the same lattice.

The estimate keeps the leading order in $1/I$. The eight-site check is exact for the uniform shear and its waves with their speed law, and leaves out scattering between waves.
