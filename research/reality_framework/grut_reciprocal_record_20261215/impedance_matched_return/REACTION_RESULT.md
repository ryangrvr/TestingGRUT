# When the wave can move the gate

[Protocol](REACTION.md) · [Solver](reaction.py) · [All 72 trials](reaction.json) · [Network comparisons](REPORT.md)

**At fixed initial wave energy, its distribution can decide whether a gate opens on time.** This calculation allows the field to do work on a mechanical coordinate and receive it back. It isolates one replacement. The neighboring network, the mechanical search and the charged field from the other experiments are absent.

![Linked oscillator profiles and the resulting gate arrivals](gate.png)

## One closed Hamiltonian

Use the speed-limited line, with $l$ private legs, endpoint masses one and intermediate masses $l/486$. Let $x$ be the pilot's occupation between zero and one, $P$ its momentum and $M_s=9a^2/(2\cdot486)$ its mass in the carrier time coordinate. Subtract the fixed rest energy. In wave coordinates normalized to energy units, the Hamiltonian is

$$
H=\frac{P^2}{2M_s}-\frac{x}{2}+H_w,\qquad
H_w=\sum_{j=0}^l\frac{\pi_j^2}{2m_j}
+\frac{(\phi_l-\phi_0)^2}{2}+w(x)B,
$$

$$
B=\frac12\left[l\sum_{j=1}^l(\phi_j-\phi_{j-1})^2-(\phi_l-\phi_0)^2\right]\ge0,
\qquad
w=1-\frac78\sin^2(\pi u/2),\quad u=\frac{\sqrt{1+8x}-1}{2}.
$$

These are positive harmonic stage energies with the mechanical energy of the earlier ramp. We keep this oscillator law even for large displacements. The [work identity](DERIVATION.md#an-exact-work-law-for-a-moving-finite-replacement) gives

$$
P'=\tfrac12-w_x B,\qquad H_w'=w_x x' B,\qquad H'=0.
$$

The spring contribution to the pilot force is nonnegative because $w_x\le0$. It opposes withdrawal. It assists motion on the way back. An interpolated profile has $B=0$ at that instant. A bent profile can have a large $B$ even when both endpoints are at rest. Pressure compensation, the path and the pilot are supplied. The energy account closes for this particular Hamiltonian.

Launch at $x=1$ with $P<0$ and kinetic energy $9/16$. This leaves energy $1/16$ in the moving part at $x=0$ in the absence of a field. At zero reflect the pilot elastically to model denied passage at the lower gate. If $P$ reaches zero first, keep that early turn as a failure. Stop at the first return to one and compare the elapsed time with a centered hand of period $T_0=6a/\sqrt{486}$. Its full aperture width is $1/18$ of a period, so its half width is $1/36$. The hand only scores arrival. It supplies no work.

## A sufficient return bound for every initial wave shape

Let $E=H_w(0)$ at launch, and suppose there is no external drive. Positivity implies $0\le wB\le H_w$. During withdrawal $w$ increases from $1/8$ toward one, so $H_w$ is nondecreasing while $H_w/w$ is nonincreasing. Thus $E\le H_w\le 8E$. Energy conservation gives

$$
K(x)=\frac1{16}+\frac{x}{2}+E-H_w\ge \frac1{16}+\frac{x}{2}-7E.
$$

For $E<1/112$ the pilot cannot turn early. On the return $w$ decreases, so the same ratio inequality gives $H_w\ge E/8$ and $H_w\le8E$. The pilot's kinetic energy on both legs is bounded by the empty trajectory with offsets $-7E$ and $+7E/8$. Integrating $ds=\sqrt{M_s/(2K)}\,|dx|$ over both legs yields

$$
f(7E/8)\le T/T_0\le f(-7E),\qquad
f(v)=2\left(\sqrt{9/16+v}-\sqrt{1/16+v}\right).
$$

The factor $M_s$ cancels. The aperture requires $35/36<T/T_0<37/36$ for this first-period guarantee. The upper time bound is the restrictive one. Solving both inequalities gives the sufficient condition

$$
\boxed{\displaystyle E<\frac{39785}{28387584}\simeq0.001401493.}
$$

This is an energy in **one pilot's units**. It guarantees full withdrawal and timely return for the isolated spring Hamiltonian for arbitrary initial phases and momenta, independent of $a$ and $l$. It is conservative. It is neither a measured transition energy nor a bound on concurrent repairs in a driven network. At $E=1/1024$ it gives $0.99773<T/T_0<1.01900$. The zero-energy case follows directly without dividing by $H_w$.

## Deliberately excite the internal mode

Use all eight combinations of $a=5,23$ and $l=3,5,7,9$. Start the field with zero momentum. For the first preparation use opposite endpoint displacements with linear interpolation. In the other use zero endpoint displacements and an internal profile proportional to $\sin(\pi j/l)$. Normalize to identical wave energy. The latter is the first fixed-end mode at preparation. The endpoints are then free. No oscillator is reset.

| Initial wave energy | Interpolated, on time | Internal mode, reached zero | Internal mode, on time |
|---:|---:|---:|---:|
| 0 | 8/8 | Same eight empty controls | Same eight controls |
| 1/1024 | 8/8 | 8/8 | 8/8 |
| 1/64 | 8/8 | 8/8 | 0/8 |
| 1/16 | 8/8 | 0/8 | 0/8 |
| 1/4 | 8/8 | 0/8 | 0/8 |

At $1/64$ internal loading delayed the return by 6.10–11.19% of a period. Interpolated loading shifted it by at most 0.012%. At $1/16$ the internally excited pilot turned around with 7.2–15.4% of occupation still present. None of the externally timed wave-only tests would have seen this loss of mechanical permission. The calculations do not show that heating the actual chart deposits its energy in this mode.

The numerical solver uses event-located DOP853 flow with an elastic reflection or a continuous turn. We compared relative tolerances $5\times10^{-10}$ and $2\times10^{-12}$, with absolute tolerances one hundredth as large. Every trajectory kept the same classification. At the tighter setting the maximum sampled absolute energy drift over forward and reversed flights was below $8.4\times10^{-10}$ in pilot units. Reversal with all momenta negated recovered each coordinate and momentum within $4.0\times10^{-9}$. The largest difference in forward timing between tolerances was $1.04\times10^{-8}$ period. These are numerical residuals. Conservation follows from the continuous Hamiltonian and the elastic boundary. The solver itself is an adaptive integration method.

The network implication is specific. A link that is mechanically replaceable on an empty chart can become unavailable at the same total energy when that energy sits in different internal modes. A network test must propagate the internal phases and include their actual forces. A test using the mean stored energy alone can miss the effect.
