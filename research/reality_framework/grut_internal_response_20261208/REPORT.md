# Learning a physical law from inside a closed system

8 December 2026 · TestingGRUT PR #35 · Foundational verdict B/C

A part of a closed universe can compare what changes in its records when another part acts. It has no external time dial or way to vary the universe's law. This suggests a test of GRUT's account of physical organization. Use one autonomous Hamiltonian. Recover relationships from records that the system can access. Measure how a change in a relationship changes a signal. Use that measurement to predict how the matter carrying the signal moves the same relationship.

A family of stable Gaussian models makes the test exact. Two laws can have the same entire matter ground state at **every held value of a bond**, while differing in long-wave propagation and bond forces. They can also agree on their full matter generator at the reference bond. A comparison of signal ratios at different physical bond readings then predicts a held-out difference in bond acceleration between a vacuum preparation and a one-quantum preparation. A separate geometry-only energy control shifts the vacuum force and cancels from the matter difference.

## What static records identify

Let $x_i,p_i$ be canonical material ports. Their physical meaning and commutation relations are supplied. Neither spatial coordinates nor an external metric are used in the inference. At a held bond setting let $D=\mu^2 I+L_b>0$, where $L_b$ is the weighted graph Laplacian and $\mu>0$ is a regulator. Denote $W=D^{1/2}$. With $\hbar=1$, consider the quadratic law

$$
H_{\mathrm m}=\frac12 p^{\mathsf T}Kp+\frac12 x^{\mathsf T}Vx,
\qquad K>0,\qquad V=WKW .
$$

The state with wavefunction proportional to $\exp(-x^{\mathsf T}Wx/2)$ is the unique matter ground state. For example, define $a=(W^{1/2}x+iW^{-1/2}p)/\sqrt2$. The Hamiltonian is $a^\dagger W^{1/2}KW^{1/2}a+\tfrac12\mathrm{tr}(WK)$. Positivity makes the state annihilated by all $a_i$ the ground state. Its covariances are $X=W^{-1}/2$ and $P=W/2$, with zero symmetrized cross block. Consequently the full state, all its reduced states and all equal-time statistics of the declared ports agree for every admissible $K$. Modular flow constructed solely from these reduced states agrees as well. The frequencies are the eigenvalues of $W^{1/2}KW^{1/2}$ and in general can differ. The distinction between ground-state structure and dynamics has established precedents. [Gaussian lattice ground states](https://arxiv.org/abs/quant-ph/0509167) · [Dynamics compatible with a fixed ground-state construction](https://arxiv.org/abs/cond-mat/0311345)

The geometry operator itself in this class follows from the static records as $D=(2P)^2$. An independent normal-mode calculation for two different $K$ on a scrambled weighted five-port graph recovers all six bonds, with maximum matrix error $3.67\times10^{-14}$. No edge list or coordinates enter that inference. The class of Gaussian states, the choice of material ports and the identification of off-diagonal $D$ with graph weights are physical inputs. This reconstructs an interaction geometry in the model.

Full simultaneous access is unnecessary for a local estimate on one controlled sequence. In the massless infinite-chain limit the momentum kernel is

$$
W_{ij}=\frac{4}{\pi[1-4(i-j)^2]} .
$$

An observer with access to the interval containing $R$ neighbors on each side of two neighboring sites forms $(2P_{\mathrm{accessible}})^2$. Missing entries in $D_{ij}$ are the scalar product of the two excluded columns of $W$. Each excluded squared norm is at most $32/(27\pi^2 R^3)$ using $|W_{ij}|\le4/[3\pi(i-j)^2]$ off the diagonal and the integral bound on the tail. The same bound then applies to each tested entry. At $R=8$ the measured maximum error in the two-site block is $9.415\times10^{-5}$. This uses a specified accessible region. The process that generates a region with this access remains open. The massless expression is for momentum correlations, which have a finite limit even though the uniform position mode needs separate treatment.

## What two internally compared signals add

Use two matter preparations of the same Hamiltonian, differing by a momentum displacement at port $i$. Since $\dot x=Kp$, the initial tangent of the change in port $j$ against the change in port $i$ is

$$
r_{ji}=\frac{d\,\Delta\langle x_j\rangle}{d\,\Delta\langle x_i\rangle}
=\frac{K_{ji}}{K_{ii}} .
$$

The displayed derivatives are with respect to the two mean records along their joint trajectory at preparation. Neither the strength of that kick nor the time unit for that trajectory is needed for the ratio. The position units of the declared ports are calibrated. A local change of those units must be applied to the covariance and response data together.

Reciprocity gives $K_{jj}/K_{ii}=r_{ji}/r_{ij}$ wherever both readings are nonzero. Their quotient is positive for a symmetric $K$. On a connected set of reciprocal nonzero observations one diagonal normalization fixes all the rest. Composing along two different paths agrees exactly when the product of the ratios of reciprocal readings is one around every cycle. Agreement reconstructs the symmetric matrix, whose positivity is a separate check. A disconnected set retains a normalization on each component. This is an internal check on transporting a clock calibration across shared records. The replay separately changes the normalization of each kick history and recovers the same kinetic matrix, with maximum error $1.11\times10^{-16}$. An inconsistent cycle is rejected by the regression test.

Combining the measured $K$ with the reconstructed $W$ fixes the quadratic dynamics at this geometry up to the common rate unit and an additive scalar energy. To see why the second measurement matters, consider the concrete finite-range family

$$
K_\zeta=(1-\zeta)I+\zeta D/\kappa,\qquad
V_\zeta=D K_\zeta,\qquad 0\le\zeta\le1 .
$$

On the regular ring choose $\kappa=2+\mu^2$. Its on-site impulse coefficient is one everywhere for both endpoint laws. The common ground state still leaves $\zeta$ free. A neighboring signal ratio is $r_{ji}=-\zeta/\kappa$ at unit bond weight. For a mode with eigenvalue $\lambda$ of $L_b$, the two endpoint frequencies are $(\mu^2+\lambda)^{1/2}$ and $(\mu^2+\lambda)^{3/2}/\kappa$. In the massless long-wave limit they grow as $|k|$ and $|k|^3$. The ratios of the second mode frequency to the first approach 2 and 8. These are ratios among internal signals. They require no choice of time unit and concern low-wave-number propagation.

For variation of one bond weight $b$, write $u=e_i-e_j$ and $\partial_bD=uu^{\mathsf T}$. The two vacuum matter forces conjugate to $b$ follow by differentiating the frozen energy,

$$
\begin{aligned}
F_{\zeta=0}&=-\tfrac14 u^{\mathsf T}D^{-1/2}u,\\
F_{\zeta=1}&=-\tfrac{3}{4\kappa}u^{\mathsf T}D^{1/2}u .
\end{aligned}
$$

The derivative is the expectation of the source operator in the common ground state. It is a generalized force on a material bond parameter. In the large regular ring at vanishing regulator, the two quadratic forms approach $4/\pi$ and $32/(3\pi)$, so the endpoint forces approach $-1/\pi$ and $-4/\pi$. The normalization $\kappa$ is held fixed during the variation. In this family the measured neighboring impulse $r_{ji}$ predicts the force factor $1-6r_{ji}$ relative to the $\zeta=0$ law in the same limit. The 2,048-site replay gives a force ratio of $4.000000784$ and mode ratios of $1.999997642$ and $7.999971709$. Equal-time information about the geometry and a shared calibration at a single port cannot predict either held-out comparison. [Ground-state generalized forces](https://doi.org/10.1103/PhysRev.56.340)

## The bond is part of the system

The ring calculation could be read as a comparison driven from outside. To test the reciprocal response, promote one bond to a dynamical coordinate $Q$ with its own momentum. Use a triangle with common unit weights at preparation, regulator $\mu=1/2$, and the selected bond weight $b(Q)=1+\epsilon\tanh Q$ with $\epsilon=1/4$. Prepare the bond in the undisplaced ground state of $P_Q^2/(2M)+M Q^2/2$, $M=2$, and prepare matter in the reference ground state or add one quantum to the selected relative mode. The bond always has positive weight. All later evolution uses the same time-independent coupled Hamiltonian.

Only the relative mode $X=(x_0-x_1)/\sqrt2$ depends on the bond. Its $D$ eigenvalue is $d(Q)=13/4+2\epsilon\tanh Q$. In addition to $K_\zeta$ test a term $\alpha\tanh Q\,uu^{\mathsf T}/2$ in $K$ and use the same rule $V=WK W$. On this triangle the projector commutes with $D(Q)$, and the change is supported on the selected pair. The active mode frequency is

$$
\omega(Q)=\sqrt{d(Q)}
\left[1-\zeta+\zeta\,d(Q)/\kappa+\alpha\tanh Q\right],
\qquad \kappa=9/4 .
$$

The chosen $\zeta\in[0,1]$ and $\alpha=0$ or $1/4$ have positive kinetic coefficients at all $Q$. The matter term and the bond oscillator together have a Hamiltonian bounded below. A change in $\alpha$ preserves every frozen matter ground state and the **entire** frozen matter Hamiltonian at $Q=0$. Thus even perfect calibration of all signals at that one value cannot infer the force.

There is a finite record comparison that resolves this ambiguity within the family. In the same closed law, prepare the bond wave packet centered at $Q=0$ and at the two displaced settings $\pm1/4$. Compare the initial response of the two ports to a momentum displacement at port 0. Let $s=\langle\tanh Q\rangle$ in each prepared packet. The record ratio is

$$
r(s)=\frac{-\zeta/\kappa-cs}{1+cs},
\qquad c=\zeta\epsilon/\kappa+\alpha/2 .
$$

This relation holds for the finite-width packets at preparation. The replay extracts the two position slopes from the coupled quantum Hamiltonian after the kick using its Heisenberg derivative. The two spectator modes are solved separately. The center reading determines $\zeta$. The reading at $-1/4$ determines $\alpha$ via $c=(r(0)-r(s))/[s(1+r(s))]$. The other displaced reading is withheld and checked against the prediction. The kick reads the matter's kinetic response while the bond remains a physical part of the Hamiltonian. The bond-motion data are unused in this calibration.

The held-out prediction uses fresh preparations with the centered bond and either zero or one reference-mode quantum. In an even packet $\langle\tanh Q\,\mathrm{sech}^2 Q\rangle=0$. At preparation the exact acceleration contrast is

$$
\left.\left(\frac{d^2\langle Q\rangle_1}{dt^2}-\frac{d^2\langle Q\rangle_0}{dt^2}\right)\right|_0
=-\frac{\langle\mathrm{sech}^2 Q\rangle_0}{M}\,\omega'(0).
$$

This follows directly from $\ddot Q=-\partial_Q H/M$ and the two reference oscillator covariances. For both states the terms odd in $Q$ have zero mean, and the extra quantum supplies exactly the displayed linear change. It is an initial-response theorem for the full packet and needs no adiabatic approximation. $\omega'(0)$ comes from the prior matter calibration. The force that follows from the matter record uses the same physical bond that sets the frequencies.

Include an identical reference oscillator in the two preparations, with mean displacement $1-\cos t$ from a common initial reading, in its declared frequency and displacement units. Its initial acceleration is one. Comparing the **difference** of the mean bond readings to the mean reference displacement gives the displayed acceleration contrast as both go to zero. The joint replay uses the reference reading to label the monotone part of the two mean curves. This is an ensemble comparison with prepared quantum meters and a common reference. It does not assert exact single-shot timing or the autonomous origin of the meters.

| Prepared law | Center impulse ratio | Predicted extra-quantum acceleration | Full quantum replay |
|---|---:|---:|---:|
| $\zeta=0,\ \alpha=0$ | 0 | −0.05730634 | −0.05730634 |
| $\zeta=1,\ \alpha=0$ | −0.44444444 | −0.24832749 | −0.24832749 |
| $\zeta=3/8,\ \alpha=0$ | −0.16666667 | −0.12893928 | −0.12893928 |
| $\zeta=3/8,\ \alpha=1/4$ | −0.16666667 | −0.31518490 | −0.31518490 |

The latter two laws have identical matter spectra, ground states and initial impulse calibration at the reference bond. Their differing $\alpha$ is read from the displaced preparations, then tested against the bond-motion comparison. The largest change in either mean bond trajectory over the sampled window when increasing the two oscillator cutoffs from $(14,8)$ to $(22,12)$ is below $1.75\times10^{-8}$ in the chosen units. The replay uses a direct diagonalization of the coupled generator and a separate initial double-commutator check.

An arbitrary geometry-only term $f(Q)I$ has the same force on the two matter preparations at identical initial $Q$. The difference cancels it. The replay adds $0.3\tanh Q$ and shifts the vacuum acceleration by about $-0.12397$ while the displayed contrast is unchanged to rounding. This demonstrates why internal calibration of matter backreaction leaves an absolute vacuum force open. It also prevents attributing every motion of the geometry record to stress from the matter being studied.

## What this changes in the theory

The previous microscopic clock test varied the weights of Hamiltonian terms to simulate candidate local lapses on a supplied ring. That was an audit of a proposed dictionary. The present comparison has different physical inputs. It reads the response of one prepared material system, uses the change in **its own** signals across conditional bond records, and predicts how those signals' carriers move the bond. A static match of the geometry, an agreed clock algebra, or agreement of signal speeds at a single geometry is weaker than this reciprocal prediction. The calculation derives the prediction in the declared family and exercises a control that passes all three weaker comparisons at the same reference geometry.

| Claim | Status |
|---|---|
| Static covariance identifies the graph operator on the accessible class | Pass in the Gaussian model, with a quantitative finite-access check on the chain |
| Identical static records determine the physical law | Fail, with differing dispersion and stress |
| A single geometry's complete dynamics determines its response to changing geometry | Fail, with the matched $\alpha$ control |
| Relative signal comparisons predict held-out matter backreaction in one autonomous law | Pass in the specified oscillator family |
| The same measurement selects an absolute vacuum force | Fail, with the geometry-only control |
| The system derives its physical ports, spatial dimension, universal stress coupling or Einstein geometry | Open. The graph, the Hamiltonian class, the material preparations and the reference oscillator are supplied. **B/C retained.** |

The working principle is to judge geometry by an internal comparison that closes in both directions. A relationship changes which signals the matter can carry, and the measured dependence predicts how that same matter changes the relationship. For gravity, the corresponding derivation must survive changing the accessible probe, changing scale and checking clock closure with the same physical geometry. The present result determines a matter backreaction within a material model. It neither supplies that microscopic gravitational limit nor infers a law from the mathematical possibility of self-description alone.

## Replay

Python 3.12, NumPy 2.3.5 and SciPy 1.17.0 are used from the repository root.

```sh
python research/reality_framework/grut_internal_response_20261208/internal_response.py \
  --output research/reality_framework/grut_internal_response_20261208/results.json
python -m unittest discover -s research/reality_framework/grut_internal_response_20261208 -v
```

The graph recovery, response ratios, cutoff check and separate predictions are in [results.json](results.json). The calibration and held-out dynamics are simulated from the declared laws. They are available for independent numerical replay.
