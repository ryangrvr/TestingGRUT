# Two coupled metrics and selection of a proportional geometry

The intent of a literal second physical perspective can be tested in a theory with two separately sourced metrics. Use standard Hassan–Rosen bimetric gravity on a supplied four-dimensional manifold. Its interaction leaves simultaneous diffeomorphisms of the two metrics as a symmetry. In the proportional vacuum the two metrics have a common causal cone and two tensor responses. This calculation tests what a fixed interchange-symmetric action constrains. The original GRUT link-capacity obstruction concerns a different microscopic law. [Bimetric action](https://doi.org/10.1007/JHEP02(2012)126) · [Link-capacity result](https://github.com/ryangrvr/TestingGRUT/blob/b640470470c0f7ce881783d444609fed2eee8925/research/reality_framework/grut_scalar_gauss_bonnet_candidate_20261206/RELATIONAL_MATCHING_AUDIT.md)

## A fixed law with three proportional branches

Take positive equal Planck coefficients $M$, interaction scale $m>0$, and action

$$
\begin{aligned}
S={}&\frac{M^2}{2}\int d^4x\left(\sqrt{-g}\,R[g]+\sqrt{-f}\,R[f]\right)\\
&-m^2M^2\int d^4x\,\sqrt{-g}\sum_{n=0}^4\beta_ne_n\!\left(\sqrt{g^{-1}f}\right)
+S_g[g,\psi_g]+S_f[f,\psi_f] .
\end{aligned}
$$

$e_n$ are elementary symmetric polynomials. Give the separate matter sectors the same field content and their own minimal metric coupling. They serve as probes and vanish in the background calculation. The interchange symmetry requires $\beta_n=\beta_{4-n}$ on the proportional branch with the positive matrix square root. Write $\beta=(a,b,d,b,a)$ and set $f=q^2g$ with $q>0$. Both equations reduce to Einstein equations with vacuum coefficients

$$
\begin{aligned}
\Lambda_g/m^2 &= a+3bq+3dq^2+bq^3 ,\\
\Lambda_f/m^2 &= a+3b/q+3d/q^2+b/q^3 .
\end{aligned}
$$

The Einstein tensor is invariant under constant rescaling of the metric as a covariant two-tensor. The proportional vacuum requires $\Lambda_g=q^2\Lambda_f$. Multiplying that condition by $q$ gives

$$
0=(q^2-1)\left[b(q^2+1)-(a-3d)q\right].
$$

For the fixed illustrative action $(a,b,d)=(5/2,1,0)$, all positive roots are $q=1/2,1,2$. The de Sitter Hubble constants measured in the respective metrics obey $H_g^2=\Lambda_g/3$ and $H_f=H_g/q$. Around these vacua the Fierz–Pauli mass in the $g$ frame is

$$
\mu^2=m^2(1+q^{-2})(bq+2dq^2+bq^3).
$$

The massive spin-two de Sitter helicity-zero norm requires $\mu^2>2H_g^2$ for the strictly positive range in this test. The inequality is invariant under conversion to the $f$ frame. The massless mode has the ordinary linearized Einstein equation on the background. [Proportional equations, tensor mass and matter couplings](https://arxiv.org/abs/1512.00021) · [Higuchi bound](https://doi.org/10.1016/0550-3213(87)90691-2)

| $q$ | $H_g^2/m^2$ | $H_f^2/m^2$ | $\mu^2/m^2$ | $(\mu^2-2H_g^2)/m^2$ | Linear Higuchi check |
|---:|---:|---:|---:|---:|---|
| $1/2$ | $11/8$ | $11/2$ | $25/8$ | $3/8$ | Pass |
| 1 | $13/6$ | $13/6$ | 4 | $-1/3$ | Fail |
| 2 | $11/2$ | $11/8$ | $25/2$ | $3/2$ | Pass |

The equal-metric solution exists algebraically. Its perturbative massive sector fails the stated unitarity check. The two positive-margin solutions are exchange partners. If one holds the matter reference fixed, labeling which sector is observed matters to its calibrated measurement. An interchange-symmetric preparation and a covariant closed evolution give equal probabilities to any two events exchanged by the symmetry. For a unitary $U$ commuting with interchange $X$, this follows from $X\rho_0X^\dagger=\rho_0$ and $\operatorname{tr}(XEX^\dagger U\rho_0U^\dagger)=\operatorname{tr}(E U\rho_0U^\dagger)$. A viability filter on branches does not provide a transition into one of them or a boundary preparation.

On an expanding proportional de Sitter branch a homogeneous relative tensor obeys $\ddot h_-+3H_g\dot h_-+\mu^2h_-=0$. On the two passing reference branches $\mu^2/H_g^2=25/11$ exactly. With $n=H_g t_g$ the relative solution is

$$
h_-(n)= e^{-3n/2}
\left(A\cos(n/\sqrt{44})+B\sin(n/\sqrt{44})\right).
$$

The envelope after four e-folds has factor $e^{-6}=0.00247875$ relative to its initial envelope. The constant solution of the common tensor equation has no such decay. In the limit of long wavelengths this gives a physical sense in which an expanding background preserves a common response and suppresses differences. The relative shear is defined by comparing the two fractional metric perturbations. A strictly homogeneous common perturbation can have coordinate freedom. The test assumes the expanding proportional vacuum and linear perturbations. Time reversal changes the damping sign on the contracting branch. The analysis gives neither a generic basin of attraction nor the observed matter cosmology.

## A conserved-stress test and an independent curvature parameter

Let $x_g=\delta g/2$ and $x_f=\delta(f/q^2)/2$ for the transverse-traceless parts, with indices in the common background convention. Define the two stress source coefficients by the variation $J_gx_g+J_fx_f$ integrated in the common $g$-frame volume. Then the canonically normalized fields are $M x_g$ and $Mq x_f$. Their massless and massive direction vectors are $(1,q)/\sqrt{1+q^2}$ and $(q,-1)/\sqrt{1+q^2}$. Inverting the tensor operator gives the response between the two calibrated source channels as

$$
\mathcal D
=\frac{1}{M^2(1+q^2)}
\left[
\begin{pmatrix}1&1\\1&1\end{pmatrix}G_0+
\begin{pmatrix}q^2&-1\\-1&q^{-2}\end{pmatrix}G_\mu
\right],
$$

where $G_0$ and $G_\mu$ are the common-background retarded tensor Green functions with masses zero and $\mu$. Both residue matrices are positive semidefinite. Their off-diagonal values have opposite signs. The shared pole couples equally to the two calibrated stress sources. For the matched TT sources $J_f=q^2J_g$ and empty incoming relative mode the relative response is zero and the shared TT dynamics reduce to the linear Einstein equation. The full inhomogeneous matter problem has additional conditions and cannot be inferred from this tensor-sector check alone. A source on the $g$ sector by itself drives both modes. At $q=2$ its massive-to-massless TT residue ratio is 4 and the corresponding $f$ ratio is $1/4$. A cross-source measurement would require independent access to both matter channels. Single-sector propagation can test extra tensor response within a calibrated waveform model. [Example of tensor propagation tests in standard bigravity](https://doi.org/10.1103/PhysRevLett.119.111101)

The branch condition and response leave a measurable quantity free. Change the illustrative action to $(a,b,d)=(25/8,1/2,5/8)$, retaining the same $m$ and $M$. At $q=2$, the normalized residue matrices and $\mu^2/m^2=25/2$ are identical to the reference. The Hubble scale is now $H_g^2/m^2=47/8$ instead of $11/2$. Its Higuchi margin is positive at $3/4$. The control preserves the spin-two mass and source weights while changing the curvature that sets the Green functions. Specifying the two-sector content and linear source mixing is insufficient to select the cosmological curvature.

The two-metric calculation is a continuum comparison for the proposed idea. A GRUT derivation would have to select the interaction or the physical source dictionary from its own microscopic dynamics and give a preparation and probabilities for the resulting histories. Observational viability would require matching nested matter, gravity and cosmology data under that law. The conventional bimetric reference has the calculated properties already. The fixed scalar–Gauss–Bonnet benchmark uses a separate action and scalar gap. [Exact results](two_metric_replay.json) · [Working theory](WORKING_THEORY.md)
