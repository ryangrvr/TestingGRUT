# GRUT working theory of material organization and shared spacetime

12 December 2026. Continuum candidate and reproducible comparison based on TestingGRUT draft PR #35 at 0f81b11d14be7819e38f2b04de8f27868e3fe1a3.

## Result and domain

One generally covariant action has a conserved material stock, an autonomous density-driven transition to finite shear stiffness, a readable strain record, and a metric that responds to both the strain and the record. Its regular continuum constraints close. When its matter generator is discretized on the three previously grown supports, the two normal clock comparisons and the mixed shear and dilation comparisons converge toward their continuum targets. The adverse additive ruler control survives with an error near one. The same action predicts the mixing of a tensor wave and a stored strain using an independently measurable elastic response. A resolved pair of poles is a prediction for the frozen comparison. The expanding comparison gives a smaller time-dependent signal.

This is a classical working theory for the ordered material continuum. Its state space starts with a smooth \(3+1\)-dimensional metric, material labels with nonsingular gradients, a regular velocity Legendre map, and an action with a specified constitutive family. Its verified stability is local to the declared reference sector. The archived growing graph supplies test stencils. A derivation of the continuum action, spacetime dimension, and gravitational normalization from intrinsic graph dynamics remains open. **Foundational verdict B/C.** [Clock-closure basis](https://github.com/ryangrvr/TestingGRUT/blob/fc0d74500bf36d2ea2e882880daa4bc6e7dde5f0/research/reality_framework/grut_internal_clock_closure_20261207/REPORT.md) · [Formed-geometry seam](https://github.com/ryangrvr/TestingGRUT/blob/0f81b11d14be7819e38f2b04de8f27868e3fe1a3/research/reality_framework/grut_formed_geometry_seam_20261210/REPORT.md)

## 1. State and action

Use natural units and metric signature \((-+++)\). Three scalar labels \(X^I\) record material directions. On the positive-density branch set
\[
 B^{IJ}=g^{\mu\nu}\partial_\mu X^I\partial_\nu X^J,\qquad
 b=\sqrt{\det B},\qquad
 J^\mu=\frac{\epsilon^{\mu\nu\rho\sigma}\epsilon_{IJK}}{3!}\,
       \partial_\nu X^I\partial_\rho X^J\partial_\sigma X^K .
\]
The orientation makes \(J^\mu\) future-directed, \(J^\mu J_\mu=-b^2\), and \(\nabla_\mu J^\mu=0\) identically. This gives a finite conserved material charge on a compact section. The current defines \(U^\mu=J^\mu/b\). Let \(P^{\mu\nu}=g^{\mu\nu}+U^\mu U^\nu\), \(E_I^\mu=(B^{-1})_{IJ}g^{\mu\nu}\partial_\nu X^J\), and \(e=\tfrac12(b^{-2/3}B)^{\rm TF}\). Relative material angles and the determinant of the three directional records enter the same invariant. A symmetric traceless material tensor \(Q\) has five independent record components. The organization field \(s\) and availability field \(\chi\) are scalars. These material field variables use the standard effective-field description of relativistic fluids and solids. [Relativistic fluid EFT](https://arxiv.org/abs/1107.0731) · [Relativistic solid EFT and its metric response](https://arxiv.org/abs/1210.0569)

Define
\[
\begin{gathered}
 \nu^2(b)=\frac{1-b}{1+b},\qquad r(s)=\frac{s^2}{1+s^2},\qquad
 \rho_{\rm iso}=\rho_* b^{1+w}+\frac{Z m_s^2}{4}(s^2-\nu^2)^2,\\
 W=(1+w)\rho_* b^{1+w},\qquad
 \mu_0=\beta_0 W r,\qquad \mu_1=\beta_1 W,\qquad I=\frac{2\mu_1}{\Omega^2}.
\end{gathered}
\]
Here \(\nu^2\) is a signed coefficient. The action, written per proper four-volume, is
\[
\begin{split}
{\cal L}={}&\frac{M^2}{2}R-\rho_{\rm iso}
-\frac{Z}{2}g^{\mu\nu}\partial_\mu s\partial_\nu s
-\mu_0\, e:e-\mu_1(re-Q):(re-Q)\\
&+\frac I2\left[(U^\mu\partial_\mu Q):(U^\nu\partial_\nu Q)
-c_Q^2 P^{\mu\nu}\partial_\mu Q:\partial_\nu Q\right]+{\cal L}_{\rm opt},\\
{\cal L}_{\rm opt}={}&\frac b2\sum_{A=\chi,u,v}\left[
 (U^\mu\partial_\mu A)^2-a(\chi)b^{2/3}\sum_I(E_I^\mu\partial_\mu A)^2
 -m_A^2(A-A_0)^2\right],\qquad a(\chi)=\frac{1+\cos^2\chi}{2}.
\end{split}
\]
The optical carriers are excitations of this material. The characteristic coefficient measured by an optical ray can differ from the spacetime metric used in the constraint algebra. At the unstrained reference the optical speed squared is \(a(\chi)\) in a proper material frame. The density normalization holds that speed fixed under homogeneous changes of the material stock at fixed \(\chi\). At unit stock density the optical rest law matches the ruler Gram and local masses. The spatial metric is independent, so even an unstrained material rest-frame experiment does not identify a sound cone with the metric light cone. Minimal metric test probes measure the latter.

The fixed comparison inputs are \(M=10,\rho_*=1,w=1/8,\beta_0=1/8,\beta_1=1/16,\Omega=2,c_Q^2=1/4,Z=0.01,m_s=3\), \(m_\chi=m_v=1,m_u=0,\chi_0=\pi/3,u_0=v_0=0\). They are model units, without an astronomical calibration. The normalization corresponds to \(8\pi G=M^{-2}\). With probe and material stress absent the metric equations are vacuum Einstein equations. This proposal takes the prior Einstein generator in its declared two-derivative class as input. Its physical choices are the elastic, material phase, and record functions.

## 2. The local clock condition fixes the moving completion

Write \(\phi^A\) for all material scalar components, \(y^A=(\dot\phi^A-N^i\partial_i\phi^A)/N\) for their normal derivatives and \(F_i^A=\partial_i\phi^A\). The matter action depends on the derivatives through
\[
 {\cal I}^{AB}=q^{ij}F_i^A F_j^B-y^A y^B .
\]
For example, the squared material time derivative of a scalar \(A\) is \({\cal I}^{AI} (B^{-1})_{IJ}{\cal I}^{JA}-{\cal I}^{AA}\). With \({\cal L}_{AB}\) the symmetric derivative of the matter Lagrangian with respect to \({\cal I}^{AB}\), its Legendre relations give
\[
 p_A=-2\sqrt q\,{\cal L}_{AB}y^B,\qquad
 h_{p_A}=y^A,\qquad
 h_{F_i^A}=-2\sqrt q\,{\cal L}_{AB}q^{ij}F_j^B .
\]
Thus the normal energy current equals the physical shift density with the same tensor at every admitted jet,
\[
 j^i=\sum_A h_{p_A}h_{F_i^A}=q^{ij}\sum_A p_A F_j^A.
\]
The calculation uses the coupled Legendre map. Prescribing independent ruler velocities at fixed momenta would alter this comparison.

The local converse is useful. In an orthonormal normal frame the current condition reads \(\sum_A(y^A{\cal L}_{F_i^A}+F_i^A{\cal L}_{y^A})=0\). The left side is the variation under an infinitesimal boost of the derivative jets. Within the regular first-derivative scalar class, the current condition for all local states is equivalent to boost invariance on each connected admissible orbit. A future timelike material current provides a rest frame in each orbit. Therefore a rest constitutive law specified on all the required strains and probe derivatives fixes its moving value in this class. This restriction concerns the calibrated rest function rather than the choice of that function. It excludes the archived additive moving ruler law and the simple advection-only correction as extensions obeying all clock comparisons.

The Einstein generator is
\[
 h_g=\frac{2}{M^2\sqrt q}\left(\pi_{ij}\pi^{ij}-\frac12\pi^2\right)
       -\frac{M^2}{2}\sqrt q\,{}^{(3)}R .
\]
The constraints are \({\cal H}=h_g+h=0\) and \({\cal D}_i=-2q_{ij}\nabla_k\pi^{jk}+\sum_Ap_AF_i^A=0\). The matter bracket has \({\cal D}^\mathrm{matter}\) as its shift. The mixed matter–gravity terms in two normal updates cancel under interchange of lapses because \(h\) has no derivative of \(q\) or dependence on its momentum. The spatial generator acts on the metric as a tensor, each field as a scalar, and the momenta as densities. The usual Einstein bracket then combines with the matter bracket into
\[
 \{H[N_1],H[N_2]\}=D[q^{ij}(N_1\partial_j N_2-N_2\partial_jN_1)],\qquad
 \{H[N],D[V]\}=-H[V^i\partial_iN].
\]
The two spatial generators close by the Lie bracket of vector fields. The bracket identities hold off shell in the stated classical continuum domain. [Geometric deformation algebra](https://doi.org/10.1016/0003-4916(73)90096-1)

## 3. Matched checks on the formed supports

The initial comparison was specified before its local replay. At 64 seeded moving and strained local states, direct complex-step derivatives gave maximum relative current mismatch \(9.11\times10^{-16}\). The minimum sampled velocity Hessian eigenvalue was 0.008162 in model units. A unit-density material state with axial stretches \(1.2,0.8,1/0.96\) gave squared optical speeds \(0.434028,0.976563,0.576000\), and the massive probe's squared proper gap was one. In a separate unstrained state with material speed 0.3, evaluation of the action gave the two lab-frame characteristic speeds \(-0.6430921\) and \(0.8815027\). Both followed from the previously fixed rest response by the boost law. The same calculation predicted squared frequency 0.9642384 for the massive probe at zero lab wave number.

On the pinned trial-zero grown graphs I used the same filled support, compact lapse profiles, and availability defect as the earlier seam. The loaded and empty cases share identical canonical material momentum and geometry. The comparison solves for physical velocities separately. The two normal tests use \(N\) with \(xN\) or \(yN\), and the mixed tests use a shear and a dilation. All residual targets are zero. The matter stencil uses centered gradients and their variational adjoints. The mixed test also varies the independent spatial metric according to its shift action.

| Records / complete radius | Additive control, normal y | Coupled law, normal y | Coupled law, normal x | Coupled law, mixed shear | Coupled law, mixed dilation |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4,096 / 6 | -0.403942 | -0.078222 | 0.145388 | \(1.10\times10^{-16}\) | -0.118549 |
| 32,768 / 14 | -0.832703 | -0.007066 | 0.004397 | \(7.04\times10^{-17}\) | -0.023031 |
| 262,144 / 27 | -0.949425 | -0.002203 | 0.001478 | \(2.96\times10^{-17}\) | -0.006141 |

The exact continuum identities and the finite-grid rates have separate standing. The numerical graph comparison tests the matter generator and the shift response on frozen supports with supplied frames. The complete Einstein metric dynamics are specified in the continuum action and the tensor example below. Exact constraint closure here is a continuum result.

## 4. Formation, retention, and physical access under the same action

On a flat compact section with scale factor \(A\), use material labels with unit winding, \(b=A^{-3}\), \(\chi=\chi_0\), \(Q=u=v=0\) in the background. The exact homogeneous equations are
\[
3M^2H^2=\frac{Z}{2}\dot s^2+\rho_{\rm iso}(b,s),\qquad
\ddot s+3H\dot s+\frac1Z\partial_s\rho_{\rm iso}=0,\qquad
\dot b=-3Hb .
\]
The pressure is \(p=Z\dot s^2/2+b\partial_b\rho_{\rm iso}-\rho_{\rm iso}\). Their energy balance gives \(\dot\rho+3H(\rho+p)=0\). For \(b>1\) the symmetric state \(s=0\) has positive restoring curvature. When the physical stock dilutes through \(b=1\), its order curvature changes sign and the lower-energy branches move to \(s=\pm\sqrt{\nu^2}\). Their relaxed shear moduli are positive. At an ordered minimum the matter quadratic energy groups into positive kinetic and bulk terms, positive gradients for \(s,Q\), the square of \(2s\,\delta s-(\nu^2)' \delta b\), the static strain term, and the strain–record square. The example's reference transverse and longitudinal characteristic speeds are subluminal. The phase instability at the symmetric state when \(b<1\) is the mechanism of ordering. Long-wavelength self-gravitating scalar perturbations outside the tested cases have separate stability questions.

In the joint evolution, the scale factor increases from 0.8 to 1.8. The order seed 0.003 starts with \(r=8.9999\times10^{-6}\), ends at \(r=0.3239654\), and stays above 0.2445074 across the declared late interval \(A=1.55\) to \(1.8\). An initial tensor perturbation \(10^{-4}\) induces a strain record reaching \(8.6915\times10^{-5}\). The metric response differs from the matched instantaneous shear control by up to \(2.0577\times10^{-4}\) of the initial tensor amplitude. The check is at linear order in tensor amplitude on the evolved background. Two independent integration methods agree on the order field to \(6.9\times10^{-11}\). The background conservation residual is below \(2.3\times10^{-16}\). The elapsed proper time at the stop is 20.58274 model units.

A second check starts at the exactly symmetric homogeneous solution. The order perturbation with comoving wave number \(k\) obeys \(\ddot{\delta s}_k+3H\dot{\delta s}_k+(k^2/A^2-m_s^2\nu^2)\delta s_k=0\) at linear order. Over the same expansion window the low-\(k\) modes amplify and the \(k=6\) comparison has strictly positive squared frequency throughout and no growth beyond its initial amplitude. The large linear gains are ratios for infinitesimal seeds. The nonlinear example above tracks homogeneous phase selection with a finite seed. In both cases the changing conserved density sets the instability threshold. The spacetime and the material winding are supplied, so this result concerns formation of an ordered constitutive phase.

The field \(Q\) is a physical retained distinction. In the frozen weak-gravity limit, a localized record-velocity packet carried almost all its energy within the initial core, and the core energy subsequently fell below \(10^{-20}\) of the global total at time 24. The finite periodic evolution conserved the total quadratic energy to roundoff. It is coherent transport in a finite window. A reduced local observer loses access when the packet leaves, with no thermal erasure in the full law. The five strain components are a continuum field inventory. A fixed-bit ultraviolet realization and exact recovery of all allowed birth orders have distinct capacity requirements. [Archived history theorem](https://github.com/ryangrvr/TestingGRUT/blob/0f81b11d14be7819e38f2b04de8f27868e3fe1a3/research/reality_framework/grut_distinction_first_20261211/REPORT.md)

## 5. A quantitative prediction fixed by independent shear measurements

At fixed \(b,s\), small strain loads give the retarded modulus
\[
G(\omega,k)=G_\infty-
  \frac{(G_\infty-G_0)\Omega^2}{\Omega^2+c_Q^2k^2-(\omega+i0)^2},
\quad G_0=\mu_0,\qquad G_\infty=\mu_0+\mu_1 r^2.
\]
The pole is a conservative strain mode. Dissipative coarse-graining would require a further constitutive derivation. The same modulus enters the tensor equation. For a transverse-traceless spatial metric perturbation \(\gamma\), use \(g_{ij}=A^2(e^\gamma)_{ij}\), so its determinant fixes \(b\) and \(e=-\gamma/2\) to first order. The quadratic metric kinetic term is \(M^2\dot\gamma:\dot\gamma/8\). The strain energy terms are \(\mu_0\gamma:\gamma/4+\mu_1|Q+r\gamma/2|^2\). In the frozen reference with physical \(k\), the canonical variables \(M\gamma/2,\sqrt I Q\) have squared-frequency matrix
\[
K_T(k)=
\begin{pmatrix}
k^2+2G_\infty/M^2 & \Omega\sqrt{2(G_\infty-G_0)}/M\\
\Omega\sqrt{2(G_\infty-G_0)}/M & \Omega_k^2
\end{pmatrix},\qquad
\Omega_k^2=\Omega^2+c_Q^2 k^2 .
\]
Direct second variation of the matter action confirms its static matrix entries. The Hermitian matrix has positive eigenvalues at the benchmark and \(G_0>0\) prevents a tensor instability at zero wave number in this frozen comparison.

For the two squared-frequency poles \(\lambda_\pm=\omega_\pm^2\), the prediction is
\[
 \boxed{(\Omega_k^2-\lambda_-)(\lambda_+-\Omega_k^2)
        =\frac{2\Omega^2}{M^2}(G_\infty-G_0).}
\]
Calibrate the two shear moduli with strain, \(\Omega,c_Q\) with the internal record, and \(M\) with gravity. The prediction then has no additional tensor coupling to fit. At \(b=1/4\) on the ordered minimum, \(G_0=0.01108604,\ G_\infty=0.01316467,\ k=2.3093251\) at the uncoupled crossing. The two frequencies are 2.30658843 and 2.31217234, each with metric weight \(1/2\). An instantaneous elastic law matched to the relaxed stiffness gives one pole at 2.30937307. Direct time evolution confirms the two-mode curve to \(4.3\times10^{-11}\). Also, two strain records \(Q_a,Q_b\) at the same metric and metric velocity contribute \(-4\mu_1r(Q_a-Q_b)/M^2\) to the difference in tensor acceleration. That response connects a hidden historical state to a subsequently available gravitational measurement.

The stationary doublet requires a sufficiently slowly varying background to be resolved. At the corresponding homogeneous expanding density the local \(H\) is about 0.0265, larger than the frozen frequency separation 0.00558. The expanding calculation explicitly follows the coupled modes over finite time. The frozen result is a discrimination against the specified instantaneous law. An ordinary covariant solid equipped with the same dynamical strain also satisfies the prediction. A distinctive empirical consequence and a bulk gravitational-wave fit remain open.

## 6. Reproduction and standing

The original and follow-up comparisons have separate locally frozen specifications. The package includes both numerical outputs. With Python 3.12.16, NumPy 2.3.5, and SciPy 1.17.0, run the commands from this directory in the TestingGRUT checkout.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B replay.py --research-root ..
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B followup.py
~~~

The candidate closes the moving ruler and energy-current obstruction at continuum level, constructs a closed evolving phase within a supplied spacetime, and computes a calibrated strain–tensor prediction. The rule that takes a microscopic network into this specific continuum family, the attachment strengths of the network, its absolute scale, and external replication remain open. The gravitational action and material derivative class are explicit premises, so the effective result stands at a scope where ordinary relativistic field theory is applicable.
