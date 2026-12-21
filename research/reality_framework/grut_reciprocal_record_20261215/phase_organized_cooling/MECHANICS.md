# The mechanism and the resource ledger

[Scores and decisions](REPORT.md) · [Parent mechanical equations](../collective_backreaction/DERIVATION.md) · [Main protocol](PROTOCOL.md)

## Which stock is live?

On each completed site of degree $d_i$, $N_i=60-d_i$ free half-cells have inertia $m_i=6N_i/(54^2d_i)$ each. Each hosted internal stage uses a separate triple with weights $T=(1,b,-b)$, $b^2=(9/l-1)/2$. Its complex output is $\sum T_j e^{i\theta_j}$. The remaining host weights of these cells are $1-lT_j/9$. Divide the host sum by $N_i-\sum l/9$ over hosted stages. The linear host and stage motions are orthogonal in the mass metric. At a regular site the isolated stage mass is $l/486$.

Let $M_i$ be the remaining number of cells after removing triples. For the three primary experiments at depth at least 21, take $h=\lfloor M_i/2\rfloor$ cells in each of two groups and leave the possible odd cell with the host. Relative angle $\psi=\theta_+-\theta_-$ has inertia $I=h m_i/2$. Set opposite momenta $\pm\sqrt{2I E_i}$ with random orientation and $E_i=1/2$. The center momentum vanishes. No pair is refilled. The half-cell test monitors momentum divided by group size, measured from occupation $1/2$. The largest sampled absolute deviation must be below $1/2$. The Hamiltonian itself does not impose a hard wall in momentum.

Shift the normalized host coefficients of the groups by $+\eta,-\eta$. Even at zero imbalance of weights the common output includes $2h e^{ic}\cos(\psi/2)$ in the numerator, where $c$ is the mean angle. Large internal oscillations can visibly change this amplitude. This is a mechanical reason why reducing $\eta$ alone need not suffice. The emitter potential is $I\omega_i^2(1-\cos\psi_i)$. The neighbor potential where present is $J_{ij}(1-\cos(\psi_i-\psi_j))$ with $J_{ij}=\sqrt{I_iI_j}/4$. Primary links for this interaction have both ends deep. Full couplings are in [service.cpp](service.cpp).

Energy in a shared spring is credited equally to its hosts. Kinetic and on-site energy stay at their hosts. The relative kinetic energy is included once in the full sum. The pilot change $W_p$ uses the parent mechanical reference. With deposited energy $E_0$ define

$$
\delta=E_{\rm field}+W_p-E_0,\quad
f_{\rm out}=E_{D<21}/E_0,\quad
f_{\rm conservative}=\frac{E_{D<21}+\min(W_p,0)-|\delta|}{E_0}.
$$

The last statistic deducts all net pilot supply and the magnitude of the energy defect. It is a net balance, with no labeling of the provenance of individual excitations. This finite exterior can send energy back. No entropy production, radiation to infinity or expanding bath is included.

## What exact symmetry buys

The subsequent proposals use all sites. Reserve $r=M_i-2h\ge1$ cells by setting $h=\lfloor(M_i-1)/2\rfloor$. Use the numerator

$$
(r+h)e^{i\theta_r}+h e^{i(2c-\theta_r)}
$$

for cells outside triples. The combination $2c=\theta_++\theta_-$ makes it single-valued. The tangent weights at alignment are $r,h,h$. Varying the internal separation at fixed center leaves the output unchanged. This new constitutive choice and the use of exterior pairs are costs of this construction.

For the [paired-rotation control](PARITY.md) write $z_i$ for the visible host output. Add $J_{ij}\Re(\bar z_i z_j)(1-\cos(\psi_j-\psi_i))$ to the visible spring on permanent raw edges. This equals replacing a fraction $J_{ij}$ of that spring by two equally weighted springs with opposite phase rotations. An optional asymmetry adds $\varepsilon J_{ij}\Im(\bar z_i z_j)\sin(\psi_j-\psi_i)$. At $\varepsilon=0$, all common phases and momenta zero give unit outputs. Their variations are imaginary at alignment, so the first variation of the real product vanishes. Every service line has $B=0$. Relative coordinates alone evolve under

$$
H_\psi=\sum_i\left[\frac{\Pi_i^2}{2I_i}+I_i\omega_0^2(1-\cos\psi_i)\right]
+\sum_{\rm raw}J_{ij}(1-\cos(\psi_j-\psi_i)).
$$

Pilots on that invariant solution have exactly their cold trajectories. At nonzero pulse amplitude the Hessian changes. In a pure phase variation with fixed moduli the visible stiffness becomes $1-J_{ij}(1-\cos\Delta\psi)$. Even perfect cancellation of the force at rest leaves the response exposed.

## Coupling through the service line

In [split](SPLIT.md) and [overlap](OVERLAP.md) keep $H_\psi$ independent of the visible springs on the raw graph. For each replacing edge, use

$$
H_e=\tfrac12|z_l-z_0|^2+WB,\qquad
B=\tfrac12\left(l\sum_{j=1}^l |z_j-z_{j-1}|^2-|z_l-z_0|^2\right)\ge0.
$$

Write $d=\sum_{\rm path}\sin^2(\Delta\psi/2)/l$, $t=(w-1/8)/(7/8)$ in terms of the original bypass fraction $w(x)$. The split uses $W=w+(1-w)d$. Overlap uses $W=w+(1-w)td$. The forces are $-B\,W_w w'(x)$ on the pilot and $-B\nabla_\psi W$ on the relative coordinates. A decoupled control uses $W=w$. The unforced common solution remains invariant. The [code](parity.cpp) evaluates the complete potential and its two reactions. Directional finite differences on nonaligned fields are checked in [split.cpp](split.cpp).

**The original turning bound has a domain.** On a first descending ramp with the inherited launch energy a premature turn requires work greater than $1/16$. The split has $0\le W_w=1-d\le1$ and preserves the necessary $\sup B>1/14$ test. Overlap has $W_w=1+(1-2t)d$. Even with a changing heat field,

$$
\int_{1/8}^1 W_w\,dw\le\frac78\int_0^1[1+\max(0,1-2t)]dt=\frac{35}{32}.
$$

Hence an early turn in this case requires $\sup B>2/35$. Neither number is a sufficient trigger. Later trips can start from different kinetic energies. The recorded extrema are sampled in integration time.

## Why exact static matching can miss a finite-frequency pulse

For a frozen linear line, hold the endpoint amplitudes fixed and eliminate its internal harmonic stages. Write $D_W(\omega)$ for the resulting two-end dynamic stiffness. With three legs, $k=3W$ and $r=m\omega^2$, its symmetric and antisymmetric eigenvalues are

$$
D_+=-r-\frac{r^2}{k-r},\qquad
D_-=2-\frac r9-\frac{r^2}{9(3k-r)} .
$$

The static response and the first inertial correction agree for all $W>0$. The next correction depends on $W$. More generally, differentiating the stationary quadratic action at fixed endpoint data $a$ cancels all internal variations and gives

$$
a^\dagger(\partial_W D_W)a=2B[z(a)].
$$

For positive stage masses, nonzero frequency, at least three legs and away from internal poles, zero on the right requires a linear interpolation. The inertial equations then force every internal amplitude to vanish. Two consecutive internal zeros force the entire linear interpolation to vanish. Thus for any nonzero endpoint drive the derivative is strictly positive. Two distinct fractions in the same pole-free interval cannot make **exactly** the same finite-frequency two-port response with those masses. This is a limitation on this passive architecture. It is no lower bound of 0.1% on a time-dependent chart. [Matrix checks for three and five legs](line.py) · [Values](line.json)

## Finite occupation

Use $N=2s$ quanta per tested stage and a spin-$s$ doublet. Take the normalized transverse vector $(J_x,J_y)/s$ and imbalance $p=J_z/N$. The action quantum $1/N$ and coherent hopping are hypotheses. The transverse amplitude changes with imbalance. A finite matrix cannot realize a canonical phase commutator proportional to the identity, since a commutator has zero trace. Mere conservation of $N$ does not imply this dynamics.

For clamped endpoints $(1,0)$, define $H=\sum p^2/(2m)+wB$ with $m=3/486$, $B=(3/2)\sum_{\rm legs}\|\Delta z\|^2$ as a sum of operator squares. Activate one or both internal stages on the three-leg path. We diagonalize $NH$ in the $J_x$ basis. Parity is the total excitation number modulo two. With $Y=\sqrt N J_y/s$, the normalized impulse is

$$
2\sum_{j\ {\rm odd}}\langle 0|Y_{\rm last}|j\rangle\langle j|Y_{\rm first}|0\rangle
\sin[(E_j-E_0)t]
$$

where $E_j$ are eigenvalues of $NH$. The code squares before basis compression and bounds omitted odd-state response with twice the product of the two discarded vector norms. That bound applies inside the projected basis. Cutoff enlargement checks the basis separately. The comparison is with the clamped harmonic response, over 256 samples and the fixed parent interval. The two-stage test includes their common spring. No whole-chart quantum trajectory was run.

For an isolated mean-force pilot starting with the clamped system in its ground state, any final state at $w=1$ costs at least $E_0^{\rm physical}(1)-E_0^{\rm physical}(1/8)$. This is a variational work bound, independent of adiabaticity. The same descent argument with $\langle B\rangle$ in place of $B$ applies to that classical pilot. A fully quantum pilot would require a measurement model. The lower bound does not ensure arrival or timing when it is below the mechanical budget. No vacuum-energy subtraction was made. [Spin implementation](doublet.py) · [Boundary checks](boundary.py) · [Pulse refinement](crossing.py)
