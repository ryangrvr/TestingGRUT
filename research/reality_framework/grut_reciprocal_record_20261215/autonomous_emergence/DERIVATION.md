# Repair, equilibrium and the current response

20 December 2026 · [Measured results](REPORT.md) · [Previous Hamiltonian](../micro_to_mobile_continuum/REPORT.md) · [Wave identities](../emergent_vacuum/DERIVATION.md)

## 1. A link needs both material and energy

Let $b_e$ run from zero to one and let $d_i=\sum_{e\ni i} b_e$. A completed edge takes $a$ units from each endpoint. Initially every possible site has $Q$ available, even sites outside the connected component. If $q_i$ is free material, the invariant and its local current equation are

$$
\sum_i q_i +2a\sum_e b_e = NQ,\qquad
\dot q_i + a\dot d_i=-\sum_j I_{ij},\qquad I_{ij}=-I_{ji}.
$$

At rest $q_i=Q-a d_i$. The primary convention $a=1/2$ treats material as a coherent mean, while $a=1$ costs two per link. The older local capacity law with every $C_i$ fixed is stronger. A nonzero divergence of the current changes $C_i$.

For the original 54 places put $f_i=q_i/54$, $s_i=\sqrt{f_i(1-f_i)}$. At held shear and zero field, the implemented Hamiltonian, including the proposed energy of free stock, is

$$
H=\sum_i\left[\frac{\epsilon}{2a}q_i+
\frac{p_i^2}{2\nu_i}+\nu_i(\cosh r_i-1)\right]
+\sum_{e=ij} b_e\left[h_{ij}+\nu_e(\cosh(r_i-r_j)-1)\right]+H_{\rm store},
$$

$$
\nu_i=q_i/27,\qquad \nu_e=(\nu_i+\nu_j)/2,\qquad
h_{ij}=f_i+f_j-2s_i s_j\cos(\theta_i-\theta_j).
$$

The canonical pairs are $(\theta_i,q_i)$ and $(r_i,p_i)$. A common phase rotation can be dropped. Binding releases $\epsilon$ before paying the changed interactions. This term changes the relative energy of topologies. It is an extra physical postulate even though it drops out of neutral transport at fixed number. For a pair of isolated, initially aligned endpoints the exact cost is

$$
\epsilon_{\min,1}=2[(Q-a)/54]^2.
$$

There is no energy to buy even the first link at $\epsilon=0$ in the tested mobile sector. The older fixed-filling charge $50/81$ would ignore the endpoint debits. For a new edge one must evaluate **all** incident terms at the new population. [The ledger](ledger.py) uses the degrees immediately before each event and checks telescoping against the final hopping sum. The first edge sets the maximum at $Q=30$. At $\epsilon=1$ the first-edge bound explains the high-stock cutoff. The low cutoff is $Q\ge6a+1$ for one surviving mobile unit per site. Strict positivity alone requires $Q>6a$. The swept integer results apply to these histories and the at-rest path.

## 2. A closed energy account can still heat the system

In the radiative trial, the difference between local energy before and after each provisional debit, including the new edge and the change in inertia, is $R$. Reject an overdraft or a missing three-step witness. Otherwise each endpoint receives $R/2$ by setting $p_i'^2=p_i^2+\nu_i'R$. Signs come from a fixed random stream. Assembly stores the same exact surplus locally before the live run starts. The two initial preparations release all of it or retain all of it. All subsequent accepted repairs release their surplus. The topology changes are timed energy-preserving jumps. No reverse transition or Hamiltonian for the random choices has been derived.

[The solver](thermal.cpp) splits off the kinetic flow. In a drift of length $h$, $r$ increases by $hv$ and $\theta$ decreases by $hv^2/54$, with $v=p/\nu$. The remaining fixed-$r$ flow uses implicit midpoint. A symmetric composition with weights $a_4,1-2a_4,a_4$, $a_4=1/(2-\sqrt[3]2)$, raises the order to four. Symplecticity applies between events in the converged midpoint limit. The charge current of a live edge is $2s_i s_j\sin(\theta_i-\theta_j)$ outward from $i$. The neutral stock constraint and the divergence of the electric field are different tests. The zero-field runs have zero electric field identically.

Define the shell by a fixed indicator $w_i$ for depth at least 12 on the **planned** completed chart. Otherwise a changing shell could sweep across the energy being measured. Charge onsite energy locally and each edge half to each end. With $H_w$ this weighted sum, net export is $H_w(0)+\sum_{\rm jumps}\Delta H_w-H_w(t)$. Subtracting the analogous free-number balance removes rest energy when $a=1/2$ and $\epsilon=1$. The mechanical part of the current has a direct expression,

$$
J_r=\frac12\sum_{ij\ {\rm edges}}(w_i-w_j)\nu_{ij}
\sinh(r_i-r_j)(v_i+v_j).
$$

This follows by differentiating the radial kinetic energy and the two halves of each gradient energy at fixed density. [The independent integration](flux.cpp) samples the actual nonlinear trajectory and uses composite Simpson quadrature separately between successive events. The remaining current includes hopping, density work and numerical error. Positive net export need not produce a cold interior.

For the separate ideal storage arm the surplus stays as $p_e^2/2$ on a new cyclic coordinate. It cannot leak back. The record remains exactly at zero by symmetry. To follow carriers near a pole of the filling coordinates use

$$
{\bf S}_i=(s_i\cos\theta_i,s_i\sin\theta_i,f_i-1/2),\qquad
54\dot{\bf S}_i=(-2\sum_j S_j^x,-2\sum_j S_j^y,d_i)\times{\bf S}_i .
$$

The sums are over active neighbors. The [midpoint solver](stored.cpp) differentiates this equation and its update. Length, total population and the quadratic fixed-topology Hamiltonian are midpoint invariants up to solve error. For a phase kick $-F_i/27$, the initial derivative is $(F_i S_i^y,-F_i S_i^x,0)/27$. Read $2\delta\dot S_i^z$ against the independent electric pulse. The second experiment changes only the tangent, leaving the base trajectory untouched.

## 3. Why the revised law has an exact stationary solution

The old hopping derivative depends on coordination even at half filling. Replace it by the average of the old particle and hole energies. Give each unoccupied direction one available place. With $a=1/2$ define

$$
h^{\rm sym}_{ij}=1-2s_i s_j\cos(\theta_i-\theta_j),\qquad
m_i=60-d_i,\quad n_i=q_i+d_i/2,\quad f_i=q_i/m_i.
$$

This is an effective continuous capacity during a ramp. It has 54 places in a fully coordinated neighborhood. In the reformulated phase space $(\theta_i,n_i)$ are canonical. The link coordinates carry the binding change. At $n_i=30$ one has $q_i=m_i/2$ for every degree. Aligned phases then give no current, $\partial h^{\rm sym}/\partial f_i=0$ and $h^{\rm sym}=1/2$. All phases advance together at unit rate. Set the fields and their momenta to zero. This remains a solution for **any** admissible progress history. For comparison the control with only a change of capacity still has derivative $d_i/m_i$. A fixed place count with the symmetric energy still changes the filling at a debit.

Take a dormant candidate whose first successful qualification batch is $j$. Assign the ideal coordinate $x_e$ mass $M_e=(3j+2)^2/4$. A previously completed three-edge path sets its gate $g_e$ to one. On the forward solution $x_e\ge0$, $b_e=g_e\min(x_e,1)$. Keep the old raw links fully occupied. Write the mechanical energy as

$$
H_{\rm sym}=\sum_i n_i+\sum_e\left[\frac{P_e^2}{2M_e}
+b_e(h^{\rm sym}_e-1)\right]+H_{\rm radial}.
$$

The free-energy term contributes the minus one in the bracket. The gate can be specified by products of completion indicators along admissible routes. It changes at $x_e=0$ for the newly unlocked slider. Thus changing the gate multiplies zero, carrying no work on this branch. An explicit force discontinuity remains. With the right derivative at release the forward solution in elapsed time $t$ is

$$
T_e=2\sqrt{M_e},\qquad
x_e(t)=
\begin{cases}
(t/T_e)^2 & 0\le t\le T_e,\\
1+2(t-T_e)/T_e & t>T_e.
\end{cases}
$$

The momentum is $\min(t,T_e)/2$ and the kinetic energy is $b_e/2$. The other half unit is in hopping. The loss of one free unit pays both terms exactly. The earliest completion time is the earliest maximum completion time along a witnessing path plus $T_e$. [The event calculation](symmetry.py) finds paths from the signed occupied ports. It uses no spatial radius, depth, target wave, energy reset or global repair deadline. Ties complete together. No candidate exhausted its eight batches in these four histories. In these samples the ballot affected the time to completion and left the full reachable closure intact.

There is a useful bound at fixed topology. With $\delta_i=f_i-1/2$, the inequality $2s_i s_j\le s_i^2+s_j^2$ gives

$$
\sum_e b_e(h^{\rm sym}_e-1/2)\ge \sum_i d_i \delta_i^2.
$$

A small fixed excess above the aligned minimum bounds the mean square filling error on active sites. This proves no decay. Energy deposited by a perturbation cannot leave through a decoupled store on a fixed chart. The gate construction only supplies a forward solution from the declared data. Hard stops, unbounded free travel, a compiled mark distribution, effective places and access to three-link witnesses are assumptions. Return from a finite track, reversible qualification memory and a clock for the whole history are separate physical problems.

## 4. Independent stationary and wave checks

With the original hopping law and the link incidence gradient $G$, let $A$ be adjacency, $U=|G|$, $d=G r$ in this paragraph and $c=2(\cosh r-1)+U^T(\cosh d-1)$. At fixed total number the stationarity equation for 54 fixed places is

$$
\deg_i+c_i-(1-2f_i)(As)_i/s_i=\mu .
$$

At each iteration solve the scalar number constraint using $f_i=(1-z_i/\sqrt{z_i^2+4(As)_i^2})/2$ with $z_i=\deg_i+c_i-\mu$. For the new law replace $z_i$ by $(c_i-\mu)m_i/54$ and hold $\sum m_i f_i$ fixed. At zero field the original energy has a strictly positive filling Hessian for every connected chart in the open filling interval. Each two-site determinant is proportional to $1-(1-2f_i)^2(1-2f_j)^2>0$ and each diagonal is positive. The aligned stationary point is the unique interior filling minimum. At imposed magnetic flux we check local stability only.

For perturbations of $\nu=q/27$, put $X_i=(1-2f_i)/s_i$. The pressure and current matrices are

$$
Q_0=\operatorname{diag}\left(\frac{As}{8s^3}\right)-
\frac18\operatorname{diag}(X)A\operatorname{diag}(X),\qquad
T=G^T\operatorname{diag}(2s_i s_j/729)G .
$$

For variable places multiply $Q_0$ on both sides by $\operatorname{diag}(54/m_i)$. In the symmetric stationary branch this gives $Q_{ii}=(d_i/2)(54/m_i)^2$, $T=L/1458$ with $L=G^TG$. Ordered half filling therefore predicts $c_*=\sqrt{1.5}/27$ and **no** third-derivative term. At other ordered fillings the coefficient of $-tD^{(3)}$ is $(1-2f)^2/[48f(1-f)]$. The general current readout is $Tp/\tau_*$, with $\tau_*=2f_*(1-f_*)/729$. For the original stationary state $f_*$ solves the bulk equation at the finite sample's chemical potential. The wave test uses the whole chart at twelve times, normalized by the field norm over all sites and times. Six-direction first arrivals follow the [previous cap definition](../emergent_vacuum/fronts.py). The massive record is allowed 32 units because some 1% arrivals were censored at 20. We keep both counts in the cold archive.

For magnetized tests, $B=1$ is applied to the xy faces. The [stationary solve](equilibrium.py) includes the radial record, face pressure and variable mass. Completing the magnetic square subtracts twice the face pressure from the radial Hessian diagonal. For the remaining radial and density block replace each off-diagonal with minus its absolute value to form $L_c$. Checking $x>0$ and $L_c x>0$ certifies strict diagonal dominance after scaling. The electric and shear kinetic block is positive by square completion. A separate [recalculation](probes.py) uses the variable-place Hessian. A nonzero source current is necessary. Without a drive on this open exact-flux chart, $C^T W C a=0$ with $W>0$ implies $C a=0$ by taking the inner product with $a$. No spontaneous stationary uniform magnetic field has been obtained.

## 5. A short-window spectral check

The [source](window.py) is a transpose curl of an axially oscillating face packet tapered by depth. For a pure electric input $p$ normalize by $Z=p^TMp$. With the [parent block notation](../micro_to_mobile_continuum/network.py), $v=J^T \operatorname{diag}(1/\nu) F^T D_B p_E$. The leading density term is $Tv\,t^5/5!$. The paired electric autocorrelation begins at $(v^TTv/Z)t^8/8!$. We form the differences of moments before evaluation to avoid subtracting almost equal unit signals. Values are Taylor series through the eleventh power of $KM$, checked against the independent positive eighth-order coefficient. A single tapered curl has transverse gradients. The improved null uses $C^TC(\hat z\psi)$, for which the z component of the next curl vanishes in a uniform interior by commutation of differences. Inhomogeneous weights in $D_B$ allow a small residual.

The [periodic control](aperture.py) places exactly the same vector of edge amplitudes in a cube of side 80. In Fourier space form the curl with forward differences $e^{ik_j}-1$. Factor $M=LL^*$ and diagonalize the Hermitian $L^*KL$ at each momentum, with weights from $L^*p$. Verify the axial mode against the previous small ordered matrix at the measured filling. The irregular chart uses the parent Lanczos quadrature with 96 and 192 steps, quarter-unit samples through time 12 and no damping. Hard bin membership is sensitive to quadrature resolution. The transport distance and the time-domain comparison are much more stable. The stored histograms use bins of width 0.005 starting at zero. They represent quadrature nodes and weights. No lines were fitted.
