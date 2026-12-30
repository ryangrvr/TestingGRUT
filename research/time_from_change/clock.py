"""The actual six-half clock, a timing comparison and equal-prior controls.

No trajectory data or fitted parameters enter the two-system detector.
"""
from itertools import combinations
import numpy as np

J = np.sqrt(2.)
E = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
Q = np.array([[0, 1j], [-1j, 0]])
D = (np.kron(Q, Z) - np.kron(Z, Q)) / 2
ZERO = E[:, 0]


def density(psi):
    return np.outer(psi, psi.conj())


def error(x):
    return float(np.max(np.abs(x)))


def accuracy(delta):
    """Best one-read discrimination with equal priors, delta = rho+ - rho-."""
    return .5 + np.abs(np.linalg.eigvalsh(delta)).sum()/4


def spins():
    # S_i dot S_j from the permutation of two physical spins. Bit 0 is first.
    basis = np.eye(64)
    pair = {}
    for i, k in combinations(range(6), 2):
        swap = basis.reshape((2,)*6 + (64,)).swapaxes(i, k).reshape(64, 64)
        pair[i, k] = .5*swap - .25*basis
    total = 4.5*basis + 2*sum(pair.values())
    H = sum(pair[e] for e in [(0, 2), (1, 2), (2, 3), (3, 4), (3, 5)])
    P = [pair[e] + .75*basis for e in [(0, 1), (2, 3), (4, 5)]]
    # The three pair labels commute with total spin. Select rank-one joint spaces.
    columns = []
    for pattern in [(0, 0, 0), (1, 0, 1), (1, 1, 1)]:
        loss = total + sum(p if not bit else basis-p for bit, p in zip(pattern, P))
        w, v = np.linalg.eigh(loss)
        assert abs(w[0]) < 1e-10 and w[1] > .1
        columns.append(v[:, 0])
    if columns[1] @ H @ columns[2] < 0:
        columns[2] *= -1
    return pair, total, H, P[1], np.column_stack(columns)


def single():
    pair, total, H, W, V = spins()
    A = V[:, 1:]
    heff = -.75*np.eye(3)
    heff[1:, 1:] += J*X
    current = 1j*(H@W-W@H)/J
    w, v = np.linalg.eigh(H)
    phase = np.linspace(0, 2*np.pi, 257)

    def evolve(x, scale=1.):
        return v @ ((v.T@x)[:, None]*np.exp(-1j*(scale*w[:, None])*(phase/(2*J*scale))))

    states = evolve(A[:, 0])
    z = 1 - 2*np.einsum('it,it->t', states.conj(), W@states).real
    q = np.einsum('it,it->t', states.conj(), current@states).real
    a, b = states[:, 64], states[:, 192]
    delta = density(a)-density(b)
    pair_spread = {str(i)+str(k): float(np.trace(T@delta).real) for (i, k), T in pair.items()}
    marginals = [states.reshape((2,)*6+(257,)).swapaxes(i, 0).reshape(2, 32, 257) for i in range(6)]
    test = dict(singlet=error(total@V), invariant_block=error(H@V-V@heff),
                Q=error(current@A-A@Q), Z=error((np.eye(64)-2*W)@A-A@Z),
                cosine=error(z-np.cos(phase)), sine=error(q-np.sin(phase)),
                single_spin=max(error(np.einsum('ajt,bjt->abt', r, r.conj())-E[:, :, None]/2)
                                for r in marginals),
                pair_contrast=max(map(abs,pair_spread.values())),
                orthogonal=abs(a.conj()@b), blank_unchanged=error(W@evolve(V[:, 0])),
                recurrence=error(density(states[:, -1])-density(states[:, 0])),
                scale=error(states-evolve(A[:, 0], 7.)),
                current_success=abs(.5+np.trace(current@delta).real/4-1),
                incompatibility=abs(np.linalg.norm(Z@Q-Q@Z, 2)-2.))
    return dict(energy_block=(V.T@H@V).tolist(), singlets=int(sum(np.linalg.eigvalsh(total)<1e-8)),
                W_quarters=((1-z[[64, 192]])/2).tolist(), Q_quarters=q[[64, 192]].tolist(),
                differences_spin_dots=pair_spread, errors=test)


def signal(sign):
    return (ZERO-1j*sign*X@ZERO)/np.sqrt(2)


def common_time(sign):
    # Exact uniform phase average via the three distinct energies of two clocks.
    s = np.kron(signal(sign), ZERO)
    H = np.kron(X, E)+np.kron(E, X)
    w, v = np.linalg.eigh(H)
    state = v.T @ s
    rho = v @ (density(state)*(np.abs(w[:, None]-w)<1e-10)) @ v.T
    check = np.zeros_like(rho)
    for a in np.arange(19)*np.pi/19:
        u = E*np.cos(a)-1j*X*np.sin(a)
        check += density(np.kron(u, u)@s)/19
    return rho, error(rho-check)


def relational():
    plus, a = common_time(1)
    minus, b = common_time(-1)
    delta = plus-minus
    swap = np.eye(4).reshape(2, 2, 4).swapaxes(0, 1).reshape(4,4)
    s = delta.reshape(2, 2, 2, 2)
    # Independently forget the phase of the first clock as well.
    u = np.kron(X, E)
    results = dict(optimal=accuracy(delta), detector=.5+np.trace(D@delta).real/4,
                   signal_only=accuracy(np.trace(s,axis1=1,axis2=3)),
                   reference_only=accuracy(np.trace(s,axis1=0,axis2=2)),
                   real_effects=accuracy(delta.real), unordered=accuracy((delta+swap@delta@swap)/2),
                   independent=accuracy((delta+u@delta@u)/2))
    H = np.kron(X,E)+np.kron(E,X)
    errs = {k:abs(x-(.75 if k in ['optimal','detector'] else .5)) for k,x in results.items()}
    errs.update(phase_sum=max(a,b),commutes=error(H@D-D@H),
                identity=error(delta-D/2), effect_norm=abs(np.linalg.norm(D, 2)-1.))
    return dict(success=results, errors=errs)


def transfers():
    # Only one of [front, memory, rear, spare] is active. The others are blank.
    # D is evaluated on the block at the indicated location and the reference.
    e = np.eye(4)
    put = np.kron(e[:, :1], np.eye(4))
    flip = np.kron(np.eye(4)-density(e[1]),np.eye(4))+np.kron(density(e[1]),np.kron(X,E))
    spare = np.kron(e[[0,3,2,1]],np.eye(4))
    cases = [(f'angle_{k}_pi_over_8', k*np.pi/8, np.eye(16)) for k in range(5)]
    cases += [('reset',np.pi/2,spare), ('flip',np.pi/2,flip)]
    records = {}
    for name, angle, after in cases:
        delta = put @ (common_time(1)[0]-common_time(-1)[0]) @ put.T
        log = []
        for i in [0,2]:
            perm = list(range(4))
            perm[i],perm[1] = 1,i
            gate = np.exp(1j*angle)*(np.cos(angle)*np.eye(4)-1j*np.sin(angle)*e[perm])
            G = after@np.kron(gate,np.eye(4))
            delta = G@delta@G.conj().T
            log.append({loc:.5+np.trace(np.kron(density(e[j]),D)@delta).real/4
                        for j,loc in enumerate(['front','memory','rear','spare'])})
        records[name] = log
    return records
