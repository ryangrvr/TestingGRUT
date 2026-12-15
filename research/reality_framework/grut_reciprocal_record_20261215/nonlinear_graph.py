"""Nonlinear gauge and live-record evolution on the formed cubical graph."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from grown_record import FRAMEWORK, Cubes, seam


class NonlinearGraph:
    def __init__(self, cells):
        self.mesh = cells.mesh
        self.d0, self.d1 = cells.d0, cells.d1
        h = self.mesh.h
        self.d0_scaled = self.d0.astype(float) / h
        self.d1_scaled = self.d1.astype(float) / h
        self.d0_transpose = self.d0_scaled.T.tocsr()
        self.d1_transpose = self.d1_scaled.T.tocsr()
        self.nv, self.ne, self.nf = self.mesh.n, len(self.mesh.i), self.d1.shape[0]
        self.ix = [self.ne, 2*self.ne, 2*self.ne+self.nv, 2*self.ne+2*self.nv, 2*self.ne+3*self.nv]
        self.vertices = cells.corners.ravel()
        self.edge = [cells.edge_samples[...,a].ravel() for a in range(3)]
        self.face = [cells.face_samples[...,a].ravel() for a in range(3)]
        self.ce, self.cb = np.concatenate(self.edge), np.concatenate(self.face)
        self.wv = np.bincount(self.vertices, minlength=self.nv)/8
        self.we = np.bincount(self.ce, minlength=self.ne)/8
        self.wf = np.bincount(self.cb, minlength=self.nf)/8
        self.orphan_e = self.we == 0
        self.orphan_f = self.wf == 0
        self.wv[self.wv==0] = 1/8
        self.we[self.orphan_e] = 1/8
        self.wf[self.orphan_f] = 1/8
        self.inv_e = 1/self.we
        self.inv_v = 1/self.wv
        self.reference = float(h**3)
        self.cells = cells

    def split(self, field):
        return np.split(field, self.ix)

    def initial(self):
        m = self.mesh
        xp = self.cells.midpoints
        a_spatial = .35/2 * np.column_stack([-xp[:,1],xp[:,0],np.zeros(self.ne)])
        a = seam.plateau(xp, .24, .5) * a_spatial[np.arange(self.ne),self.cells.edge_axis]
        b = self.d1_scaled @ a
        corner = sum(b[index]**2 for index in self.face)
        strength = (np.bincount(self.vertices, weights=corner, minlength=self.nv)/8)/self.wv
        r = -.5*np.log1p(strength)
        lower = m.x[self.cells.face_origin]
        step = (1 - np.eye(3)[self.cells.face_axis])*m.h/2
        center = lower+step
        seed = .002 * seam.radial_bump(center-np.array([-.09,0.,0.]), .17) * (self.cells.face_axis==2)
        P = self.d1_transpose @ seed
        empty = np.zeros(self.nv)
        return np.concatenate([a, P, r, empty, empty, empty])

    def rhs(self, state):
        A,P,r,chi,pr,pc = self.split(state)
        u = np.exp(r)
        D = self.inv_e*P
        B = self.d1_scaled @ A
        u_c = u[self.vertices]
        chi_c = chi[self.vertices]
        ue_inv = 1/u_c
        squares = np.zeros_like(u_c)
        product = np.zeros_like(u_c)
        eg, bg = [], []
        for edge, face in zip(self.edge, self.face):
            flux = B[face]
            e = (D[edge]-chi_c*flux)*ue_inv
            eg.append(e)
            bg.append(u_c*flux-chi_c*e)
            squares += .5*u_c*(e*e-flux*flux)
            product += e*flux
        dA = -self.inv_e*np.bincount(self.ce, weights=np.concatenate(eg), minlength=self.ne)/8
        dA[self.orphan_e] = -D[self.orphan_e]
        m_load = np.bincount(self.cb, weights=np.concatenate(bg), minlength=self.nf)/8
        m_load[self.orphan_f] = self.wf[self.orphan_f]*B[self.orphan_f]
        dP = self.d1_transpose @ m_load
        v1 = np.bincount(self.vertices, weights=squares, minlength=self.nv)/8
        v2 = np.bincount(self.vertices, weights=product, minlength=self.nv)/8

        speed_r, speed_c = self.inv_v*pr, self.inv_v*u**2*pc
        inv_u2 = u**-2
        d_chi = self.d0_scaled @ chi
        i, j = self.mesh.i, self.mesh.j
        stiffness_chi = .5*(inv_u2[i]+inv_u2[j])*self.we
        s1 = self.we*d_chi**2
        gradient_conjugate = (np.bincount(i, s1, self.nv)+np.bincount(j, s1, self.nv))*inv_u2/2
        force_r = (
            v1 - pc*speed_c - self.wv*(u-(1+chi**2)/u)/2 + gradient_conjugate
            - self.d0_transpose @ (self.we*(self.d0_scaled @ r))
        )
        force_c = v2-self.wv*chi/u-self.d0_transpose @ (stiffness_chi*d_chi)
        return np.concatenate([dA,dP,speed_r,speed_c,force_r,force_c])

    def energies(self, state):
        A,P,r,chi,pr,pc = self.split(state)
        u = np.exp(r)
        D = self.inv_e*P
        B = self.d1_scaled @ A
        uc, cc = u[self.vertices], chi[self.vertices]
        energy_e, energy_b = 0., 0.
        for ix, jx in zip(self.edge, self.face):
            b = B[jx]
            energy_e += np.sum((D[ix]-cc*b)**2/uc)/16
            energy_b += np.sum(uc*b**2)/16
        energy_e += self.we[self.orphan_e] @ D[self.orphan_e]**2/2
        energy_b += self.wf[self.orphan_f] @ B[self.orphan_f]**2/2
        dr = self.d0_scaled @ r
        dc = self.d0_scaled @ chi
        i,j = self.mesh.i,self.mesh.j
        gradient = .5*self.we @ (dr**2 + .5*(u[i]**-2+u[j]**-2)*dc**2)
        kinetic = .5*self.inv_v @ (pr**2+u**2*pc**2)
        potential = .5*self.wv @ (u+(1+chi**2)/u-2)
        return self.reference*np.array([energy_e, energy_b, kinetic, potential, gradient])

    def gauss(self, state):
        P = self.split(state)[1]
        return float(np.linalg.norm(self.d0.T @ P)/max(np.linalg.norm(P),1e-30))


def rk4(task, state, step):
    s1 = task.rhs(state)
    s2 = task.rhs(state + step*s1/2)
    s3 = task.rhs(state + step*s2/2)
    s4 = task.rhs(state + step*s3)
    return state+step*(s1+2*s2+2*s3+s4)/6


def replay(task, duration, slots, label, checkpoint=None):
    q = task.initial()
    e0 = float(task.energies(q).sum())
    secant_step = 2.**-16
    direction = task.rhs(q)
    autonomous_variation = (
        task.energies(q+secant_step*direction).sum()-task.energies(q-secant_step*direction).sum()
    )/(2*secant_step*e0)
    assert abs(autonomous_variation)<1e-6
    output = []
    unit = duration/slots
    sampled = set(np.linspace(0, slots, 25,dtype=int))
    before = None
    first = 0
    if checkpoint is not None and checkpoint.exists():
        with np.load(checkpoint,allow_pickle=False) as saved:
            assert int(saved['slots']) == slots and float(saved['duration']) == duration
            q = saved['state']
            prior = saved['before']
            before = prior if prior.size else None
            output = json.loads(str(saved['readouts']))
            first = int(saved['next_step'])
        print(f'{label} resumed at step {first}/{slots}',file=sys.stderr,flush=True)
    for i in range(first,slots+1):
        if i in sampled:
            energy = task.energies(q)
            P, r, chi = task.split(q)[1:4]
            e = float(energy.sum())
            output.append({
                "time": i*unit, "electric": float(energy[0]), "magnetic": float(energy[1]),
                "record_kinetic": float(energy[2]), "record_potential": float(energy[3]),
                "record_gradient": float(energy[4]), "relative_energy_change": e/e0-1,
                "relative_gauss": task.gauss(q),
                "central_record_r": float(r[task.mesh.center]), "central_record_chi": float(chi[task.mesh.center]),
                "record_rms": float(np.sqrt(task.wv@(r**2+chi**2)/np.sum(task.wv))),
            })
        if i and i % max(1,slots//8) == 0 and label:
            print(f"{label} step {i}/{slots}", file=sys.stderr, flush=True)
        if i == slots-8:
            before = q.copy()
        if i < slots:
            q = rk4(task, q, unit)
            if checkpoint is not None and (i+1) % max(1,slots//8) == 0:
                temporary = checkpoint.with_suffix('.tmp')
                with temporary.open('wb') as stream:
                    np.savez(stream,slots=slots,duration=duration,state=q,
                             before=np.empty(0) if before is None else before,
                             readouts=json.dumps(output),next_step=i+1)
                temporary.replace(checkpoint)
    undo = q.copy()
    for _ in range(8):
        undo = rk4(task, undo, -unit)
    assert max(r["relative_gauss"] for r in output)<1e-10
    return q, {
        "time_step_over_link_spacing": unit/task.mesh.h, "steps": slots,
        "initial_hamiltonian_directional_energy_residual": float(autonomous_variation),
        "inverse_last_eight_relative_state_defect": float(np.linalg.norm(undo-before)/np.linalg.norm(before)),
        "max_relative_energy_error": max(abs(r["relative_energy_change"]) for r in output),
        "max_relative_gauss": max(r["relative_gauss"] for r in output),
        "checkpoints": output,
    }


def run(smoke):
    mesh = seam.grow(4096 if smoke else 262144)
    task = NonlinearGraph(Cubes.formed(mesh))
    duration = .24 if smoke else 4.8
    count = max(16,math.ceil(duration/(.12*mesh.h)))
    q, primary = replay(task, duration, count, "Coarse")
    q2, refined = replay(task, duration, 2*count, "Refined")
    error = np.linalg.norm(q2-q)/np.linalg.norm(q2)
    assert error < 1e-3 and refined["max_relative_energy_error"] < 2e-4
    return {
        "growth": mesh.growth, "coarse": primary, "refined": refined,
        "relative_final_state_difference": float(error),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.smoke), indent=2) + "\n")


if __name__ == "__main__":
    main()
