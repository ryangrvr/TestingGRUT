"""Derive reciprocal-record inertia from oppositely oriented local response witnesses."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


ETA = np.array([-1.,1.,1.])
INERTIA = 1.
SOURCE = np.array([1.30,.22,.12])
TIMES = np.linspace(0,16.,401)


def dot(x,y):
    return np.sum(x*y*ETA,axis=-1)


def cross(x,y):
    return np.cross(x,y)*ETA


def tangent(x,v):
    return v+dot(x,v)[...,None]*x


def witnesses(x,p,kappa):
    j = cross(x,p)
    norm = np.sqrt(1+dot(j,j)/(4*kappa*kappa))
    return np.stack([norm[...,None]*x+j/(2*kappa),norm[...,None]*x-j/(2*kappa)],axis=-2)


def canonical(pair,kappa):
    difference = pair[...,0,:]-pair[...,1,:]
    middle = (pair[...,0,:]+pair[...,1,:])/2
    norm = np.sqrt(-dot(middle,middle))
    x = middle/norm[...,None]
    p = -cross(x,kappa*difference)
    return x,p


def witness_rhs(_time,flat,kappa,normalized,source=SOURCE,inertia=INERTIA):
    pair = flat.reshape(2,3)
    x,_ = canonical(pair,kappa)
    difference = pair[0]-pair[1]
    separation_gradient = kappa**2/inertia*difference
    if normalized:
        middle = (pair[0]+pair[1])/2
        source_gradient = tangent(x,-source)/(2*np.sqrt(-dot(middle,middle)))
    else:
        source_gradient = -source/2
    return np.r_[cross(separation_gradient+source_gradient,pair[0]),
                 -cross(-separation_gradient+source_gradient,pair[1])]/kappa


def cotangent_rhs(_time,flat,kappa,normalized):
    x,p = flat.reshape(2,3)
    if normalized:
        norm = 1.
        dx = p/INERTIA
    else:
        norm = np.sqrt(1+dot(p,p)/(4*kappa*kappa))
        potential = -dot(SOURCE,x)
        dx = (1/INERTIA+potential/(4*kappa*kappa*norm))*p
    dp = norm*tangent(x,SOURCE)+dot(dx,p)*x
    return np.r_[dx,dp]


def solve(rhs,initial,args):
    solution = solve_ivp(rhs,(TIMES[0],TIMES[-1]),initial.ravel(),args=args,t_eval=TIMES,
                         method='DOP853',rtol=2e-12,atol=1e-13,max_step=.07)
    assert solution.success
    return solution.y.T.reshape(-1,2,3)


def case(x,p,kappa,reference):
    prepared = witnesses(x,p,kappa)
    rows = []
    for normalized in (True,False):
        pair = solve(witness_rhs,prepared,(kappa,normalized))
        x_now,p_now = canonical(pair,kappa)
        theory = solve(cotangent_rhs,np.stack([x,p]),(kappa,normalized))
        mapped = np.stack([x_now,p_now],axis=1)
        difference = pair[:,0]-pair[:,1]
        lock_energy = (kappa**2/(2*INERTIA))*dot(difference,difference)
        source_energy = -dot(SOURCE,x_now if normalized else np.mean(pair,axis=1))
        energy = lock_energy+source_energy
        phase_defect = float(np.max(abs(dot(pair,pair)+1)))
        energy_defect = float(np.max(abs(energy-energy[0])))
        difference_theory = float(np.max(abs(theory-mapped)))
        assert max(phase_defect,energy_defect,difference_theory)<1e-9
        rows.append({'midpoint_normalized':normalized,
                     'max_unit_determinant_defect':phase_defect,'max_energy_error':energy_defect,
                     'exact_cotangent_flow_error':difference_theory,
                     'relative_tilt_distance_max':float(np.max(np.arccosh(1+dot(difference,difference)/2))),
                     'difference_from_declared_continuum_record':float(np.max(abs(mapped-reference)))})
    return {'witness_area_coefficient':kappa,'lock_strength':kappa**2/INERTIA,'cases':rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    c,s = np.cosh(.38),np.sinh(.38)
    x = np.array([c,s,0.])
    p = np.array([.21*s,.21*c,.3])
    reference = solve(cotangent_rhs,np.stack([x,p]),(1.,True))
    rows = [case(x,p,kappa,reference) for kappa in (.7,1.4,2.8,5.6,11.2)]
    convergence = np.array([row['cases'][1]['difference_from_declared_continuum_record'] for row in rows])
    assert max(abs(convergence[-2:]*np.array([5.6,11.2])**2/(convergence[-3]*2.8**2)-1))<.1
    args.output.write_text(json.dumps({'two_local_witnesses':rows},indent=2)+'\n')


if __name__ == '__main__':
    main()
