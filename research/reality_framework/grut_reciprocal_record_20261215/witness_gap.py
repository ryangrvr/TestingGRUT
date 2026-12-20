"""Distinguish normalized and raw readings after matching their vacuum record gap."""

import argparse
import json
from pathlib import Path

import numpy as np

from witness_pair import dot, witness_rhs


def spectrum(field,kappa,normalized):
    source = np.array([1+field**2/2,field**2/2,0.])
    fixed = np.sqrt(-dot(source,source))
    midpoint = source/fixed
    tangent = np.array([[midpoint[1],midpoint[0],0.],[0.,0.,1.]])
    base = np.tile(midpoint,(2,1))
    inverse_inertia = 1. if normalized else 1-1/(4*kappa*kappa)
    assert inverse_inertia>0
    operator = np.empty((4,4))
    for col in range(4):
        shift = np.zeros((2,3),dtype=complex)
        shift[col//2] = 1e-24j*tangent[col%2]
        result = witness_rhs(0.,(base+shift).ravel(),kappa,normalized,source,1/inverse_inertia)
        rates = result.imag.reshape(2,3)/1e-24
        operator[:,col] = dot(rates[:,None,:],tangent[None,:,:]).ravel()
    roots = np.linalg.eigvals(operator)
    gap = np.sort(roots.imag[roots.imag>0])
    predicted = np.sqrt(fixed*(1. if normalized else 1+(fixed-1)/(4*kappa*kappa)))
    assert len(gap)==2 and max(abs(roots.real))<1e-10 and max(abs(gap-predicted))<1e-10
    return {'field':field,'kappa':kappa,'normalized_midpoint':normalized,
            'shared_static_energy':float(fixed-1),'bare_lock_strength':kappa*kappa*inverse_inertia,
            'gaps':gap.tolist(),'predicted_gap':float(predicted)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    rows = [spectrum(field,kappa,normalized) for kappa in (1.,2.,4.)
            for field in (0.,.5,1.,2.) for normalized in (True,False)]
    args.output.write_text(json.dumps({'vacuum_matched_witness_gaps':rows},indent=2)+'\n')


if __name__ == '__main__':
    main()
