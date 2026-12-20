"""Quantize the response matrix on its full hyperboloid in a frozen flux cell."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal


def radial(flux_factor,hbar,count,m=0,states=1,outer=4.):
    faces = np.linspace(1.,outer,count+1)
    step = faces[1]-faces[0]
    trace_half = (faces[:-1]+faces[1:])/2
    link = .5*hbar**2*(faces**2-1)/step**2
    diagonal = link[:-1]+link[1:]+flux_factor*trace_half-1
    diagonal[-1] += link[-1]
    diagonal += .5*hbar**2*m*m/(trace_half**2-1)
    levels,vectors = eigh_tridiagonal(diagonal,-link[1:-1],select='i',select_range=(0,states-1))
    return trace_half,levels,vectors


def slope(flux_factor,hbar,count,outer):
    x,_,vectors = radial(flux_factor,hbar,count,outer=outer)
    return float(x @ vectors[:,0]**2)


def run_cell(hbar,count,outer=4.):
    flux = np.sqrt(2.)
    t,energies,modes = radial(flux,hbar,count,states=16,outer=outer)
    first = float(t @ modes[:,0]**2)
    overlaps = modes[:,1:].T @ (t*modes[:,0])
    second = -2*np.sum(overlaps**2/(energies[1:]-energies[0]))
    eps = 8e-4
    difference = (slope(flux+eps,hbar,count,outer)-slope(flux-eps,hbar,count,outer))/(2*eps)
    assert second<0 and abs(second-difference)<2e-5
    norm = slope(1.,hbar,count,outer)**2
    parallel = (first/flux)**2/norm
    split = first*second/(flux*norm)
    _,angle,_ = radial(flux,hbar,count,m=1,outer=outer)
    _,reverse,_ = radial(flux,hbar,count,m=-1,outer=outer)
    assert angle[0] == reverse[0]
    return {'hbar':hbar,'radial_cells':count,'outer_trace_half':outer,
            'ground_energy_at_unit_flux':float(energies[0]),
            'angular_gap':float(angle[0]-energies[0]),'opposite_angular_gap':float(reverse[0]-energies[0]),
            'first_derivative':first,'second_derivative':float(second),
            'difference_estimate_of_second_derivative':float(difference),
            'parallel_squared_speed_after_vacuum_calibration':float(parallel),
            'perpendicular_squared_speed_after_vacuum_calibration':float(parallel+split),
            'adiabatic_cell_shear_of_the_two_polarizations':float(split)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    quantum = []
    for hbar in (.03,.1,.3):
        rows = [run_cell(hbar,n) for n in (1024,4096,8192)]
        longer = run_cell(hbar,8192,5.)
        assert abs(rows[-1]['adiabatic_cell_shear_of_the_two_polarizations']
                   -rows[-2]['adiabatic_cell_shear_of_the_two_polarizations'])<2e-5
        quantum.append({'radial_refinement':rows,'extended_wall':longer})
    args.output.write_text(json.dumps({'single_cell_quantization':quantum},indent=2)+'\n')


if __name__ == '__main__':
    main()
