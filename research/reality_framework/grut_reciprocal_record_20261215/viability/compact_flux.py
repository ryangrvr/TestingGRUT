"""Finite-state Villain reference for a Coulomb phase on cubic spatial slices."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


ORDER = 16
PLANES = tuple(itertools.combinations(range(4), 2))


def periodic_shift(a,axis,step=1):
    return np.roll(a,-step,axis=axis)


def plaquette(links,i,j):
    return (links[i]+periodic_shift(links[j],i)-periodic_shift(links[i],j)-links[j]) % ORDER


def tables(beta):
    angle = (2*np.pi*np.arange(ORDER)/ORDER+np.pi)%(2*np.pi)-np.pi
    distances = angle[:,None] + 2*np.pi*np.arange(-4,5)[None,:]
    weights = np.exp(-beta*distances**2/2)
    sums = weights.sum(axis=1)
    average = np.sum(weights*distances,axis=1)/sums
    variance = np.sum(weights*(distances-average[:,None])**2,axis=1)/sums
    return np.log(sums),-beta*average,-beta+beta**2*variance,np.sin(angle)


def update(links,phases,log_weight,rng):
    for axis in range(4):
        for parity in phases:
            shift = rng.integers(-3,4,size=len(parity[0]),dtype=np.int16)
            difference = np.zeros(len(shift))
            for orth in range(4):
                if orth == axis:
                    continue
                curl = plaquette(links,axis,orth)
                forward = curl[parity]
                backward = periodic_shift(curl,orth,-1)[parity]
                difference += log_weight[(forward+shift)%ORDER]-log_weight[forward]
                difference += log_weight[(backward-shift)%ORDER]-log_weight[backward]
            mask = np.log(rng.random(len(shift))) < difference
            accepted = tuple(indices[mask] for indices in parity)
            links[axis][accepted] = (links[axis][accepted]+shift[mask])%ORDER


def readout(links,derivative,curvature,sine,phase):
    scores = []
    correlators = []
    volume = links[0].size
    for i,j in PLANES:
        curl = plaquette(links,i,j)
        force = derivative[curl].sum()
        scores.append([-curvature[curl].sum()/volume,force,force**2/volume])
        if j<3:
            shape = [1,1,1,1]
            shape[i] = len(phase)
            flow = np.sum(sine[curl]*phase.reshape(shape),axis=(0,1,2))/np.sqrt(len(phase)**3)
            correlators.append([np.mean(np.real(flow.conj()*np.roll(flow,-distance))) for distance in (0,1,2,3)])
    return scores,np.mean(correlators,axis=0)


def summarize(points,correlation,length):
    # Whole independent-start blocks support a delete-one-block estimate.
    all_points = points.reshape(-1,points.shape[-2],points.shape[-1])
    samples,planes,_ = all_points.shape
    volume = 2*length**4

    def stiffness(x):
        average = x.mean(axis=0)
        return float(np.mean(average[:,0]-average[:,2]+average[:,1]**2/volume))

    center = stiffness(all_points)
    blocks = points.reshape(-1,points.shape[1]//10,planes,3)
    omitted = [stiffness(np.concatenate([blocks[:i],blocks[i+1:]]).reshape(-1,planes,3))
               for i in range(len(blocks))]
    statistical = np.sqrt((len(blocks)-1)*np.var(omitted))
    observed = correlation.reshape(-1,4).mean(axis=0)
    ratio = observed[2]/observed[1]
    omega = None
    if 0<ratio<1:
        omega = brentq(lambda mass:np.cosh(mass*(length-2))/np.cosh(mass*(length-1))-ratio,1e-7,12.)
    return {'helicity_per_aspect_ratio':center,'block_jackknife_error':float(statistical),
            'individual_start_helicities':[stiffness(x) for x in points],
            'magnetic_correlations_t0_to_t3':observed.tolist(),
            'effective_transverse_gap_t1_t2':omega,
            'free_lattice_photon_gap':float(2*np.arcsinh(np.sin(np.pi/length))),
            'measurement_count':samples}


def experiment(length,beta):
    shape = (length,length,length,2*length)
    parity = sum(np.indices(shape))%2
    phases = [np.where(parity==p) for p in (0,1)]
    phase = np.exp(-2j*np.pi*np.arange(length)/length)
    log_weight,derivative,curvature,sine = tables(beta)
    points,correlations = [],[]
    for seed,start_hot in ((3511,False),(3521,True)):
        rng = np.random.default_rng(seed+length+int(100*beta))
        links = (rng.integers(0,ORDER,size=(4,*shape),dtype=np.int16) if start_hot
                 else np.zeros((4,*shape),dtype=np.int16))
        gauge = rng.integers(0,ORDER,size=shape,dtype=np.int16)
        changed = np.array([(a+gauge-periodic_shift(gauge,i))%ORDER for i,a in enumerate(links)])
        assert all(np.array_equal(plaquette(links,i,j),plaquette(changed,i,j)) for i,j in PLANES)
        sample,series = [],[]
        for step in range(1500):
            update(links,phases,log_weight,rng)
            if step>=500 and (step-500)%4==0:
                p,c = readout(links,derivative,curvature,sine,phase)
                sample.append(p)
                series.append(c)
        points.append(sample)
        correlations.append(series)
    row = summarize(np.asarray(points),np.asarray(correlations),length)
    row.update(spatial_length=length,time_length=2*length,beta=beta,local_group_order=ORDER)
    print(length,beta,row['helicity_per_aspect_ratio'],flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    rows = []
    for length,beta in itertools.product((4,6,8),(.42,1.6)):
        rows.append(experiment(length,beta))
        args.output.write_text(json.dumps({'finite_group_flux':rows},indent=2)+'\n')


if __name__=='__main__':
    main()
