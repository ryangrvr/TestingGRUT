"""Evolve a physically loaded era clock along with the magnetic record and Einstein background."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


B = I = 1.
M = 3.


def constitutive(y,charge):
    a,c,_,_,r,v,_,_ = y
    volume = np.exp(2*a+c)
    u = np.exp(r)
    flux = np.exp(-2*a)
    magnetic = .5*u*flux**2
    cost = np.cosh(r)-1
    moving = .5*I*v*v
    matter = magnetic+cost+moving
    shifted = B*B+matter
    ratio = B*charge/(volume*shifted)
    lapse = 1/np.sqrt(1+ratio**2)
    rho = shifted/lapse-B*B
    radial = B*B+lapse*(magnetic-cost+moving-B*B)
    parallel = B*B+lapse*(-magnetic-cost+moving-B*B)
    return volume,magnetic,lapse,rho,radial,parallel,B*ratio*lapse


def proper(y,charge):
    _,_,h,s,r,v,_,_ = y
    _volume,magnetic,lapse,rho,radial,parallel,clock_rate = constitutive(y,charge)
    h_rate = -(rho+(2*radial+parallel)/3)/(2*M*M)-s*s/3
    s_rate = (radial-parallel)/(M*M)-3*h*s
    return np.array([h+s/3,h-2*s/3,h_rate,s_rate,lapse*v,
                     -3*h*v-lapse*(magnetic+np.sinh(r))/I,clock_rate,1.])


def initial(charge,cosmological):
    y = np.array([0.,0.,0.,0.,-.5*np.log(2.),0.,0.,0.])
    rho = constitutive(y,charge)[3]
    y[2] = np.sqrt((cosmological+rho/(M*M))/3)
    return y


def check_legendre(y,charge):
    r,v = y[4:6]
    volume,magnetic,lapse,rho,_,_,clock_rate = constitutive(y,charge)

    def lagrangian(record_rate,clock):
        normal_lapse = np.sqrt(1-clock**2/B**2)
        return B*B-(B*B+magnetic+np.cosh(r)-1)*normal_lapse+I*record_rate**2/(2*normal_lapse)

    hv = 1e-23j
    rates = lapse*v,clock_rate
    momentum = np.array([
        lagrangian(rates[0]+hv,rates[1]).imag/hv.imag,
        lagrangian(rates[0],rates[1]+hv).imag/hv.imag,
    ])
    expected = np.array([I*v,charge/volume])
    energy = momentum @ rates-lagrangian(*rates)
    return max(np.max(abs(momentum-expected)),abs(rho-energy))


def case(charge,cosmological):
    y0 = initial(charge,cosmological)
    settings = {'method':'DOP853','rtol':2e-12,'atol':2e-13,'dense_output':True}
    score_n = np.array([0.,.25,.5,1.,1.5,2.,3.,4.,5.,6.] if cosmological else [0.,.25,.5,1.,1.5,2.])
    efold = solve_ivp(lambda _,y: proper(y,charge)/y[2],(0,score_n[-1]),y0,
                      max_step=.11,**settings)
    assert efold.success
    last = efold.y[:,-1]
    coordinate = solve_ivp(lambda _,y:proper(y,charge),(0,last[7]),y0,
                           max_step=.12,**settings)
    assert coordinate.success
    phases = efold.sol(score_n)
    phases_proper = coordinate.sol(phases[7])
    proper_defect = float(np.max(abs(phases_proper-phases)))
    assert proper_defect<5e-8
    assert max(abs((2*phases[0]+phases[1])/3-score_n))<5e-12
    clock_defect = None
    if charge:
        clock_cut = int(np.flatnonzero(score_n==2.)[0])
        end = phases[6,clock_cut]

        def by_clock(_z,y):
            drift = proper(y,charge)
            return drift/drift[6]

        own = solve_ivp(by_clock,(0,end),y0,max_step=.012,**settings)
        assert own.success
        clock_defect = float(np.max(abs(own.sol(phases[6,:clock_cut+1])-phases[:,:clock_cut+1])))
        assert clock_defect<8e-8
    constraint = []
    legendre = []
    lapses = []
    density_and_pressure = []
    tail = []
    for y in phases.T:
        volume,_,lapse,rho,radial,parallel,clock_rate = constitutive(y,charge)
        constraint.append(abs(3*y[2]**2-y[3]**2/3-rho/(M*M)-cosmological))
        legendre.append(check_legendre(y,charge))
        lapses.append(lapse)
        density_and_pressure.append([rho,radial,parallel,clock_rate])
        if cosmological:
            tail.append(charge/(3*np.sqrt(cosmological/3)*volume))
    assert max(constraint)<2e-10 and max(legendre)<3e-14
    if tail:
        assert np.all(phases[6,-1]-phases[6] <= np.asarray(tail)+1e-13)
    return {'clock_charge_per_reference_volume':charge,'Lambda':cosmological,
            'columns':['efold','log_a_transverse','log_a_axial','H','shear','r','record_speed',
                       'internal_clock','proper_time','material_lapse'],
            'data':np.column_stack([score_n,phases.T,lapses]).tolist(),
            'stress_and_clock_speed':density_and_pressure,'clock_tail_bound':tail,
            'max_einstein_constraint':float(max(constraint)),'max_legendre_readout_error':float(max(legendre)),
            'max_proper_vs_volume_clock_error':proper_defect,'max_material_clock_vs_volume_clock_error':clock_defect}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    values = [case(charge,cosmological) for charge,cosmological in ((.2,.06),(.4,.06),(0.,.06),(.2,0.))]
    args.output.write_text(json.dumps({'operating_clocks':values},indent=2)+'\n')


if __name__ == '__main__':
    main()
