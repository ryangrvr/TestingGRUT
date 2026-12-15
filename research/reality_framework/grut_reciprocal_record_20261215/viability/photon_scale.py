"""Translate the live vacuum couplings and the magnetic impulse to physical units."""

import argparse
import json
import math
from pathlib import Path

from scipy import constants


HBARC_GEV_M = constants.hbar*constants.c/constants.electron_volt/1e9
TESLA_GEV2 = math.sqrt((HBARC_GEV_M*1e9)**3/(constants.mu_0*constants.electron_volt))/1e18
ALPS = 1.5e-9
CAST = 5.8e-11
CMS_RANGE = (1e-4,4e-4)


def field_readout(b, tesla):
    f = TESLA_GEV2*tesla/b
    gamma = math.hypot(1.,f)
    mixing2 = f*f/gamma
    split_at_calibrated_k = mixing2/math.hypot(gamma,2*math.sqrt(mixing2))
    return {'b_GeV2':b,'sqrt_b_GeV':math.sqrt(b),'test_field_tesla':tesla,'unit_flux_in_tesla':b/TESLA_GEV2,
            'field_over_b':f,'upper_bound_on_impulse_weight_difference':f*f/(1+f*f),
            'impulse_weight_difference_at_k_equal_to_gap':split_at_calibrated_k}


def diphoton_width(gap,coupling):
    return coupling**2*gap**3/(64*math.pi)


def scopes():
    detector_length = 10.
    field = 10.
    chamber_b = TESLA_GEV2*field
    chamber_gap = math.pi*HBARC_GEV_M/detector_length
    example_mass,example_g = 10.,2e-5
    width = diphoton_width(example_mass,example_g)
    return {'tesla_in_GeV_squared':TESLA_GEV2,
            'heavy_contact_benchmark':field_readout(1e4,10.),
            'unit_field_ten_tesla_ten_metre_chamber':{'b_GeV2':chamber_b,'sqrt_b_eV':math.sqrt(chamber_b)*1e9,
                                                    'minimum_gap_eV':chamber_gap*1e9,
                                                    'minimum_coupling_per_GeV':chamber_gap/chamber_b},
            'weak_mixing_short_mass_lines':[
                {'experiment':'ALPS II','coupling_per_GeV':ALPS,'approximate_mass_max_eV':1e-4,
                 'weak_branch_minimum_sqrt_b_GeV_at_upper_mass':math.sqrt(1e-13/ALPS)},
                {'experiment':'CAST','coupling_per_GeV':CAST,'approximate_mass_max_eV':.02,
                 'weak_branch_minimum_sqrt_b_GeV_at_upper_mass':math.sqrt(2e-11/CAST)}],
            'CMS_published_resonance_band':{'gap_range_GeV':[5,100],'coupling_limit_range_per_GeV':list(CMS_RANGE),
                                          'sqrt_b_span_at_given_mass_GeV':[
                                              {'gap_GeV':x,'lower_threshold_span_GeV':[math.sqrt(x/g) for g in CMS_RANGE[::-1]]}
                                              for x in (5.,10.,30.,100.)]},
            'illustrative_resonant_search_point':{'gap_GeV':example_mass,'coupling_per_GeV':example_g,
                                                 'sqrt_b_GeV':math.sqrt(example_mass/example_g),
                                                 'each_two_photon_width_GeV':width,'proper_decay_length_m':HBARC_GEV_M/width,
                                                 'equivalent_single_resonance_coupling_per_GeV':math.sqrt(2)*example_g},
            'contact_propagator_bound_below_maximum_energy':[
                {'mass_over_maximum_collision_energy':r,'maximum_fractional_s_kernel_error':1/(r*r-1)}
                for r in (2.,3.,5.,10.)]}


def figure(path):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    import numpy as np

    with plt.rc_context({'font.family':'DejaVu Sans','svg.hashsalt':'viability','font.size':10}):
        fig,axis = plt.subplots(figsize=(8.1,4.8),layout='constrained')
        for low,high,limit,label,colour in ((1e-15,1e-4,ALPS,'ALPS II, weak mixing','#264f79'),
                                           (1e-15,.02,CAST,'CAST, solar production','#498366')):
            x = np.geomspace(low,high,140)
            axis.loglog(x,np.sqrt(x*1e-9/limit),color=colour,label=label,lw=2)
        x = np.geomspace(5e9,1e11,120)
        y = np.sqrt(x*1e-9/(np.array(CMS_RANGE)[:,None]))
        axis.fill_between(x,y[1],y[0],alpha=.24,color='#a94725',label='CMS, resonance limit span')
        axis.plot([3e11,1e14],[100,100],color='#595959',ls='--',lw=2,label='Heavy contact benchmark')
        axis.axhline(math.sqrt(TESLA_GEV2*10),color='#754795',ls=':',lw=2,
                     label='Unit flux at 10 T')
        axis.set(xlabel=r'Vacuum gap $\Omega$ (eV)',ylabel=r'Field scale $\sqrt{b}$ (GeV)',
                 xlim=(1e-15,1e14),ylim=(1e-9,1e5),title='Photon benchmarks in their tested regimes')
        axis.grid(which='major',alpha=.2)
        axis.legend(frameon=False,loc='upper left',fontsize=8.7)
        fig.savefig(path,metadata={'Date':None})
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--figure',type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(scopes(),indent=2)+'\n')
    if args.figure:
        figure(args.figure)


if __name__=='__main__':
    main()
