"""Write the reciprocal record by changing formed-face area at fixed initial volume."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from material_clock import I,M,constitutive,initial,proper


R0 = -.5*np.log(2.)
MAGNETIC = .5*np.exp(R0)
GAP = np.sqrt(1/np.exp(R0)/I)


def frozen(amp):
    frequency = GAP/2
    gain = 4*MAGNETIC/(I*(GAP**2-frequency**2))
    stress_gain = -8*MAGNETIC+2*MAGNETIC*gain

    cycle = 2*np.pi/frequency
    time = np.linspace(0,4*cycle,801)
    phase = np.cos(frequency*time)

    def driven(amplitude):
        def rhs(t,y):
            r,v = y
            strain = amplitude*np.cos(frequency*t)
            magnetic = .5*np.exp(r-4*strain)
            return np.array([v,-(magnetic+np.sinh(r))/I])

        sol = solve_ivp(rhs,(0,time[-1]),[R0+amplitude*gain,0.],method='DOP853',
                        atol=3e-15,rtol=3e-13,max_step=.12,t_eval=time)
        assert sol.success
        return sol.y[0]

    driven_plus,driven_minus = driven(amp),driven(-amp)
    signal = driven_plus-R0
    magnetic = .5*np.exp(driven_plus-4*amp*phase)
    pressure = 2*(magnetic-MAGNETIC)
    normal = np.trapezoid(phase**2,time)*amp
    measured = np.trapezoid(signal*phase,time)/normal
    stress = np.trapezoid(pressure*phase,time)/normal
    linear_error = max(abs(measured-gain),abs(stress-stress_gain))

    forcing = 2*MAGNETIC*(gain-2)/I
    secular = time*np.sin(GAP*time)
    bounded = forcing*(1-np.cos(GAP*time))/GAP**2
    second = bounded+forcing*secular/(2*GAP)
    second_pressure = 2*MAGNETIC*(second+.5*((gain-4)*phase)**2)
    even_signal = .5*(driven_plus+driven_minus)-R0
    even_error = np.linalg.norm(even_signal-amp**2*second)/np.linalg.norm(amp**2*second)
    slope = np.dot(secular,even_signal/amp**2-bounded)/np.dot(secular,secular)
    chamber_fit = measured-gain-amp*np.trapezoid(second*phase,time)/np.trapezoid(phase**2,time)
    pressure_fit = stress-stress_gain-amp*np.trapezoid(second_pressure*phase,time)/np.trapezoid(phase**2,time)
    assert even_error<.003 and max(abs(chamber_fit),abs(pressure_fit))<3e-6
    return {'strain_amplitude':amp,'scored_omega':float(frequency),
            'log_record_gain':float(measured),'log_record_prediction':float(gain),
            'stress_difference_gain':float(stress),'stress_difference_prediction':float(stress_gain),
            'original_linear_only_gate':bool(linear_error<1e-5),'largest_linear_only_error':float(linear_error),
            'max_second_order_gain_error':float(max(abs(chamber_fit),abs(pressure_fit))),
            'relative_even_record_waveform_error':float(even_error),
            'measured_scaled_resonant_slope':float(slope),'predicted_scaled_resonant_slope':float(forcing/(2*GAP)),
            'peak_even_record':float(np.max(np.abs(even_signal)))}


def closed(shear):
    y = initial(0.,0.)
    y[3] = shear
    y[2] = np.sqrt(y[2]**2+shear**2/9)

    def integrate(limit):
        return solve_ivp(lambda _,state:proper(state,0.),(0,limit),y,method='DOP853',
                         rtol=2e-13,atol=2e-15,max_step=.035,dense_output=True)

    forward,backward = integrate(12.),integrate(-.1)
    assert forward.success and backward.success
    return forward.sol,backward.sol


def run():
    magnitude = .16
    plus,plus_past = closed(magnitude)
    minus,minus_past = closed(-magnitude)
    prediction = 2*MAGNETIC*magnitude/(9*I)
    write = []
    for t in (.04,.02,.01,.005):
        odd = .25*((plus(t)[4]-minus(t)[4])-(plus_past(-t)[4]-minus_past(-t)[4]))
        write.append({'proper_time':t,'signed_odd_log_record':float(odd),
                      'measured_cubic_coefficient':float(odd/t**3),'predicted_cubic_coefficient':float(prediction)})
    assert abs(write[-1]['measured_cubic_coefficient']/prediction-1)<2e-4
    histories = []
    defect = 0.
    for t in (0.,.1,.25,.5,1.,2.,4.,8.,12.):
        outcomes = []
        for sol in (plus,minus):
            a,c,h,s,r,v,_,_ = sol(t)
            volume,magnetic,_,rho,px,pz,_ = constitutive(sol(t),0.)
            defect = max(defect,abs(3*h*h-s*s/3-rho/(M*M)))
            outcomes.append({'volume':float(volume),'log_directional_ratio':float(a-c),
                             'log_record':float(r),'record_velocity':float(v),
                             'magnetic_energy':float(magnetic),'pressure_difference':float(px-pz)})
        histories.append({'proper_time':t,'opposite_initial_shears':outcomes,
                          'odd_log_record':float((outcomes[0]['log_record']-outcomes[1]['log_record'])/2)})
    assert defect<2e-9
    return {'static_chamber_response':[frozen(amp) for amp in (1e-3,2.5e-4,6.25e-5)],
            'closed_pair':{'initial_shear_magnitudes':magnitude,'cubic_write':write,
                           'histories':histories,'max_einstein_constraint_defect':float(defect)}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(),indent=2)+'\n')


if __name__ == '__main__':
    main()
