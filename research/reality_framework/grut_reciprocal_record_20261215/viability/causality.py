"""Check the live principal form and the finite-energy ruler domain."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar


ETA = np.diag([-1., 1., 1., 1.])


def field(electric, magnetic):
    f = np.zeros((4, 4))
    f[0, 1:] = -np.asarray(electric)
    f[1:, 0] = -f[0, 1:]
    f[1:, 1:] = -np.cross(np.eye(3), magnetic)
    return f


def stress(inverse, f, gradients, u, chi):
    upper = inverse @ f @ inverse
    potential = (u + (1 + chi**2)/u - 2)/2
    metric = np.diag([1., u**-2])
    grad_upper = inverse @ gradients
    gradient_contraction = np.sum(gradients * (grad_upper @ metric))
    scalar = grad_upper @ metric @ grad_upper.T - gradient_contraction*inverse/2
    electromagnetic = u * (upper @ np.linalg.inv(inverse) @ upper.T
                           - np.sum(upper*f)*inverse/4)
    return electromagnetic + scalar - potential*inverse


def equilibrium_checks():
    rng = np.random.default_rng(3517)
    cases = []
    for name, e, m in [("parallel", [0,0,e], [0,0,m]) for m in (0.,1.,10.,100.,1000.)
                       for e in (0.,.4,.95)] + [("null", [m,0,0], [0,m,0]) for m in (1.,10.,100.)]:
        f = field(e, m)
        delta = 1 + np.dot(m,m) - np.dot(e,e) - np.dot(e,m)**2
        assert delta > 0
        u = delta**-.5
        chi = u * np.dot(e,m)
        open_metric = ETA - f@ETA@f
        q = ETA - stress(ETA, f, np.zeros((4,2)), u, chi)
        expected = np.sqrt(delta)*np.linalg.inv(open_metric)
        relative = float(np.max(np.abs(q-expected))/np.max(np.abs(expected)))
        h_null_covectors = rng.normal(size=(120,3))
        h_null_covectors /= np.linalg.norm(h_null_covectors,axis=1)[:,None]
        h_null_covectors = np.column_stack([np.ones(len(h_null_covectors)),h_null_covectors])
        maximum = float(np.max(np.einsum('na,ab,nb->n',h_null_covectors,q,h_null_covectors)))
        eigenvalues = np.linalg.eigvalsh(q)
        assert relative < 2e-8 and maximum < 2e-9 and sum(eigenvalues<0) == 1
        cases.append({'field_type':name,'electric':e,'magnetic':m,'delta':float(delta),
                      'metric_identity_relative_error':relative,'ruler_principal_eigenvalues':eigenvalues.tolist(),
                      'max_sampled_value_on_reference_null_covectors':maximum})
    return cases


def action_density(z, f, gradient, u, chi):
    h = ETA + z@z.T
    inverse = np.linalg.inv(h)
    metric = np.diag([1.,u**-2])
    potential = (u + (1 + chi**2)/u - 2)/2
    gradient_contraction = np.sum(gradient * (inverse @ gradient @ metric))
    electromagnetic = u*np.sum((inverse@f@inverse)*f)/4
    return -np.sqrt(-np.linalg.det(h))*(1+potential+electromagnetic+gradient_contraction/2)


def normal_variations():
    rng = np.random.default_rng(3518)
    rows = []
    for _ in range(40):
        z = rng.normal(scale=.23,size=(4,2))
        h = ETA + z@z.T
        assert np.linalg.det(h)<0
        inverse = np.linalg.inv(h)
        f = field(rng.normal(scale=.48,size=3),rng.normal(scale=.8,size=3))
        gradient = rng.normal(scale=.24,size=(4,2))
        u = np.exp(rng.normal(scale=.36))
        chi = rng.normal(scale=.25)
        k = rng.normal(size=4)
        vertical = rng.normal(size=2)
        good_a = rng.normal(size=4)
        good_y = rng.normal(size=2)
        tangential = inverse@z@vertical
        norm = vertical@vertical - tangential@h@tangential
        delta_z = np.outer(k,vertical)
        potential = good_a + tangential@f
        delta_f = np.outer(k,potential)-np.outer(potential,k)
        delta_y = np.outer(k,good_y + tangential@gradient)
        core_f = np.outer(k,good_a)-np.outer(good_a,k)
        core_y = np.outer(k,good_y)
        q = inverse-stress(inverse,f,gradient,u,chi)
        value = (u/2*np.sum((inverse@core_f@inverse)*core_f)
                 + np.sum(core_y*(inverse@core_y@np.diag([1.,u**-2]))) + norm*k@q@k)
        prediction = -np.sqrt(-np.linalg.det(h))*value
        center = action_density(z,f,gradient,u,chi)

        def centered(step):
            plus = action_density(z+step*delta_z,f+step*delta_f,gradient+step*delta_y,u,chi)
            minus = action_density(z-step*delta_z,f-step*delta_f,gradient-step*delta_y,u,chi)
            return (plus+minus-2*center)/step**2

        actual = (4*centered(2e-4)-centered(4e-4))/3
        error = float(abs(prediction-actual)/max(1.,abs(prediction)))
        assert error<4e-6 and norm>0
        rows.append({'principal_prediction':float(prediction),'second_variation':float(actual),
                     'relative_defect':error,'normal_amplitude_squared':float(norm)})
    return rows


def pressure_thresholds():
    rows = []
    for f in (0.,.3,1.,np.sqrt(2),2.,5.,10.,30.,100.,300.,1000.):
        gamma = np.hypot(1.,f)
        f2 = f*f
        if f2<=2:
            exact = 2-gamma
            s = np.log(gamma)
        else:
            s = np.arctanh(1/f2)
            exact = gamma * 2*np.sinh(s/2)**2

        def first_energy(offset):
            needed_kinetic = (np.cosh(offset)-f2*np.sinh(offset))/gamma
            return gamma*2*np.sinh(offset/2)**2 + max(0.,needed_kinetic)

        # Include the nonsmooth zero-kinetic seam in the numerical minimization.
        candidates = [minimize_scalar(first_energy,bounds=(-1.,max(1.,2*s)),method='bounded',
                                      options={'xatol':1e-14}).fun]
        if f2>1:
            candidates.append(first_energy(np.arctanh(1/f2)))
        error = float(abs(min(candidates)-exact))
        assert error < 3e-10
        rows.append({'b_normalized_magnetic_flux':float(f),'threshold_excess_energy_over_b_squared':float(exact),
                     'offset_at_first_failure':float(s),'absolute_independent_minimum_error':error})
    return rows


def gravitational_crossing():
    initial = [np.arccosh(3.),0.,0.]

    def rhs(_time,state):
        r,v,_ = state
        density = np.cosh(r)-1+v*v/2
        hubble = np.sqrt(density/(3*100**2))
        return [v,-3*hubble*v-np.sinh(r),hubble]

    def margin(_time,state):
        r,v,_ = state
        return 1 - (v*v/2 - (np.cosh(r)-1))

    margin.direction = -1
    sol = solve_ivp(rhs,(0.,3.),initial,rtol=2e-12,atol=2e-14,max_step=.015,
                    dense_output=True,events=margin,method='DOP853')
    assert sol.success and len(sol.t_events[0])==1
    time = sol.t_events[0][0]
    slopes = []
    for t in [0.,time,time+.08,time+.2]:
        r,v,N = sol.sol(t)
        potential = np.cosh(r)-1
        speed = (1-v*v/2+potential)/(1+v*v/2+potential)
        slopes.append({'time':float(t),'record':float(r),'volume_efold':float(3*N),
                       'ruler_squared_speed':float(speed)})
    assert slopes[-1]['ruler_squared_speed']<0
    return {'M_over_b_units':100,'crossing_time':float(time),'samples':slopes}


def impulse():
    gamma = np.sqrt(2.)
    s = np.sqrt(2+2*gamma)
    poles = 1+gamma/2+np.array([-s,s])/2
    weights = (1+gamma/s*np.array([1,-1]))/2
    assert abs(np.sum(1/poles)-2)<1e-14
    assert abs(np.sum(poles*weights)-1)<1e-14
    return {'squared_poles':poles.tolist(),'reciprocal_sum':float(np.sum(1/poles)),
            'perpendicular_weights':weights.tolist(),'in_plane_weights':(poles*weights).tolist(),
            'weighted_static_susceptibilities':[float(np.sum(weights/poles)),1.]}


def magnetic_group_speeds():
    rows = []
    for flux in (0.,1.,10.,100.,1e4,1e6):
        gamma = np.hypot(1.,flux)
        mix = flux**2/gamma
        high = []
        minimum = np.inf
        maximum = 0.
        for k in np.geomspace(1e-5,1e9,81):
            for angle in (0.,np.pi/8,np.pi/4,np.pi/2):
                sine,cosine = np.sin(angle),np.cos(angle)
                separation = np.hypot(gamma,2*np.sqrt(mix)*k*sine)
                upper = k*k+(gamma+separation)/2
                product = k*k*(k*k+gamma*cosine**2+sine**2/gamma)
                lower = product/upper
                lower_velocity = np.hypot(k*cosine,k*sine*(1-mix/separation))/np.sqrt(lower)
                upper_velocity = np.hypot(k*cosine,k*sine*(1+mix/separation))/np.sqrt(upper)
                minimum = min(minimum,lower)
                maximum = max(maximum,lower_velocity,upper_velocity)
                if k==1e9:
                    high.extend([lower_velocity,upper_velocity])
        assert minimum>0 and maximum<=1+2e-13
        rows.append({'flux':flux,'smallest_tested_squared_frequency':float(minimum),
                     'maximum_group_speed':float(maximum),'largest_front_limit_error_at_k_1e9':
                     float(np.max(abs(1-np.asarray(high))))})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    output = {'impulse':impulse(),'equilibrium_cones':equilibrium_checks(),'ruler_normal_variations':normal_variations(),
              'magnetic_group_speeds':magnetic_group_speeds(),'pressure_thresholds':pressure_thresholds(),
              'gravitating_counterexample':gravitational_crossing()}
    args.output.write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    main()
