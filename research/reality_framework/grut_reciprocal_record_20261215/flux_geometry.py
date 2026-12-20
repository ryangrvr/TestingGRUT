"""Solve a static cylindrical Einstein field sourced by the live reciprocal record."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp


AXIS = 2e-5
BASE_INTENSITY = .45
M = 1.


def equilibrium(a,intensity):
    return .5*np.log1p(-intensity**2*np.exp(-4*a))


def stresses(a,r,dr,intensity,inertia):
    field = intensity*np.exp(-2*a-r)
    magnetic = .5*intensity**2*np.exp(-4*a-r)
    cost = np.cosh(r)-1
    gradient = .5*inertia*dr**2
    density = magnetic+cost+gradient
    return field,magnetic,cost,density,magnetic-cost+gradient,magnetic-cost-gradient


def axis_data(intensity,r0,inertia):
    field,magnetic,cost,*_ = stresses(0.,r0,0.,intensity,inertia)
    a2 = (magnetic-cost)/(2*M*M)
    c3 = -(magnetic+cost)/(M*M)-2*a2
    r2 = (magnetic+np.sinh(r0))/(2*inertia) if inertia else 0.
    return np.array([a2*AXIS**2/2,a2*AXIS,AXIS+c3*AXIS**3/6,1+c3*AXIS**2/2,
                     r0+r2*AXIS**2/2,r2*AXIS,field*AXIS**2/2])


def direction_rhs(_,y,intensity,inertia):
    a,da,c,dc,r,dr,_flux = y
    field,magnetic,cost,_rho,_,_ = stresses(a,r,dr,intensity,inertia)
    geometric_drag = 2*da+dc/c
    return np.asarray([da,(magnetic-cost)/(M*M)-geometric_drag*da,dc,
                       -c*(magnetic+cost)/(M*M)-2*da*dc,dr,
                       (magnetic+np.sinh(r))/inertia-geometric_drag*dr,c*field])


def instantaneous(outer,intensity=BASE_INTENSITY):
    def rhs(_,y):
        a,da,c,dc,_flux = y
        r = equilibrium(a,intensity)
        field,magnetic,cost,*_ = stresses(a,r,0.,intensity,0.)
        return np.asarray([da,(magnetic-cost)/(M*M)-(2*da+dc/c)*da,dc,
                           -c*(magnetic+cost)/(M*M)-2*da*dc,c*field])

    y0 = axis_data(intensity,equilibrium(0.,intensity),0.)[[0,1,2,3,6]]
    sol = solve_ivp(rhs,(AXIS,outer),y0,rtol=3e-13,atol=1e-14,max_step=.07,dense_output=True,method='DOP853')
    assert sol.success

    def complete(x):
        a,da,c,dc,flux = sol.sol(x)
        r = equilibrium(a,intensity)
        dr = 2*da*intensity**2*np.exp(-4*a)/(1-intensity**2*np.exp(-4*a))
        return np.asarray([a,da,c,dc,r,dr,flux])

    return complete


def live(outer,inertia,reference,tolerance):
    target = reference(outer)[-1]

    def rhs(x,y,parameters):
        return direction_rhs(x,y,np.exp(parameters[0]),inertia)

    def boundary(left,right,parameters):
        intensity,r0 = np.exp(parameters[0]),parameters[1]
        initial = axis_data(intensity,r0,inertia)
        return np.r_[left-initial,right[4]-equilibrium(right[0],intensity),right[-1]-target]

    near = np.geomspace(AXIS,.05,98)
    grid = np.r_[near,np.linspace(.05,outer,250)[1:]]
    solution = solve_bvp(rhs,boundary,grid,reference(grid),
                         p=[np.log(BASE_INTENSITY),equilibrium(0.,BASE_INTENSITY)],
                         tol=tolerance,max_nodes=18000)
    assert solution.success, solution.message
    return solution.sol,float(np.exp(solution.p[0])),len(solution.x)


def readouts(solution,outer,intensity,inertia):
    axis_to_wall = np.linspace(AXIS,outer,1025)
    samples = solution(axis_to_wall)
    a,da,c,dc,r,dr,flux = samples
    field,magnetic,cost,density,p_radial,p_azimuth = stresses(a,r,dr,intensity,inertia)
    residual = np.max(abs(da**2+2*da*dc/c-p_radial/(M*M)))
    speeds = (1-np.array([p_radial,p_azimuth,-density]))/(1+density)
    assert np.min(speeds)>0 and residual<2e-8 and np.min(c)>0
    axis_to_circle = np.linspace(AXIS,2.,4097)
    ca,_,_,_,cr,cd,_ = solution(axis_to_circle)
    _,_,_,rho,p,_ = stresses(ca,cr,cd,intensity,inertia)
    transit = np.trapezoid(np.exp(-ca)*np.sqrt((1+rho)/(1-p)),axis_to_circle)
    result = {
        'conserved_flux_per_2pi':float(flux[-1]),
        'wall_base_warp':float(a[-1]),'wall_circumference_over_2pi':float(c[-1]),
        'axis_field':float(field[0]),'axis_log_record':float(r[0]),
        'axis_ricci_scalar':float((4*cost[0]+inertia*dr[0]**2)/(M*M)),
        'neutral_radial_transit_to_two':float(transit),
        'native_record_lag_max':float(np.max(abs(r-equilibrium(a,intensity)))),
        'smallest_squared_ruler_speed':float(np.min(speeds)),
        'largest_einstein_radial_constraint':float(residual),
    }
    return result


def case(outer,inertia):
    reference = instantaneous(outer)
    solved,intensity,nodes = live(outer,inertia,reference,2e-9)
    alternative,alt_intensity,_ = live(outer,inertia,reference,1.2e-10)
    grid = np.linspace(AXIS,outer,257)
    convergence = max(np.max(abs(solved(grid)-alternative(grid))),abs(intensity-alt_intensity))
    assert convergence<2e-8
    # A separate initial-value integration on the well-conditioned interior.
    forward = solve_ivp(direction_rhs,(AXIS,1.),solved(AXIS),args=(intensity,inertia),
                        method='DOP853',max_step=.03,rtol=3e-13,atol=1e-14,dense_output=True)
    points = np.linspace(AXIS,1.,81)
    independent = float(np.max(abs(forward.sol(points)-solved(points))))
    assert forward.success and independent<4e-7
    model = readouts(solved,outer,intensity,inertia)
    control = readouts(reference,outer,BASE_INTENSITY,0.)
    assert abs(model['conserved_flux_per_2pi']-control['conserved_flux_per_2pi'])<1e-9
    return {'outer_proper_radius':outer,'inertia':inertia,'matched_intensity':intensity,
            'mesh_nodes':nodes,'max_tolerance_refinement_error':float(convergence),
            'max_independent_interior_ivp_error':independent,'live':model,'instantaneous':control,
            'axis_ricci_difference':model['axis_ricci_scalar']-control['axis_ricci_scalar'],
            'neutral_transit_difference':model['neutral_radial_transit_to_two']-control['neutral_radial_transit_to_two']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    rows = [case(outer,inertia) for outer,inertia in ((12.,.02),(12.,.1),(12.,.4),(18.,.1))]
    args.output.write_text(json.dumps({'stationary_self_gravitating_flux_tubes':rows},indent=2)+'\n')


if __name__ == '__main__':
    main()
