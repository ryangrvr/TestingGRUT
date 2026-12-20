"""Test what is and is not fixed by transverse matching."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from replay import FluxCell, compare_linear, finite_poles


class TracePotential(FluxCell):
    def __init__(self, wave_number, nonlinear):
        super().__init__(wave_number, np.pi/2)
        self.coefficient = nonlinear

        def equilibrium(u):
            trace = u+1/u
            derivative = (1+nonlinear*(trace-2))/2
            return derivative*(1/u**2-1)-self.field**2/2

        self.u0 = brentq(equilibrium, .1, 1.)
        self.base[4] = np.log(self.u0)

    def rhs(self, time, state):
        powers = state.reshape(self.base.shape)
        r, chi = powers[4:6]
        u = np.exp(r)
        ordinary = super().rhs(time, state).reshape(self.base.shape)
        trace = u+(1+chi**2)/u
        derivative = np.vstack([u-(1+chi**2)/u,2*chi/u])
        ordinary[6:8] -= self.coefficient/2*(trace-2)*derivative
        return ordinary.ravel()


def trace_comparison(coefficient):
    waves = []
    for k in (.04, .02, .01, 1.):
        cell = TracePotential(k, coefficient)
        u = cell.u0
        first = (1+coefficient*(u+1/u-2))/2
        second = coefficient/2
        gap_common = 2*first/u
        difference = second*(u-1/u)**2
        g_squared = u*cell.field**2
        predictions = []
        for mass_squared in (gap_common+difference,gap_common):
            gap = math.sqrt(mass_squared**2+4*g_squared*k*k)
            poles = np.sqrt(k*k+np.array([mass_squared-gap,mass_squared+gap])/2)
            predictions.append(poles)
        actual = finite_poles(cell)
        discrepancy = np.max(np.abs(np.array([p["omega"] for p in actual])-predictions))
        assert discrepancy < 2e-10
        waves.append({
            "wave_number": k,
            "branch_frequencies": [p["omega"] for p in actual],
            "light_squared_speed_per_polarization": [(p["omega"][0]/k)**2 for p in actual],
            "admissible_prediction_speeds": [1-g_squared/(gap_common+difference),u*u],
            "maximum_frequency_discrepancy": float(discrepancy),
        })
    return {"nonlinear_trace_coefficient":coefficient,"at_unit_flux":waves}


def run():
    factor = .8
    rows = []
    for field in (0., .5, 1., 2.):
        u = 1/np.sqrt(1+field**2)
        # Around a homogeneous stationary record the first variation of this
        # multiplier multiplies two background derivatives, both zero.
        multiplier = 1+factor*(u+1/u-2)
        base = compare_linear(FluxCell(1,np.pi/2,field=field))
        changed = compare_linear(FluxCell(1,np.pi/2,field=field,inertia=multiplier))
        assert changed["difference_in_lower_omega"] < 1e-10
        rows.append({
            "field": field, "inertia_multiplier": float(multiplier),
            "invariant_metric_omega": base["polarizations"][0]["omega"],
            "rescaled_inertia_omega": changed["polarizations"][0]["omega"],
            "rescaled_polarization_split": changed["difference_in_lower_omega"],
            "unshifted_static_ruler_omega": changed["static_ruler_omega"],
        })
    return {"trace_selection": [trace_comparison(0.),trace_comparison(.75)],"inertia_selection":rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(),indent=2)+"\n")


if __name__=="__main__":
    main()
