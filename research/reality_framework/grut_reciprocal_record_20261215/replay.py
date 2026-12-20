"""Solve the live reciprocal-record law, its ruler and matched controls."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares


def transverse_minimum(d, magnetic, scale=1.):
    pair = np.stack([d, magnetic], axis=-1)
    moment = np.eye(2) + pair.T @ pair / scale**2
    volume = np.sqrt(np.linalg.det(moment))
    record = volume * np.linalg.inv(moment)
    energy = scale**2 * (volume - 1)
    return record, energy, moment


def record_metric(r, chi, extra):
    """Invariant hyperbolic metric and the trace-kinetic control."""
    u = np.exp(r)
    reciprocal = (1 + chi**2) / u
    trace = u + reciprocal
    trace_gradient = np.column_stack([u - reciprocal, 2*chi/u])
    metric = np.zeros((len(r), 2, 2), dtype=r.dtype)
    metric[:, 0, 0] = 1
    metric[:, 1, 1] = u**-2
    derivative = np.zeros((len(r), 2, 2, 2), dtype=r.dtype)
    derivative[:, 0, 1, 1] = -2*u**-2
    if extra:
        curvature = np.zeros((len(r), 2, 2), dtype=r.dtype)
        curvature[:, 0, 0] = trace
        curvature[:, 0, 1] = curvature[:, 1, 0] = -trace_gradient[:, 1]
        curvature[:, 1, 1] = 2/u
        metric += extra * trace_gradient[..., None] * trace_gradient[:, None, :]
        pair = curvature[..., None] * trace_gradient[:, None, None, :]
        derivative += extra * (pair + np.swapaxes(pair, 2, 3))
    return metric, derivative, trace, trace_gradient


def derivative_matrix(count, length):
    assert count % 2 == 1
    modes = 2 * np.pi * np.fft.fftfreq(count, d=length/count)
    derivative = np.fft.ifft(1j*modes[:, None] * np.fft.fft(np.eye(count), axis=0), axis=0).real
    assert np.max(np.abs(derivative + derivative.T)) < 1e-12
    return derivative


class FluxCell:
    def __init__(self, wave_number, angle, count=33, field=1., extra=0., scale=1., inertia=1.):
        self.k = wave_number
        self.angle = angle
        self.n = count
        self.field = field
        self.extra = extra
        self.scale = scale
        self.inertia = inertia
        self.d = derivative_matrix(count, 2*np.pi/wave_number)
        self.u0 = 1 / np.sqrt(1+(field/scale)**2)
        self.base = np.zeros((8, count))
        self.base[4] = np.log(self.u0)
        self.chart_phase = 2*np.pi*np.arange(count)/count
        s, c = np.sin(self.chart_phase), np.cos(self.chart_phase)
        self.probes = np.array([s, c, s, c, c, c, c, c])
        self.parallel = field * np.cos(angle)
        self.transverse = field * np.sin(angle)

    def fields(self, state):
        ay, az, dy, dz, r, chi, pr, pc = state
        u = np.exp(r)
        d = np.column_stack([np.zeros_like(dy), dy, dz])
        magnetic = np.column_stack([
            np.full_like(ay, self.parallel), -self.d @ az, self.transverse + self.d @ ay,
        ])
        e = (d - chi[:, None]*magnetic) / u[:, None]
        h = u[:, None]*magnetic - chi[:, None]*e
        return u, d, magnetic, e, h

    def rhs(self, _time, flattened):
        state = flattened.reshape(self.base.shape)
        ay, az, dy, dz, r, chi, pr, pc = state
        u, d, magnetic, e, h = self.fields(state)
        metric, derivative, _, trace_gradient = record_metric(r, chi, self.extra)
        momenta = np.column_stack([pr, pc])
        speed = np.linalg.solve(metric, momenta[..., None])[..., 0] / self.inertia
        slope = self.d @ np.column_stack([r, chi])
        geometric = np.einsum("ni,naij,nj->na", speed, derivative, speed)
        geometric -= np.einsum("ni,naij,nj->na", slope, derivative, slope)
        gradient_energy = self.d @ np.einsum("nij,nj->ni", metric, slope)
        load = np.column_stack([
            .5*u*np.sum(e**2 - magnetic**2, axis=1), np.sum(e*magnetic, axis=1),
        ])
        pressure = self.inertia * (gradient_energy + geometric/2) + load - self.scale**2 / 2 * trace_gradient
        return np.vstack([
            -e[:, 1], -e[:, 2], -self.d@h[:, 2], self.d@h[:, 1],
            speed.T, pressure.T,
        ]).ravel()

    def energy(self, flattened):
        state = flattened.reshape(self.base.shape)
        u, d, magnetic, e, h = self.fields(state)
        r, chi, pr, pc = state[4:]
        metric, _, trace, _ = record_metric(r, chi, self.extra)
        momentum = np.column_stack([pr, pc])
        speed = np.linalg.solve(metric, momentum[..., None])[..., 0] / self.inertia
        slope = self.d @ np.column_stack([r, chi])
        density = .5*u*np.sum(e**2+magnetic**2, axis=1)
        density += self.scale**2/2*(trace-2)
        density += np.einsum("ni,ni->n", momentum, speed)/2
        density += self.inertia/2*np.einsum("ni,nij,nj->n", slope, metric, slope)
        return float(np.mean(density))

    def linear_response(self):
        operator = np.empty((8, 8))
        leak = 0.
        for j in range(8):
            challenge = np.zeros_like(self.base, dtype=complex)
            challenge[j] = 1e-24j*self.probes[j]
            derivative = self.rhs(0, (self.base + challenge).ravel()).imag.reshape(self.base.shape) / 1e-24
            operator[:, j] = 2*np.mean(derivative*self.probes, axis=1)
            leak = max(leak, np.max(np.abs(derivative-operator[:, j, None]*self.probes)))
        assert leak < 1e-10
        return operator

    def observe(self, state, polarization):
        return float(2*np.mean(state.reshape(self.base.shape)[polarization]*self.probes[polarization]))


def analytic(cell):
    omega_0_squared = cell.scale**2 / cell.inertia
    mu_squared = omega_0_squared / cell.u0
    mixing_squared = cell.u0 * cell.field**2 / cell.inertia
    transverse_squared = (cell.k*np.sin(cell.angle))**2
    separation = np.sqrt(mu_squared**2 + 4*mixing_squared*transverse_squared)
    poles = cell.k**2 + np.array([mu_squared-separation, mu_squared+separation])/2
    weights = []
    for bare_mass_squared in (mu_squared, mu_squared-mixing_squared*np.sin(cell.angle)**2):
        upper = (poles[1] - cell.k**2 - bare_mass_squared) / separation
        weights.append([1-upper, upper])
    ruler = cell.k * np.sqrt(np.cos(cell.angle)**2 + cell.u0**2*np.sin(cell.angle)**2)
    return poles, weights, float(ruler)


def finite_poles(cell):
    generator = cell.linear_response()
    actual = []
    for indices in ((0, 2, 4, 6), (1, 3, 5, 7)):
        block = generator[np.ix_(indices, indices)]
        values = np.linalg.eigvals(block)
        assert max(np.abs(values.real)) < 1e-10
        freq = np.sort(values.imag[values.imag > 0])
        assert len(freq) == 2
        kick = np.array([0., -cell.u0, 0., 0.])
        slope = (block @ kick)[0]
        third = (block @ block @ block @ kick)[0]
        gap = freq[1]**2 - freq[0]**2
        upper = (-third/slope-freq[0]**2)/gap
        actual.append({"omega": freq.tolist(), "weights": [float(1-upper), float(upper)]})
    return actual


def compare_linear(cell):
    poles, weights, ruler = analytic(cell)
    measured = finite_poles(cell)
    error_poles = np.max(np.abs(np.array([p["omega"] for p in measured])**2-poles))
    error_weights = np.max(np.abs(np.array([p["weights"] for p in measured])-weights))
    if not cell.extra:
        assert max(error_poles, error_weights) < 1e-10
    return {
        "k": cell.k, "angle_to_flux_radians": cell.angle,
        "field": cell.field, "trace_kinetic_weight": cell.extra,
        "static_ruler_omega": ruler,
        "record_minimum_u": float(cell.u0),
        "polarizations": measured,
        "common_law_prediction_omega_squared": poles.tolist(),
        "common_law_prediction_weights": weights,
        "difference_in_lower_omega": abs(measured[0]["omega"][0]-measured[1]["omega"][0]),
        "max_omega_squared_difference_from_common_prediction": float(error_poles),
        "max_weight_difference_from_common_prediction": float(error_weights),
    }


def scalar_ruler(field, size=1.):
    g = np.diag([-1., 1., 1., 1.])
    x, y, z = field
    f = np.zeros_like(g)
    f[1:, 1:] = np.array([[0, z, -y], [-z, 0, x], [y, -x, 0]])
    base = g+f/size

    def lagrangian(v):
        h = base + np.outer(v, v)/size**2
        return size**2*(1-np.sqrt(-np.linalg.det(h)))

    axes = np.eye(4)
    step = 2.**-11
    hessian = np.empty((4, 4))
    for i in range(4):
        for j in range(4):
            v, w = step*axes[i], step*axes[j]
            hessian[i, j] = (lagrangian(v+w)+lagrangian(-v-w)-lagrangian(v-w)-lagrangian(-v+w))/(4*step**2)
    inverse = -hessian[1:, 1:]/hessian[0, 0]
    target = np.linalg.inv(g-f @ g @ f/size**2)[1:, 1:]
    error = float(np.max(np.abs(inverse-target)))
    assert error < 2e-6
    return {"flux": list(field), "inverse_ruler_metric": inverse.tolist(), "max_error": error}


def finite_pulse(polarization, count, amplitude, reverse):
    cell = FluxCell(1., np.pi/2, count)
    start = cell.base.copy()
    start[polarization+2] = -cell.u0*amplitude*cell.probes[polarization+2]
    end = 30.
    times = np.linspace(0, end, 401)
    setup = {"rtol": 2e-11, "atol": 5e-14, "max_step": .15}
    sol = solve_ivp(cell.rhs, (0, end), start.ravel(), method="DOP853", t_eval=times, **setup)
    assert sol.success
    trace = np.array([cell.observe(s, polarization) for s in sol.y.T]) / amplitude
    poles, weights, instant = analytic(cell)

    def predicted(v):
        w, r = v[:2], v[2:]
        return (np.sin(times[:, None]*w) / w) @ r

    candidate = np.r_[np.sqrt(poles), weights[polarization]]
    fit = least_squares(lambda v: predicted(v)-trace, candidate, xtol=1e-13, ftol=1e-13, gtol=1e-13)
    prediction_error = float(np.linalg.norm(predicted(candidate)-trace)/np.linalg.norm(trace))
    instant_error = float(np.linalg.norm(np.sin(instant*times)/instant - trace)/np.linalg.norm(trace))
    energy = np.array([cell.energy(s) for s in sol.y.T])
    excess = energy[0] - cell.energy(cell.base.ravel())
    energy_defect = float(np.max(np.abs(energy-energy[0]))/excess)
    assert prediction_error < 2e-3 and energy_defect < 2e-5
    returned = None
    if reverse:
        undo = solve_ivp(cell.rhs, (end, 0), sol.y[:, -1], method="DOP853", **setup)
        assert undo.success
        returned = float(np.max(np.abs(undo.y[:, -1]-start.ravel()))/amplitude)
        assert returned < 2e-7
    memory = sol.y.reshape(8, count, -1)[4:6] - cell.base[4:6, :, None]
    return {
        "polarization": ["perpendicular electric", "in-plane electric"][polarization],
        "points": count, "kick": amplitude,
        "fitted_omega": fit.x[:2].tolist(),
        "fitted_weights": fit.x[2:].tolist(),
        "common_law_relative_pulse_error": prediction_error,
        "instantaneous_relative_pulse_error": instant_error,
        "energy_error_per_kick_energy": energy_defect,
        "inverse_error_per_kick": returned,
        "record_peak_rms": np.max(np.sqrt(np.mean(memory**2, axis=1)), axis=1).tolist(),
    }


def run():
    rng = np.random.default_rng(20261215)
    defects = []
    for d, magnetic in rng.normal(size=(32, 2, 3)):
        R, energy, moment = transverse_minimum(d, magnetic)
        known = np.sqrt(1+d@d+magnetic@magnetic+np.sum(np.cross(d, magnetic)**2))-1
        actual = np.trace(R @ moment)/2-1
        defects.append(max(abs(np.linalg.det(R)-1), abs(energy-known), abs(actual-known)))
    assert max(defects) < 1e-12
    linear = [compare_linear(FluxCell(k, angle)) for k in (.4, 1., 2.) for angle in (0., np.pi/4, np.pi/2)]
    comparison = compare_linear(FluxCell(1., np.pi/2, extra=1))
    assert comparison["difference_in_lower_omega"] > 1e-3
    vacuum = [compare_linear(FluxCell(1., np.pi/2, field=0., extra=weight)) for weight in (0, 1)]
    assert np.max(np.abs(np.asarray(vacuum[0]["polarizations"][0]["omega"])-vacuum[1]["polarizations"][0]["omega"])) < 1e-12
    return {
        "auxiliary_reduction_max_defect": max(defects),
        "neutral_rulers": [scalar_ruler([0., 0., 1.]), scalar_ruler([1/np.sqrt(6), -1/np.sqrt(6), 0.])],
        "linear_transfer": linear+[compare_linear(FluxCell(1., np.pi/2, field=1/np.sqrt(3)))],
        "same_static_and_vacuum_control": comparison,
        "vacuum_calibration": vacuum,
        "pulse_comparisons": [
            finite_pulse(i, n, amp, n == 33 and amp == .001)
            for n, amp in ((33, .001), (65, .001), (33, .005)) for i in range(2)
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n")


if __name__ == "__main__":
    main()
