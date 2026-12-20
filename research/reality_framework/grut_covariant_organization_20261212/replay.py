"""Reproduce the clock, material, and tensor checks for the continuum candidate."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

from model import (
    AVAILABILITY, DEFAULT, FIELD_COUNT, ORGANIZATION,
    availability, constitutive_coefficients, isotropic_energy,
    isotropic_energy_density_derivative, isotropic_energy_order_derivative,
    lagrangian, order_minimum_squared, tensor_matrix,
)


COMPLEX_STEP = 1e-24
ROOT = Path(__file__).resolve().parent
P = DEFAULT


def velocity_gradient(fields, gradients, velocities, q_inverse):
    derivative = np.empty_like(velocities)
    displaced = velocities.astype(complex)
    for field in range(FIELD_COUNT):
        displaced[..., field] += 1j * COMPLEX_STEP
        derivative[..., field] = lagrangian(fields, gradients, displaced, q_inverse).imag / COMPLEX_STEP
        displaced[..., field] -= 1j * COMPLEX_STEP
    return derivative / np.sqrt(np.linalg.det(q_inverse))[..., None]


def spatial_gradient(fields, gradients, velocities, q_inverse):
    derivative = np.empty_like(gradients)
    displaced = gradients.astype(complex)
    for field in range(FIELD_COUNT):
        for axis in range(3):
            displaced[..., field, axis] += 1j * COMPLEX_STEP
            derivative[..., field, axis] = lagrangian(fields, displaced, velocities, q_inverse).imag / COMPLEX_STEP
            displaced[..., field, axis] -= 1j * COMPLEX_STEP
    return -derivative / np.sqrt(np.linalg.det(q_inverse))[..., None, None]


def velocity_hessian(fields, gradients, velocities, q_inverse):
    hessian = np.empty((*velocities.shape, FIELD_COUNT))
    step = 1e-5
    for field in range(FIELD_COUNT):
        offset = np.zeros_like(velocities)
        offset[..., field] = step
        positive = velocity_gradient(fields, gradients, velocities + offset, q_inverse)
        negative = velocity_gradient(fields, gradients, velocities - offset, q_inverse)
        hessian[..., :, field] = (positive - negative) / (2 * step)
    return (hessian + hessian.swapaxes(-2, -1)) / 2


def legendre_velocity(fields, gradients, momentum, q_inverse):
    velocities = np.zeros_like(momentum)
    minimum_eigenvalue = np.inf
    for _ in range(12):
        mismatch = momentum - velocity_gradient(fields, gradients, velocities, q_inverse)
        maximum_mismatch = float(np.max(np.abs(mismatch)))
        if maximum_mismatch < 1e-12:
            return velocities, maximum_mismatch, float(minimum_eigenvalue)
        hessian = velocity_hessian(fields, gradients, velocities, q_inverse)
        minimum_eigenvalue = min(minimum_eigenvalue, np.min(np.linalg.eigvalsh(hessian)))
        if minimum_eigenvalue <= 0:
            raise ValueError("The sampled state left the positive Legendre branch")
        velocities += np.linalg.solve(hessian, mismatch[..., None])[..., 0]
    raise ValueError("The positive branch Legendre solve did not converge")


def local_states():
    random = np.random.default_rng(90117)
    n = 64
    fields = random.normal(0.0, 0.025, (n, FIELD_COUNT))
    fields[:, ORGANIZATION] += 0.7
    fields[:, AVAILABILITY] += P.availability_center
    gradients = random.normal(0.0, 0.04, (n, FIELD_COUNT, 3))
    gradients[:, :3] += np.eye(3)
    velocities = random.normal(0.0, 0.06, (n, FIELD_COUNT))
    q_factor = np.eye(3) + random.normal(0.0, 0.06, (n, 3, 3))
    q_inverse = q_factor @ q_factor.swapaxes(-1, -2)
    momentum = velocity_gradient(fields, gradients, velocities, q_inverse)
    h_gradient = spatial_gradient(fields, gradients, velocities, q_inverse)
    actual = np.einsum("na,nai->ni", velocities, h_gradient)
    target = np.einsum("na,naj,nij->ni", momentum, gradients, q_inverse)
    current_error = np.max(
        np.linalg.norm(actual - target, axis=1) / np.linalg.norm(target, axis=1)
    )
    minimum = np.min(np.linalg.eigvalsh(velocity_hessian(fields, gradients, velocities, q_inverse)))
    assert current_error < 1e-9 and minimum > 0

    field = np.zeros(FIELD_COUNT)
    field[ORGANIZATION] = .6
    field[AVAILABILITY] = P.availability_center
    gradient = np.zeros((FIELD_COUNT, 3))
    gradient[:3] = np.diag([1.2, .8, 1 / (.8 * 1.2)])
    velocity = np.zeros(FIELD_COUNT)
    step = .01
    rest = lagrangian(field, gradient, velocity, np.eye(3))
    velocity[6] = step
    time = 2 * (lagrangian(field, gradient, velocity, np.eye(3)) - rest) / step**2
    velocity[6] = 0
    observed = []
    for i in range(3):
        gradient[6, i] = step
        observed.append(2 * (rest - lagrangian(field, gradient, velocity, np.eye(3))) / step**2 / time)
        gradient[6, i] = 0
    field[6] = step
    mass_squared = 2 * (rest - lagrangian(field, gradient, velocity, np.eye(3))) / step**2 / time
    expected = availability(P.availability_center) / np.diag(gradient[:3])**2
    assert np.max(np.abs(np.array(observed) - expected)) < 1e-10
    assert abs(mass_squared - 1) < 1e-10
    return {
        "sampled_states": n,
        "relative_energy_current_error": float(current_error),
        "minimum_velocity_hessian_eigenvalue": float(minimum),
        "matched_optical_squared_speeds": observed,
        "target_optical_squared_speeds": expected.tolist(),
        "proper_mass_squared": float(mass_squared),
    }


def graph_case(seam, n):
    mesh = seam.grow(n)
    x = mesh.x
    cut = seam.plateau(x)
    lapse = seam.radial_bump(x, .23)
    support = lapse != 0
    chi, _ = seam.smooth_profile(x)
    fields = np.zeros((n, FIELD_COUNT))
    fields[:, :3] = x
    fields[:, ORGANIZATION] = .7
    fields[:, AVAILABILITY] = chi
    loaded = fields.copy()
    amplitude = .15
    loaded[:, 5] = amplitude * cut * (x[:, 0] + x[:, 1])
    p = np.zeros((np.count_nonzero(support), FIELD_COUNT))
    p[:, 0] = .06
    q_inverse = np.eye(3)
    field_gradient = mesh.gradient(fields)
    loaded_gradient = mesh.gradient(loaded)
    matter = []
    minimum_eigenvalue = np.inf
    maximum_legendre_error = 0.
    for state, gradient in ((fields, field_gradient), (loaded, loaded_gradient)):
        selected = state[support]
        selected_gradient = gradient[support]
        velocity, error, eigenvalue = legendre_velocity(selected, selected_gradient, p, q_inverse)
        h_gradient = spatial_gradient(selected, selected_gradient, velocity, q_inverse)
        matter.append((velocity, h_gradient))
        minimum_eigenvalue = min(minimum_eigenvalue, eigenvalue)
        maximum_legendre_error = max(maximum_legendre_error, error)

    # The shift target of the load-minus-empty normal bracket is zero at fixed
    # metric and material momentum, with all carrier momenta set to zero.
    sound = availability(chi)
    unperturbed_material_speed = p[0, 0] / isotropic_energy_density_derivative(1., .7)
    normal_scale = mesh.h3 * np.sum(
        sound * lapse**2 * amplitude**2 * unperturbed_material_speed
    )
    normal_residuals = []
    for axis in (1, 0):
        other_lapse = x[:, axis] * lapse
        normal_brackets = []
        for velocity, h_gradient in matter:
            pad = np.zeros((n, FIELD_COUNT))
            pad[support] = velocity
            derivative_nm = (
                lapse[support, None, None] * mesh.gradient(other_lapse[:, None] * pad)[support]
                - other_lapse[support, None, None] * mesh.gradient(lapse[:, None] * pad)[support]
            )
            normal_brackets.append(mesh.h3 * np.sum(h_gradient * derivative_nm))
        normal_residuals.append(float((normal_brackets[1] - normal_brackets[0]) / normal_scale))

    def energy_difference(weight, spatial_metric, live, empty, live_gradient, empty_gradient):
        active = weight != 0
        metric = np.broadcast_to(spatial_metric, (n, 3, 3))[active]
        inverse = np.linalg.inv(metric)
        zeros = np.zeros((np.count_nonzero(active), FIELD_COUNT))
        dx = lagrangian(live[active], live_gradient[active], zeros, inverse)
        dy = lagrangian(empty[active], empty_gradient[active], zeros, inverse)
        return mesh.h3 * np.sum(weight[active] * np.sqrt(np.linalg.det(metric)) * (dy - dx))

    mixed_scale = mesh.h3 * amplitude**2 * np.sum(lapse * sound)
    mixed_residuals = []
    for axis in (1, 0):
        shift = np.zeros_like(x)
        shift[:, 0] = cut * x[:, axis]
        shift_gradient = mesh.gradient(shift)
        metric_variation = shift_gradient + shift_gradient.swapaxes(-2, -1)
        dfield = np.einsum("ni,nai->na", shift, field_gradient)
        dload = np.einsum("ni,nai->na", shift, loaded_gradient)
        dN = np.sum(shift * mesh.gradient(lapse), axis=1)
        t = 1j * COMPLEX_STEP
        delta_energy = energy_difference(
            lapse, np.eye(3) + t * metric_variation, loaded + t * dload,
            fields + t * dfield, loaded_gradient + t * mesh.gradient(dload),
            field_gradient + t * mesh.gradient(dfield),
        ).imag / COMPLEX_STEP
        advection = energy_difference(dN, np.eye(3), loaded, fields, loaded_gradient, field_gradient)
        mixed_residuals.append(float((delta_energy + advection) / mixed_scale))

    other_lapse = x[:, 1] * lapse
    bad = -mesh.h3 * np.sum(sound * amplitude**2 * unperturbed_material_speed * (
        lapse * mesh.gradient(other_lapse)[:, 1] - other_lapse * mesh.gradient(lapse)[:, 1]
    )) / normal_scale
    return {
        "n": n, "radius": mesh.radius, "lapse_vertices": int(np.count_nonzero(support)),
        "normal_normal_y": normal_residuals[0], "normal_normal_x": normal_residuals[1],
        "mixed_shear": mixed_residuals[0], "mixed_dilation": mixed_residuals[1],
        "additive_ruler_control_y": float(bad),
        "maximum_legendre_error": maximum_legendre_error,
        "minimum_velocity_hessian_eigenvalue": float(minimum_eigenvalue),
    }


def characteristic_speeds(density, order):
    fraction, static, coupling, _ = constitutive_coefficients(density, order)
    u_b = isotropic_energy_density_derivative(density, order)
    separation = order**2 - order_minimum_squared(density)
    u_bb = (1 + P.fluid_w) * P.fluid_w * P.density * density**(P.fluid_w - 1)
    u_bb += P.order_inertia * P.order_scale**2 * (
        2 / (1 + density)**4 - 2 * separation / (1 + density)**3
    )
    frozen_shear = static + coupling * fraction**2
    return np.array([frozen_shear / (density * u_b),
                     density * u_bb / u_b + 4 * frozen_shear / (3 * density * u_b)])


def spectrum():
    density = .25
    order = np.sqrt(order_minimum_squared(density))
    fraction, static, coupling, _ = constitutive_coefficients(density, order)
    difference = coupling * fraction**2
    k = np.sqrt((P.record_gap**2 - 2 * (static + difference) / P.planck_mass**2)
                / (1 - P.record_speed_squared))
    matrix = tensor_matrix(density, order, k)
    eigenvalues, modes = np.linalg.eigh(matrix)
    omega = np.sqrt(eigenvalues)
    predicted_product = (2 * difference * P.record_gap**2 / P.planck_mass**2)
    measured_product = (matrix[1, 1] - eigenvalues[0]) * (eigenvalues[1] - matrix[1, 1])
    assert abs(measured_product - predicted_product) < 1e-10
    metric_weights = modes[0]**2
    assert np.min(metric_weights) > 0.05

    def dynamics(_, state):
        position, velocity = state[:2], state[2:]
        return np.r_[velocity, -matrix @ position]

    times = np.linspace(0, 100, 401)
    solution = solve_ivp(dynamics, (0, 100), [1., 0., 0., 0.], t_eval=times,
                         method="DOP853", atol=2e-13, rtol=2e-12)
    assert solution.success
    predicted_metric = np.cos(times[:, None] * omega) @ metric_weights
    time_error = np.max(abs(solution.y[0] - predicted_metric))
    assert time_error < 1e-8
    speeds = characteristic_speeds(density, order)
    assert np.min(speeds) > 0 and np.max(speeds) < 1
    return {
        "density": density,
        "ordered_fraction": float(fraction),
        "relaxed_modulus": float(static),
        "unrelaxed_modulus": float(static + difference),
        "k_physical": float(k),
        "tensor_pole_frequencies": omega.tolist(),
        "tensor_pole_squared_frequency_split": float(eigenvalues[1] - eigenvalues[0]),
        "metric_pole_weights": metric_weights.tolist(),
        "predicted_pole_product": float(predicted_product),
        "measured_pole_product": float(measured_product),
        "instantaneous_model_pole": float(np.sqrt(k**2 + 2 * static / P.planck_mass**2)),
        "time_response_match_max_error": float(time_error),
        "highest_local_solid_speeds_squared_T_L": speeds.tolist(),
    }


def expanding_solution():
    a_start, a_stop = .8, 1.8
    k = 3.5
    initial_tensor = 1e-4
    initial = [0., .003, 0., initial_tensor, 0., 0., 0., initial_tensor, 0.]
    log_scale = np.linspace(np.log(a_start), np.log(a_stop), 1001)

    def quantities(log_a, order, rate):
        b = np.exp(-3 * log_a)
        rho = P.order_inertia * rate**2 / 2 + isotropic_energy(b, order)
        hubble = np.sqrt(rho / (3 * P.planck_mass**2))
        return b, rho, hubble

    def derivative(log_a, state):
        _, order, rate, gamma, gamma_rate, record, record_rate, control, control_rate = state
        b, _, hubble = quantities(log_a, order, rate)
        order_acceleration = (-3 * hubble * rate
                              - isotropic_energy_order_derivative(b, order) / P.order_inertia)
        k_physical_squared = (k * np.exp(-log_a))**2
        fraction, static, coupling, _ = constitutive_coefficients(b, order)
        load = fraction * gamma / 2 + record
        gamma_acceleration = (-3 * hubble * gamma_rate - k_physical_squared * gamma
                              - (2 * static * gamma + 4 * coupling * fraction * load) / P.planck_mass**2)
        record_acceleration = (3 * P.fluid_w * hubble * record_rate
                               - P.record_speed_squared * k_physical_squared * record
                               - P.record_gap**2 * load)
        control_acceleration = (-3 * hubble * control_rate
                                - (k_physical_squared + 2 * static / P.planck_mass**2) * control)
        return np.array([1., rate, order_acceleration, gamma_rate, gamma_acceleration,
                         record_rate, record_acceleration, control_rate, control_acceleration]) / hubble

    runs = [solve_ivp(derivative, (log_scale[0], log_scale[-1]), initial,
                      t_eval=log_scale, method=method, atol=2e-13, rtol=2e-11)
            for method in ("DOP853", "Radau")]
    assert all(run.success for run in runs)
    time, order, rate, gamma, _, record, _, control, _ = runs[0].y
    b, density, hubble = quantities(log_scale, order, rate)
    scale = np.exp(log_scale)
    r = order**2 / (1 + order**2)
    late = scale >= 1.55
    u_b = isotropic_energy_density_derivative(b, order)
    u_s = isotropic_energy_order_derivative(b, order)
    order_acceleration = -3 * hubble * rate - u_s / P.order_inertia
    rho_rate = (P.order_inertia * rate * order_acceleration - 3 * hubble * b * u_b + u_s * rate)
    pressure = b * u_b - isotropic_energy(b, order) + P.order_inertia * rate**2 / 2
    conservation = np.max(np.abs(rho_rate + 3 * hubble * (density + pressure)))
    intersolver = np.max(np.abs(runs[0].y - runs[1].y), axis=1)
    response = np.max(abs(record)) / initial_tensor
    difference = np.max(abs(gamma - control)) / initial_tensor
    speeds = np.stack([characteristic_speeds(bi, si) for bi, si in zip(b, order)])
    assert r[-1] > .2 and np.min(r[late]) > .05
    assert response > .01
    assert np.max(intersolver) < 2e-8 and conservation < 1e-11
    assert np.min(speeds) >= 0 and np.max(speeds) < 1
    return {
        "initial_order_fraction": float(r[0]),
        "final_order": float(order[-1]),
        "final_order_fraction": float(r[-1]),
        "minimum_late_order_fraction": float(np.min(r[late])),
        "proper_time_at_stop": float(time[-1]),
        "maximum_strain_record_over_initial_tensor": float(response),
        "maximum_tensor_difference_from_instantaneous_control_over_initial_tensor": float(difference),
        "maxima_intersolver_difference_by_component": intersolver.tolist(),
        "maximum_background_conservation_error": float(conservation),
        "range_longitudinal_principal_speed_squared": [float(np.min(speeds[:, 1])),
                                                       float(np.max(speeds[:, 1]))],
        "range_transverse_principal_speed_squared": [float(np.min(speeds[:, 0])),
                                                     float(np.max(speeds[:, 0]))],
        "curve": [
            {"scale": float(scale[i]), "proper_time": float(time[i]), "density": float(b[i]),
             "order_fraction": float(r[i]), "tensor": float(gamma[i]), "record": float(record[i]),
             "instantaneous_tensor_control": float(control[i])}
            for i in range(0, len(scale), 20)
        ],
    }


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research-root", required=True, type=Path)
    parser.add_argument("--output", default=ROOT / "results.json", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.research_root.resolve() / "grut_formed_geometry_seam_20261210"))
    import seam

    report = {"protocol_sha256": hashlib.sha256((ROOT / "PROTOCOL.md").read_bytes()).hexdigest()}
    report["local_closure"] = local_states()
    print("Local closure verified", flush=True)
    report["frozen_spectrum"] = spectrum()
    report["closed_expansion"] = expanding_solution()
    print("Spectrum and expanding solution verified", flush=True)
    report["formed_supports"] = []
    for n in seam.SIZES:
        result = graph_case(seam, n)
        report["formed_supports"].append(result)
        print(f"Formed support N={n}: {result}", flush=True)
    rows = report["formed_supports"]
    for key in ("normal_normal_y", "normal_normal_x", "mixed_shear", "mixed_dilation"):
        amounts = [abs(result[key]) for result in rows]
        assert amounts[0] > amounts[1] > amounts[2] and amounts[-1] < .05, (key, amounts)
    assert abs(rows[-1]["additive_ruler_control_y"]) > .5
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Wrote {args.output}", flush=True)


if __name__ == "__main__":
    run()
