"""Fixed-coupling mass and waveform-degeneracy checks for the threshold candidate."""

from hashlib import sha1
import json
from math import ceil, exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares, minimize_scalar

from replay import C, M_SUN_TIME, MPC, STRAIN_CURVE_GIT_SHA, scalar_charge_per_mass
from threshold_check import REDSHIFT, SOURCE_THRESHOLD_HZ, phase_space


DISTANCE_MPC = 50
THRESHOLD = SOURCE_THRESHOLD_HZ / (1 + REDSHIFT)
SOURCE_PAIRS = [(5.0, 10.0, False), (5.0, 1.4, True), (3.6, 1.4, True), (3.0, 1.4, True)]


def scalar_chirp(frequency, mass_1, mass_2, charge_1, charge_2, threshold):
    """GR chirp rate and the fractional leading correction from one scalar."""
    eta = mass_1 * mass_2 / (mass_1 + mass_2)**2
    total = (mass_1 + mass_2) * (1 + REDSHIFT) * M_SUN_TIME
    chirp = eta**0.6 * total
    velocity = (pi * total * frequency)**(1 / 3)
    gr_chirp = (96 / 5) * pi**(8 / 3) * chirp**(5 / 3) * frequency**(11 / 3)
    d = charge_1 - charge_2
    q_bar = (mass_2 * charge_1 + mass_1 * charge_2) / (mass_1 + mass_2)
    s = threshold / frequency * velocity
    conservative = (2 / 3) * charge_1 * charge_2 * (1 + s + 2 * s**2) * np.exp(-s)
    dipole = 5 / 96 * (d / velocity)**2 * phase_space(frequency, threshold, 1)
    quadrupole = q_bar**2 / 6 * phase_space(frequency, threshold / 2, 2)
    return gr_chirp, conservative + dipole + quadrupole


def integrate_phase(frequency, rate, fraction, resum=False):
    ratio = fraction / (1 + fraction) if resum else fraction
    slope = cumulative_trapezoid(-2 * pi * ratio / rate, frequency, initial=0)
    return cumulative_trapezoid(slope, frequency, initial=0)


def scalar_phase(frequency, mass_1, mass_2, charge_1, charge_2, threshold):
    return integrate_phase(frequency, *scalar_chirp(frequency, mass_1, mass_2, charge_1, charge_2, threshold))


def binary_weights(frequency, mass_1, mass_2, spectrum):
    eta = mass_1 * mass_2 / (mass_1 + mass_2)**2
    chirp = eta**0.6 * (mass_1 + mass_2) * (1 + REDSHIFT) * M_SUN_TIME
    amplitude = sqrt(5 / 24) * pi**(-2 / 3) * chirp**(5 / 6)
    amplitude *= frequency**(-7 / 6) / (DISTANCE_MPC * MPC / C)
    noise = np.exp(np.interp(np.log(frequency), np.log(spectrum[:, 0]), np.log(spectrum[:, 1])))
    widths = np.diff(frequency)
    quadrature = np.r_[widths[0], widths[:-1] + widths[1:], widths[-1]] / 2
    return 2 * amplitude * np.sqrt(quadrature) / noise


def taylor_f2(frequency, chirp_seconds, eta, spin_1, spin_2, tide_2, neutron_star=False):
    """Point-mass 3.5PN phase with aligned spin and 5PN/6PN tides."""
    total_seconds = chirp_seconds / eta**0.6
    v = (pi * total_seconds * frequency)**(1 / 3)
    delta = np.sqrt(1 - 4 * eta)
    x1, x2 = (1 + delta) / 2, (1 - delta) / 2
    c2 = 3715 / 756 + 55 * eta / 9
    c3 = -16 * pi
    c4 = 15293365 / 508032 + 27145 * eta / 504 + 3085 * eta**2 / 72
    c5 = pi * (38645 / 756 - 65 * eta / 9)
    c6 = (
        11583231236531 / 4694215680 - 640 * pi**2 / 3 - 6848 * np.euler_gamma / 21
        + eta * (-15737765635 / 3048192 + 2255 * pi**2 / 12)
        + 76055 * eta**2 / 1728 - 127825 * eta**3 / 1296
    )
    c7 = pi * (77096675 / 254016 + 378515 * eta / 1512 - 74045 * eta**2 / 756)
    for x, spin in ((x1, spin_1), (x2, spin_2)):
        c3 += spin * x * (25 + 38 * x / 3)
        c5 -= spin * x * (13915 / 84 - 10 * eta / 3 + x * (12760 / 81 + 170 * eta / 9))
        c6 += spin * pi * x * (1490 / 3 + 260 * x)
        c7 += spin * x * (
            -170978035 / 48384 + 2876425 * eta / 672 + 4735 * eta**2 / 144
            + x * (-7189233785 / 1524096 + 458555 * eta / 3024 - 5345 * eta**2 / 72)
        )
    # Spin-orbit through 3.5PN and quadratic spin through 3PN.
    quadrupole_2 = 4 if neutron_star else 1
    c4 -= 10 * eta * (79 / 8) * spin_1 * spin_2
    c6 += eta * (32675 / 112 + 5575 * eta / 18) * spin_1 * spin_2
    for x, spin, quadrupole in ((x1, spin_1, 1), (x2, spin_2, quadrupole_2)):
        c4 -= 10 * (5 * quadrupole + 1 / 16) * (x * spin)**2
        c6 += (x * spin)**2 * (
            quadrupole * (47035 / 84 + 2935 * x / 6 - 120 * x**2)
            - 410825 / 672 - 1085 * x / 12 + 1255 * x**2 / 36
        )
    tide = (16 / 13) * (12 - 11 * x2) * x2**4 * tide_2
    delta_tide = 0.5 * tide_2 * (
        delta * (1 - 13272 * eta / 1319 + 8944 * eta**2 / 1319)
        - (1 - 15910 * eta / 1319 + 32850 * eta**2 / 1319 + 3380 * eta**3 / 1319)
    )
    c10 = -39 * tide / 2
    c12 = -3115 * tide / 64 + 6595 * delta * delta_tide / 364
    return 3 / (128 * eta * v**5) * (
        1 + c2 * v**2 + c3 * v**3 + c4 * v**4 + c5 * (1 + 3 * np.log(v)) * v**5
        + (c6 - 6848 * np.log(4 * v) / 21) * v**6 + c7 * v**7 + c10 * v**10 + c12 * v**12
    )


def tied_shapes(frequency, mass_1, mass_2, neutron_star):
    eta = mass_1 * mass_2 / (mass_1 + mass_2)**2
    chirp = (mass_1 + mass_2) * (1 + REDSHIFT) * M_SUN_TIME * eta**0.6
    parameters = np.array([chirp, eta, 0, 0, 400 if neutron_star else 0], dtype=complex)
    derivatives = []
    for index in range(5 if neutron_star else 4):
        changed = parameters.copy()
        changed[index] += 1e-25j
        derivatives.append(taylor_f2(frequency, *changed, neutron_star=neutron_star).imag / 1e-25)
    return derivatives


def eccentric_phase(frequency, chirp, eta, reference, e2):
    v = (pi * chirp * frequency / eta**0.6)**(1 / 3)
    v_ref = (pi * chirp * reference / eta**0.6)**(1 / 3)
    correction = (
        1 + (299076223 / 81976608 + 18766963 * eta / 2927736) * v**2
        + (2833 / 1008 - 197 * eta / 36) * v_ref**2
        + pi * (-2819123 * v**3 / 282600 + 377 * v_ref**3 / 72)
    )
    return -(3 / (128 * eta * v**5)) * (2355 / 1462) * e2 * (frequency / reference)**(-19 / 9) * correction


def acceleration_phase(frequency, chirp, eta, spins, tide, acceleration):
    # Stationary-phase delay evaluated at the circular GR emission time.
    phase_derivative = taylor_f2(
        frequency + 1e-25j, chirp, eta, *spins, tide, neutron_star=True,
    ).imag / 1e-25
    time_before = phase_derivative / (2 * pi)
    return pi * frequency * (acceleration / C) * time_before**2


def make_projector(shapes, weights, cutoff=1e-12):
    columns = np.column_stack(shapes) * weights[:, None]
    columns /= np.linalg.norm(columns, axis=0)
    vectors, singular, _ = np.linalg.svd(columns, full_matrices=False)
    basis = vectors[:, singular >= cutoff * singular[0]]

    def residual(phase):
        weighted = phase * weights
        return weighted - basis @ (basis.T @ weighted)

    return residual


def fit_one_scalar(project, target, frequency, masses, charges):
    target_residual = project(target)

    def at(threshold):
        response = project(scalar_phase(frequency, *masses, *charges, threshold))
        scale = np.linalg.norm(response)
        if scale < 1e-14:
            return float(np.linalg.norm(target_residual)), 0.0
        unit = response / scale
        component = max(0.0, np.dot(target_residual, unit))
        return float(np.linalg.norm(target_residual - component * unit)), float(component / scale)

    # Search the detector-frame region where either radiation threshold can
    # lie in the band. This is a numerical search over the specified family.
    grid = np.unique(np.r_[np.linspace(0, 2 * frequency[-1], 481), THRESHOLD, frequency[0]])
    values = np.array([at(t)[0] for t in grid])
    candidates = [(float(values[0]), 0.0), (float(values[-1]), float(grid[-1]))]
    for i in range(1, len(grid) - 1):
        if values[i] <= min(values[i-1], values[i+1]) and values[i] < max(values[i-1], values[i+1]):
            best = minimize_scalar(lambda t: at(t)[0], bounds=(grid[i-1], grid[i+1]), method="bounded")
            candidates.append((min(float(best.fun), float(values[i])),
                               float(best.x if best.fun < values[i] else grid[i])))
    _, threshold = min(candidates)
    norm, amplitude = at(threshold)
    return {"norm": norm, "detector_dipole_threshold_hz": threshold, "flux_scale": amplitude}


def nonlinear_witness(spectrum, mass_1, mass_2, upper, initial, allow_eccentricity,
                      acceleration_limit=0.0, fixed_gap_hz=None):
    """Construct an admissible one-scalar alternative with a small phase distance."""
    frequency = np.sort(np.r_[np.geomspace(5, upper, 4097), THRESHOLD])
    eta = mass_1 * mass_2 / (mass_1 + mass_2)**2
    chirp = (mass_1 + mass_2) * (1 + REDSHIFT) * M_SUN_TIME * eta**0.6
    weights = binary_weights(frequency, mass_1, mass_2, spectrum)
    x = frequency / THRESHOLD
    charges = (scalar_charge_per_mass(mass_1), 0)
    true_gr = taylor_f2(frequency, chirp, eta, 0.0, 0.0, 400.0, neutron_star=True)
    true_phase = true_gr + sum(
        scalar_phase(frequency, mass_1, mass_2, *charges, gap)
        for gap in (0, THRESHOLD)
    )
    affine = np.column_stack((np.ones_like(x), x)) * weights[:, None]
    affine_q, affine_r = np.linalg.qr(affine)

    def model(parameters):
        chirp_shift, eta_shift, s1, s2, t2, flux_scale = parameters[:6]
        gap = parameters[6] if fixed_gap_hz is None else fixed_gap_hz
        perturbed_chirp = chirp * np.exp(0.001 * chirp_shift)
        perturbed_eta = eta + 0.01 * eta_shift
        total_source = perturbed_chirp / (perturbed_eta**0.6 * (1 + REDSHIFT) * M_SUN_TIME)
        split = sqrt(1 - 4 * perturbed_eta)
        bh, ns = total_source * (1 + split) / 2, total_source * (1 - split) / 2
        fit = taylor_f2(frequency, perturbed_chirp, perturbed_eta, s1 / 10, s2 / 20, 400 * t2,
                        neutron_star=True)
        fit += flux_scale * scalar_phase(frequency, bh, ns, scalar_charge_per_mass(bh), 0, gap)
        if allow_eccentricity:
            eccentricity_index = 6 + int(fixed_gap_hz is None)
            e2 = parameters[eccentricity_index] * 1e-4
            fit += eccentric_phase(frequency, perturbed_chirp, perturbed_eta, THRESHOLD, e2)
        if acceleration_limit:
            fit += acceleration_phase(
                frequency, perturbed_chirp, perturbed_eta, (s1 / 10, s2 / 20), 400 * t2, parameters[-1]
            )
        return fit

    def residual(parameters):
        weighted = (model(parameters) - true_phase) * weights
        return weighted - affine_q @ (affine_q.T @ weighted)

    def jacobian(parameters):
        steps = np.eye(len(parameters)) * 1e-4
        return np.column_stack([
            (residual(parameters + step) - residual(parameters - step)) / 2e-4
            for step in steps
        ])

    low = [-20, (0.10 - eta) / 0.01, -2, -1, 0.25, 0]
    high = [20, (0.249 - eta) / 0.01, 2, 1, 3.75, 4]
    trial = [0, 0, 0, 0, 1, initial["flux_scale"]]
    if fixed_gap_hz is None:
        low.append(0)
        high.append(2 * upper)
        trial.append(initial["detector_dipole_threshold_hz"])
    if allow_eccentricity:
        low.append(0)
        high.append(25)
        trial.append(1e-8)
    if acceleration_limit:
        low.append(-acceleration_limit)
        high.append(acceleration_limit)
        trial.append(0)
    trial = np.clip(trial, np.array(low) + 1e-9, np.array(high) - 1e-9)
    result = least_squares(
        residual, trial, jac=jacobian, bounds=(low, high), x_scale="jac", max_nfev=250,
    )
    pars = result.x
    weighted = (model(pars) - true_phase) * weights
    offset, time_slope = np.linalg.solve(affine_r, -(affine_q.T @ weighted))
    delta = weighted / weights + offset + time_slope * x
    phase_norm = float(np.linalg.norm(delta * weights))
    waveform_norm = float(np.linalg.norm(2 * np.sin(delta / 2) * weights))
    assert abs(waveform_norm - phase_norm) <= phase_norm * np.max(np.abs(delta))**2 / 24 + 1e-10
    recovered_chirp = chirp * exp(0.001 * pars[0])
    recovered_eta = eta + 0.01 * pars[1]
    recovered_total = recovered_chirp / (recovered_eta**0.6 * (1 + REDSHIFT) * M_SUN_TIME)
    recovered_split = sqrt(1 - 4 * recovered_eta)
    return {
        "waveform_norm": waveform_norm,
        "max_absolute_phase_residual_rad": float(np.max(np.abs(delta))),
        "converged": bool(result.success),
        "source_masses_solar": [recovered_total * (1 + recovered_split) / 2,
                               recovered_total * (1 - recovered_split) / 2],
        "phase_offset_rad": float(offset),
        "arrival_time_shift_s": float(time_slope) / (2 * pi * THRESHOLD),
        "effective_distance_mpc_matching_leading_amplitude": DISTANCE_MPC * (recovered_chirp / chirp)**(5 / 6),
        "aligned_spins": [float(pars[2] / 10), float(pars[3] / 20)],
        "neutron_star_tidal_deformability": float(pars[4] * 400),
        "scalar_flux_scale": float(pars[5]),
        "scalar_dipole_threshold_detector_hz": float(pars[6]) if fixed_gap_hz is None else fixed_gap_hz,
        "eccentricity_at_detector_threshold": (
            sqrt(pars[6 + int(fixed_gap_hz is None)] * 1e-4) if allow_eccentricity else 0.0
        ),
        "equivalent_line_of_sight_acceleration_m_per_s2": float(pars[-1]) if acceleration_limit else 0.0,
    }


def screen(spectrum, mass_1, mass_2, neutron_star, upper=80, samples=8193, fit_threshold=True,
           star_charge_fraction=0.0):
    frequency = np.sort(np.r_[np.geomspace(5, upper, samples), THRESHOLD])
    weights = binary_weights(frequency, mass_1, mass_2, spectrum)
    masses = (mass_1, mass_2)
    charge_1 = scalar_charge_per_mass(mass_1)
    charge_2 = 0.0 if neutron_star else scalar_charge_per_mass(mass_2)
    charges = (charge_1, charge_2)
    massive = scalar_phase(frequency, *masses, charge_1, charge_2 + star_charge_fraction * charge_1, THRESHOLD)
    x = frequency / THRESHOLD
    simple = [np.ones_like(x), x, x**(-7 / 3), x**(-5 / 3)]
    environmental = [x**(-34 / 9), x**(-13 / 3)]
    powers = (-1, -2/3, -1/3, 1/3, 2/3, 5/3, 7/3)
    enlarged = [*simple, *(x**p for p in powers), *environmental, np.log(x), x**(1/3) * np.log(x)]
    tied = [*simple[:2], *tied_shapes(frequency, *masses, neutron_star)]
    restricted = make_projector(simple, weights)
    flexible = make_projector(enlarged, weights)
    physical = make_projector([*tied, x**(-7 / 3)], weights)
    extra = make_projector([*tied, x**(-7 / 3), *environmental], weights)
    norms = {
        "leading_chirp_mass_and_massless_dipole": float(np.linalg.norm(restricted(massive))),
        "tied_gr_parameters_and_massless_dipole": float(np.linalg.norm(physical(massive))),
        "tied_gr_with_eccentricity_acceleration_and_massless_dipole": float(np.linalg.norm(extra(massive))),
        "enlarged_phase_span": float(np.linalg.norm(flexible(massive))),
        "enlarged_phase_span_tighter_svd_cutoff": float(
            np.linalg.norm(make_projector(enlarged, weights, cutoff=1e-14)(massive))
        ),
    }

    result = {
        "source_masses_solar": list(masses),
        "second_body_neutron_star": neutron_star,
        "intrinsic_chirp_mass_solar": (mass_1 + mass_2) * (mass_1 * mass_2 / (mass_1 + mass_2)**2)**0.6,
        "scalar_charge_contrast": charge_1 - charge_2,
        "detector_band_high_hz": upper,
        "tensor_snr": float(np.linalg.norm(weights)),
        "norms": norms,
        "identical_events_to_norm_5_enlarged_span": ceil((5 / norms["enlarged_phase_span"])**2),
    }
    if fit_threshold:
        target = massive + scalar_phase(frequency, *masses, *charges, 0)
        project = make_projector(tied, weights)
        project_extra = make_projector([*tied, *environmental], weights)
        result["single_scalar_with_free_gap_and_amplitude"] = fit_one_scalar(project, target, frequency, masses, charges)
        result["single_scalar_with_free_gap_amplitude_and_environment"] = fit_one_scalar(
            project_extra, target, frequency, masses, charges
        )
    return result


def evaluate():
    curve = Path(__file__).resolve().parent / "data" / "CE40_ASD.txt"
    raw = curve.read_bytes()
    blob = sha1(("blob " + str(len(raw)) + "\0").encode() + raw).hexdigest()
    if blob != STRAIN_CURVE_GIT_SHA:
        raise ValueError("Unexpected CE40 amplitude spectrum")
    spectrum = np.loadtxt(curve)
    mass_comparison = [screen(spectrum, *pair) for pair in SOURCE_PAIRS]
    high_frequency_anchor = [screen(spectrum, *pair, upper=200) for pair in SOURCE_PAIRS if pair[2]]
    witness = []
    for case in [*mass_comparison[-2:], *high_frequency_anchor[-2:]]:
        masses = case["source_masses_solar"]
        upper = case["detector_band_high_hz"]
        witness.append({
            "injected_masses_solar": masses,
            "detector_band_high_hz": upper,
            "independently_circular_and_unaccelerated": nonlinear_witness(
                spectrum, *masses, upper, case["single_scalar_with_free_gap_and_amplitude"], False
            ),
            "fitted_eccentricity_with_bounded_acceleration": [
                {
                    "acceleration_bound_m_per_s2": bound,
                    **nonlinear_witness(
                        spectrum, *masses, upper, case["single_scalar_with_free_gap_amplitude_and_environment"],
                        True, acceleration_limit=bound,
                    ),
                }
                for bound in (0.0, 0.1, 1.0)
            ],
            "massless_scalar_with_fitted_environment": nonlinear_witness(
                spectrum, *masses, upper, {"flux_scale": 1.0}, True, acceleration_limit=1.0, fixed_gap_hz=0.0
            ),
        })
    return {
        "fixed_source_threshold_hz": SOURCE_THRESHOLD_HZ,
        "redshift": REDSHIFT,
        "distance_mpc": DISTANCE_MPC,
        "mass_comparison": mass_comparison,
        "high_frequency_anchor": high_frequency_anchor,
        "nonlinear_one_field_witnesses": witness,
        "star_charge_sensitivity_for_3p6_plus_1p4": [
            screen(spectrum, 3.6, 1.4, True, fit_threshold=False, star_charge_fraction=fraction)["norms"]
            for fraction in (-0.01, 0.0, 0.01)
        ],
    }


if __name__ == "__main__":
    print(json.dumps(evaluate(), indent=2, sort_keys=True))

