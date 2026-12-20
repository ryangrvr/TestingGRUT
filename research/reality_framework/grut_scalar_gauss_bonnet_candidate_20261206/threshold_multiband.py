"""Mid-band plus ground-band threshold test for the same black-hole inspiral."""

from hashlib import sha1
import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import least_squares, lsq_linear, minimize_scalar

from replay import M_SUN_TIME, STRAIN_CURVE_GIT_SHA, scalar_charge_per_mass
from threshold_review import (
    REDSHIFT, THRESHOLD, acceleration_phase, binary_weights, eccentric_phase, integrate_phase,
    make_projector, scalar_chirp, scalar_phase, taylor_f2, tied_shapes,
)


def decihertz_band(masses, years=4, samples=6145):
    total = sum(masses)
    eta = masses[0] * masses[1] / total**2
    chirp = eta**0.6 * total * (1 + REDSHIFT) * M_SUN_TIME
    up = 1.0
    time = years * 365.25 * 86400
    low = (up**(-8 / 3) + 256 / 5 * pi**(8 / 3) * chirp**(5 / 3) * time)**(-3 / 8)
    f = np.geomspace(low, up, samples)
    # Isoyama, Nakano and Nakamura, PTEP 2018 073E01, Eq. (20).
    psd = 4.040e-46 * (1 + 1.584e-2 * f**-4 + 1.584e-3 * f**2)
    return f, np.column_stack((f, np.sqrt(psd)))


def band_phase(f, masses, gap):
    return scalar_phase(f, *masses, scalar_charge_per_mass(masses[0]), 0.0, gap)


def fit_gap(project, target, two_band_phase, ground_limit):
    residual = project(target)

    def fit(gap):
        trial = project(two_band_phase(gap))
        trial_norm = np.linalg.norm(trial)
        if trial_norm < 1e-14:
            return float(np.linalg.norm(residual)), 0.0
        unit = trial / trial_norm
        matched = max(0.0, np.dot(residual, unit))
        return float(np.linalg.norm(residual - matched * unit)), float(matched / trial_norm)

    grid = np.unique(np.r_[
        0, np.geomspace(1e-8, 2, 351), np.linspace(2, ground_limit, 361), THRESHOLD
    ])
    norms = np.array([fit(gap)[0] for gap in grid])
    candidates = [(norms[0], grid[0]), (norms[-1], grid[-1])]
    for i in range(1, len(grid) - 1):
        if norms[i] <= min(norms[i-1], norms[i+1]) and norms[i] < max(norms[i-1], norms[i+1]):
            result = minimize_scalar(
                lambda gap: fit(gap)[0], bounds=(grid[i-1], grid[i+1]), method="bounded",
                options={"xatol": 1e-10},
            )
            candidates.extend(((float(result.fun), float(result.x)), (norms[i], grid[i])))
    _, gap = min(candidates)
    norm, scale = fit(gap)
    return {"phase_norm": norm, "threshold_detector_hz": float(gap), "flux_scale": scale}


def nonlinear_joint(frequencies, weights, masses, initial_gap, fixed_gap=None):
    """Check the best small-gap branch against the waveform with the full leading balance law."""
    eta = masses[0] * masses[1] / sum(masses)**2
    chirp = eta**0.6 * sum(masses) * (1 + REDSHIFT) * M_SUN_TIME
    charge = scalar_charge_per_mass(masses[0])
    bands = []
    for f, w in zip(frequencies, weights):
        gr_rate, light = scalar_chirp(f, *masses, charge, 0.0, 0.0)
        _, heavy = scalar_chirp(f, *masses, charge, 0.0, THRESHOLD)
        truth = taylor_f2(f, chirp, eta, 0.0, 0.0, 400.0, neutron_star=True)
        truth += integrate_phase(f, gr_rate, light + heavy, resum=True)
        x = f / np.sqrt(f[0] * f[-1])
        basis, _ = np.linalg.qr(np.column_stack((w, w * x)))
        bands.append((f, w, truth, basis))

    def evaluate_phase(parameters):
        chirp_fit = chirp * exp(1e-4 * parameters[0])
        eta_fit = eta + 0.001 * parameters[1]
        difference = sqrt(1 - 4 * eta_fit)
        source_mass = chirp_fit / (eta_fit**0.6 * (1 + REDSHIFT) * M_SUN_TIME)
        components = (source_mass * (1 + difference) / 2, source_mass * (1 - difference) / 2)
        scalar = scalar_charge_per_mass(components[0])
        spins = (0.01 * parameters[2], 0.01 * parameters[3])
        tide, amplitude = 400 * parameters[4], parameters[5]
        gap = fixed_gap if fixed_gap is not None else 0.02 * sqrt(max(0.0, parameters[6]))
        offsets = 6 + int(fixed_gap is None)
        projections = []
        for k, (f, w, truth, basis) in enumerate(bands):
            phase = taylor_f2(f, chirp_fit, eta_fit, *spins, tide, neutron_star=True)
            rate, fraction = scalar_chirp(f, *components, scalar, 0.0, gap)
            phase += integrate_phase(f, rate, amplitude * fraction, resum=True)
            e2 = parameters[offsets + 2 * k] * (1e-8 if k == 0 else 1e-4)
            a_line = parameters[offsets + 2 * k + 1] * (1e-9 if k == 0 else 1.0)
            phase += eccentric_phase(f, chirp_fit, eta_fit, np.sqrt(f[0] * f[-1]), e2)
            phase += acceleration_phase(f, chirp_fit, eta_fit, spins, tide, a_line)
            diff = (phase - truth) * w
            projections.append(diff - basis @ (basis.T @ diff))
        return projections

    def residual(p):
        return np.concatenate(evaluate_phase(p))

    lo = [-100, (0.10 - eta) / 0.001, -20, -5, 0.25, 0.0]
    hi = [100, (0.249 - eta) / 0.001, 20, 5, 3.75, 4.0]
    start = [0, 0, 0, 0, 1, 1]
    if fixed_gap is None:
        lo.append(0.0)
        hi.append(16.0)
        start.append(max(0.01, (initial_gap / 0.02)**2))
    lo.extend([0, -1000, 0, -1])
    hi.extend([10000, 1000, 25, 1])
    start.extend([1e-6, 0.0, 1e-6, 0.0])

    def jacobian(p):
        steps = np.eye(len(p)) * 2e-4
        return np.column_stack([(residual(p + d) - residual(p - d)) / 4e-4 for d in steps])

    start = np.array(start)
    lo, hi = np.array(lo), np.array(hi)
    tangent = jacobian(start)
    units = np.maximum(np.linalg.norm(tangent, axis=0), 1e-12)
    linear = lsq_linear(tangent / units, -residual(start), bounds=((lo - start) * units, (hi - start) * units),
                        method="bvls")
    second_start = np.clip(start + linear.x / units, lo + 1e-10, hi - 1e-10)
    fits = [
        least_squares(residual, seed, jac=jacobian, bounds=(lo, hi), x_scale="jac", max_nfev=250)
        for seed in (start, second_start)
    ]
    fit = min(fits, key=lambda candidate: candidate.cost)
    exact = [2 * w * np.sin(d / (2 * w)) for d, w in zip(evaluate_phase(fit.x), weights)]
    return {
        "phase_norm": float(np.linalg.norm(residual(fit.x))),
        "waveform_norm": float(np.linalg.norm(np.concatenate(exact))),
        "per_band_waveform_norm": [float(np.linalg.norm(z)) for z in exact],
        "detector_gap_hz": fixed_gap if fixed_gap is not None else 0.02 * sqrt(fit.x[6]),
        "flux_scale": float(fit.x[5]),
        "bounded_tangent_norm_at_initial_point": float(np.linalg.norm(linear.fun)),
        "parameter_shifts": {
            "fractional_chirp_mass": float(np.expm1(1e-4 * fit.x[0])),
            "symmetric_mass_ratio": float(0.001 * fit.x[1]),
            "aligned_spins": (0.01 * fit.x[2:4]).tolist(),
            "tidal_deformability": float(400 * fit.x[4]),
        },
        "converged": bool(fit.success),
        "max_absolute_phase_in_band_rad": [
            float(np.max(np.abs(d / w))) for d, w in zip(evaluate_phase(fit.x), weights)
        ],
    }


def analyze(spectrum, masses, upper=200, samples=(6145, 8193), cutoff=1e-12, nonlinear=True):
    low_f, low_spectrum = decihertz_band(masses, samples=samples[0])
    ground_f = np.sort(np.r_[np.geomspace(5, upper, samples[1]), THRESHOLD])
    low_weight = binary_weights(low_f, *masses, low_spectrum)
    ground_weight = binary_weights(ground_f, *masses, spectrum)
    weights = np.r_[low_weight, ground_weight]
    low_zero = np.zeros_like(low_f)
    ground_zero = np.zeros_like(ground_f)
    low_x = low_f / THRESHOLD
    ground_x = ground_f / THRESHOLD

    def two_band_phase(gap):
        return np.r_[band_phase(low_f, masses, gap), band_phase(ground_f, masses, gap)]

    target = two_band_phase(0) + two_band_phase(THRESHOLD)
    # Each instrument can refit its own constant and linear phase.
    phase_offsets = [
        np.r_[np.ones_like(low_f), ground_zero], np.r_[low_x, ground_zero],
        np.r_[low_zero, np.ones_like(ground_f)], np.r_[low_zero, ground_x],
    ]
    low_tied = tied_shapes(low_f, *masses, True)
    ground_tied = tied_shapes(ground_f, *masses, True)
    intrinsic = [np.r_[lo, hi] for lo, hi in zip(low_tied, ground_tied)]
    low_env = [low_x**(-34 / 9), low_x**(-13 / 3)]
    ground_env = [ground_x**(-34 / 9), ground_x**(-13 / 3)]
    separate_env = [np.r_[z, ground_zero] for z in low_env] + [np.r_[low_zero, z] for z in ground_env]
    nuisance = [*phase_offsets, *intrinsic, *separate_env]
    common_projection = make_projector(nuisance, weights, cutoff)
    low_projection = make_projector(
        [np.ones_like(low_x), low_x, *low_tied, *low_env], low_weight, cutoff
    )
    low_dipole = band_phase(low_f, masses, 0)
    low_sigma = 1 / float(np.linalg.norm(low_projection(low_dipole)))

    # An adverse control allows independent ground-band post-Newtonian and
    # environmental phase coefficients even after measuring the low band.
    ground_powers = [-7/3, -5/3, -1, -2/3, -1/3, 1/3, 2/3, 5/3, 7/3]
    ground_smooth = [ground_x**p for p in ground_powers]
    ground_smooth.extend([np.log(ground_x), ground_x**(1/3) * np.log(ground_x)])
    adverse = make_projector(
        [*nuisance, *[np.r_[low_zero, z] for z in ground_smooth]], weights, cutoff
    )
    high_pn = [ground_x * np.log(ground_x), *(ground_x**p for p in (4/3, 5/3, 2, 7/3))]
    higher_order = make_projector(
        [*nuisance, *[np.r_[low_zero, z] for z in high_pn]], weights, cutoff
    )
    all_phase = make_projector(
        [*nuisance, *[np.r_[low_zero, z] for z in [*ground_smooth, high_pn[0], high_pn[1], high_pn[3]]]],
        weights, cutoff
    )
    best = fit_gap(common_projection, target, two_band_phase, 2 * upper)
    gap_high = THRESHOLD
    high_only = two_band_phase(gap_high)
    high_residual = common_projection(target)
    high_basis = common_projection(high_only)
    # The projected high-gap phase deficit is an unwrapped diagnostic.
    high_scale = max(0.0, np.dot(high_residual, high_basis) / np.dot(high_basis, high_basis))
    best_massless = common_projection(two_band_phase(0))
    massless_scale = max(0.0, np.dot(high_residual, best_massless) / np.dot(best_massless, best_massless))
    comparison = {
        "masses_solar": list(masses),
        "decihertz_detector_band_hz": [float(low_f[0]), float(low_f[-1])],
        "ground_band_high_hz": upper,
        "decihertz_tensor_norm": float(np.linalg.norm(low_weight)),
        "ground_tensor_norm": float(np.linalg.norm(ground_weight)),
        "decihertz_local_dipole_scale_stddev": low_sigma,
        "tied_joint_best_one_scalar": best,
        "tied_joint_massless_only_norm": float(np.linalg.norm(high_residual - massless_scale * best_massless)),
        "tied_joint_forced_10_hz_gap_unwrapped_norm": float(np.linalg.norm(high_residual - high_scale * high_basis)),
        "adverse_independent_ground_phase_best_one_scalar": fit_gap(
            adverse, target, two_band_phase, 2 * upper
        ),
        "independent_ground_4pn_through_6pn_best_one_scalar": fit_gap(
            higher_order, target, two_band_phase, 2 * upper
        ),
    }
    if upper == 200:
        comparison["adverse_low_and_high_ground_phase_best_one_scalar"] = fit_gap(
            all_phase, target, two_band_phase, 2 * upper
        )
    if upper == 200 and nonlinear:
        comparison["nonlinear_small_gap_one_scalar_refit"] = nonlinear_joint(
            (low_f, ground_f), (low_weight, ground_weight), masses, best["threshold_detector_hz"]
        )
        comparison["nonlinear_forced_near_10_hz_refit"] = nonlinear_joint(
            (low_f, ground_f), (low_weight, ground_weight), masses, THRESHOLD, fixed_gap=THRESHOLD
        )
    return comparison


def kinetic_mixing_check():
    cases = []
    for kappa in (-1 / 3, 0.0, 1 / 3):
        kinetic = np.array([[1, kappa], [kappa, 1]])
        bare_mass_squared = np.diag([0, 1 - kappa**2])
        mass_squared, states = eigh(bare_mass_squared, kinetic)
        residues = (np.ones(2) @ states)**2
        ratio = (1 - kappa) / (1 + kappa)
        assert np.allclose(mass_squared, [0, 1])
        assert np.allclose(residues, [1, ratio])
        cases.append({
            "kinetic_mixing": kappa,
            "massive_to_massless_residue": ratio,
            "dipole_strength_20_hz_in_low_frequency_units": 1 + ratio * (3 / 4)**1.5,
        })
    return cases


def evaluate():
    curve = Path(__file__).resolve().parent / "data" / "CE40_ASD.txt"
    raw = curve.read_bytes()
    blob = sha1(("blob " + str(len(raw)) + "\0").encode() + raw).hexdigest()
    if blob != STRAIN_CURVE_GIT_SHA:
        raise ValueError("Unexpected CE40 amplitude spectrum")
    spectrum = np.loadtxt(curve)
    results = [
        analyze(spectrum, masses, upper) for masses in [(3.6, 1.4), (3.0, 1.4)]
        for upper in (80, 200)
    ]
    control = analyze(spectrum, (3.0, 1.4), samples=(3073, 4097), nonlinear=False)
    solver_control = analyze(spectrum, (3.0, 1.4), cutoff=1e-14, nonlinear=False)
    high_pn = "independent_ground_4pn_through_6pn_best_one_scalar"
    reference_norm = results[-1][high_pn]["phase_norm"]
    resolution_norm = control[high_pn]["phase_norm"]
    solver_norm = solver_control[high_pn]["phase_norm"]
    assert abs(resolution_norm - reference_norm) < 1e-3
    assert abs(solver_norm - reference_norm) < 1e-3

    # Sufficient condition on two calibrated reduced dipole strengths.
    f_a, f_b = 0.2, 0.6
    ratio = (0.95 / 1.05)**(2 / 3)
    gap_limit = sqrt((1 - ratio) / (f_a**-2 - ratio * f_b**-2))
    amplitude_limit = 1.05 / (1 - (gap_limit / f_b)**2)**1.5
    return {
        "kinetic_mixing_at_fixed_physical_gap": kinetic_mixing_check(),
        "two_band_forecast": results,
        "numerical_control_for_3_plus_1p4_high_pn_comparison": {
            "half_grid_norm": resolution_norm,
            "svd_cutoff_1e_minus_14_norm": solver_norm,
        },
        "one_field_bound_if_two_decihertz_strengths_within_5_percent": {
            "detector_frequencies_hz": [f_a, f_b],
            "maximum_detector_gap_hz": gap_limit,
            "maximum_amplitude": amplitude_limit,
        },
    }


if __name__ == "__main__":
    print(json.dumps(evaluate(), indent=2, sort_keys=True))

