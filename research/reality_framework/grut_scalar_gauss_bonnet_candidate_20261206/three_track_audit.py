"""Three-track audit of the fixed two-channel scalar–Gauss–Bonnet benchmark."""

from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha1, sha256
from itertools import combinations
import json
from math import factorial, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import ndtri

from replay import ACTION_LENGTH_KM, M_SUN_TIME, STRAIN_CURVE_GIT_SHA, scalar_charge_per_mass
from threshold_check import SOURCE_THRESHOLD_HZ
from threshold_multiband import band_phase, decihertz_band, fit_gap
from threshold_review import (
    DISTANCE_MPC, REDSHIFT, binary_weights, integrate_phase, make_projector, scalar_chirp, tied_shapes,
)


HERE = Path(__file__).resolve().parent
BASE = "4f09fe61e864c2f3622cbe47b31a44af46aee964"
ET_SHA256 = "e6a1541fc7b4d65fb3ee2d3f81c3d5be31a057092501e3d8ef4894130698fa94"
MASSES = (3.0, 1.4)
TOTAL = sum(MASSES)
ETA = MASSES[0] * MASSES[1] / TOTAL**2
TOTAL_SECONDS = TOTAL * (1 + REDSHIFT) * M_SUN_TIME
CHIRP_SECONDS = ETA**0.6 * TOTAL_SECONDS
THRESHOLD = SOURCE_THRESHOLD_HZ / (1 + REDSHIFT)
EOS_TIDAL_REFERENCE = 400.0
EOS_CENTRAL_MEASUREMENT = 265.18
EOS_SIGMA = 237.88 / ndtri(0.95)
EOS_SLOPE = 6.0
DESIGN_NORM = 5.0
CUTOFF = 1e-12


@dataclass(frozen=True)
class Band:
    detector: str
    harmonic: int
    frequency: np.ndarray
    weight: np.ndarray

    @property
    def orbital_frequency_twice(self):
        return self.frequency * (2 / self.harmonic)

    @property
    def x(self):
        return self.orbital_frequency_twice / THRESHOLD


def load_spectra():
    ce_file = HERE / "data/CE40_ASD.txt"
    ce_raw = ce_file.read_bytes()
    ce_blob = sha1(f"blob {len(ce_raw)}\0".encode() + ce_raw).hexdigest()
    et_file = HERE / "data/ETLF_2026a_10km_2-10Hz_ASD.txt"
    if ce_blob != STRAIN_CURVE_GIT_SHA or sha256(et_file.read_bytes()).hexdigest() != ET_SHA256:
        raise ValueError("Unexpected detector curve bytes")
    return np.loadtxt(ce_file), np.loadtxt(et_file)


def mode33_ratio(frequency_twice_orbital, inclination_degrees):
    if not 0 <= inclination_degrees <= 180:
        raise ValueError("Inclination must be between zero and 180 degrees")
    v = (pi * TOTAL_SECONDS * frequency_twice_orbital)**(1 / 3)
    # Kidder Eq. (82), polarization-summed spin harmonics, and SPA Jacobian.
    return (9 / 8) * sqrt(1 - 4 * ETA) * v * np.sin(np.deg2rad(inclination_degrees)) * sqrt(2 / 3)


def threshold_grid(lower, upper, count, harmonic=2):
    threshold = THRESHOLD * harmonic / 2
    edges = [f for f in (threshold / 2, threshold) if lower < f < upper]
    return np.unique(np.r_[np.geomspace(lower, upper, count), edges])


def make_bands(spectra, use_et=False, use_33=False, inclination_degrees=60, samples=(6145, 8193)):
    ce, et = spectra
    f_low, bdecigo = decihertz_band(MASSES, samples=samples[0])
    f_ce = np.sort(np.r_[np.geomspace(5, 200, samples[1]), THRESHOLD])
    bands = [
        Band("B-DECIGO", 2, f_low, binary_weights(f_low, *MASSES, bdecigo)),
        Band("CE40", 2, f_ce, binary_weights(f_ce, *MASSES, ce)),
    ]
    if use_33 and inclination_degrees not in (0, 180):
        frequency = threshold_grid(5, 200, samples[1], harmonic=3)
        # binary_weights evaluates the Newtonian f^-7/6 amplitude at the
        # detector frequency. Convert it to f_22 = 2*f_33/3.
        amplitude_scale = (2 / 3)**(-7 / 6) * mode33_ratio(frequency * (2 / 3), inclination_degrees)
        weight = binary_weights(frequency, *MASSES, ce) * amplitude_scale
        bands.append(Band("CE40", 3, frequency, weight))
    if use_et:
        frequency = threshold_grid(2, 10, samples[0])
        bands.append(Band("ET-LF", 2, frequency, binary_weights(frequency, *MASSES, et)))
    return bands


def gap_phase_derivative(frequency):
    """Derivative of the massive phase with respect to the source-frame threshold."""
    q = scalar_charge_per_mass(MASSES[0])
    rate, _ = scalar_chirp(frequency, *MASSES, q, 0, THRESHOLD)
    v = (pi * TOTAL_SECONDS * frequency)**(1 / 3)
    dipole = 5 / 96 * (q / v)**2
    quadrupole = (MASSES[1] * q / TOTAL)**2 / 6
    frac = np.zeros_like(frequency)
    for factor, power, magnitude in ((1.0, 1.5, dipole), (0.5, 2.5, quadrupole)):
        gap = factor * THRESHOLD
        uncut = np.maximum(0, 1 - (gap / frequency)**2)
        frac -= 2 * power * gap * factor / (1 + REDSHIFT) * magnitude * uncut**(power - 1) / frequency**2
    return integrate_phase(frequency, rate, frac)


class Forecast:
    """Whitened phase vectors for one source and shared detector band parameters."""

    def __init__(self, bands, eos=False, environment=True):
        self.bands = bands
        self.eos = eos
        self.detectors = tuple(dict.fromkeys(b.detector for b in bands))
        self.rho = float(np.linalg.norm(np.concatenate([b.weight for b in bands])))
        self.grids = {
            name: np.unique(np.concatenate([b.orbital_frequency_twice for b in bands if b.detector == name]))
            for name in self.detectors
        }
        self.indices = [np.searchsorted(self.grids[b.detector], b.orbital_frequency_twice) for b in bands]
        self.phase = lru_cache(maxsize=820)(self._phase)
        self.physical = self._physical_columns(environment)

    def stack(self, vectors, prior=0.0):
        weighted = [b.weight * (b.harmonic / 2) * q for b, q in zip(self.bands, vectors, strict=True)]
        if self.eos:
            weighted.append(np.array([prior]))
        return np.concatenate(weighted)

    def _physical_columns(self, environment):
        by_band = [tied_shapes(b.orbital_frequency_twice, *MASSES, True) for b in self.bands]
        # Convert the external Lambda_1.4 likelihood to the local Lambda_NS
        # coordinate using Lambda_NS = Lambda_1.4 * (1.4/m_NS)^6 at the fiducial.
        dm_c = MASSES[1] / CHIRP_SECONDS
        dm_eta = TOTAL / sqrt(1 - 4 * ETA) - 3 * MASSES[1] / (5 * ETA)
        prior = np.array([
            EOS_SLOPE * EOS_TIDAL_REFERENCE * dm_c / MASSES[1],
            EOS_SLOPE * EOS_TIDAL_REFERENCE * dm_eta / MASSES[1],
            0, 0, 1,
        ]) / EOS_SIGMA
        cols = [self.stack(list(z), p) for z, p in zip(zip(*by_band), prior, strict=True)]
        for name in self.detectors:
            for power in (0, 1, -34 / 9, -13 / 3) if environment else (0, 1):
                cols.append(self.stack([b.x**power if b.detector == name else np.zeros_like(b.x)
                                        for b in self.bands]))
        return cols

    def from_orbital_grid(self, response):
        by_detector = {key: response(frequencies) for key, frequencies in self.grids.items()}
        return self.stack([by_detector[b.detector][index] for b, index in zip(self.bands, self.indices)])

    def _phase(self, threshold):
        return self.from_orbital_grid(lambda grid: band_phase(grid, MASSES, threshold))

    def as_ce_column(self, fn):
        return self.stack([fn(b.x) if b.detector == "CE40" else np.zeros_like(b.x) for b in self.bands])

    def pn_columns(self):
        high = [self.as_ce_column(lambda x: x * np.log(x))]
        high.extend(self.as_ce_column(lambda x, p=p: x**p) for p in (4 / 3, 5 / 3, 2, 7 / 3))
        groups = {
            "ground_dipole_0PN_1PN": [self.as_ce_column(lambda x, p=p: x**p) for p in (-7 / 3, -5 / 3, -1)],
            "1.5PN": [self.as_ce_column(lambda x: x**(-2 / 3))],
            "2PN": [self.as_ce_column(lambda x: x**(-1 / 3))],
            "2.5PN": [self.as_ce_column(np.log)],
            "3PN": [self.as_ce_column(lambda x: x**(1 / 3)),
                    self.as_ce_column(lambda x: x**(1 / 3) * np.log(x))],
            "3.5PN": [self.as_ce_column(lambda x: x**(2 / 3))],
            "5PN_tidal_shape": [high[2]],
        }
        return high, groups

    def projector(self, extra=(), cutoff=CUTOFF):
        cols = [*self.physical, *extra]
        return make_projector(cols, np.ones_like(cols[0]), cutoff)

    def profile(self, ratio=1.0, extra=(), eos_offset=0.0):
        # The fixed injection stays at A=1. The single-pole comparator is
        # profiled over its gap and nonnegative strength.
        truth = self.phase(0.0) + ratio * self.phase(THRESHOLD)
        if self.eos:
            truth[-1] += eos_offset
        return fit_gap(self.projector(extra), truth, self.phase, 400.0)

    def exponentiate_fit(self, fit, extra):
        trial = self.phase(fit["threshold_detector_hz"])
        residual = self.projector(extra)(self.phase(0.0) + self.phase(THRESHOLD) - fit["flux_scale"] * trial)
        weight = np.concatenate([b.weight for b in self.bands])
        physical_phase = residual[:weight.size] / weight
        strain_residual = 2 * weight * np.sin(physical_phase / 2)
        prior_residual = residual[weight.size:]
        return {
            "norm_at_phase_profiled_fit": float(np.linalg.norm(np.r_[strain_residual, prior_residual])),
            "max_absolute_phase_radians": float(np.max(np.abs(physical_phase))),
            "absolute_eos_prior_pull": float(np.linalg.norm(prior_residual)),
        }


def mismatch_budget(separation, rho):
    return {
        "tensor_norm": rho,
        "phase_separation": separation,
        "max_mismatch_below_full_separation": 0.5 * (separation / rho)**2,
        "max_mismatch_retaining_norm_5": (
            0.5 * ((separation - DESIGN_NORM) / rho)**2 if separation > DESIGN_NORM else None
        ),
    }


def massless_comparator_norm(setup, extra=(), cutoff=CUTOFF):
    project = setup.projector(extra, cutoff)
    light, residual = project(setup.phase(0.0)), project(setup.phase(THRESHOLD))
    shift = max(-1.0, np.dot(light, residual) / np.dot(light, light))
    return float(np.linalg.norm(residual - shift * light))


def union_pn(high, groups):
    return [c for i, c in enumerate(high) if i != 2] + [
        c for group in groups.values() for c in group
    ]


def baseline_splits(spectra, samples=(6145, 8193)):
    setup = Forecast(make_bands(spectra, samples=samples))
    high, groups = setup.pn_columns()
    order = tuple(groups)
    base = [col for i, col in enumerate(high) if i != 2]
    all_extra = union_pn(high, groups)
    return setup, high, groups, order, base, all_extra


def decompose(setup, high, groups, order, base, selected, broad):
    light, heavy = setup.phase(0.0), setup.phase(THRESHOLD)
    cols = [*setup.physical, *base]
    indices = {}
    for name in order:
        indices[name] = list(range(len(cols), len(cols) + len(groups[name])))
        cols.extend(groups[name])
    width = len(setup.physical) + len(base)
    full_design = np.column_stack(cols)
    full_design /= np.linalg.norm(full_design, axis=0)
    modes, singular, right = np.linalg.svd(full_design, full_matrices=False)
    keep = singular >= CUTOFF * singular[0]
    modes = modes[:, keep]
    resolved = singular[keep, None] * right[keep]
    inside_heavy, inside_light = modes.T @ heavy, modes.T @ light
    outside_heavy = heavy - modes @ inside_heavy
    outside_light = light - modes @ inside_light
    variances = {}
    # Every subset uses the same resolved broad space. Independently
    # truncating nearly dependent columns in each subset need not give
    # nested projections. Fix the comparator gap at zero for attribution.
    for count in range(len(order) + 1):
        for subset in combinations(order, count):
            chosen = list(range(width)) + [i for key in subset for i in indices[key]]
            basis, scales, _ = np.linalg.svd(resolved[:, chosen], full_matrices=False)
            basis = basis[:, scales >= 1e-14 * singular[0]]
            h = inside_heavy - basis @ (basis.T @ inside_heavy)
            p = inside_light - basis @ (basis.T @ inside_light)
            # A_fit >= 0. Write the residual relative to A=1 to avoid
            # subtracting two almost equal large projected powers.
            cross = np.dot(p, h) + np.dot(outside_light, outside_heavy)
            strength = np.dot(p, p) + np.dot(outside_light, outside_light)
            shift = max(-1.0, cross / strength)
            residue = h - shift * p
            tail = outside_heavy - shift * outside_light
            variances[frozenset(subset)] = float(np.dot(residue, residue) + np.dot(tail, tail))
    empty, full = frozenset(), frozenset(order)
    n = len(order)
    splits = {}
    for key in order:
        contribution = sum(
            factorial(len(s)) * factorial(n - 1 - len(s)) / factorial(n)
            * (v - variances[s | {key}])
            for s, v in variances.items() if key not in s
        )
        splits[key] = contribution
    assert np.isclose(sum(splits.values()), variances[empty] - variances[full], atol=1e-9)
    worst_nesting = min(
        value - variances[s | {key}]
        for s, value in variances.items() for key in order if key not in s
    )
    assert worst_nesting > -1e-5
    selected_set = frozenset(("5PN_tidal_shape",))
    current = selected_set
    ordered = {}
    for key in order:
        augmented = current | {key}
        ordered[key] = {
            "absorbed_squared_norm": variances[current] - variances[augmented],
            "remaining_squared_norm": variances[augmented],
        }
        current = augmented
    return {
        "attribution_fixed_comparator_gap_hz": 0.0,
        "attribution_resolved_broad_rank": int(np.count_nonzero(keep)),
        "attribution_broad_design_columns": len(cols),
        "smallest_subset_power_drop": worst_nesting,
        "selected_at_zero_gap": sqrt(variances[selected_set]),
        "broad_at_zero_gap": sqrt(variances[full]),
        "profiled_endpoint_change_in_squared_norm": selected["phase_norm"]**2 - broad["phase_norm"]**2,
        "ordered_from_selected": ordered,
        "shapley_from_untied_tidal_seed": splits,
        "shapley_seed_squared_norm": variances[empty],
        "shapley_total_absorbed": variances[empty] - variances[full],
        "full_leave_one_out_increase_in_squared_norm": {
            key: variances[full - {key}] - variances[full] for key in order
        },
        "tidal_already_free_in_original_selected_span": high[2] is groups["5PN_tidal_shape"][0],
    }


def fisher(setup, ratio, extra=(), free_f0=False, free_amplitude=True):
    heavy = setup.phase(THRESHOLD)
    light = setup.phase(0.0)
    nuisances = list(extra)
    if free_amplitude:
        nuisances.append(light + ratio * heavy)
    project = setup.projector(nuisances)
    r = project(heavy)
    norm = np.linalg.norm(r)
    if norm <= 0:
        raise ArithmeticError("The R direction is unidentified")
    marginal = 1.0
    result = {}
    if free_f0:
        f0 = ratio * project(setup.from_orbital_grid(gap_phase_derivative))
        f0_norm = np.linalg.norm(f0)
        cosine = float(np.dot(r / norm, f0 / f0_norm))
        marginal = sqrt(1 - cosine**2)
        result.update(sigma_f0_source_hz=float(1 / (f0_norm * marginal)), corr_R_f0=-cosine)
    sigma = float(1 / (norm * marginal))
    return {
        **result, "sigma_R": sigma, "sigma_kappa": 2 * sigma / (1 + ratio)**2,
        "f0_varied": free_f0, "overall_strength_varied": free_amplitude,
    }


def observational_sanity(ratio):
    # GW230529 analysis uses 20--1792 Hz and a one-shape -1PN phase.
    # At this order delta(phi_-2) = -5 d^2 / 168 per unit reduced strength.
    q = scalar_charge_per_mass(3.6)
    upper = 5 / 168 * q**2 * (1 + ratio)
    at_low = 5 / 168 * q**2 * (1 + ratio * (1 - (10 / 20)**2)**1.5)
    return {
        "event_central_bh_mass_solar": 3.6,
        "leading_abs_phi_minus2_upper_scale": upper,
        "leading_abs_phi_minus2_flux_scale_at_20Hz_zero_redshift": at_low,
        "fraction_of_published_8e_minus5": upper / 8e-5,
        "effective_max_sqrt_alpha_gb_km_lvk_convention": (
            ACTION_LENGTH_KM * (1 + ratio)**0.25 / (2 * sqrt(2) * pi**0.25)
        ),
    }


def portal_spectrum(n, mixing):
    """Check a sector-basis S_N kinetic metric with its physical gap held fixed."""
    if n < 2 or not -1 / (n - 1) < mixing < 1:
        raise ValueError("Kinetic metric must be positive")
    singlet = np.ones(n) / sqrt(n)
    relative = np.eye(n) - np.outer(singlet, singlet)
    k_diag, k_rel = 1 + (n - 1) * mixing, 1 - mixing
    kinetic = (1 - mixing) * np.eye(n) + mixing * np.ones((n, n))
    mass_squared = k_rel * relative
    values, states = eigh(mass_squared, kinetic)
    # Unit local source. Only ratios of the residues enter this check.
    residues = states[0]**2
    ratio = sum(residues[1:]) / residues[0]
    assert np.allclose(values, np.r_[0, np.ones(n - 1)], atol=1e-13)
    assert np.allclose(mass_squared @ np.ones(n), 0.0, atol=1e-13)
    assert np.isclose(ratio, (n - 1) * k_diag / k_rel)
    return {
        "N": n, "sector_basis_off_diagonal_kinetic": mixing, "ratio": float(ratio),
        "singlet_residue_for_unit_local_source": float(residues[0]),
        "sum_of_gapped_residues_for_unit_local_source": float(sum(residues[1:])),
        "diagonal_shift_mass_residual_norm": float(np.linalg.norm(mass_squared @ np.ones(n))),
    }


def run():
    spectra = load_spectra()
    setup, high, groups, order, base, broad_pn = baseline_splits(spectra)
    selected = setup.profile(extra=high)
    broad = setup.profile(extra=broad_pn)
    assert np.isclose(selected["phase_norm"], 11.23128400340949, atol=1e-5, rtol=0)
    assert np.isclose(broad["phase_norm"], 1.7339603150334013, atol=1e-4, rtol=0)
    decomposition = decompose(setup, high, groups, order, base, selected, broad)

    physical = Forecast(make_bands(spectra), environment=False)
    higher_mode = Forecast(make_bands(spectra, use_33=True), eos=True, environment=False)
    higher_mode_environment = Forecast(make_bands(spectra, use_33=True), eos=True)
    with_et = Forecast(make_bands(spectra, use_et=True))
    et_high, et_groups = with_et.pn_columns()
    et_broad = union_pn(et_high, et_groups)
    combined = Forecast(make_bands(spectra, use_et=True, use_33=True), eos=True)
    combined_high, combined_groups = combined.pn_columns()
    combined_broad = union_pn(combined_high, combined_groups)
    experiments = {
        "original_selected_PN": (setup, high, selected),
        "original_broad_ground_PN": (setup, broad_pn, broad),
        "physical_only_22": (physical, (), None),
        "physical_33_and_EOS": (higher_mode, (), None),
        "physical_33_and_EOS_with_environment": (higher_mode_environment, (), None),
        "ET_LF_selected_PN": (with_et, et_high, None),
        "ET_LF_broad_ground_PN": (with_et, et_broad, None),
        "ET_LF_33_EOS_selected_PN_with_environment": (combined, combined_high, None),
        "ET_LF_33_EOS_broad_ground_PN_with_environment": (combined, combined_broad, None),
    }
    scores = {}
    for name, (exercise, pn, existing) in experiments.items():
        fit = existing if existing is not None else exercise.profile(extra=pn)
        scores[name] = {
            "one_pole_profile": fit, "exponentiated_fit_control": exercise.exponentiate_fit(fit, pn),
            **mismatch_budget(fit["phase_norm"], exercise.rho),
        }

    eos_offset = (EOS_CENTRAL_MEASUREMENT - EOS_TIDAL_REFERENCE) / EOS_SIGMA
    actual_center = {}
    for name in ("physical_33_and_EOS", "ET_LF_33_EOS_broad_ground_PN_with_environment"):
        exercise, pn, _ = experiments[name]
        fixed_law_residual = np.zeros_like(exercise.phase(0.0))
        fixed_law_residual[-1] = eos_offset
        fixed_law_norm = float(np.linalg.norm(exercise.projector(pn)(fixed_law_residual)))
        one_pole = exercise.profile(extra=pn, eos_offset=eos_offset)
        actual_center[name] = {
            "one_pole_profile": one_pole, "fixed_law_residual_norm": fixed_law_norm,
            "delta_chi_squared": one_pole["phase_norm"]**2 - fixed_law_norm**2,
        }

    precision = {}
    for name, exercise, pn, free_f0 in (
        ("selected_fixed_f0", setup, high, False),
        ("selected_free_f0", setup, high, True),
        ("broad_fixed_f0", setup, broad_pn, False),
        ("ET_LF_33_EOS_selected_fixed_f0", combined, combined_high, False),
        ("ET_LF_33_EOS_selected_free_f0", combined, combined_high, True),
        ("ET_LF_33_EOS_broad_fixed_f0", combined, combined_broad, False),
    ):
        precision[name] = {
            "marginalized_A": fisher(exercise, 1, pn, free_f0),
            "fixed_A": fisher(exercise, 1, pn, free_f0, free_amplitude=False),
        }

    alternatives = []
    for ratio in (0.5, 1.0, 2.0):
        case_selected = selected if ratio == 1 else setup.profile(ratio, high)
        case_broad = broad if ratio == 1 else setup.profile(ratio, broad_pn)
        alternatives.append({
            "R": ratio, "kappa": (1 - ratio) / (1 + ratio),
            "GW230529_scale_check": observational_sanity(ratio),
            "selected_one_scalar": case_selected, "broad_one_scalar": case_broad,
            "selected_fixed_f0_local_sigma": fisher(setup, ratio, high),
            "separation_from_R_1_local_selected": abs(ratio - 1) / precision["selected_fixed_f0"]["marginalized_A"]["sigma_R"],
        })

    # Reuse the primary source law for checks on the derivative and resolution.
    analytic = setup.from_orbital_grid(gap_phase_derivative)
    step = 0.001
    numerical = (setup.phase(THRESHOLD + step / (1 + REDSHIFT))
                 - setup.phase(THRESHOLD - step / (1 + REDSHIFT))) / (2 * step)
    relative = float(np.linalg.norm(numerical - analytic) / np.linalg.norm(analytic))
    assert relative < 5e-4
    half, half_high, _, _, _, half_broad = baseline_splits(spectra, samples=(3073, 4097))
    selected_half = massless_comparator_norm(half, half_high)
    broad_half = massless_comparator_norm(half, half_broad)
    assert abs(selected_half - selected["phase_norm"]) < 1e-3
    assert abs(broad_half - broad["phase_norm"]) < 1e-3
    checked = {
        "f0_derivative_step_source_hz": step,
        "f0_derivative_relative_norm_difference": relative,
        "physical_mass_ratio": MASSES[1] / MASSES[0],
        "33_frequency_source_hz": 1.5 * SOURCE_THRESHOLD_HZ,
        "33_frequency_detector_hz": 1.5 * THRESHOLD,
        "33_tensor_norm_at_60_deg": float(np.linalg.norm([b.weight for b in combined.bands if b.harmonic == 3])),
        "33_face_on_amplitude": float(mode33_ratio(np.array([THRESHOLD]), 0)[0]),
        "ET_LF_tensor_norm_2_to_10_hz": float(np.linalg.norm([b.weight for b in combined.bands if b.detector == "ET-LF"])),
        "selected_massless_half_grid": selected_half,
        "broad_massless_half_grid": broad_half,
        "selected_massless_svd_cutoff_1e_minus_14": massless_comparator_norm(setup, high, 1e-14),
        "broad_massless_svd_cutoff_1e_minus_14": massless_comparator_norm(setup, broad_pn, 1e-14),
    }
    return {
        "benchmark": {
            "reference_commit": BASE, "masses_solar": list(MASSES), "distance_mpc": DISTANCE_MPC,
            "redshift": REDSHIFT, "lambda_km": ACTION_LENGTH_KM, "source_f0_hz": SOURCE_THRESHOLD_HZ,
            "massive_rest_energy_ev": 4.135667696e-15 * SOURCE_THRESHOLD_HZ / 2,
            "external_eos_gaussian_width": EOS_SIGMA, "external_eos_measured_center": EOS_CENTRAL_MEASUREMENT,
        },
        "track1": {
            "separation_and_mismatch": scores, "PN_power_attribution": decomposition,
            "external_eos_measured_center_control": actual_center,
        },
        "track2": {"fisher": precision, "ratio_alternatives": alternatives},
        "track3_EFT_checks": [portal_spectrum(n, mixing) for n in (2, 3, 4) for mixing in (-0.1, 0.0, 0.1)],
        "numerical_and_mode_checks": checked,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
