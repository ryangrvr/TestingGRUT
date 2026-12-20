"""Physical-link response of the pinned GRUT-RAI capacity Hamiltonian."""

import argparse
import hashlib
import json
from itertools import combinations
from pathlib import Path
import runpy

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import eigh, eigh_tridiagonal


RAI_REVISION = "e07acb805f8b953eca0ac3ceb3f28d4f99e22113"
RAI_SOURCE_BLOB = "ac093cbf297194ed4681ef98618361a46a410006"
HERE = Path(__file__).resolve().parent
ARCHIVED_LINK_AMPLITUDES = (0.08, 0.04, 0.02, 0.01)
REFERENCE_BETA = 0.02
HBAR_C_EV_M = 1.973269804e-7
H_EV_S = 4.135667696e-15


def four_vertex_control():
    """The ten basis states of the published C_i=1 control."""
    edges = tuple(combinations(range(4), 2))
    matchings = tuple((a, b) for a, b in combinations(edges, 2) if not set(a) & set(b))
    configurations = [(), *((edge,) for edge in edges), *matchings]
    state_index = {config: i for i, config in enumerate(configurations)}
    vacancy_count = np.array([4 - 2 * len(config) for config in configurations], dtype=float)
    flip = np.zeros((len(configurations), len(configurations)))
    for i, config in enumerate(configurations):
        for j in range(len(config)):
            removed = state_index[config[:j] + config[j + 1:]]
            flip[removed, i] = flip[i, removed] = 1
    incident = np.array(
        [[(0, target) in config for target in (1, 2, 3)] for config in configurations], dtype=float
    )
    full_matching = np.zeros_like(incident)
    full_matching[-3:] = np.eye(3)
    assert_allclose(incident[-3:], full_matching[-3:], atol=0, rtol=0)
    return vacancy_count, flip, incident, full_matching


def common_sector(nodes, link_amplitude, vacancy_cost=1.0):
    """Jacobi matrix on normalized, permutation-invariant matching classes.

    The basis is ordered by missing bonds r = 0, ..., nodes/2.
    """
    if nodes < 2 or nodes % 2 or vacancy_cost <= 0 or link_amplitude <= 0:
        raise ValueError("Use an even vertex count and positive cost and link amplitude.")
    r = np.arange(nodes // 2 + 1, dtype=float)
    coupling = -link_amplitude * np.sqrt((nodes / 2 - r[:-1]) * (r[1:] * (2 * r[1:] - 1)))
    return 2 * vacancy_cost * r, coupling


def fixed_vertex_sector(nodes, link_amplitude, vacancy_cost):
    """Matchings averaged over permutations fixing the addressed vertex."""
    half = nodes // 2
    classes = [(k, bound) for k in range(half + 1) for bound in (False, True)
               if (k > 0 or not bound) and (k < half or bound)]
    positions = {group: index for index, group in enumerate(classes)}
    hamiltonian = np.diag(np.array([vacancy_cost * (nodes - 2 * k) for k, _ in classes], dtype=float))
    for i, (k, bound) in enumerate(classes):
        free = nodes - 2 * k
        if k == half:
            continue
        if bound:
            j = positions[k + 1, True]
            hamiltonian[i, j] = hamiltonian[j, i] = -link_amplitude * np.sqrt(k * free * (free - 1) / 2)
        else:
            j = positions[k + 1, True]
            hamiltonian[i, j] = hamiltonian[j, i] = -link_amplitude * np.sqrt(free - 1)
            if free >= 4:
                j = positions[k + 1, False]
                hamiltonian[i, j] = hamiltonian[j, i] = -link_amplitude * np.sqrt((k + 1) * (free - 1) * (free - 2) / 2)
    return hamiltonian


def common_gap(nodes, link_amplitude, vacancy_cost=1.0):
    diag, hop = common_sector(nodes, link_amplitude, vacancy_cost)
    energies, modes = eigh_tridiagonal(diag, hop, select="i", select_range=(0, 1))
    beta = link_amplitude * np.sqrt(nodes) / vacancy_cost
    lower_gap = vacancy_cost * (2 - 3 * beta) if beta < 1 else None
    defect_upper = beta / (2 * (1 - beta)) if beta < 1 else None
    gap = float(energies[1] - energies[0])
    fixed = eigh(fixed_vertex_sector(nodes, link_amplitude, vacancy_cost), subset_by_index=(0, 1), eigvals_only=True)
    fixed_gap = float(fixed[1] - fixed[0])
    weight = float(np.sum(modes[1:, 0] ** 2))
    assert_allclose(fixed[0], energies[0], atol=1e-12 * vacancy_cost, rtol=0)
    assert fixed_gap <= gap + 1e-12 * vacancy_cost
    if defect_upper is not None:
        assert fixed_gap >= lower_gap - 1e-12 * vacancy_cost
        assert weight <= defect_upper + 1e-14
    return {
        "vertices": nodes,
        "common_sector_dimension": len(diag),
        "beta": float(beta),
        "common_gap": gap,
        "fixed_vertex_common_gap": fixed_gap,
        "rigorous_common_gap_lower_bound": float(lower_gap) if lower_gap is not None else None,
        "probability_of_at_least_one_missing_bond": weight,
        "rigorous_defect_probability_upper_bound": float(defect_upper) if defect_upper is not None else None,
    }


def residue_matrix(transitions, weights):
    return (transitions * weights) @ transitions.T


def response(gaps, transitions, soft):
    """Connected Euclidean response of three equally calibrated record sources."""
    singlet = np.ones(3) / np.sqrt(3)
    p_common = np.outer(singlet, singlet)
    p_relative = np.eye(3) - p_common
    soft_matrix = residue_matrix(transitions[:, soft], np.ones(np.count_nonzero(soft)))
    weight_relative = np.sum((p_relative @ transitions) ** 2, axis=0) / 2
    weight_common = (singlet @ transitions) ** 2
    w = np.trace(soft_matrix) / 2
    assert w > 0
    assert_allclose(soft_matrix, w * p_relative, rtol=3e-7, atol=2e-14)
    assert_allclose(weight_common[soft], 0, atol=2e-14, rtol=0)
    roundoff = float(np.sum(weight_common[soft]))
    # A symmetry-forbidden pole is exactly absent. Removing its numerical
    # leakage before the inverse-cube moment avoids amplifying roundoff.
    weight_common[soft] = 0
    # C = 2 sum_n gap_n W_n/(gap_n^2 + nu^2). Its inverse has a
    # regular Taylor expansion on each massive channel at fixed finite size.
    c0 = 2 * np.array([np.sum(weight_common / gaps), np.sum(weight_relative / gaps)])
    minus_c_prime = 2 * np.array([np.sum(weight_common / gaps**3), np.sum(weight_relative / gaps**3)])
    inverse_slope = minus_c_prime / c0**2
    common, relative = inverse_slope
    f_sum = residue_matrix(transitions, 2 * gaps)
    return {
        "relative_soft_residue_eigenvalue": float(w),
        "soft_residue_rank": int(np.linalg.matrix_rank(soft_matrix, tol=w * 1e-7)),
        "soft_cross_to_diagonal": float(soft_matrix[0, 1] / soft_matrix[0, 0]),
        "common_soft_weight_before_symmetry_projection": roundoff,
        "common_soft_spectral_weight": 0.0,
        "common_total_spectral_weight": float(np.sum(weight_common)),
        "static_connected_response_common_and_relative": c0.tolist(),
        "inverse_response_slope_common_and_relative": inverse_slope.tolist(),
        "inverse_response_slope_cross_to_diagonal": float((common - relative) / (common + 2 * relative)),
        "high_frequency_first_moment": f_sum.tolist(),
        "relative_soft_first_moment_cross": float(-2 * np.sum(gaps[soft] * weight_relative[soft]) / 3),
    }


def four_vertex_response(link_amplitude, vacancy_cost=1.0):
    vacancy, flips, incident, matching = four_vertex_control()
    hamiltonian = np.diag(vacancy_cost * vacancy) - link_amplitude * flips
    energy, states = np.linalg.eigh(hamiltonian)
    gaps = energy[1:] - energy[0]
    soft = np.arange(len(gaps)) < 2
    common_diag, common_hop = common_sector(4, link_amplitude, vacancy_cost)
    common_energies, _ = eigh_tridiagonal(common_diag, common_hop)
    # Two copies of the same relative 2 x 2 block and three single-edge
    # states odd under exchange with their complementary edge.
    relative_energies = vacancy_cost + np.array([-1, 1]) * np.hypot(vacancy_cost, np.sqrt(2) * link_amplitude)
    analytic_spectrum = np.sort(np.r_[common_energies, np.tile(relative_energies, 2), [2 * vacancy_cost] * 3])
    assert_allclose(analytic_spectrum, energy, atol=3e-14 * vacancy_cost, rtol=0)
    assert_allclose(gaps[0], gaps[1], atol=3e-14 * vacancy_cost, rtol=0)
    results = {}
    for name, probes in (("incident_links", incident), ("saturated_matching_records", matching)):
        transitions = (probes.T * states[:, 0]) @ states[:, 1:]
        results[name] = response(gaps, transitions, soft)
    # Verify the microscopic first-moment cancellation directly as an
    # operator identity, without subtraction across almost degenerate poles.
    change = incident[:, None, :] - incident[None, :, :]
    for i, j in combinations(range(3), 2):
        assert np.count_nonzero(flips * change[:, :, i] * change[:, :, j]) == 0
    f_sum = np.array(results["incident_links"]["high_frequency_first_moment"])
    assert_allclose(f_sum, np.diag(np.diag(f_sum)), atol=2e-14 * vacancy_cost, rtol=0)
    return {
        "link_amplitude_over_vacancy_cost": link_amplitude / vacancy_cost,
        "relative_gap": float(np.mean(gaps[soft])),
        "relative_gap_over_vacancy_cost_times_amplitude_ratio_to_fourth": float(
            np.mean(gaps[soft]) / (vacancy_cost * (link_amplitude / vacancy_cost) ** 4)
        ),
        "first_common_gap": float(common_energies[1] - common_energies[0]),
        **results,
    }


def scale_check(capacity):
    """Give the frozen portal its best case under the literal unit identification."""
    mass = H_EV_S * 5
    cutoff_ceiling = HBAR_C_EV_M / 500
    ratio = capacity["relative_gap"] / capacity["first_common_gap"]
    assigned_hard_energy = mass / ratio
    return {
        "fixed_mass_rest_energy_ev": mass,
        "illustrative_cutoff_ceiling_ev": cutoff_ceiling,
        "required_mass_to_cutoff_ratio_if_hard_pole_is_cutoff": mass / cutoff_ceiling,
        "capacity_soft_to_first_common_ratio": ratio,
        "first_common_energy_ev_if_soft_gap_matches_mass": assigned_hard_energy,
        "first_common_inverse_energy_length_m_if_speed_is_c": HBAR_C_EV_M / assigned_hard_energy,
        "factor_above_cutoff_guideline_if_literal_identification": assigned_hard_energy / cutoff_ceiling,
    }


def check_archive(source_path, results):
    """Verify the original script blob, then compare its archived eigenvalue gaps."""
    source = source_path.read_bytes()
    digest = hashlib.sha1(f"blob {len(source)}\0".encode() + source).hexdigest()
    if digest != RAI_SOURCE_BLOB:
        raise ValueError("Expected the capacity source at the pinned RAI revision.")
    expected = json.loads(source_path.with_name("RESULTS.json").read_text())["microscopic_capacity"]
    reference = runpy.run_path(str(source_path))["microscopic_capacity_control"]()
    archived = [point["splitting"] for point in expected["spectrum"]]
    assert reference["dimension"] == expected["dimension"] == 10
    assert [point["kappa"] for point in reference["spectrum"]] == list(ARCHIVED_LINK_AMPLITUDES)
    assert_allclose([point["splitting"] for point in reference["spectrum"]], archived, atol=2e-14, rtol=0)
    assert_allclose([point["relative_gap"] for point in results], archived, atol=2e-14, rtol=0)


def replay(source=None):
    finite = [four_vertex_response(ratio) for ratio in ARCHIVED_LINK_AMPLITUDES]
    if source is not None:
        check_archive(source, finite)
    return {
        "source_revision": RAI_REVISION,
        "source_blob": RAI_SOURCE_BLOB,
        "four_vertices": finite,
        "controlled_common_sector_scaling": [
            common_gap(n, REFERENCE_BETA / np.sqrt(n)) for n in (4, 8, 16, 64, 256, 1024)
        ],
        "conditional_scale_identification": scale_check(finite[-1]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rai-capacity-source", type=Path, help="Original script with its pinned adjacent RESULTS.json")
    args = parser.parse_args()
    print(json.dumps(replay(args.rai_capacity_source), indent=2, sort_keys=True, allow_nan=False))
