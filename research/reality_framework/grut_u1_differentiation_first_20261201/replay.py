"""Deterministic formation, influence and readout controls from TEST_SPEC.md."""

import json
import platform
from itertools import combinations
from math import ceil, comb, factorial, lgamma, log, pi, sqrt

import numpy as np
import scipy
from numpy.testing import assert_allclose
from scipy.sparse import coo_matrix, csr_matrix, diags, eye, kron
from scipy.sparse.linalg import expm_multiply


TOLERANCE = 2e-10
FORMATION_TIME = 1.0
PROBE_TIME = pi / 2
FORMATION_SIZES = (4, 6, 8, 16, 64, 256, 1024)
FULL_SIZES = (4, 6, 8)
PROBE_ARMS = ("screened", "residual_all_pair", "contact_only")


def norm_squared(vector):
    return float(np.vdot(vector, vector).real)


def evolve(hamiltonian, vector, time):
    # Each Hamiltonian used here has zero trace.
    state = expm_multiply((-1j * time) * hamiltonian, vector, traceA=0)
    assert_allclose(norm_squared(state), 1, atol=TOLERANCE, rtol=0)
    return state


def grade_probabilities(size):
    rates = np.array([
        sqrt((grade + 1) * comb(size - 2 * grade, 2) / (size - 1))
        for grade in range(size // 2)
    ])
    reduced = diags([rates, rates], [-1, 1], format="csr")
    blank = np.eye(1, size // 2 + 1).ravel()
    return abs(evolve(reduced, blank, FORMATION_TIME)) ** 2


def formation_metrics(size, probabilities):
    paired = (2 / size) * np.arange(probabilities.size)
    mean = float(paired @ probabilities)
    return {
        "paired_fraction_mean": mean,
        "paired_fraction_stddev": float(sqrt((paired - mean) ** 2 @ probabilities)),
        "probability_paired_fraction_at_least_one_quarter": float(probabilities[ceil(size / 8):].sum()),
        "perfect_matching_probability": float(probabilities[-1]),
        "log_labelled_perfect_matchings_per_vertex": (
            lgamma(size + 1) - (size // 2) * log(2) - lgamma(size // 2 + 1)
        ) / size,
    }


def list_matchings(vertices):
    if not vertices:
        yield ()
        return
    first, *rest = vertices
    yield from list_matchings(rest)
    for place, partner in enumerate(rest):
        for other in list_matchings(rest[:place] + rest[place + 1:]):
            yield ((first, partner),) + other


def matching_hamiltonian(size, matchings):
    index = {matching: i for i, matching in enumerate(matchings)}
    rows, cols = [], []
    for i, matching in enumerate(matchings):
        for position in range(len(matching)):
            reduced = matching[:position] + matching[position + 1:]
            j = index[reduced]
            rows.extend((i, j))
            cols.extend((j, i))
    rate = 1 / sqrt(size - 1)
    values = np.full(len(rows), rate)
    return csr_matrix((values, (rows, cols)), shape=(len(index), len(index)))


def probe_hamiltonian(organization, matchings, size, arm):
    rows, cols, strengths = [], [], []
    for i, matching in enumerate(matchings):
        free = set(range(size)) - {vertex for pair in matching for vertex in pair}
        pairs = set(matching)
        if arm == "screened":
            weak_pairs = set(combinations(sorted(free), 2))
        elif arm == "residual_all_pair":
            weak_pairs = set(combinations(range(size), 2)) - pairs
        else:
            weak_pairs = set()
        for links, rate in ((pairs, 1.0), (weak_pairs, 1 / (size - 1))):
            for a, b in sorted(links):
                row, column = i * size + a, i * size + b
                rows.extend((row, column))
                cols.extend((column, row))
                strengths.extend((rate, rate))
    dimension = organization.shape[0] * size
    probe = coo_matrix((strengths, (rows, cols)), shape=(dimension, dimension)).tocsr()
    assert float(abs(probe).sum(axis=1).max()) <= 2 + TOLERANCE
    return kron(organization, eye(size), format="csr") + probe


def first_exterior_order(hamiltonian, matchings, size, final_order):
    tag = tuple((a, a + 1) for a in range(0, size, 2))
    source = np.zeros(hamiltonian.shape[0])
    source[size * matchings.index(tag)] = 1
    for order in range(1, final_order + 1):
        source = hamiltonian @ source
        coefficient = norm_squared(source.reshape(-1, size)[:, 2:]) / factorial(order)**2
        if order < final_order:
            assert coefficient == 0
    assert coefficient > 0
    return coefficient


def exterior_with_matching_records(state, vacuum, exterior_probability):
    # Trace out two source-pair probe modes while granting the receiver all
    # organization registers. The vacuum block is a rank-at-most-three update.
    columns = np.column_stack((state[:, 0], state[:, 1], vacuum))
    _, coordinates = np.linalg.qr(columns, mode="reduced")
    difference = (coordinates * np.array([1, 1, -1])) @ coordinates.conj().T
    norm = abs(np.linalg.eigvalsh(difference)).sum()
    return float((exterior_probability + norm) / 2)


def full_probe_replay(size, reduced_distribution):
    matchings = list(list_matchings(list(range(size))))
    organization = matching_hamiltonian(size, matchings)
    blank = np.eye(1, len(matchings)).ravel()
    formed = evolve(organization, blank, FORMATION_TIME)
    full_distribution = np.bincount(
        [len(matching) for matching in matchings],
        weights=abs(formed)**2,
        minlength=size // 2 + 1,
    )
    assert_allclose(full_distribution, reduced_distribution, atol=TOLERANCE, rtol=0)
    tags = np.array([(0, 1) in matching for matching in matchings])
    tag_probability = norm_squared(formed[tags])
    any_partner = (size - 1) * tag_probability
    mean = formation_metrics(size, reduced_distribution)["paired_fraction_mean"]
    assert_allclose(any_partner, mean, atol=TOLERANCE, rtol=0)
    tagged_state = np.where(tags, formed / sqrt(tag_probability), 0)
    vacuum = evolve(organization, tagged_state, PROBE_TIME)
    probe_seed = np.eye(1, size).ravel()
    initial = np.kron(tagged_state, probe_seed)

    # The only organization coupling out of the tag subspace is deletion.
    # Its destination map is an isometry, independent of exterior occupation.
    deletion = organization[~tags, :][:, tags]
    assert np.all(deletion.getnnz(axis=0) == 1)
    assert np.all(deletion.getnnz(axis=1) <= 1)
    assert_allclose(deletion.data, 1 / sqrt(size - 1), atol=TOLERANCE, rtol=0)
    cut_error = PROBE_TIME / sqrt(size - 1)

    readouts = {}
    for arm, order in zip(PROBE_ARMS, (3, 1, 4)):
        hamiltonian = probe_hamiltonian(organization, matchings, size, arm)
        result = evolve(hamiltonian, initial, PROBE_TIME).reshape(-1, size)
        outside = norm_squared(result[:, 2:])
        joint = exterior_with_matching_records(result, vacuum, outside)
        partner = norm_squared(result[:, 1])
        retained = norm_squared(result[tags, :])
        assert outside <= joint + TOLERANCE
        if arm == "screened":
            assert outside <= cut_error**2 + TOLERANCE
            assert 1 - partner <= cut_error**2 + TOLERANCE
            assert 1 - retained <= cut_error**2 + TOLERANCE
            assert joint <= 2 * cut_error + TOLERANCE
        leading = first_exterior_order(hamiltonian, matchings, size, order)
        if arm == "screened":
            assert_allclose(leading, (size - 2) / (9 * (size - 1)**4), atol=2e-13, rtol=0)
        readouts[arm] = {
            "partner_probability": partner,
            "original_tag_probability": retained,
            "exterior_probe_trace_distance": outside,
            "exterior_with_all_records_trace_distance": joint,
            "first_exterior_arrival_order_from_perfect_matching": order,
            "leading_exterior_probability_coefficient_from_perfect_matching": leading,
        }
    target = readouts["screened"]
    return {
        "matching_dimension": len(matchings),
        "one_probe_dimension": size * len(matchings),
        "tag_01_probability_before_insertion": tag_probability,
        "any_partner_probability_before_insertion": any_partner,
        "full_vs_grade_max_error": float(abs(full_distribution - reduced_distribution).max()),
        "screened_cut_exterior_probe_upper_bound": min(1.0, cut_error**2),
        "screened_cut_joint_receiver_upper_bound": min(1.0, 2 * cut_error),
        "screened_cut_partner_lower_bound": max(0.0, 1 - cut_error**2),
        "fixed_readout_criterion_satisfied": bool(
            target["partner_probability"] > target["exterior_probe_trace_distance"]
            and target["exterior_probe_trace_distance"]
            < readouts["residual_all_pair"]["exterior_probe_trace_distance"]
        ),
        "arms": readouts,
    }


def single_site(operator, site, size):
    return kron(kron(eye(2**site), operator), eye(2**(size - site - 1)), format="csr")


def hermitian_norm(matrix):
    return float(abs(np.linalg.eigvalsh(matrix.toarray())).max())


def memory_readout():
    size, ratio, strength, time = 8, 0.5, 0.25, pi
    x = csr_matrix([[0.0, 1.0], [1.0, 0.0]])
    y = csr_matrix([[0, -1j], [1j, 0]])
    z = diags([1.0, -1.0], format="csr")
    xs = [single_site(x, j, size) for j in range(size)]
    zs = [single_site(z, j, size) for j in range(size)]
    hx = -sum(a @ b for a, b in zip(zs, zs[1:])) - ratio * sum(xs)
    left = eye(2**size, format="csr")
    terms = []
    for j in range(size):
        terms.append(ratio**j * left @ zs[j])
        left = left @ xs[j]

    def normalization(width):
        return sqrt((1 - ratio**2) / (1 - ratio**(2 * width)))

    mode = normalization(size) * sum(terms)
    reference = 2 * normalization(size) * ratio**size
    assert_allclose(hermitian_norm(1j * (hx @ mode - mode @ hx)), reference, atol=TOLERANCE, rtol=0)

    pointer = eye(2, format="csr")
    hx_full = kron(hx, pointer, format="csr")
    observable = kron(eye(2**size), y, format="csr")
    occupied_mode = kron(mode, pointer, format="csr")
    up_down = []
    for label, index in ((1, 0), (-1, 2**size - 1)):
        basis = np.zeros(2**size)
        basis[index] = 1
        signed = (basis + label * (mode @ basis)) / 2
        up_down.append((label, np.kron(signed / np.linalg.norm(signed), np.array([1, 0]))))

    controls = {
        "spectator": (0 * hx_full, 0.0, None),
        "fixed_incompatible_end_term": (
            strength * kron(xs[0], pointer), 2 * strength * normalization(size), None
        ),
    }
    for width in (1, 4):
        truncated = normalization(width) * sum(terms[:width])
        overlap = normalization(size) / normalization(width)
        commutator = 2 * strength * sqrt(1 - overlap**2)
        reference_error = time * (reference / 2 + strength * sqrt(2 * (1 - overlap)))
        controls[f"reader_{width}"] = (
            strength * kron(truncated, x), commutator, max(0.0, 1 - 2 * reference_error)
        )
    report = {}
    for name, (interaction, commutator, contrast_bound) in controls.items():
        actual = hermitian_norm(1j * (interaction @ occupied_mode - occupied_mode @ interaction))
        assert_allclose(actual, commutator, atol=TOLERANCE, rtol=0)
        decay_bound = min(1.0, (time * (reference + commutator) / 2)**2)
        history, pointer_mean = [], []
        for label, initial in up_down:
            state = evolve(hx_full + interaction, initial, time)
            history.append(norm_squared((state - label * (occupied_mode @ state)) / 2))
            pointer_mean.append(float(np.vdot(state, observable @ state).real))
            assert history[-1] <= decay_bound + TOLERANCE
        contrast = abs(pointer_mean[0] - pointer_mean[1]) / 2
        if contrast_bound is not None:
            assert contrast + TOLERANCE >= contrast_bound
        report[name] = {
            "added_commutator_norm": actual,
            "wrong_history_probabilities": history,
            "wrong_history_probability_upper_bound": decay_bound,
            "pointer_Y_contrast": contrast,
            "pointer_Y_contrast_lower_bound": contrast_bound,
        }
    selected = report["reader_4"]
    return {
        "prepared_chain_blocks": size,
        "bare_memory_commutator_norm": reference,
        "time": time,
        "fixed_readout_criterion_satisfied": (
            selected["pointer_Y_contrast"] >= 0.80
            and max(selected["wrong_history_probabilities"]) <= 0.01
        ),
        "arms": report,
    }


def main():
    distributions = {size: grade_probabilities(size) for size in FORMATION_SIZES}
    result = {
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
        "formation_time": FORMATION_TIME,
        "probe_time": PROBE_TIME,
        "formation": {size: formation_metrics(size, p) for size, p in distributions.items()},
        "probes": {size: full_probe_replay(size, distributions[size]) for size in FULL_SIZES},
        "memory": memory_readout(),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
