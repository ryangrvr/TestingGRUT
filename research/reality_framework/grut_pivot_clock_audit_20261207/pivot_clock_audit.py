"""Reproduce the clock-order audit of the degree-two GRUT-RAI switch law."""

import argparse
from hashlib import sha1
import importlib.util
from itertools import combinations
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.sparse.linalg import expm_multiply


RAI_BLOB = "ac093cbf297194ed4681ef98618361a46a410006"


def ring(node_count):
    return frozenset(tuple(sorted((site, (site + 1) % node_count))) for site in range(node_count))


def switches(host):
    for first, second in combinations(sorted(host), 2):
        a, b = first
        c, d = second
        if len({a, b, c, d}) != 4:
            continue
        for right, left in ((c, d), (d, c)):
            replacement = {tuple(sorted((a, right))), tuple(sorted((b, left)))}
            if replacement.isdisjoint(host):
                yield (host - {first, second}) | replacement, (a, b, c, d)


def host_matrices(node_count):
    hosts = [ring(node_count)]
    host_indices = {hosts[0]: 0}
    endpoints = []
    connectivity = []
    for source, host in enumerate(hosts):
        for target, vertices in switches(host):
            if target not in host_indices:
                host_indices[target] = len(hosts)
                hosts.append(target)
            target_index = host_indices[target]
            if source < target_index:
                connectivity.append((source, target_index))
                endpoints.append(vertices)
    return hosts, host_indices, np.array(connectivity), np.array(endpoints)


def weighted_graph_operator(lapse, host_count, connectivity, endpoints):
    left, right = connectivity.T
    weights = np.mean(lapse[endpoints], axis=1)
    return sparse.coo_matrix(
        (np.tile(weights, 4) * np.repeat([1, 1, -1, -1], len(weights)),
         (np.r_[left, right, left, right], np.r_[left, right, right, left])),
        shape=(host_count, host_count),
    ).tocsr()


def weighted_matter_operator(hosts, lapse):
    node_count = len(lapse)
    edges = np.asarray([sorted(host) for host in hosts])
    weights = np.mean(lapse[edges], axis=2).ravel()
    indexed = edges + node_count * np.arange(len(hosts))[:, None, None]
    left, right = indexed.reshape(-1, 2).T
    dimension = len(hosts) * node_count
    return sparse.coo_matrix(
        (np.tile(weights, 4) * np.repeat([1, 1, -1, -1], len(weights)),
         (np.r_[left, right, left, right], np.r_[left, right, right, left])),
        shape=(dimension, dimension),
    ).tocsr()


def weighted_clock(lapse, hosts, connectivity, endpoints):
    graph = weighted_graph_operator(lapse, len(hosts), connectivity, endpoints)
    return sparse.kron(graph, sparse.eye(len(lapse)), format="csr") + weighted_matter_operator(hosts, lapse)


def beta_particle(node_count, k, q=1, hopping=1.0, rest_energy=0.0):
    """Fourier projection, with a unit circle radius and an independent shift."""
    h = 2 * pi / node_count
    higher = k + q
    energy_difference = 4 * hopping * (sin(higher * h / 2)**2 - sin(k * h / 2)**2)
    clock_matrix_element = (
        rest_energy + 4 * hopping * cos(q * h / 2) * sin(higher * h / 2) * sin(k * h / 2)
    )
    shift_matrix_element_without_i = q * (k + higher) / 2
    return energy_difference * clock_matrix_element / shift_matrix_element_without_i


def band_comparison():
    rows = []
    q = 1
    mass = 32
    for node_count in (32, 64, 128, 256, 512):
        h = 2 * pi / node_count
        per_site = []
        for k in (2, 4):
            per_site.append({
                "incoming_angular_momentum": k,
                "beta_particle_unit_microscopic_rate": beta_particle(node_count, k, q),
                "beta_particle_fixed_continuum_kinetic": beta_particle(node_count, k, q, 1 / h**2),
                "beta_rest_energy_control_at_mass_32": beta_particle(
                    node_count, k, q, 1 / (2 * mass * h**2), rest_energy=mass
                ),
                # Centered-difference healthy scalar wave, compared with the
                # independently declared derivative of the clock profile.
                "beta_canonical_wave_control": (sin((k + q) * h) - sin(k * h)) / (q * h),
            })
        rates = [row["beta_particle_fixed_continuum_kinetic"] for row in per_site]
        rows.append({
            "sites": node_count,
            "modes": per_site,
            "beta_ratio_held_out_to_calibration": rates[1] / rates[0],
            "minimax_relative_error_of_one_beta": (rates[1] - rates[0]) / sum(rates),
        })
    return rows


def intrinsic_local_switches(hosts, connectivity, endpoints, node_count):
    """A reciprocal radius-three control using only each occupied graph."""
    adjacency = np.zeros((len(hosts), node_count, node_count), dtype=int)
    indexed_hosts = np.asarray([sorted(host) for host in hosts])
    left, right = indexed_hosts.transpose(2, 0, 1)
    adjacency[np.arange(len(hosts))[:, None], left, right] = 1
    adjacency += adjacency.transpose(0, 2, 1).copy()
    paths = adjacency + np.eye(node_count, dtype=int)
    close = paths @ paths @ paths > 0
    pairs = np.array(list(combinations(range(4), 2)))
    first = endpoints[:, pairs[:, 0]]
    second = endpoints[:, pairs[:, 1]]
    local = np.all(
        close[connectivity[:, 0, None], first, second]
        & close[connectivity[:, 1, None], first, second],
        axis=1,
    )
    return connectivity[local], endpoints[local]


def exact_live_graph_fixture(rai=None):
    n = 8
    hosts, indices, connectivity, endpoints = host_matrices(n)
    clock_n = np.eye(n)[1]
    clock_m = np.eye(n)[4] + np.eye(n)[5]
    h_n = weighted_clock(clock_n, hosts, connectivity, endpoints)
    h_m = weighted_clock(clock_m, hosts, connectivity, endpoints)

    initial = np.zeros(len(hosts) * n)
    initial[0] = 1
    target_graph = (hosts[0] - {(0, 1), (4, 5)}) | {(0, 4), (1, 5)}
    target = indices[target_graph] * n + 4
    commutator = h_n @ (h_m @ initial) - h_m @ (h_n @ initial)
    rest_n = h_n + sparse.diags(32 * np.tile(clock_n, len(hosts)))
    rest_m = h_m + sparse.diags(32 * np.tile(clock_m, len(hosts)))
    rest_commutator = rest_n @ (rest_m @ initial) - rest_m @ (rest_n @ initial)

    windows = []
    for dt in (0.001, 0.0005):
        state = initial.astype(complex)
        for generator, direction in ((h_n, 1), (h_m, 1), (h_n, -1), (h_m, -1)):
            state = expm_multiply(-1j * direction * dt * generator, state)
        windows.append({
            "pulse_duration": dt,
            "target_probability_over_duration_to_fourth": float(abs(state[target])**2 / dt**4),
        })

    # This projection keeps the original graph record after the two updates.
    position = 2 * pi * np.arange(n) / n
    momentum_one = np.exp(1j * position) / sqrt(n)
    momentum_two = np.exp(2j * position) / sqrt(n)
    capture = np.zeros_like(initial, dtype=complex)
    capture[:n] = momentum_one
    uniform = weighted_clock(np.ones(n), hosts, connectivity, endpoints)
    modulated = weighted_clock(np.exp(1j * position), hosts, connectivity, endpoints)
    clock_bracket = uniform @ (modulated @ capture) - modulated @ (uniform @ capture)
    ratio = np.vdot(momentum_two, clock_bracket[:n]) / 1.5

    local_rows, local_ends = intrinsic_local_switches(hosts, connectivity, endpoints, n)
    local_n = weighted_clock(clock_n, hosts, local_rows, local_ends)
    local_m = weighted_clock(clock_m, hosts, local_rows, local_ends)
    local_commutator = local_n @ (local_m @ initial) - local_m @ (local_n @ initial)
    local_uniform = weighted_clock(np.ones(n), hosts, local_rows, local_ends)
    local_modulated = weighted_clock(np.exp(1j * position), hosts, local_rows, local_ends)
    local_clock_bracket = local_uniform @ (local_modulated @ capture) - local_modulated @ (local_uniform @ capture)
    local_beta = np.vdot(momentum_two, local_clock_bracket[:n]).real / 1.5

    average_laplacian = np.zeros((n, n))
    for host in hosts:
        for a, b in host:
            average_laplacian[a, a] += 1
            average_laplacian[b, b] += 1
            average_laplacian[a, b] -= 1
            average_laplacian[b, a] -= 1
    average_laplacian /= len(hosts)
    average_target = 2 * n / (n - 1) * (np.eye(n) - np.ones((n, n)) / n)

    if rai is not None:
        source_bytes = rai.read_bytes()
        blob = sha1(f"blob {len(source_bytes)}\0".encode() + source_bytes).hexdigest()
        if blob != RAI_BLOB:
            raise ValueError("The GRUT-RAI source does not match the pinned Git blob")
        spec = importlib.util.spec_from_file_location("rai_capacity", rai)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        archived_hosts, archived_graph = module.rewiring_laplacian(hosts[0])
        if hosts != archived_hosts:
            raise ValueError("The archived host ordering differs")
        archived_particle = sparse.block_diag(
            [module.site_laplacian(host, n) for host in archived_hosts], format="csr"
        )
        difference = uniform - sparse.kron(archived_graph, sparse.eye(n), format="csr") - archived_particle
        difference.eliminate_zeros()
        if difference.nnz:
            raise ValueError("The uniform-lapse operator differs from the GRUT-RAI Hamiltonian")

    return {
        "sites": n,
        "graphs": len(hosts),
        "dimension": len(initial),
        "target_unscaled_commutator": float(commutator[target]),
        "target_unscaled_commutator_with_rest_energy": float(rest_commutator[target]),
        "target_fourth_order_probability_coefficient": float(abs(commutator[target])**2),
        "largest_absolute_target_bracket_at_site_four": float(np.max(np.abs(commutator[4::n]))),
        "order_loop_replay": windows,
        "frozen_beta_one_to_two": beta_particle(n, 1),
        "live_graph_conditioned_beta_one_to_two": float(ratio.real),
        "live_beta_imaginary_roundoff": float(ratio.imag),
        "intrinsic_radius_three_control": {
            "allowed_switches_from_ring": int(np.count_nonzero(local_rows[:, 0] == 0)),
            "site_four_residual": float(np.linalg.norm(local_commutator[4::n])),
            "graph_conditioned_beta_one_to_two": float(local_beta),
        },
        "uniform_graph_projection": {
            "matter_block_error_against_complete_graph": float(
                np.max(np.abs(average_laplacian - average_target))
            ),
            "nonuniform_matter_gap_at_unit_hopping": 2 * n / (n - 1),
        },
    }


def smoothstep(t):
    t = np.clip(t, 0, 1)
    return t**3 * (10 - 15 * t + 6 * t**2)


def smooth_lapses(x):
    n = x * smoothstep(32 * x - 1) * smoothstep(12 - 32 * x)
    m = smoothstep(32 * x - 16) * smoothstep(28 - 32 * x)
    return n, m


def smooth_remote_commutator(node_count, exchange_rate, hopping):
    """Only the selected one-switch targets are needed at arbitrary size."""
    x = np.arange(node_count) / node_count
    n, m = smooth_lapses(x)
    source_sites = np.flatnonzero((x > 1 / 8) & (x < 1 / 4))
    receivers = np.flatnonzero((x >= 5 / 8) & (x < 3 / 4))
    source = x[source_sites]
    packet = np.exp(-1 / (256 * (source - 1 / 8) * (1 / 4 - source)))
    packet /= np.linalg.norm(packet)

    # The selected new edges are (x,y) and (x+1,y+1); source weight is
    # nonzero only on the first clock's interval.
    n_x, n_u = n[source_sites], n[source_sites + 1]
    m_y, m_v = m[receivers], m[receivers + 1]
    clock_n_swap = (n_x + n_u)[:, None] / 4
    clock_m_swap = (m_y + m_v)[None, :] / 4
    clock_n_hop = n_x[:, None] / 2
    clock_m_hop = m_y[None, :] / 2
    amplitude = exchange_rate * hopping * (
        clock_m_swap * clock_n_hop - clock_n_swap * clock_m_hop
    ) * packet[:, None]
    measured = float(np.linalg.norm(amplitude))
    exact = exchange_rate * hopping * sqrt(len(receivers)) / (8 * node_count)
    return {
        "sites": node_count,
        "receiver_count": len(receivers),
        "exchange_rate": exchange_rate,
        "hopping": hopping,
        "remote_residual_lower_bound": measured,
        "closed_formula": exact,
        "max_graph_record_change_rate_bound": 2 * exchange_rate * (node_count - 1),
    }


def scaling_comparison():
    rows = []
    for node_count in (32, 128, 512, 2048):
        h = 2 * pi / node_count
        for power in (0, 1, 1.5, 2):
            rows.append({
                "exchange_rate_power": power,
                **smooth_remote_commutator(node_count, node_count**(-power), 1 / h**2),
            })
    return rows


def matched_matter_cones():
    """Time-of-flight and sign controls on the already matched Bianchi background."""
    results = []
    for coefficient in (8, 0, -8):
        strength = coefficient / 32

        def ray_speed(t):
            weight = strength / t**10
            return sqrt((1 - weight / 2) / (1 + weight)) / t

        def distance(t):
            return quad(ray_speed, 1, t, epsabs=1e-13, epsrel=1e-13)[0]

        arrival = brentq(lambda time: distance(time) - np.log(2), 1, 3, xtol=1e-13)
        results.append({
            "matter_operator_coefficient": coefficient,
            "transverse_speed_squared_at_emission": 1 / (1 + strength),
            "longitudinal_speed_squared_at_emission": (1 - strength / 2) / (1 + strength),
            "arrival_proper_time": arrival,
            "fractional_change_in_emission_to_arrival_interval": arrival - 2,
        })
    return results


def run(rai=None):
    return {
        "rai_reference_source_blob": RAI_BLOB,
        "exact_live_graph_fixture": exact_live_graph_fixture(rai),
        "same_graph_beta_calibration": band_comparison(),
        "separated_smooth_clock_scaling": scaling_comparison(),
        "matched_covariant_matter_cones": matched_matter_cones(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rai-source", type=Path, help="Compare the pinned GRUT-RAI source directly.")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = json.dumps(run(args.rai_source), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf-8")
    else:
        print(output, end="")
