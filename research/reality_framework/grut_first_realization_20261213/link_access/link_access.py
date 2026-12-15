"""Check the peer stationary drift and bounded qualifier banks on formed graphs."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "peer_renewal"))
sys.path.insert(0, str(HERE.parents[1] / "grut_formed_geometry_seam_20261210"))
from peer import REVERSE_SPACE, direction_of, finite_renewal, null_directions
from replay import boost, lorentz_product, radii, random_directions
from seam import grow


ERROR = 0.01
FROZEN_SIZES = (4096, 32768, 262144)
LIVE_SIZES = (4096, 32768)
BANKS = (512, 8192)
VISITS = (1, 4, 8, 16)
PAIR_COUNT = 2048
PAIR_STAGES = (64, 256, 1024, 4096)
PAIR_SEED = 7312049
GRAPH_SEED = 4126049


def conditional_state(left, right):
    relative = np.maximum(lorentz_product(left, right), 1)
    beta = np.sqrt(1 - relative**-2)
    gap = relative**-2 / (1 + beta)
    return relative, beta, gap


def required_ticks(gap, error=ERROR):
    """Exact worst-case certification of the joint angular output."""
    max_hold = error / (1 + math.sqrt(1 - error))
    return np.ceil(math.log(max_hold) / np.log1p(-gap**2 / 4)).astype(np.int64)


def bank_rapidity(bank, error=ERROR):
    max_hold = error / (1 + math.sqrt(1 - error))
    required_hazard = -math.expm1(math.log(max_hold) / bank)
    return math.atanh(1 - 2 * math.sqrt(required_hazard))


def stationary_own_directions(rng, frame, peer, beta, gap, witnesses):
    """Inverse angular CDF in the three-dimensional endpoint rest frame."""
    away = -boost(peer, frame * REVERSE_SPACE)[:, 1:]
    lengths = np.linalg.norm(away, axis=1)
    axes = np.zeros_like(away)
    axes[:, 0] = 1
    np.divide(away, lengths[:, None], out=axes, where=lengths[:, None] > 1e-12)
    base = random_directions(rng, len(frame))
    transverse = base - np.einsum("ij,ij->i", base, axes)[:, None] * axes
    transverse = direction_of(null_directions(transverse))
    uniform = rng.random(len(frame))
    z = 2 * uniform - 1
    tilted = beta > 1e-10
    b = witnesses - 2
    if b == -1:
        lo = np.log(gap[tilted])
        hi = np.log1p(beta[tilted])
        z[tilted] = np.expm1(lo + uniform[tilted] * (hi - lo)) / beta[tilted]
    elif b:
        power = b + 1
        lo = gap[tilted] ** power
        hi = (1 + beta[tilted]) ** power
        z[tilted] = np.expm1(np.log(lo + uniform[tilted] * (hi - lo)) / power) / beta[tilted]
    z = np.clip(z, -1, 1)
    return z[:, None] * axes + np.sqrt(1 - z**2)[:, None] * transverse


def pair_walk(witnesses):
    rng = np.random.default_rng(PAIR_SEED)
    chain = radii(1, PAIR_STAGES[-1])
    frames = np.column_stack([np.full(2 * PAIR_COUNT, 2.0), random_directions(rng, 2 * PAIR_COUNT)])
    frames /= chain[1]
    peers = np.arange(len(frames)) ^ 1
    checkpoints = []
    for stage in range(1, PAIR_STAGES[-1]):
        peer_frames = frames[peers]
        _, beta, gap = conditional_state(frames, peer_frames)
        directions = stationary_own_directions(rng, frames, peer_frames, beta, gap, witnesses)
        eta = math.log(chain[stage + 1] / chain[stage])
        rest = np.column_stack([
            np.full(len(frames), math.cosh(eta)), math.sinh(eta) * directions
        ])
        frames = boost(rest, frames)
        frames[:, 0] = np.sqrt(1 + np.sum(frames[:, 1:] ** 2, axis=1))
        if stage + 1 in PAIR_STAGES:
            gamma, _, _ = conditional_state(frames[::2], frames[1::2])
            relative = np.arccosh(gamma)
            checkpoints.append({
                "stage": stage + 1,
                "radius": float(chain[stage + 1]),
                "median_rapidity": float(np.median(relative)),
                "mean_rapidity": float(np.mean(relative)),
                "stage_times_mean_squared_rapidity": float((stage + 1) * np.mean(relative**2)),
            })
    first, last = checkpoints[-2:]
    slope = (last["mean_rapidity"] - first["mean_rapidity"]) / math.log(last["radius"] / first["radius"])
    return {
        "witnesses": witnesses, "pairs": PAIR_COUNT, "checkpoints": checkpoints,
        "late_mean_rapidity_slope_per_log_radius": slope,
    }


def opposite_retention():
    tau = radii(1, 16384)[1:]
    q = (1 + tau**4) ** -2
    rate = tau**4 / (1 + tau**4) ** 2
    ticks = np.ceil(2 / rate)
    return {
        "terms": len(tau),
        "sum_inverse_radius_fourth": float(np.sum(tau**-4)),
        "exact_rounded_clock_log_retention": float(np.sum(2 * ticks * np.log1p(-q))),
        "rounded_clock_pair_retention": float(np.exp(np.sum(2 * ticks * np.log1p(-q)))),
        "real_valued_budget_pair_retention": float(np.exp(np.sum(4 / rate * np.log1p(-q)))),
    }


def component_readout(n, left, right, admitted):
    left, right = left[admitted], right[admitted]
    graph = coo_matrix(
        (np.ones(len(left), dtype=np.uint8), (left, right)), shape=(n, n)
    ).tocsr()
    number, label = connected_components(graph, directed=False)
    sizes = np.bincount(label, minlength=number)
    return {
        "admitted_edges": int(len(left)),
        "components": int(number),
        "largest_component": int(sizes.max()),
        "isolated_sites": int(np.count_nonzero(sizes == 1)),
    }


def frozen_cut(mesh):
    domain = mesh.x[:, 0] < 0
    interface = domain[mesh.i] != domain[mesh.j]
    answers = []
    for separation, bank in ((1.3, 512), (1.3, 2048), (0.0, 512)):
        frame = np.zeros((mesh.n, 4))
        frame[:, 0] = math.cosh(separation / 2)
        frame[:, 1] = np.where(domain, 1, -1) * math.sinh(separation / 2)
        _, _, gap = conditional_state(frame[mesh.i], frame[mesh.j])
        admitted = required_ticks(gap) <= bank
        answers.append({
            "cross_interface_rapidity": separation,
            "ticks_per_endpoint": bank,
            "interface_edges": int(interface.sum()),
            "admitted_interface_edges": int(np.sum(interface & admitted)),
            **component_readout(mesh.n, mesh.i, mesh.j, admitted),
        })
    assert answers[0]["admitted_interface_edges"] == 0
    assert answers[1]["largest_component"] == answers[2]["largest_component"] == mesh.n
    return answers


def reserve_release(mesh):
    """Compare the same installed stock with and without readable local receipts."""
    domain = mesh.x[:, 0] < 0
    interface = domain[mesh.i] != domain[mesh.j]
    local_receipts = np.zeros(mesh.n, dtype=bool)
    local_receipts[mesh.i[~interface]] = True
    local_receipts[mesh.j[~interface]] = True
    reciprocal = local_receipts[mesh.i] & local_receipts[mesh.j]
    local_ticks = int(required_ticks(1))
    gap = 1 - math.tanh(1.3)
    interface_ticks = int(required_ticks(gap))
    assert local_ticks <= 512 < interface_ticks <= 2048
    crosses = interface & reciprocal
    return {
        "installed_ticks_per_endpoint_per_edge": 2048,
        "open_ticks_before_receipts": 512,
        "sealed_ticks_before_receipts": 1536,
        "local_ticks_per_completed_receipt": local_ticks,
        "crossing_ticks_per_completed_receipt": interface_ticks,
        "sites_with_preceding_local_receipt": int(np.count_nonzero(local_receipts)),
        "carrier_slots_for_local_receipts": int(4 * local_ticks * np.count_nonzero(~interface)),
        "carrier_slots_for_crossing_receipts_if_used": int(4 * interface_ticks * np.count_nonzero(crosses)),
        "sealed_or_unreadable": component_readout(mesh.n, mesh.i, mesh.j, ~interface),
        "ready_after_reciprocal_receipts": component_readout(mesh.n, mesh.i, mesh.j, ~interface | crosses),
    }


def edge_batches(mesh):
    """Arrange disjoint edge attempts without using a metric or a frame."""
    masks = [0] * mesh.n
    groups = []
    for edge, (i, j) in enumerate(zip(mesh.i, mesh.j)):
        free_bits = ~(masks[i] | masks[j])
        first_free = free_bits & -free_bits
        color = first_free.bit_length() - 1
        if color == len(groups):
            groups.append([])
        groups[color].append(edge)
        masks[i] |= first_free
        masks[j] |= first_free
    batches = [np.asarray(group) for group in groups]
    for batch in batches:
        assert len(np.unique(np.r_[mesh.i[batch], mesh.j[batch]])) == 2 * len(batch)
    return batches


def qualifier_update(rng, frames, labels, ticks, copied):
    """Run two independent peer clocks and return their selected null rays."""
    peers = frames[::-1].reshape(-1, 4)
    frames = frames.reshape(-1, 4)
    relative, beta, _ = conditional_state(frames, peers)
    frame_relative = boost(frames, peers * REVERSE_SPACE)
    velocity = frame_relative[:, 1:] / frame_relative[:, :1]
    local_labels = direction_of(boost(null_directions(labels), peers * REVERSE_SPACE))
    throttle = np.ones(len(frames))
    if copied:
        throttle = np.divide(
            0.5 * np.arccosh(relative), relative**2 * beta,
            out=np.full(len(frames), 0.5), where=beta > 1e-8,
        )
    selected, refreshed = finite_renewal(
        rng, local_labels, velocity, np.tile(ticks, 2).astype(float), 1 if copied else 2, throttle,
    )
    result = labels.copy()
    result[refreshed] = direction_of(boost(null_directions(selected[refreshed]), peers[refreshed]))
    return result


def graph_walk(mesh, batches, bank, copied):
    rng = np.random.default_rng(GRAPH_SEED + mesh.n)
    labels = random_directions(rng, mesh.n)
    records = np.column_stack([np.full(mesh.n, 2.0), labels])
    rank = np.ones(mesh.n, dtype=np.int64)
    chain = radii(1, 1 + len(batches) * VISITS[-1])
    remaining = np.full(len(mesh.i), bank, dtype=np.int64)
    results = []
    total_paid = 0

    for visit in range(1, VISITS[-1] + 1):
        completed = 0
        over_original = 0
        over_balance = 0
        for edge in batches:
            frames = records / chain[rank, None]
            i, j = mesh.i[edge], mesh.j[edge]
            _, _, gap = conditional_state(frames[i], frames[j])
            ticks = required_ticks(gap)
            ready = ticks <= remaining[edge]
            over_original += int(np.count_nonzero(ticks > bank))
            over_balance += int(np.count_nonzero(~ready & (ticks <= bank)))
            if not np.any(ready):
                continue
            i, j = i[ready], j[ready]
            vertices = np.r_[i, j]
            ticks = ticks[ready]
            paired = np.stack([frames[i], frames[j]])
            selected = qualifier_update(rng, paired, labels[vertices], ticks, copied)
            rays = null_directions(selected)
            cost = lorentz_product(frames[vertices], rays)
            assert np.all(cost > 0)
            records[vertices] += rays / cost[:, None]
            labels[vertices] = selected
            rank[vertices] += 1
            remaining[edge[ready]] -= ticks
            total_paid += int(4 * ticks.sum())
            completed += len(i)
        assert completed + over_original + over_balance == len(mesh.i)

        if visit in VISITS:
            frames = records / chain[rank, None]
            error = np.max(np.abs(lorentz_product(frames, frames) - 1))
            assert error < 1e-9
            assert np.all(remaining >= 0)
            assert 4 * (bank * len(mesh.i) - remaining.sum()) == total_paid
            relative, _, gap = conditional_state(frames[mesh.i], frames[mesh.j])
            readable = required_ticks(gap) <= remaining
            results.append({
                "visit": visit,
                "completed_attempts": completed,
                "deferred_over_original_bank": over_original,
                "deferred_over_remaining_bank": over_balance,
                "total_carrier_slots_allocated_to_ticks": total_paid,
                "remaining_tick_balance_per_edge_mean": float(np.mean(remaining)),
                "all_edge_median_rapidity": float(np.median(np.arccosh(relative))),
                "never_updated_sites": int(np.count_nonzero(rank == 1)),
                "site_mean_peer_updates": float(np.mean(rank - 1)),
                "normalization_error": float(error),
                **component_readout(mesh.n, mesh.i, mesh.j, readable),
            })

    return {
        "arm": "copied" if copied else "two_probe",
        "carrier_slots_installed": int(4 * bank * len(mesh.i)),
        "initial_ticks_per_endpoint_per_edge": bank,
        "checkpoints": results,
    }


def run():
    data = {
        "joint_angular_error_target": ERROR,
        "bank_limits": {bank: bank_rapidity(bank) for bank in (512, 2048, 8192)},
        "opposite_ray_retention": opposite_retention(),
        "stationary_pairs": [pair_walk(witnesses) for witnesses in (1, 2, 3, 4)],
        "graphs": [],
    }
    for n in FROZEN_SIZES:
        mesh = grow(n)
        row = {
            "growth": mesh.growth, "frozen_cut": frozen_cut(mesh),
            "closed_reserve_release": reserve_release(mesh),
        }
        if n in LIVE_SIZES:
            batches = edge_batches(mesh)
            row["matchings_per_visit"] = len(batches)
            row["live"] = [
                graph_walk(mesh, batches, bank, copied)
                for bank in BANKS for copied in (False, True)
            ]
        data["graphs"].append(row)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
