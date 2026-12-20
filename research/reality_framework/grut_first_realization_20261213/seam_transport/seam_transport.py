"""Conserved carrier routing and transport around the grown interface."""

import argparse
from collections import deque
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "link_access"))
from link_access import component_readout, conditional_state, grow, required_ticks
from seam import availability, availability_prime, R_DEFECT, smooth_profile, THETA


SIZES = (4096, 32768, 262144)
BULK_BANKS = (32, 96)
CROSS_RAPIDITY = 1.3
PACKET_SIZE = 256
TEXTURE_ANGLE = math.pi / 6
BOND_TWIST = 0.125
MINKOWSKI = np.array([1.0, -1.0, -1.0, -1.0])
IDENTITY = np.eye(4)


def edge_cut(mesh):
    negative = mesh.x[:, 0] < 0
    crossing = negative[mesh.i] != negative[mesh.j]
    left, right = mesh.i[crossing], mesh.j[crossing]
    assert np.all(negative[left] & ~negative[right])
    assert len(np.unique(left)) == len(np.unique(right)) == len(left)
    on_face = np.zeros(mesh.n, dtype=bool)
    on_face[np.r_[left, right]] = True
    return negative, crossing, on_face, left, right


def neighbor_forest(mesh, domain, roots):
    """Record one predecessor per site by nearest completed root message."""
    neighbors = np.column_stack([mesh.outgoing, mesh.incoming])
    parent = np.full(mesh.n, -2, dtype=np.int64)
    depth = np.zeros(mesh.n, dtype=np.int64)
    parent[roots] = -1
    queue = deque(roots)
    order = []
    while queue:
        site = queue.popleft()
        order.append(site)
        for receiver in neighbors[site]:
            if receiver >= 0 and parent[receiver] == -2 and domain[receiver] == domain[site]:
                parent[receiver] = site
                depth[receiver] = depth[site] + 1
                queue.append(receiver)
    assert len(order) == mesh.n and np.all(parent >= -1)
    attached = np.flatnonzero(parent >= 0)
    children = attached[np.argsort(parent[attached], kind="stable")]
    offsets = np.r_[0, np.cumsum(np.bincount(parent[attached], minlength=mesh.n))]
    levels = []
    for value in range(int(depth.max()) + 1):
        levels.append(np.flatnonzero(depth == value))
    return parent, order, children, offsets, levels


def signed_balances(stock, demand, parent, order):
    balance = stock - demand
    for site in reversed(order):
        if parent[site] >= 0:
            balance[parent[site]] += balance[site]
    return balance


def request_stock(stock, demand, balance, forest, roots):
    """Ask children only for the export needed to fund planned imports and receipts."""
    parent, order, children, offsets, _ = forest
    transfer = np.minimum(balance, 0)
    transfer[roots] = 0
    for site in order:
        need = int(demand[site] + transfer[site] - stock[site])
        adjacent = children[offsets[site]:offsets[site + 1]]
        for child in adjacent:
            if balance[child] < 0:
                need -= balance[child]
        for child in adjacent:
            if need > 0 and balance[child] > 0:
                transfer[child] = min(need, balance[child])
                need -= transfer[child]
        assert need <= 0
    assert np.all(transfer[parent >= 0] <= balance[parent >= 0])
    return transfer


def execute_transfers(stock, transfer, forest):
    parent, _, _, _, levels = forest
    inventory = stock.copy()
    slots = 0
    for level in reversed(levels[1:]):
        chosen = level[transfer[level] > 0]
        debit = transfer[chosen]
        assert np.all(inventory[chosen] >= debit)
        inventory[chosen] -= debit
        np.add.at(inventory, parent[chosen], debit)
        if len(debit):
            slots += int(np.max((debit + PACKET_SIZE - 1) // PACKET_SIZE))
    for level in levels[1:]:
        chosen = level[transfer[level] < 0]
        credit = -transfer[chosen]
        np.add.at(inventory, parent[chosen], -credit)
        assert np.all(inventory[parent[chosen]] >= 0)
        inventory[chosen] += credit
        if len(credit):
            slots += int(np.max((credit + PACKET_SIZE - 1) // PACKET_SIZE))
    assert np.all(inventory >= 0) and stock.sum() == inventory.sum()
    return inventory, slots


def mobilize(mesh, cut):
    domain, crossing, on_face, left, right = cut
    roots = np.array([left.min(), right.min()])
    forest = neighbor_forest(mesh, domain, roots)
    parent, order, _, _, levels = forest
    local_quantity = int(required_ticks(1))
    crossing_quantity = int(required_ticks(1 - math.tanh(CROSS_RAPIDITY)))
    demand = on_face.astype(np.int64) * crossing_quantity
    bulk_link = ~crossing & ~on_face[mesh.i] & ~on_face[mesh.j]
    local_edge_count = int(np.count_nonzero(~crossing))
    cut_access_interior = ~crossing & (on_face[mesh.i] != on_face[mesh.j])
    no_move = component_readout(mesh.n, mesh.i, mesh.j, ~crossing)
    cases = []
    for bank in BULK_BANKS:
        stock = np.zeros(mesh.n, dtype=np.int64)
        np.add.at(stock, mesh.i[bulk_link], bank - local_quantity)
        np.add.at(stock, mesh.j[bulk_link], bank - local_quantity)
        assert np.all(stock[on_face] == 0)
        total_stock = [int(stock[domain].sum()), int(stock[~domain].sum())]
        balance = signed_balances(stock, demand, parent, order)
        funded_limit = min(len(left), *(n // crossing_quantity for n in total_stock))
        paid_local = 2 * local_quantity * local_edge_count
        installed = paid_local + sum(total_stock)
        initial = {
            "off_interface_initial_ticks_per_endpoint_per_edge": bank,
            "installed_endpoint_tick_units": installed,
            "ticks_spent_on_local_receipts": paid_local,
            "released_ticks_by_domain": total_stock,
            "all_crossing_ticks_required_per_domain": int(len(left) * crossing_quantity),
            "untouched_interface_stock": int(stock[on_face].sum()),
            "conservation_ceiling_crossing_links": funded_limit,
            "with_transport_disabled": no_move,
        }
        if np.any(balance[roots] < 0):
            cases.append({**initial, "all_crossing_windows_funded": False})
            continue

        transfer = request_stock(stock, demand, balance, forest, roots)
        final, slots = execute_transfers(stock, transfer, forest)
        assert np.all(final >= demand)
        remaining = final - demand
        paid_crossing = int(demand.sum())
        assert int(remaining.sum()) + paid_crossing + paid_local == installed

        absolute = np.abs(transfer)
        active = ~crossing.copy()
        active[crossing] = (final[left] >= crossing_quantity) & (final[right] >= crossing_quantity)
        inbound = []
        for side in (True, False):
            count = int(np.count_nonzero(cut_access_interior & (domain[mesh.i] == side)))
            inbound.append(math.ceil(len(left) * crossing_quantity / (PACKET_SIZE * count)))
        cases.append({
            **initial,
            "all_crossing_windows_funded": True,
            "interface_tick_units_delivered": int(final[on_face].sum()),
            "ticks_spent_if_crossing_comparisons_are_run": paid_crossing,
            "remaining_tick_units_after_both_stages": int(remaining.sum()),
            "routed_stock_tick_hops": int(absolute.sum()),
            "routes_used": int(np.count_nonzero(absolute)),
            "maximum_tick_units_through_one_route": int(absolute.max()),
            "local_packet_actions": int(np.sum((absolute + PACKET_SIZE - 1) // PACKET_SIZE)),
            "staged_port_slots_bound": slots,
            "face_cut_slot_lower_bound_by_domain": inbound,
            "certified_after_routing": component_readout(mesh.n, mesh.i, mesh.j, active),
        })
    return {
        "packet_tick_units": PACKET_SIZE,
        "same_side_ticks_per_receipt_at_each_endpoint": local_quantity,
        "crossing_ticks_per_receipt_at_each_endpoint": crossing_quantity,
        "crossing_links": len(left),
        "same_side_links_with_no_stock_to_release": int(np.count_nonzero(~crossing & ~bulk_link)),
        "forest_max_depth": len(levels) - 1,
        "tree_control_messages_per_complete_pass": int(np.count_nonzero(parent >= 0)),
        "cases": cases,
    }


def crossing_plaquettes(mesh, left, right):
    groups = []
    for axis in (1, 2):
        other_left, other_right = mesh.outgoing[left, axis], mesh.outgoing[right, axis]
        valid = (other_left >= 0) & (other_right >= 0)
        keep = np.flatnonzero(valid)
        keep = keep[mesh.outgoing[other_left[keep], 0] == other_right[keep]]
        groups.append(np.column_stack([left[keep], right[keep], other_right[keep], other_left[keep]]))
    return groups


def lorentz_inverse(matrices):
    return MINKOWSKI[:, None] * np.swapaxes(matrices, -1, -2) * MINKOWSKI[None, :]


def plane_boost(source, target):
    """Move a unit clock by a proper boost, fixing the plane's orthogonal complement."""
    axis = source + target
    gamma = np.sum(source * MINKOWSKI * target, axis=-1)
    return (
        IDENTITY + 2 * target[..., :, None] * (MINKOWSKI * source)[..., None, :]
        - axis[..., :, None] * (MINKOWSKI * axis)[..., None, :] / (1 + gamma[..., None, None])
    )


def multiply_loop(steps):
    product = IDENTITY
    for step in steps:
        product = step @ product
    return product


def orientation_angle(loops_in_rest_frame):
    rotation = loops_in_rest_frame[:, 1:, 1:]
    sine = np.linalg.norm(np.stack([
        rotation[:, 2, 1] - rotation[:, 1, 2],
        rotation[:, 0, 2] - rotation[:, 2, 0],
        rotation[:, 1, 0] - rotation[:, 0, 1],
    ]), axis=0) / 2
    cosine = (np.trace(rotation, axis1=-2, axis2=-1) - 1) / 2
    return np.arctan2(sine, cosine)


def loop_readout(frames, loops, connection, center_edge=None):
    steps = []
    edge_errors = []
    root_frame = frames[loops[:, 0]]
    to_rest_chart = plane_boost(IDENTITY[0], root_frame)
    for leg in range(4):
        i, j = loops[:, leg], loops[:, (leg + 1) % 4]
        source, target = frames[i], frames[j]
        if connection == "frame_maps":
            forward = plane_boost(IDENTITY[0], target) @ lorentz_inverse(plane_boost(IDENTITY[0], source))
            reverse = plane_boost(IDENTITY[0], source) @ lorentz_inverse(plane_boost(IDENTITY[0], target))
        else:
            forward, reverse = plane_boost(source, target), plane_boost(target, source)
        if center_edge is not None:
            low, high = center_edge
            sign = ((i == low) & (j == high)).astype(int) - ((i == high) & (j == low))
            chosen = sign != 0
            angle = sign[chosen] * BOND_TWIST
            turn = np.broadcast_to(IDENTITY, (len(angle), 4, 4)).copy()
            turn[:, 2, 2] = turn[:, 3, 3] = np.cos(angle)
            turn[:, 2, 3] = -np.sin(angle)
            turn[:, 3, 2] = np.sin(angle)
            forward[chosen] = turn @ forward[chosen]
            reverse[chosen] = reverse[chosen] @ lorentz_inverse(turn)
            assert np.allclose(
                (turn @ source[chosen, :, None])[..., 0], source[chosen], atol=1e-12, rtol=0,
            )
            assert np.allclose(
                (turn @ target[chosen, :, None])[..., 0], target[chosen], atol=1e-12, rtol=0,
            )

        edge_errors.append([
            np.max(np.abs((forward @ source[..., None])[..., 0] - target)),
            np.max(np.abs(lorentz_inverse(forward) @ forward - IDENTITY)),
            np.max(np.abs(reverse @ forward - IDENTITY)),
        ])
        steps.append(forward)
    product = multiply_loop(steps)
    in_rest = lorentz_inverse(to_rest_chart) @ product @ to_rest_chart
    angles = orientation_angle(in_rest)
    reverse_product = multiply_loop([lorentz_inverse(step) for step in reversed(steps)])
    backward_error = np.max(np.abs(reverse_product @ product - IDENTITY))
    axis_error = np.max(np.abs(in_rest[:, :, 0] - IDENTITY[0]))
    errors = np.max(np.asarray(edge_errors), axis=0)
    assert max(axis_error, backward_error, *errors) < 1e-11
    return angles, {
        "maximum_angle": float(angles.max()),
        "count_above_1e-10": int(np.count_nonzero(angles > 1e-10)),
        "max_clock_transport_error": float(errors[0]),
        "max_lorentz_error": float(errors[1]),
        "max_edge_inverse_error": float(errors[2]),
        "max_loop_inverse_error": float(backward_error),
        "max_loop_time_axis_error": float(axis_error),
    }


def optical_angle(points, order):
    """Integral of the induced optical connection on the central symmetry plane."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    total = 0.0
    for first, second in zip(points, np.roll(points, -1, axis=0)):
        dx = second - first
        x = first + (nodes[:, None] + 1) * dx / 2
        chi, grad_chi = smooth_profile(x)
        grad_phi = -availability_prime(chi)[:, None] * grad_chi / (2 * availability(chi)[:, None])
        total += float(weights @ (grad_phi[:, 1] * dx[0] - grad_phi[:, 0] * dx[1])) / 2
    return total


def loop_cases(mesh, cut):
    domain, crossing, _, left, right = cut
    groups = crossing_plaquettes(mesh, left, right)
    loops = np.concatenate(groups)
    center = np.flatnonzero(right == mesh.center)
    assert len(center) == 1
    central_edge = (left[center[0]], right[center[0]])
    collinear = np.zeros((mesh.n, 4))
    collinear[:, 0] = math.cosh(CROSS_RAPIDITY / 2)
    collinear[:, 1] = np.where(domain, -1, 1) * math.sinh(CROSS_RAPIDITY / 2)
    _, cold = loop_readout(collinear, loops, "plane")
    twisted_angles, twisted = loop_readout(collinear, loops, "plane", central_edge)

    texture = np.broadcast_to(IDENTITY[0], (mesh.n, 4)).copy()
    theta = TEXTURE_ANGLE / 2 * np.where(np.rint(mesh.x[:, 1] / mesh.h).astype(int) % 2 == 0, 1, -1)
    texture[~domain, 0] = math.cosh(CROSS_RAPIDITY)
    texture[~domain, 1] = math.sinh(CROSS_RAPIDITY) * np.cos(theta[~domain])
    texture[~domain, 2] = math.sinh(CROSS_RAPIDITY) * np.sin(theta[~domain])
    angles, textured = loop_readout(texture, loops, "plane")
    _, framed = loop_readout(texture, loops, "frame_maps")
    cosh_side = math.cosh(CROSS_RAPIDITY) ** 2 - math.sinh(CROSS_RAPIDITY) ** 2 * math.cos(TEXTURE_ANGLE)
    cos_base_angle = math.cosh(CROSS_RAPIDITY) * (cosh_side - 1) / (
        math.sinh(CROSS_RAPIDITY) * math.sqrt(cosh_side**2 - 1)
    )
    area = math.pi - TEXTURE_ANGLE - 2 * math.acos(cos_base_angle)
    expected = np.r_[np.full(len(groups[0]), area), np.zeros(len(groups[1]))]
    area_error = float(np.max(np.abs(angles - expected)))
    assert area_error < 1e-11
    has_twist = np.isin(loops, central_edge).sum(axis=1) == 2
    assert np.max(np.abs(twisted_angles - BOND_TWIST * has_twist)) < 1e-11

    _, _, collinear_gap = conditional_state(collinear[mesh.i], collinear[mesh.j])
    _, _, textured_gap = conditional_state(texture[mesh.i], texture[mesh.j])
    plain_deadline = required_ticks(collinear_gap)
    textured_deadline = required_ticks(textured_gap)
    assert np.array_equal(plain_deadline[crossing], textured_deadline[crossing])

    central = groups[0][(groups[0][:, 0] == central_edge[0]) & (groups[0][:, 1] == central_edge[1])]
    assert len(central) == 1
    points = mesh.x[central[0]]
    assert np.all(points[:, 2] == 0)
    theta16, theta32 = optical_angle(points, 16), optical_angle(points, 32)
    center_density = -2 * availability_prime(THETA) * THETA / (R_DEFECT**2 * availability(THETA))
    assert abs(theta32 - theta16) < 1e-11
    return {
        "crossing_plaquettes_by_transverse_directions_y_z": [len(group) for group in groups],
        "collinear_plane_boosts": cold,
        "collinear_with_central_transverse_twist": twisted,
        "noncollinear_plane_boosts": textured,
        "noncollinear_full_frame_maps": framed,
        "expected_velocity_triangle_area": area,
        "max_angle_error_from_velocity_triangle_area": area_error,
        "same_crossing_deadline_with_both_clock_patterns": int(textured_deadline[crossing][0]),
        "maximum_same_side_deadline_in_noncollinear_pattern": int(textured_deadline[~crossing].max()),
        "optical_center_plaquette": {
            "coordinate_spacing": mesh.h,
            "angle": theta32,
            "quadrature_difference": abs(theta32 - theta16),
            "angle_per_coordinate_area": theta32 / mesh.h**2,
            "center_limit_angle_per_coordinate_area": center_density,
        },
    }


def run():
    previous = json.loads((HERE.parent / "link_access" / "results.json").read_text())
    archived = {case["growth"]["n"]: case["growth"] for case in previous["graphs"]}
    results = []
    for size in SIZES:
        mesh = grow(size)
        assert mesh.growth == archived[size]
        cut = edge_cut(mesh)
        results.append({
            "growth": mesh.growth,
            "mobilization": mobilize(mesh, cut),
            "loops": loop_cases(mesh, cut),
        })
    return {"grown_supports": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
