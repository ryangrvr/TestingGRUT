"""Compare parallel request basins with a single collection tree per domain."""

import argparse
import json
from pathlib import Path

import numpy as np

from seam_transport import (
    HERE, PACKET_SIZE, edge_cut, execute_transfers, grow, neighbor_forest,
    request_stock, signed_balances,
)


def available_stock(mesh, crossing, face, reserved, paid):
    sources = ~crossing & ~face[mesh.i] & ~face[mesh.j]
    endpoints = np.r_[mesh.i[sources], mesh.j[sources]]
    return (reserved - paid) * np.bincount(endpoints, minlength=mesh.n)


def supply_distance_lower_bound(domain, stock, deficit, depth):
    total = 0
    for side in (domain, ~domain):
        missing = int(deficit[side].sum())
        histogram = np.bincount(depth[side], weights=stock[side]).astype(np.int64)
        for hops, available in enumerate(histogram):
            used = min(int(available), missing)
            missing -= used
            total += used * hops
        assert not missing
    return total


def basin_delivery(mesh, cut, bank, reference):
    domain, crossing, face, left, right = cut
    stock = available_stock(mesh, crossing, face, bank, reference["same_side_ticks_per_receipt_at_each_endpoint"])
    requirement = face.astype(np.int64) * reference["crossing_ticks_per_receipt_at_each_endpoint"]
    deficit = requirement.copy()
    installed_available = int(stock.sum())
    assert np.all(stock[face] == 0)
    waves = []
    lower_bound = None
    tick_hops = packet_actions = payload_slots = control_tree_edges = 0
    while np.any(deficit):
        roots = np.flatnonzero(deficit)
        if not np.any(domain[roots]):
            roots = np.r_[roots, left.min()]
        if np.all(domain[roots]):
            roots = np.r_[roots, right.min()]
        roots.sort()
        forest = neighbor_forest(mesh, domain, roots)
        parent, order, _, _, levels = forest
        if lower_bound is None:
            depth = np.empty(mesh.n, dtype=np.int64)
            for distance, level in enumerate(levels):
                depth[level] = distance
            lower_bound = supply_distance_lower_bound(domain, stock, deficit, depth)

        balance = signed_balances(stock, np.zeros(mesh.n, dtype=np.int64), parent, order)
        grant = np.minimum(deficit, balance)
        grant[parent >= 0] = 0
        balance[roots] -= grant[roots]
        transfer = request_stock(stock, grant, balance, forest, roots)
        delivered, slots = execute_transfers(stock, transfer, forest)
        assert np.all(transfer >= 0) and np.all(delivered >= grant)
        before = int(np.count_nonzero(deficit))
        stock = delivered - grant
        deficit -= grant
        assert np.count_nonzero(deficit) < before
        assert int(stock.sum()) + int((requirement - deficit).sum()) == installed_available
        assert np.all(stock[face] == 0)
        tick_hops += int(transfer.sum())
        packet_actions += int(((transfer + PACKET_SIZE - 1) // PACKET_SIZE).sum())
        payload_slots += slots
        control_tree_edges += mesh.n - len(roots)
        waves.append({
            "outstanding_interface_endpoints": int(np.count_nonzero(deficit)),
            "new_endpoint_tick_units": int(grant.sum()),
            "crossing_links_ready": int(np.count_nonzero((deficit[left] == 0) & (deficit[right] == 0))),
        })
    assert tick_hops >= lower_bound
    return {
        "initial_bulk_bank": bank,
        "minimum_tick_hop_lower_bound": lower_bound,
        "payload_tick_hops": tick_hops,
        "payload_packet_actions": packet_actions,
        "staged_payload_slots": payload_slots,
        "sum_of_tree_edges_over_request_waves": control_tree_edges,
        "waves": waves,
        "unused_released_tick_units": int(stock.sum()),
    }


def run():
    original = json.loads((HERE / "results.json").read_text())
    output = []
    for case in original["grown_supports"]:
        mesh = grow(case["growth"]["n"])
        assert mesh.growth == case["growth"]
        cut = edge_cut(mesh)
        reference = case["mobilization"]
        arms = [
            basin_delivery(mesh, cut, row["off_interface_initial_ticks_per_endpoint_per_edge"], reference)
            for row in reference["cases"] if row["all_crossing_windows_funded"]
        ]
        output.append({"records": mesh.n, "arms": arms})
    return {"grown_supports": output}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
