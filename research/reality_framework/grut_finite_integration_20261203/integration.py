"""Exact reachable-sector replay of the finite integration specification."""

import argparse
import json
from collections import defaultdict
from itertools import product
from math import asin, comb, sqrt
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.linalg import eigh


SITES = 4
ROUNDS = 2
G = 1 / 16
T_STAR = np.pi / (2 * G)
WINDOW = np.array([0.90, 0.95, 1., 1.05, 1.10])
TOLERANCE = 1e-10
MIN_SUCCESS = .99
MAX_RESERVE = 2
BLANK = -1
IDLE_HOPS = 5


class Site(NamedTuple):
    data: int
    battery: int
    reserve: int
    fault: tuple[int, int]
    audit: tuple[int, int]
    waste: tuple[int, int]


class Device(NamedTuple):
    sites: tuple[Site, ...]
    pointer: int = BLANK


class Gate(NamedTuple):
    kind: str
    site: int
    round: int = 0


GATES = tuple(Gate(kind, site, round_index)
              for round_index, kind, site in product(range(ROUNDS), ("fault", "repair", "recharge"),
                                                     range(SITES)))
GATES += (Gate("readout", 0),)
FINISH = len(GATES)
GATES += (Gate("idle", 0),) * IDLE_HOPS
HOPS = len(GATES)
WEIGHTS = tuple(G * sqrt((index + 1) * (HOPS - index)) for index in range(HOPS))


def replace_item(items, index, value):
    return items[:index] + (value,) + items[index + 1:]


def with_site(device, index, site):
    return device._replace(sites=replace_item(device.sites, index, site))


def repair_site(site, round_index, left, right):
    if left != right:
        return site
    initial = (1 - left, 1, 0, 0)
    restored = (left, 0, 1, 1)
    present = (site.data, site.battery, site.audit[round_index], site.waste[round_index])
    if present == initial:
        result = restored
    elif present == restored:
        result = initial
    else:
        return site
    data, battery, audit, waste = result
    return site._replace(data=data, battery=battery,
                         audit=replace_item(site.audit, round_index, audit),
                         waste=replace_item(site.waste, round_index, waste))


def recharge_site(site, round_index):
    if not site.audit[round_index]:
        return site
    if site.battery == 0 and site.reserve > 0:
        return site._replace(battery=1, reserve=site.reserve - 1)
    if site.battery == 1 and site.reserve < MAX_RESERVE:
        return site._replace(battery=0, reserve=site.reserve + 1)
    return site


def apply(device, gate, cut=None):
    if gate.kind in ("idle", cut):
        return device
    index, round_index = gate.site, gate.round
    site = device.sites[index]
    if gate.kind == "readout":
        if device.pointer == BLANK:
            return device._replace(pointer=site.data)
        if device.pointer == site.data:
            return device._replace(pointer=BLANK)
        return device
    if gate.kind == "fault":
        site = site._replace(data=site.data ^ site.fault[round_index])
    elif gate.kind == "repair":
        left = device.sites[(index - 1) % SITES].data
        right = device.sites[(index + 1) % SITES].data
        site = repair_site(site, round_index, left, right)
    elif gate.kind == "recharge":
        site = recharge_site(site, round_index)
    return with_site(device, index, site)


def energy(store):
    return store.battery + store.reserve + sum(store.waste)


def initial_state(faults, label, empty_reserve=None):
    return Device(tuple(Site(label, 1, 0 if i == empty_reserve else MAX_RESERVE,
                             tuple(int(fault == i) for fault in faults), (0, 0), (0, 0))
                        for i in range(SITES)))


def expected_final(faults, label):
    start = initial_state(faults, label)
    return Device(tuple(s._replace(reserve=MAX_RESERVE - sum(s.fault), audit=s.fault, waste=s.fault)
                        for s in start.sites), label)


def local_involution_checks():
    """Exhaust the registers read by a gate, with spectators held fixed."""
    seed = initial_state((None, None), 0)
    site = seed.sites[0]
    counts = {}
    for gate in (Gate("fault", 0), Gate("readout", 0), Gate("repair", 0), Gate("recharge", 0)):
        configurations = []
        if gate.kind == "fault":
            for data, armed in product((0, 1), repeat=2):
                configurations.append(with_site(seed, 0, site._replace(data=data, fault=(armed, 0))))
        elif gate.kind == "readout":
            for data, pointer in product((0, 1), (BLANK, 0, 1)):
                configurations.append(with_site(seed._replace(pointer=pointer), 0, site._replace(data=data)))
        elif gate.kind == "repair":
            for d, f, a, w, left, right in product((0, 1), repeat=6):
                candidate = with_site(seed, 0, site._replace(data=d, battery=f, audit=(a, 0), waste=(w, 0)))
                candidate = with_site(candidate, 3, seed.sites[3]._replace(data=left))
                configurations.append(with_site(candidate, 1, seed.sites[1]._replace(data=right)))
        elif gate.kind == "recharge":
            for f, r, a in product((0, 1), range(MAX_RESERVE + 1), (0, 1)):
                configurations.append(with_site(seed, 0, site._replace(battery=f, reserve=r, audit=(a, 0))))
        for initial in configurations:
            final = apply(initial, gate)
            assert apply(final, gate) == initial
            assert [energy(s) for s in final.sites] == [energy(s) for s in initial.sites]
        counts[gate.kind] = len(configurations)
    cell_sites = (0, *(gate.site for gate in GATES))
    assert all((right - left) % SITES in (0, 1, SITES - 1)
               for left, right in zip(cell_sites[:-1], cell_sites[1:], strict=True))
    return counts


def sector(initial, weights, cut=None):
    """Enumerate all reachable clock and register configurations using both directions."""
    states = [(0, initial)]
    indices = {states[0]: 0}
    entries = {}
    for column, (clock, device) in enumerate(states):
        entries[column, column] = sum(map(energy, device.sites))
        arrows = []
        if clock > 0:
            arrows.append((clock - 1, clock - 1))
        if clock < HOPS:
            arrows.append((clock + 1, clock))
        for arrival, link in arrows:
            target = (arrival, apply(device, GATES[link], cut))
            if target not in indices:
                indices[target] = len(states)
                states.append(target)
            entries[indices[target], column] = weights[link]
    matrix = np.zeros((len(states), len(states)))
    for (row, column), value in entries.items():
        matrix[row, column] = value
    assert np.array_equal(matrix, matrix.T)
    assert len(states) == HOPS + 1
    assert [clock for clock, _ in states] == list(range(HOPS + 1))
    assert len(set(matrix.diagonal())) == 1
    return tuple(device for _, device in states), matrix


def propagated(matrix, times):
    values, vectors = eigh(matrix)
    return (np.exp(-1j * times[:, None] * values) * vectors[0]) @ vectors.T


def binomial_row(t):
    p = float(np.sin(G * t) ** 2)
    return [comb(HOPS, k) * p ** k * (1 - p) ** (HOPS - k) for k in range(HOPS + 1)]


def majority(device, label):
    return sum(s.data == label for s in device.sites) > SITES // 2


def measurements(device, expected, label):
    correct_data = all(s.data == label for s in device.sites)
    audit = tuple(s.audit for s in device.sites) == tuple(s.audit for s in expected.sites)
    waste = tuple(s.waste for s in device.sites) == tuple(s.waste for s in expected.sites)
    reserve = tuple(s.reserve for s in device.sites) == tuple(s.reserve for s in expected.sites)
    charged = all(s.battery for s in device.sites)
    return (majority(device, label), device.pointer == label,
            correct_data and audit and waste, charged and reserve and waste)


def bell_memory_after_tracing_pointer(paths, amplitudes):
    """Trace the clock, pointer and resource stores, then test the memory/reference Bell state."""
    projected = defaultdict(complex)
    for label, states in enumerate(paths):
        for step, device in enumerate(states):
            if all(s.data == label for s in device.sites):
                environment = device._replace(sites=tuple(s._replace(data=0) for s in device.sites))
                projected[step, environment] += amplitudes[label][step] / 2
    return float(sum(abs(coefficient) ** 2 for coefficient in projected.values()))


def payment_trace(paths, faults):
    device_path = paths[0]
    paid = []
    for round_index, site in enumerate(faults):
        if site is None:
            continue
        repair = 1 + GATES.index(Gate("repair", site, round_index))
        refill = 1 + GATES.index(Gate("recharge", site, round_index))
        before, after = (device_path[step].sites[site] for step in (repair - 1, repair))
        assert before.battery == 1 and after.battery == 0
        assert before.reserve == after.reserve
        assert before.waste[round_index] == 0 and after.waste[round_index] == 1
        assert before.audit[round_index] == 0 and after.audit[round_index] == 1
        before, after = (device_path[step].sites[site] for step in (refill - 1, refill))
        assert before.battery == 0 and after.battery == 1
        assert after.reserve == before.reserve - 1 and after.waste == before.waste
        paid.append({"round": round_index + 1, "site": site, "repair_cell": repair, "refill_cell": refill})
    return paid


def evaluate(faults, weights=WEIGHTS, cut=None, empty_reserve=None):
    times = WINDOW * T_STAR
    paths, propagators, masks = [], [], []
    for label in (0, 1):
        initial = initial_state(faults, label, empty_reserve)
        devices, matrix = sector(initial, weights, cut)
        paths.append(devices)
        propagators.append(propagated(matrix, times))
        target = expected_final(faults, label)
        masks.append(np.array([measurements(state, target, label) for state in devices]))
    name_columns = ("memory_majority", "correct_written_pointer", "repair_and_audit", "recharged_ledger")
    samples = []
    for index, ratio in enumerate(WINDOW):
        probabilities = np.abs(np.array([states[index] for states in propagators])) ** 2
        assert np.max(abs(probabilities.sum(axis=1) - 1)) < TOLERANCE
        joint = [mask.all(axis=1) for mask in masks]
        magnitudes = np.array([states[index] * joint[label] for label, states in enumerate(propagators)])
        marginals = np.mean([p @ mask for p, mask in zip(probabilities, masks, strict=True)], axis=0)
        row = {name: float(value) for name, value in zip(name_columns, marginals, strict=True)}
        row.update({"t_over_t_star": float(ratio),
                    "joint_classical": float(np.mean(np.sum(probabilities * joint, axis=1))),
                    "joint_bell_and_pointer": float(np.sum(abs(magnitudes.mean(axis=0)) ** 2)),
                    "memory_bell_discarding_pointer": bell_memory_after_tracing_pointer(
                        paths, [states[index] for states in propagators])})
        if weights == WEIGHTS and cut is None and empty_reserve is None:
            analytic = np.array(binomial_row(times[index]))
            assert np.max(abs(probabilities - analytic)) < TOLERANCE
            assert abs(row["joint_bell_and_pointer"] - analytic[FINISH:].sum()) < TOLERANCE
            assert abs(row["joint_classical"] - analytic[FINISH:].sum()) < TOLERANCE
        samples.append(row)
    return paths, samples


def last_store(paths):
    return [{"data": s.data, "fuel": s.battery, "reserve": s.reserve,
             "audit": s.audit, "waste": s.waste} for s in paths[0][-1].sites]


def depletion_witness(payment):
    left, right = payment["repair_cell"], payment["refill_cell"]
    odds = (comb(HOPS - 1, left - 1) / comb(HOPS - 1, right - 1)) ** (1 / (right - left))
    p = odds / (1 + odds)
    time = asin(sqrt(p)) / G
    probability = sum(binomial_row(time)[left:right])
    return {"round": payment["round"], "t_over_t_star": time / T_STAR,
            "maximum_battery_depletion_probability_in_round": probability}


def run():
    checked_basis = local_involution_checks()
    assert (HOPS, FINISH) == (30, 25)
    exact_min = min(sum(binomial_row(times * T_STAR)[FINISH:]) for times in (WINDOW[0], WINDOW[-1]))
    assert exact_min >= MIN_SUCCESS
    records, cases = [], {}
    for faults in product((None, *range(SITES)), repeat=ROUNDS):
        paths, samples = evaluate(faults)
        assert all(majority(state, label) for label, path in enumerate(paths) for state in path)
        for label, path in enumerate(paths):
            target = expected_final(faults, label)
            assert all(state.pointer == BLANK for state in path[:FINISH])
            assert all(state == target for state in path[FINISH:])
        assert abs(samples[2]["memory_bell_discarding_pointer"] - .5) < TOLERANCE
        records.append({"fault_sites": faults, "payments": payment_trace(paths, faults), "samples": samples})
        cases[faults] = paths
    timing = [depletion_witness(record) for record in payment_trace(cases[(0, 0)], (0, 0))]
    controls = {}
    for cut in ("repair", "recharge", "readout"):
        paths, samples = evaluate((0, 0), cut=cut)
        assert max(r["joint_bell_and_pointer"] for r in samples) < TOLERANCE
        controls[cut] = {"samples": samples, "terminal_label_zero": last_store(paths)}
    paths, empty = evaluate((0, 0), empty_reserve=0)
    stalled = paths[0][-1].sites[0]
    assert (stalled.data, stalled.battery, stalled.audit, stalled.waste) == (1, 0, (1, 0), (1, 0))
    assert max(r["joint_bell_and_pointer"] for r in empty) < TOLERANCE
    controls["empty_reserve"] = {"samples": empty, "terminal_label_zero": last_store(paths)}
    _, uniform = evaluate((0, 1), weights=(1.,) * HOPS)
    controls["uniform_clock"] = {"samples": uniform,
                                  "min_joint_on_sample_grid": min(r["joint_bell_and_pointer"] for r in uniform)}
    return {"sites": SITES, "clock_cells": HOPS + 1, "first_complete_cell": FINISH, "g": G,
            "largest_clock_hop": max(WEIGHTS), "t_star": T_STAR,
            "gate_basis_checks": checked_basis, "common_window": [float(WINDOW[0]), float(WINDOW[-1])],
            "joint_threshold": MIN_SUCCESS, "certified_joint_minimum": exact_min,
            "two_fault_cases": sum(all(site is not None for site in row["fault_sites"]) for row in records),
            "total_cases": len(records), "nominal_bare_quanta": 12,
            "repeat_site_depletion_diagnostics": timing, "nominal": records, "controls": controls}


def main():
    arg_parser = argparse.ArgumentParser(description=__doc__)
    arg_parser.add_argument("--output", type=Path, required=True)
    args = arg_parser.parse_args()
    args.output.write_text(json.dumps(run(), sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
