"""Compare the locally coupled work rule and its finite physical outlet."""

import argparse
import json
from math import acos, acosh, ceil, exp, pi, prod, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.fft import dst
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import jv

from distributed import (
    Controls, Rates, SEATED, SEED, TIME_RATIOS, TOLERANCE, YIELD_TIMES,
    analyse, blank, local_records, path, reachable, registered_hosts,
    replace, valid_sector,
)


DELIVERY_TIMES = (1.25, 1.30, 1.35)


def path_coefficient(n):
    host = path(n)
    original = reachable(host, blank(host))
    frontier = {0: 1}
    counts = [0] * len(original.states)
    for i in range(3 * n):
        counts = [0] * len(original.states)
        for j, coefficient in frontier.items():
            for k in original.h.indices[original.h.indptr[j]:original.h.indptr[j + 1]]:
                if original.distance[k] == i + 1:
                    counts[k] += coefficient
        frontier = {j: count for j, count in enumerate(counts) if count}
    actual, = [count for state, count in zip(original.states, counts, strict=True) if state.acted]
    expected = prod(3 * k + 1 for k in range(n))
    assert actual == expected
    return {"N": n, "K": 3 * n, "shortest_orders": actual}


def carrier_depth(host, state):
    if state.carrier == -1:
        return -1
    parents, _, _, _ = local_records(host, state)
    distance = 0
    site = state.carrier
    while site != 0:
        site, = parents[site]
        distance += 1
    return distance


def direct_delivery(host, sector):
    depth = ceil((host.n - 1) / 10)
    receivers = np.array([carrier_depth(host, s) >= depth for s in sector.states], dtype=bool)
    first = int(sector.distance[receivers].min())
    vector = np.zeros(len(sector.states), dtype=complex)
    vector[0] = 1.
    matrix = -1j * sector.h
    rows = []
    for ratio in DELIVERY_TIMES:
        amplitude = expm_multiply(matrix * (host.n * ratio), vector, traceA=0.)
        assert abs(np.vdot(amplitude, amplitude).real - 1.) < TOLERANCE
        channel = amplitude[receivers]
        rows.append({"t_over_N": ratio, "unconditioned_delivery": float(np.vdot(channel, channel).real)})
    return {"first_delivery_order": first, "readout_depth": depth, "samples": rows}


def exact_host_run(host, use_carrier, rates=None):
    settings = Controls(coupled_work=True, carry_output=use_carrier)
    sector = reachable(host, blank(host), rates, settings)
    assert all(valid_sector(host, s) for s in sector.states)
    assert all(s.certified(i) == (mode == SEATED) for s in sector.states
               for i, mode in enumerate(s.site))
    if use_carrier:
        assert all(s.acted == (s.carrier >= 0) for s in sector.states)
    outcome = analyse(host, sector)
    assert outcome["first_order"]["acted"] == len(host.bonds) + host.n + 1
    assert not outcome["support"]["stale_ready"]
    early = [s["acted"] for s in outcome["samples"] if s["t_over_N"] in YIELD_TIMES]
    outcome["registered_minimum_actuation"] = min(early)
    outcome["finite_yield_gate"] = min(early) >= 0.1 if host.n >= 4 else None
    if use_carrier:
        outcome["carrier_delivery"] = direct_delivery(host, sector)
    return outcome, sector


def validate_path_block(n, sector):
    size = 3 * n
    assert len(sector.states) == size
    assert np.array_equal(sector.distance, np.arange(size))
    band = np.ones(size - 1)
    predicted = diags((band, band), (-1, 1), format="csr")
    assert (sector.h - predicted).nnz == 0
    assert all(s.carrier == max(-1, k - 2 * n) for k, s in enumerate(sector.states))
    for row in direct_delivery(path(n), sector)["samples"]:
        reduced = ideal_path_run(n, row["t_over_N"])
        assert abs(reduced["unconditioned_delivery"] - row["unconditioned_delivery"]) < TOLERANCE


def ideal_path_run(n, ratio):
    """Propagate using the exact sine eigenbasis, independent of sparse evolution."""
    size = 3 * n
    cutoff = 2 * n + ceil((n - 1) / 10)
    time = n * ratio
    k = np.arange(1, size + 1)
    momenta = pi * k / (size + 1)
    modes = sqrt(2 / (size + 1)) * np.sin(momenta)
    state = dst(modes * np.exp(-2j * time * np.cos(momenta)), type=1, norm="ortho")
    assert abs(np.vdot(state, state).real - 1.) < TOLERANCE
    delivery = float(np.vdot(state[cutoff:], state[cutoff:]).real)
    output = {"t_over_N": ratio, "unconditioned_delivery": delivery}
    q = np.arange(1, cutoff + 1)
    semi_infinite = 1 - float(np.sum((q * jv(q, 2 * time) / time)**2))
    far_end = size - 1
    if far_end > 2 * time:
        mu = acosh(far_end / (2 * time))
        bound = min(1., time * exp(-mu * far_end + 2 * time * sinh(mu)))
    else:
        bound = 1.
    assert abs(delivery - semi_infinite) <= bound + 4 * TOLERANCE
    threshold = 2.1 / (2 * ratio)
    limit = (2 / pi) * (acos(threshold) + threshold * sqrt(1. - threshold**2))
    return {**output, "half_line_delivery": semi_infinite, "endpoint_error_bound": bound,
            "large_N_limit": limit}


def carrier_controls():
    host = path(4)
    settings = Controls(coupled_work=True, carry_output=True)
    rates = Rates.uniform(host)
    cut = Rates(rates.join, rates.contact, rates.work, replace(rates.ack, 3, 0.))
    cases = {"parked": reachable(host, blank(host, (3,)), controls=settings),
             "cut_acknowledgment": reachable(host, blank(host), cut, settings)}
    for sector in cases.values():
        assert all(valid_sector(host, s) and s.carrier == -1 and not s.acted for s in sector.states)
    return {name: {"reachable_states": len(sector.states), "carrier_support": False}
            for name, sector in cases.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    hosts = registered_hosts()
    records = {}
    for name, host in hosts.items():
        latch, _ = exact_host_run(host, False)
        carrier, sector = exact_host_run(host, True)
        if name.startswith("path_"):
            validate_path_block(host.n, sector)
        records[name] = {"root_latch": latch, "physical_outlet": carrier}
        print(name, len(sector.states), f'{carrier["registered_minimum_actuation"]:.8g}', flush=True)
    diamond = hosts["diamond"]
    varied = Rates.varied(diamond, np.random.default_rng(SEED))
    perturbed, _ = exact_host_run(diamond, True, varied)

    long_paths = {n: [ideal_path_run(n, c) for c in DELIVERY_TIMES] for n in (128, 512, 2048)}
    passes = all(s["unconditioned_delivery"] >= 0.55 for series in long_paths.values() for s in series)
    data = {
        "separate_work_path_coefficients": [path_coefficient(n) for n in (2, 3, 4, 6, 8)],
        "finite_hosts": records, "large_path_delivery": long_paths,
        "ideal_path_delivery_gate": passes, "controls": carrier_controls(),
        "fixed_nonuniform_diamond": perturbed,
    }
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
