"""Certify a continuous R2 actuation window on the six archived finite hosts."""

import argparse
from fractions import Fraction
import json
from math import factorial
from pathlib import Path
import sys

import numpy as np


def certify():
    baseline = Path(__file__).resolve().parent.parent / "grut_distributed_readiness_20261203"
    sys.path.insert(0, str(baseline))
    from distributed import Controls, blank, reachable, registered_hosts, valid_sector

    first, last = 2070, 2570
    scale = 10**15
    order = 8
    settings = Controls(coupled_work=True, carry_output=True)
    minimum = Fraction(1)
    rows = {}
    for name, host in registered_hosts().items():
        if host.n < 4:
            continue
        sector = reachable(host, blank(host), controls=settings)
        assert all(valid_sector(host, state) for state in sector.states)
        assert (sector.h - sector.h.T).nnz == 0
        assert np.all(np.abs(sector.h.data) == 1)
        h = sector.h.astype(np.int64)
        acted = np.array([state.acted for state in sector.states], dtype=bool)
        cross = h[acted][:, ~acted].tocsr()
        assert np.max(np.diff(cross.indptr)) == 1
        assert np.max(np.diff(cross.tocsc().indptr)) == 1

        dimension = len(sector.states)
        row_bound = int(np.max(np.asarray(abs(h).sum(axis=1))))
        theta = Fraction(host.n * row_bound, 1000)
        assert theta <= Fraction(1, 2)
        tail = theta ** (order + 1) / factorial(order + 1)
        floor_per_term = Fraction(dimension + 1, scale)
        assert floor_per_term < 1
        per_step = 2 * tail + 2 * order * floor_per_term
        assert last * per_step < 1
        assert 2 * scale * row_bound * host.n < 2**63
        assert 2 * scale * (order + 1) < 2**63

        vector = np.zeros((dimension, 2), dtype=np.int64)
        vector[0, 0] = scale
        min_mass = None
        min_step = None
        for step in range(1, last + 1):
            term = vector
            polynomial = vector.copy()
            for k in range(1, order + 1):
                moved = h @ term
                term = np.column_stack((
                    (host.n * moved[:, 1]) // (1000 * k),
                    (-host.n * moved[:, 0]) // (1000 * k),
                ))
                polynomial += term
            vector = polynomial
            if step >= first:
                mass = sum(int(x)**2 for x in vector[acted].ravel())
                if min_mass is None or mass < min_mass:
                    min_mass, min_step = mass, step

        probability_error = 3 * last * per_step
        bound = Fraction(min_mass, scale**2) - probability_error - Fraction(host.n, 2000)
        assert bound > Fraction(1, 10)
        minimum = min(minimum, bound)
        rows[name] = {
            "vertices": host.n,
            "dimension": dimension,
            "max_absolute_row_sum": row_bound,
            "smallest_sample_t_over_N": min_step / 1000,
            "smallest_fixed_point_probability": min_mass / scale**2,
            "sample_probability_error_upper": str(probability_error),
            "continuous_probability_lower": str(bound),
            "continuous_probability_lower_rounded_down": (bound * 10**9).__floor__() / 10**9,
        }
    assert len(rows) == 6
    return {
        "interval_t_over_N": [first / 1000, last / 1000],
        "grid_step_t_over_N": 0.001,
        "taylor_order": order,
        "fixed_point_scale": scale,
        "hosts": rows,
        "joint_lower_bound_rounded_down": (minimum * 10**9).__floor__() / 10**9,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(certify(), indent=2, sort_keys=True) + "\n")
