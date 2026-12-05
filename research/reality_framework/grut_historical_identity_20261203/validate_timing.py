"""Check selected spectral samples by sparse propagation of the original generator."""

import argparse
import json
from math import ceil
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from r2_spectrum import Controls, blank, carrier_depth, reachable, registered_hosts


def compare_sample(sector, target, time):
    start = np.zeros(len(sector.states), dtype=complex)
    start[0] = 1.
    amplitudes = expm_multiply(-1j * sector.h * time, start, traceA=0.)
    assert abs(np.vdot(amplitudes, amplitudes).real - 1) < 1e-12
    return float(np.sum(abs(amplitudes[target]) ** 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).with_name("R2_SPECTRUM.json"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.data.read_text())
    ratios = data["shared_shifted_0p10_actuation_window_all_nominal_N_ge_4"]
    assert ratios == [2.07, 2.32, 2.57]
    errors = []
    samples = {}
    for name, host in registered_hosts().items():
        if host.n < 4:
            continue
        sector = reachable(host, blank(host), controls=Controls(coupled_work=True, carry_output=True))
        acted = np.array([state.acted for state in sector.states], dtype=bool)
        probabilities = [compare_sample(sector, acted, ratio * host.n) for ratio in ratios]
        original = data["shared_shifted_actuation_probabilities"][name]
        errors.extend(abs(x - y) for x, y in zip(probabilities, original, strict=True))
        assert min(probabilities) >= .10
        samples[name] = {"actuation": probabilities}
        if name in {"diamond", "ladder", "binary_host"}:
            cutoff = ceil((host.n - 1) / 10)
            receiver = np.array([carrier_depth(host, state) >= cutoff for state in sector.states], dtype=bool)
            peak = data["physical_outlet"][name]["results"]["delivered"]["sampled_maximum"]
            probability = compare_sample(sector, receiver, peak["t_over_N"] * host.n)
            errors.append(abs(probability - peak["probability"]))
            samples[name]["delivery_sample"] = {"t_over_N": peak["t_over_N"], "probability": probability}
    assert max(errors) < 1e-12
    result = {"sampled_t_over_N": ratios, "hosts": samples, "maximum_absolute_probability_difference": max(errors),
              "method": "Sparse matrix exponential on the frozen configuration graph."}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
