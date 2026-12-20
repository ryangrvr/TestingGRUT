"""Energy-conserving record relocation at two gravitational lapses."""

import json
from itertools import product
from math import log, pi, sqrt

import numpy as np
from scipy.linalg import expm


BASIS = tuple(product(range(2), range(2), range(3)))
INDEX = {state: i for i, state in enumerate(BASIS)}
INITIAL_BATTERY_LEVEL = 1
BETA_KILLING = 1.0
MATCHED_KILLING_GAP = log(3)


def entropy(state):
    values = np.linalg.eigvalsh(state)
    values = values[values > 1e-15]
    return float(-values @ np.log(values))


def marginals(state):
    by_register = state.reshape(2, 2, 3, 2, 2, 3)
    memory = np.einsum("ijkljk->il", by_register)
    bath = np.einsum("ijkimk->jm", by_register)
    battery = np.einsum("ijkijn->kn", by_register)
    memory_bath = np.einsum("ijklmk->ijlm", by_register).reshape(4, 4)
    return memory, bath, battery, memory_bath


def hamiltonians(killing_gap, coupling):
    free = np.diag([killing_gap * (bath + battery) for _, bath, battery in BASIS])
    interaction = np.zeros_like(free)
    for i, (memory, bath, battery) in enumerate(BASIS):
        new_level = battery + bath - memory
        if memory != bath and 0 <= new_level < 3:
            interaction[i, INDEX[bath, memory, new_level]] = coupling
    return free, interaction


def readout(lapse, killing_gap=MATCHED_KILLING_GAP, time=pi / 2, coupling=1.0):
    if not 0 < lapse <= 1 or killing_gap <= 0:
        raise ValueError("Use a positive lapse up to one and a positive gap.")
    beta_local = BETA_KILLING * lapse
    local_gap = killing_gap / lapse
    reference_log_probabilities = np.array([0.0, -BETA_KILLING * killing_gap])
    reference_log_probabilities -= np.logaddexp(*reference_log_probabilities)
    bath_weights = np.exp(reference_log_probabilities)
    p = bath_weights[1]
    free, interaction = hamiltonians(killing_gap, coupling)
    unitary = expm(-1j * time * (free + interaction))
    conditional = []
    for bit in (0, 1):
        input_weights = np.array([
            bath_weights[b] if m == bit and w == INITIAL_BATTERY_LEVEL else 0.0 for m, b, w in BASIS
        ])
        conditional.append((unitary * input_weights) @ unitary.conj().T)

    state = (conditional[0] + conditional[1]) / 2
    memory, bath, battery, memory_bath = marginals(state)
    bath_population = bath.diagonal().real
    weight_population = battery.diagonal().real
    heat = killing_gap * (bath_population[1] - p)
    battery_energy_lost = killing_gap * (INITIAL_BATTERY_LEVEL - weight_population @ np.arange(3))
    initial_bath_entropy = entropy(np.diag(bath_weights))
    entropy_erased = log(2) - entropy(memory)
    memory_bath_information = entropy(memory) + entropy(bath) - entropy(memory_bath)
    battery_entropy_gain = entropy(battery)
    battery_information = entropy(memory_bath) + entropy(battery) - entropy(state)
    relative_entropy = float(-entropy(bath) - bath_population @ reference_log_probabilities)
    ledger = (entropy_erased + memory_bath_information + relative_entropy
              - battery_entropy_gain + battery_information)
    local_distances = [
        float(np.sum(np.abs(np.linalg.eigvalsh(first - second))) / 2)
        for first, second in zip(marginals(conditional[0])[:2], marginals(conditional[1])[:2], strict=True)
    ]
    joint_distance = float(np.sum(np.abs(np.linalg.eigvalsh(conditional[0] - conditional[1]))) / 2)
    bath_excited_given_one = marginals(conditional[1])[1][1, 1].real
    posterior = float(bath_excited_given_one / (2 * bath_population[1])) if bath_population[1] > 0 else None
    return {
        "lapse": lapse, "killing_gap": killing_gap, "local_gap": local_gap,
        "killing_time": time, "local_proper_time": time * lapse, "local_temperature": 1 / beta_local,
        "initial_bath_excited_probability": float(p), "final_bath_excited_probability": float(bath_population[1]),
        "final_memory_excited_probability": float(memory[1, 1].real), "battery_probabilities": weight_population.tolist(),
        "heat_killing": float(heat), "heat_local": float(heat / lapse),
        "battery_killing_energy_lost": float(battery_energy_lost),
        "normalized_heat": float(BETA_KILLING * heat), "normalized_local_heat": float(beta_local * heat / lapse),
        "memory_entropy_erased": entropy_erased, "memory_bath_mutual_information": memory_bath_information,
        "bath_relative_entropy": relative_entropy, "battery_entropy_gain": battery_entropy_gain,
        "battery_memory_bath_mutual_information": battery_information,
        "full_entropy_ledger": ledger, "global_entropy_change": entropy(state) - log(2) - initial_bath_entropy,
        "energy_commutator_norm": float(np.linalg.norm(free @ interaction - interaction @ free)),
        "memory_and_bath_record_distances": local_distances, "global_record_distance": joint_distance,
        "probability_history_one_conditioned_on_bath_excitation": posterior,
    }


def replay():
    # Static laboratories at r/r_s=2 and 8 in a common Schwarzschild exterior.
    labs = {"inner": sqrt(1 - 1 / 2), "outer": sqrt(1 - 1 / 8)}
    return {
        "beta_killing": BETA_KILLING,
        "stationary_matched_gap": {
            site: {label: readout(lapse, time=time) for label, time in (
                ("initial", 0.0), ("half_transfer", pi / 4), ("full_transfer", pi / 2)
            )}
            for site, lapse in labs.items()
        },
        "same_proper_gap_control": {
            site: readout(lapse, killing_gap=lapse * MATCHED_KILLING_GAP)
            for site, lapse in labs.items()
        },
        "interaction_cut_control": readout(labs["inner"], coupling=0.0),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, sort_keys=True, allow_nan=False))
