"""Export parity witness circuits and check their four-qubit probabilities."""

import argparse
import json
from pathlib import Path

import numpy as np


PREPARE = [("h", 0), ("h", 1), ("cx", 0, 2), ("cx", 1, 2), ("cx", 2, 3), ("barrier",)]
RETURN = [("cx", 1, 2), ("cx", 0, 2), ("h", 0), ("h", 1)]
CIRCUITS = {
    "witness_full_reversal": PREPARE+[("cx", 2, 3)]+RETURN,
    "witness_retained_pointer": PREPARE+RETURN,
    "witness_eraser": PREPARE+RETURN+[("h", 3)],
}


def simulate(operations):
    state = np.zeros(16)
    state[0] = 1
    labels = np.arange(16)
    for gate, *ports in operations:
        if gate == "h":
            bit = 1 << ports[0]
            sign = np.where(labels & bit, -1, 1)
            state = (state[labels & ~bit]+sign*state[labels | bit])/np.sqrt(2.)
        if gate == "cx":
            control, target = [1 << port for port in ports]
            flip = np.where(labels & control, target, 0)
            state = state[labels ^ flip]
    return {f"{label:04b}": float(amp**2) for label, amp in enumerate(state) if abs(amp)>1e-13}


def qasm(operations):
    statements = ['OPENQASM 2.0;', 'include "qelib1.inc";', "qreg q[4];", "creg r[4];"]
    for gate, *ports in operations:
        arguments = ",".join(f"q[{port}]" for port in ports) if ports else "q"
        statements.append(f"{gate} {arguments};")
    statements.append("measure q -> r;")
    return "\n".join(statements)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-directory", type=Path, required=True)
    options = parser.parse_args()
    options.output_directory.mkdir(parents=True, exist_ok=True)
    result = {}
    for name, operations in CIRCUITS.items():
        counts = simulate(operations)
        plus = sum(value for bits, value in counts.items() if bits[1:]=="000")
        corrected = sum(value for bits, value in counts.items()
                        if bits[1]=="0" and bits[2]==bits[3]==bits[0])
        result[name] = {"exact_outcomes_q3_q2_q1_q0": counts, "raw_plus_and_witness_ready": plus}
        if name=="witness_eraser":
            result[name]["phase_corrected_all_trials"] = corrected
            assert abs(corrected-1)<1e-14
        assert abs(plus-(1. if name=="witness_full_reversal" else .5))<1e-14
        (options.output_directory/f"{name}.qasm").write_text(qasm(operations))
    (options.output_directory/"witness_circuit_results.json").write_text(
        json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
