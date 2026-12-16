"""Stationary write-and-release on formed graphs with one escaping carrier."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.sparse import coo_matrix, diags
from scipy.special import j0, jv


SOURCE = Path(__file__).resolve().parents[1]
FRAMEWORK = SOURCE.parent
sys.path.insert(0, str(SOURCE / "live_closure"))
sys.path.insert(0, str(FRAMEWORK / "grut_formed_geometry_seam_20261210"))
from relational_unit import controlled_flip
from seam import grow


def local_encoder():
    unit = np.eye(8)
    for control, target in ((0, 1), (2, 1), (1, 0), (2, 0)):
        unit = controlled_flip(control, target) @ unit
    return unit


def chebyshev_record(matrix, root, degree, scale):
    initial = np.zeros(matrix.shape[0])
    initial[root] = 1.
    prev, current = initial, matrix @ initial / scale
    moments = [1., current[root]]
    for _ in range(2, degree + 1):
        next_ = (2 / scale) * (matrix @ current) - prev
        moments.append(next_[root])
        prev, current = current, next_
    return np.asarray(moments)


def returns(moments, scale, times):
    degree = np.arange(len(moments))
    weighted = moments * (-1j)**degree
    weighted[1:] *= 2
    return jv(degree[None, :], scale * times[:, None]) @ weighted


def exact_small_control():
    n = 13
    adjacency = diags([np.ones(n-1), np.ones(n-1)], [-1, 1], shape=(n, n)).toarray()
    encoder = local_encoder()
    decoration = block_diag(np.eye(8), *(encoder for _ in range(n-1)))
    local = .23 * np.kron(np.eye(4), np.array([[0., 1.], [1., 0.]]))
    total = decoration @ (np.kron(adjacency, np.eye(8)) + np.kron(np.eye(n), local)) @ decoration.T
    vals, basis = eigh(total)
    times = np.array([0., .4, 1.7, 4.6, 9.1])
    expected = 1 - abs(returns(chebyshev_record(adjacency, 0, 70, 2), 2, times))**2
    beginning = np.zeros(n*8)
    beginning[[4, 5]] = 1 / np.sqrt(2)
    states = np.array([basis @ (np.exp(-1j * vals * t) * (basis.T @ beginning)) for t in times])
    out = states.reshape(-1, n, 8)[:, 1:, :]
    # Success requires the carrier to have physically left the root.
    complete = np.sum(abs(out[:, :, [1, 2]])**2, axis=(1, 2))
    wrong = np.sum(abs(out)**2, axis=(1, 2)) - complete
    mismatch = np.max(abs(expected - complete))
    assert mismatch < 2e-13 and np.max(abs(wrong)) < 2e-13
    return {"finite_stationary_hamiltonian_dimension": n * 8,
            "maximum_closed_formation_probability_difference": float(mismatch),
            "maximum_off_root_wrong_label_probability": float(np.max(abs(wrong)))}


def formed_controls():
    times = np.linspace(0., 20., 1001)
    radial_rows = []
    universal = j0(2*times)**3
    for n in (4096, 32768, 262144):
        mesh = grow(n)
        adjacency = coo_matrix((np.ones(2*len(mesh.i)), (np.r_[mesh.i, mesh.j], np.r_[mesh.j, mesh.i])),
                               shape=(n, n)).tocsr()
        assert np.max(mesh.deg) == 6
        moment = chebyshev_record(adjacency, mesh.center, 220, 6)
        amplitude = returns(moment, 6, times)
        first_possible_difference = 2*mesh.radius + 2
        # Two bounded Chebyshev moments can differ by at most two.
        omitted = np.arange(first_possible_difference, 350)
        bound = 4*np.sum(abs(jv(omitted[None, :], 6*times[:, None])), axis=1)
        error = abs(amplitude - universal)
        assert np.max(error - bound) < 3e-13
        interval = (times >= 4.) & (times <= 7.)
        radial_rows.append({"formed_records": n, "complete_cubic_radius": int(mesh.radius),
                            "max_defect_from_infinite_amplitude_in_scored_window": float(np.max(error[interval])),
                            "largest_certified_amplitude_error_in_scored_window": float(np.max(bound[interval])),
                            "least_completed_joint_probability_in_scored_window": float(1 - np.max(abs(amplitude[interval])**2)),
                            "least_completed_joint_probability_in_late_finite_window_10_to_20":
                                float(1 - np.max(abs(amplitude[times >= 10.])**2)),
                            "sampled_return_probabilities_at_integer_times_0_to_20":
                                (abs(amplitude[::50])**2).tolist()})
    scored = times[(times >= 4.) & (times <= 7.)]
    one_direction = np.max(abs(j0(2*scored)))
    dimensions = [{"space_dimensions": d,
                   "least_completed_probability_from_4_through_7": float(1 - one_direction**(2*d))}
                  for d in (1, 2, 3, 4)]
    return radial_rows, dimensions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    graphs, dimensions = formed_controls()
    result = {"direct_closed_control": exact_small_control(), "formed_bulk_escapes": graphs,
              "equal_rule_infinite_lattices": dimensions, "blocked_single_root_completion_probability": 0.}
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
