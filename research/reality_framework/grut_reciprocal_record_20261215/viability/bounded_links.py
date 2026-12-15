"""Exact integer Gauss sectors, bounded carrier routing, and a matter reference."""

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


PLAIN_EDGES = ((0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5))
BOUNDARIES = np.array([[1, 0, -1, 0, -1, 1, 0], [0, 1, 0, -1, 0, -1, 1]])
FRAMEWORK = Path(__file__).resolve().parents[2]
SEAM = FRAMEWORK / "grut_first_realization_20261213" / "seam_transport"


def raising_amplitude(electric, turn, spin, rotor):
    if rotor:
        return 1.0
    return np.sqrt(1.0 - electric * (electric + turn) / (spin * (spin + 1)))


def plaquette_spectrum(spin, coupling, rotor=False):
    """Two squares sharing a link, in their complete neutral Gauss sector."""
    incidence = np.zeros((6, len(PLAIN_EDGES)), dtype=int)
    for edge, (left, right) in enumerate(PLAIN_EDGES):
        incidence[left, edge] = -1
        incidence[right, edge] = 1
    assert np.count_nonzero(incidence @ BOUNDARIES.T) == 0
    labels = [p for p in itertools.product(range(-spin, spin + 1), repeat=2)
              if abs(p[0] - p[1]) <= spin]
    index = {p: i for i, p in enumerate(labels)}
    electric = np.asarray(labels) @ BOUNDARIES
    assert np.count_nonzero(electric @ incidence.T) == 0
    hamiltonian = np.diag(coupling * np.einsum("ij,ij->i", electric, electric) / 2)
    hamiltonian += np.eye(len(labels)) * 2 / coupling
    writes = 0
    for i, label in enumerate(labels):
        for face in range(2):
            target = list(label)
            target[face] += 1
            j = index.get(tuple(target))
            if j is None:
                continue
            amplitude = 1.
            for edge in np.flatnonzero(BOUNDARIES[face]):
                turn = BOUNDARIES[face, edge]
                amplitude *= raising_amplitude(electric[i, edge], turn, spin, rotor)
            assert np.array_equal(electric[j] - electric[i], BOUNDARIES[face])
            hamiltonian[i, j] -= amplitude / (2 * coupling)
            hamiltonian[j, i] -= amplitude / (2 * coupling)
            writes += 1
    levels = eigvalsh(hamiltonian, subset_by_index=(0, 2))
    assert levels[0] >= 0
    return {"spin_or_rotor_cutoff": spin, "bare_coupling_squared": coupling, "rotor": rotor,
            "neutral_states": len(labels), "integer_gauss_preserving_raises": writes,
            "gap": float(levels[1] - levels[0]), "second_gap": float(levels[2] - levels[0]),
            "ground_state_energy": float(levels[0])}


def check_local_carrier_routing():
    """Verify the component supply condition of the bounded occupation rule."""
    sys.path.insert(0, str(SEAM))
    from distributed_supply import available_stock
    from seam_transport import edge_cut, grow

    archive = json.loads((SEAM / "results.json").read_text())["grown_supports"]
    rows = []
    for count in (4096, 32768, 262144):
        mesh = grow(count)
        reference = next(row for row in archive if row["growth"]["n"] == count)["mobilization"]
        _, crossing, face, left, right = edge_cut(mesh)
        i, j = mesh.i[~crossing], mesh.j[~crossing]
        adjacency = coo_matrix((np.ones(len(i)), (i, j)), shape=(count, count)).tocsr()
        components, label = connected_components(adjacency, directed=False)
        paid = reference["same_side_ticks_per_receipt_at_each_endpoint"]
        requirement = reference["crossing_ticks_per_receipt_at_each_endpoint"] + 159
        face_count = np.bincount(label[face], minlength=components)
        demand = face_count * requirement
        for bank in (32, 96):
            stock = available_stock(mesh, crossing, face, bank, paid)
            component_stock = np.bincount(label, weights=stock, minlength=components).astype(int)
            capacity = 6 * (bank - paid)
            assert int(stock.max()) <= capacity
            assert np.count_nonzero(face) == len(left) + len(right)
            surplus = component_stock - demand
            rows.append({"records": count, "bank": bank, "connected_components": components,
                         "crossings": len(left), "total_endpoint_demand": int(demand.sum()),
                         "components_requiring_stock": int(np.count_nonzero(face_count)),
                         "min_surplus_over_components_with_demand": int(np.min(surplus[face_count > 0])),
                         "can_fund_all_endpoints_with_bounded_local_moves": bool(np.all(surplus >= 0)),
                         "mobile_tick_capacity_at_each_vertex": capacity,
                         "mobile_counter_bits": capacity.bit_length(),
                         "reserve_counter_bits_at_endpoint": requirement.bit_length()})
    return rows


def fermion_reference():
    identity = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    pauli = (x, y, z)
    alpha = tuple(np.kron(x, matrix) for matrix in pauli)
    beta = np.kron(z, identity)
    mass, wilson = .17, .8
    rows = []
    for corner in itertools.product((0, 1), repeat=3):
        coordinate = np.pi * np.array(corner)
        helicity = int(np.prod(1 - 2 * np.array(corner)))
        expected_mass = mass + 2 * wilson * sum(corner)
        ham = sum(k * op for k, op in zip(np.sin(coordinate), alpha))
        ham += beta * (mass + wilson * np.sum(1 - np.cos(coordinate)))
        exact = eigvalsh(ham)
        assert np.allclose(exact, np.array([-1, -1, 1, 1]) * expected_mass, atol=1e-12)
        rows.append({"corner_over_pi": corner, "single_weyl_chirality": helicity,
                     "massive_wilson_dirac_energies_at_unit_spacing": exact.tolist()})
    return {"mass_at_origin": mass, "wilson_coefficient": wilson,
            "net_weyl_chirality": sum(r["single_weyl_chirality"] for r in rows), "corners": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = {"two_plaquette_integer_flux": [
                plaquette_spectrum(s, g, rotor) for g in (.35, 1.2)
                for s, rotor in [(1, False), (2, False), (4, False), (8, False),
                                 (12, True), (16, True)]],
            "bounded_carrier_routing": check_local_carrier_routing(),
            "fermion_reference": fermion_reference()}
    args.output.write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
