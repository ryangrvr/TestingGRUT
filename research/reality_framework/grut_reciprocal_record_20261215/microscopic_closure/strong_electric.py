"""Native CP-12 spectrum and oriented writes with the full electric energy."""

import argparse
import itertools
import json
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import LinearOperator, cg, eigsh, expm_multiply


CUBE = ((0, 1, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7))
SMALL = ((0, 1, 4), (0, 2, 4), (0, 3, 4))
SQUARE = ((0, 1, 3), (0, 2, 3))


def loop(paths, a, b):
    return list(paths[a]) + list(paths[b][1:-1][::-1])


class Motif:
    def __init__(self, native, paths, limit):
        self.paths = paths
        self.n = max(map(max, paths)) + 1
        all_edges = list(itertools.combinations(range(self.n), 2))
        edge_set = {tuple(sorted((a, b))) for path in paths for a, b in zip(path, path[1:])}
        self.mask = sum(1 << j for j, edge in enumerate(all_edges) if edge in edge_set)
        self.q = len(edge_set)
        _, present, incidence, _, chords, _, elimination = native.setup(self.n, self.mask)
        self.present, self.chords = present, chords
        self.edges = [all_edges[j] for j in present]
        self.limit = limit
        base = 2 * limit + 1
        self.factor = base**len(chords)
        self.stride = np.array([base**i for i in range(len(chords)-1, -1, -1)])
        self.global_modes = np.r_[np.arange(self.n), self.n + np.asarray(present)]
        self.inactive = sum(1 << (self.n + j) for j in range(len(all_edges)) if j not in present)

        occupations = np.array([sum(1 << j for j in chosen) for chosen in
                                itertools.combinations(range(self.n + self.q), self.q)])
        flags = (occupations[:, None] >> np.arange(self.n + self.q)) & 1
        holes = 1 - flags[:, self.n:]
        rhs = flags[:, :self.n].copy()
        for e, (_, right) in enumerate(self.edges):
            rhs[:, right] -= holes[:, e]
        flows = np.zeros((len(flags), self.q), dtype=np.int16)
        for leaf, neighbor, edge, sign in elimination:
            flows[:, edge] = sign * rhs[:, leaf]
            rhs[:, neighbor] += rhs[:, leaf]
            rhs[:, leaf] = 0
        assert not rhs.any()

        generators = np.zeros((self.q, len(chords)), dtype=int)
        for col, edge in enumerate(chords):
            value, residual = native.solve_tree(-incidence[:, edge], self.q, elimination)
            assert not residual.any()
            value[edge] = 1
            generators[:, col] = value
        free = np.array(list(itertools.product(range(-limit, limit + 1), repeat=len(chords))))
        through = flows[:, None, :] + (free @ generators.T)[None, :, :]
        returning = holes[:, None, :] - through
        allowed = (abs(through).max(axis=2) <= limit) & (abs(returning).max(axis=2) <= limit)
        row, chord = np.nonzero(allowed)
        self.bits = occupations[row]
        self.left, self.right = through[allowed].astype(np.int8), returning[allowed].astype(np.int8)
        self.codes = self.bits * self.factor + chord
        self.size = len(self.codes)
        self.lookup = np.full((1 << (self.n + self.q)) * self.factor, -1, dtype=np.int32)
        self.lookup[self.codes] = np.arange(self.size, dtype=np.int32)
        self.n_vertex = flags[row, :self.n].sum(axis=1)
        self.charged = np.flatnonzero(self.n_vertex)
        self.neutral = np.flatnonzero(self.n_vertex == 0)
        self.vacuum = self.neutral[np.argmin(np.sum(abs(self.left[self.neutral]), axis=1))]
        assert np.all(self.left[self.vacuum] == 0)
        assert np.max(abs(self.left @ incidence.T + self.right_support() - flags[row, :self.n])) == 0
        self.boundary = np.any((abs(self.left) == limit) | (abs(self.right) == limit), axis=1)
        self.electric = .5 * np.sum(self.left.astype(int)**2 + self.right.astype(int)**2, axis=1)
        self.full_bits = self.inactive + flags[row] @ (1 << self.global_modes)
        self.hop = self.hoppings()
        pairs = ((0, 1),) if len(paths) == 2 else ((0, 1), (1, 2), (2, 0))
        self.wilsons = [self.wilson(loop(paths, i, j)) for i, j in pairs]
        self.chiral_skew = sum(w - w.T for w in self.wilsons) / (3 * np.sqrt(3.))

    def right_support(self):
        # The signed incidence acting on through variables uses minus on right ends.
        # Add the bond holes on right vertices to obtain the sum of the two leg records.
        output = np.zeros((self.size, self.n), dtype=np.int16)
        for edge, (_, right) in enumerate(self.edges):
            output[:, right] += self.left[:, edge] + self.right[:, edge]
        return output

    def hoppings(self):
        to, source, value = [], [], []
        for edge, vertices in enumerate(self.edges):
            bond = self.n + edge
            full_bond = int(self.global_modes[bond])
            for side, vertex in enumerate(vertices):
                leg = (self.left, self.right)[side]
                mask = (((self.bits >> bond) & 1) == 1) & (((self.bits >> vertex) & 1) == 0)
                i = np.flatnonzero(mask & (leg[:, edge] < self.limit))
                after = self.bits[i] ^ ((1 << bond) | (1 << vertex))
                codes = after * self.factor + self.codes[i] % self.factor
                if side == 0 and edge in self.chords:
                    codes += self.stride[self.chords.index(edge)]
                j = self.lookup[codes]
                assert np.all(j >= 0)
                occupied_between = np.bitwise_count(self.full_bits[i] & ((1 << full_bond) - (1 << (vertex + 1))))
                sign = (1 - 2 * side) * (1. - 2 * (occupied_between % 2))
                to.append(j)
                source.append(i)
                value.append(sign)
        upward = coo_matrix((np.concatenate(value), (np.concatenate(to), np.concatenate(source))),
                            shape=(self.size, self.size)).tocsr()
        return upward + upward.T

    def wilson(self, cycle):
        shifts = np.zeros(self.q, dtype=int)
        for start, end in zip(cycle, cycle[1:] + cycle[:1]):
            edge = self.edges.index(tuple(sorted((start, end))))
            shifts[edge] += 1 if start < end else -1
        allowed = (abs(self.left + shifts).max(axis=1) <= self.limit)
        allowed &= abs(self.right - shifts).max(axis=1) <= self.limit
        i = np.flatnonzero(allowed)
        j = self.lookup[self.codes[i] + int(shifts[self.chords] @ self.stride)]
        assert np.all(j >= 0)
        return coo_matrix((np.ones(len(i)), (j, i)), shape=(self.size, self.size)).tocsr()

    def state(self, i):
        fields = [0] * (self.n * (self.n - 1))
        for e, original in enumerate(self.present):
            fields[2*original:2*original+2] = int(self.left[i, e]), int(self.right[i, e])
        return self.mask, int(self.full_bits[i]), tuple(fields)

    def hamiltonian(self, mass, electric):
        return self.hop + diags(2 * mass * self.n_vertex + electric * self.electric)


def pinned_check(native):
    motif = Motif(native, SMALL, 1)
    reference, states, index, _ = native.build(motif.n, motif.q, 1, [motif.mask], rewire=False)
    perm = [index[motif.state(j)] for j in range(motif.size)]
    assert motif.size == len(states)
    obtained = motif.hamiltonian(native.MASS, native.ELECTRIC)
    difference = reference[perm, :][:, perm] - obtained - diags(
        np.full(motif.size, native.COST * motif.q))
    assert np.linalg.norm(difference.data) < 1e-12
    port = motif.wilsons[0].tocsc()
    a = loop(SMALL, 0, 1)
    for j in range(motif.size):
        original = native.wilson_vector(motif.n, a, motif.state(j))
        destination = port.indices[port.indptr[j]:port.indptr[j+1]]
        assert (len(destination) == 0 if original not in index else
                len(destination) == 1 and motif.state(int(destination[0])) == original)
    # Hopping phases induced by a link electric rotation are exact conjugations.
    sparse = obtained.tocoo()
    phase = .83
    phases = np.exp(1j * phase * motif.left[:, 0])
    gauge = phases[sparse.row] * phases[sparse.col].conj()
    shifted = np.exp(1j * phase * (motif.left[sparse.row, 0] - motif.left[sparse.col, 0]))
    error = np.max(abs(gauge - shifted))
    assert error < 2e-15
    return {"checked_states": motif.size, "hamiltonian_difference": float(np.linalg.norm(difference.data)),
            "wilson_columns_checked": motif.size, "electric_rephasing_defect": float(error)}


def schur(ham, motif, energy, vector):
    q = motif.charged
    sub = ham[q, :][:, q] - diags(np.full(len(q), energy))
    pre = diags(1 / sub.diagonal())
    x, reason = cg(sub, vector, M=pre, rtol=2e-13, atol=1e-14, maxiter=3000)
    assert reason == 0
    error = float(np.linalg.norm(sub @ x - vector))
    assert error < 1e-10
    return x, error


def ground_checks(motif, mass, electric, initial):
    ham = motif.hamiltonian(mass, electric)
    energy, vectors = eigsh(ham, which="SA", k=1, v0=initial, tol=2e-13)
    energy, ground = float(energy[0]), vectors[:, 0]
    error = float(np.linalg.norm(ham @ ground - energy * ground))
    assert error < 1e-9
    source = motif.vacuum
    q = motif.charged
    x, schur_error = schur(ham, motif, energy, ham[q, source].toarray().ravel())
    flux_coefficients = []
    for direction in motif.wilsons:
        for operator in (direction, direction.T):
            destination = int(operator[:, source].nonzero()[0][0])
            flux_coefficients.append(float(-(ham[destination, q] @ x)[0]))
    chiral = motif.chiral_skew @ ground
    variance = float(chiral @ chiral)
    first = float(chiral @ (ham @ chiral - energy * chiral) / variance)
    effective_ground = float(ground[motif.neutral] @ ground[motif.neutral])
    row = {"mass": mass, "electric": electric, "electric_hard_cutoff": motif.limit,
           "physical_states": motif.size, "ground_energy_without_graph_offset": energy,
           "ground_energy_residual": error, "ground_cutoff_edge_weight": float(np.sum(ground[motif.boundary]**2)),
           "ground_neutral_weight": effective_ground, "six_oriented_feshbach_coefficients": flux_coefficients,
           "mean_projected_first_harmonic": float(np.mean(flux_coefficients)),
           "feshbach_solve_residual": schur_error, "ground_chirality_variance": variance,
           "chiral_spectral_centroid": first}
    return row, ground, ham


def impulse(motif, ham, ground, energy):
    w = motif.wilsons[0]
    pulses = np.column_stack((w @ ground, w.T @ ground))
    norms = np.linalg.norm(pulses, axis=0)
    pulses /= norms
    shifted = ham - diags(np.full(motif.size, energy))
    grid = np.linspace(0., 4., 33)
    values = np.empty((len(grid), 2))
    edge = np.empty_like(values)
    # Score eight equal windows. Limit the live memory of the sparse propagator.
    for start in range(0, len(grid)-1, 4):
        evolved = expm_multiply(-1j*shifted, pulses, start=0., stop=.5, num=5, endpoint=True)
        for i, wave in enumerate(evolved):
            port = -1j * (motif.chiral_skew @ wave)
            values[start+i] = np.sum(wave.conj() * port, axis=0).real
            edge[start+i] = np.sum(abs(wave[motif.boundary])**2, axis=0)
        pulses = evolved[-1].copy()
    initial_signal = values[0].copy()
    response = values - initial_signal
    peak = int(np.argmax(abs(response[:, 0])))
    assert np.max(abs(values[:, 0] + values[:, 1])) < 2e-8
    return {"initial_pulse_projection_weight": (norms**2).tolist(),
            "initial_signed_reading": initial_signal.tolist(),
            "largest_peak_after_write": response[peak].tolist(), "peak_time": grid[peak],
            "max_opposite_current_symmetry_defect": float(np.max(abs(values[:, 0] + values[:, 1]))),
            "maximum_cutoff_population_after_kick": np.max(edge, axis=0).tolist(),
            "time": grid.tolist(), "signed_response": response.tolist()}


def angle_readiness(motif, ham, ground, energy):
    """Trace out matter and read the complete two-loop angle distribution."""
    theta_size = 64
    base = 2*motif.limit + 1
    configs, groups = np.unique(motif.bits, return_inverse=True)
    packed = np.zeros((len(configs), base, base))
    chord_labels = motif.left[:, motif.chords] + motif.limit
    packed[groups, chord_labels[:, 0], chord_labels[:, 1]] = ground
    distribution = np.zeros((theta_size, theta_size))
    for batch in np.array_split(packed, max(1, len(configs)//256)):
        wave = np.fft.ifft2(batch, s=(theta_size, theta_size), axes=(-2, -1), norm="ortho")
        distribution += np.sum(abs(wave)**2, axis=0)
    assert abs(distribution.sum()-1) < 1e-12
    angles = np.meshgrid(*(2*np.pi*np.arange(theta_size)/theta_size for _ in range(2)), indexing="ij")
    chiral = np.zeros_like(distribution)
    for w in motif.wilsons:
        target = w[:, motif.vacuum].nonzero()[0][0]
        offset = motif.left[target, motif.chords]
        chiral += 2*np.sin(offset[0]*angles[0]+offset[1]*angles[1]) / (3*np.sqrt(3.))
    variance = float(np.sum(distribution * chiral**2))
    port = motif.chiral_skew @ ground
    assert abs(port @ port - variance) < 2e-10

    # Ground-state susceptibility to a gauge-invariant signed Wilson source.
    def projected(x):
        return ham @ x - energy*x + ground*(ground @ x)

    shifted = LinearOperator(ham.shape, matvec=projected, dtype=float)
    pre = diags(1/(ham.diagonal() - energy + ground**2))
    solved, reason = cg(shifted, port, M=pre, rtol=1e-12, atol=1e-14, maxiter=2000)
    assert reason == 0
    residual = np.linalg.norm(shifted @ solved - port)
    assert residual < 1e-9
    probability = float(distribution[abs(chiral)>.8].sum())
    return {"angle_grid": theta_size, "angle_distribution_total_variation_from_uniform":
                float(np.sum(abs(distribution - theta_size**-2))/2),
            "chirality_variance_from_angles": variance, "phase_magnitude_above_point8_probability": probability,
            "same_cut_probability_for_uniform_angle": float(np.mean(abs(chiral)>.8)),
            "signed_Wilson_static_susceptibility": float(2*port @ solved),
            "susceptibility_solve_residual": float(residual)}


def main():
    root = Path(__file__).resolve().parents[3]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, default=root/"constructive_physics"/"attempt12"/"model.py")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cutoff", type=int, choices=(1, 2, 3, 4), required=True)
    parser.add_argument("--square", action="store_true")
    parser.add_argument("--readiness", action="store_true")
    args = parser.parse_args()
    spec = spec_from_file_location("pinned_native_cp12", args.native)
    native = module_from_spec(spec)
    spec.loader.exec_module(native)
    checks = pinned_check(native)
    motif = Motif(native, SQUARE if args.square else CUBE, args.cutoff)
    print("CP-12 cutoff", args.cutoff, "states", motif.size, flush=True)
    initial = np.random.default_rng(96332).normal(size=motif.size)
    initial[motif.vacuum] += np.sqrt(motif.size)
    results = []
    grids = ((1., .10), (1., .25), (1., 1.), (1., 2.), (4., .25))
    for mass, electric in grids:
        row, ground, ham = ground_checks(motif, mass, electric, initial)
        if args.square:
            row["twice_loop_coefficient_over_electric"] = 2*abs(row["mean_projected_first_harmonic"])/electric
        elif args.readiness:
            row["unclamped_phase_readiness"] = angle_readiness(motif, ham, ground, row["ground_energy_without_graph_offset"])
        elif mass == 1. and electric in (.25, 1.):
            row["signed_loop_impulse"] = impulse(motif, ham, ground, row["ground_energy_without_graph_offset"])
        results.append(row)
        label = "square_motif" if args.square else "theta_motif"
        args.output.write_text(json.dumps({"pinned_builder_checks": checks, label: results}, indent=2) + "\n")
        print(mass, electric, row["mean_projected_first_harmonic"], row["ground_chirality_variance"], flush=True)


if __name__ == "__main__":
    main()
