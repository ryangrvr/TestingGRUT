"""Extract the magnetic band and compare formed graphs in the native CP-12 law."""

import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


FRAMEWORK = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(FRAMEWORK / "grut_first_realization_20261213" / "native_marker"))
from native_marker import load_cp12


def hopping_band(adjacency, coordination, mass, hop):
    eigenvalues = np.linalg.eigvalsh(adjacency)
    return np.sum(mass-np.sqrt(mass**2+hop**2*(coordination-eigenvalues)))


def matter_cell_check(native):
    """Independently build the fixed-particle Fock Hamiltonian from native hops."""
    rng = np.random.default_rng(401)
    rows = []
    for count in (4, 6):
        graph = sorted({tuple(sorted((i, (i+1) % count))) for i in range(count)})
        states = [sum(1 << i for i in indexes) for indexes in combinations(range(2*count), count)]
        locations = {bits: i for i, bits in enumerate(states)}
        matter_count = np.array([(bits & ((1 << count)-1)).bit_count() for bits in states])
        orientation = np.array([-1 if pair==(0, count-1) else 1 for pair in graph])
        for flux in (0., np.pi, .7):
            phases = rng.uniform(-np.pi, np.pi, (count, 2))
            phases[-1, 0] += orientation[-1]*(flux-orientation @ (phases[:, 0]-phases[:, 1]))
            adjacency = np.zeros((count, count), complex)
            energy = np.diag((2.1*matter_count).astype(complex))
            for edge, (start, end) in enumerate(graph):
                phase = np.exp(1j*(phases[edge, 0]-phases[edge, 1]))
                adjacency[start, end], adjacency[end, start] = phase, phase.conjugate()
                for leg, vertex in enumerate((start, end)):
                    bond = count+edge
                    strength = .73*(1-2*leg)*np.exp(1j*phases[edge, leg])
                    for col, state in enumerate(states):
                        moved = native.hop(state, vertex, bond)
                        if moved is not None:
                            after, sign = moved
                            i = locations[after]
                            energy[i, col] += strength*sign
                            energy[col, i] += strength.conjugate()*sign
            measured = np.linalg.eigvalsh(energy)[0]
            predicted = hopping_band(adjacency, 2, 1.05, .73)
            error = abs(measured-predicted)
            assert error < 2e-12
            rows.append({"vertices": count, "fock_dimension": len(states), "cycle_phase": flux,
                         "band_energy": float(predicted),
                         "full_fock_energy": float(measured), "error": float(error)})
    return rows


def square_cosine():
    rows = []
    phase = np.arange(512)*2*np.pi/512
    momenta = (phase[:, None]+2*np.pi*np.arange(4))/4
    laplace = 2-2*np.cos(momenta)
    for hop in (.08, .16, .28, .50):
        scale = np.sqrt(1+2*hop**2)
        # Rationalized difference evaluates the small band shift directly.
        band = -np.sum(hop**2*laplace/(1+np.sqrt(1+hop**2*laplace)), axis=1)
        observed = 2*np.mean((band-np.mean(band))*np.cos(phase))
        leading = 5*hop**8/(16*scale**7)
        assert observed > 0 and abs(observed/leading-1)<.18
        rows.append({"hop_over_mass": hop, "first_cosine_coefficient": float(observed),
                     "leading_native_coefficient": float(leading),
                     "ratio": float(observed/leading), "pi_lowers_energy_by": float(band[0]-band[256])})
    return rows


def graph_energies(dimension, mass, hop, sample=112):
    """Use exact Bloch bands for the pi-flux grid and connected block chain."""
    z = 2*dimension
    theta = np.arange(sample)*2*np.pi/sample
    delta = 2*np.cos(theta)
    grid_shift = np.array(0.)
    for _ in range(dimension):
        grid_shift = grid_shift[..., None]+delta
    singular_square_grid = np.maximum(0., z+grid_shift)
    offsets = 2*np.sqrt(z-1)*abs(np.sin(theta/2))
    singular_square_chain = np.column_stack((z+offsets, z-offsets, np.full((sample, z-2), z)))
    scale = mass**2+z*hop**2

    def energy(singular_square):
        a = np.sqrt(np.maximum(0., singular_square))
        return np.mean(mass-(np.sqrt(scale+hop**2*a)+np.sqrt(scale-hop**2*a))/2)

    return {"spatial_dimension_of_grid": dimension, "coordination": z, "hop_over_mass": hop/mass,
            "grid_fourth_moment": float(np.mean(singular_square_grid**2)),
            "chain_fourth_moment": float(np.mean(singular_square_chain**2)),
            "grid_band_energy_per_vertex": float(energy(singular_square_grid)),
            "chain_band_energy_per_vertex": float(energy(singular_square_chain)),
            "grid_minus_chain": float(energy(singular_square_grid)-energy(singular_square_chain))}


def binomial_weight(order):
    return comb(2*order, order)/(4**order*(2*order-1))


def even_trace_series_bound(first, scale, power):
    """Bound the weighted closed-walk series, including its explicit tail."""
    after = 130
    finite = sum(binomial_weight(n)*scale**n*n**power for n in range(first, after, 2))
    ratio = scale**2*((after+2)/after)**power
    assert 0<=ratio<1
    return finite+binomial_weight(after)*scale**after*after**power/(1-ratio)


def realized_chain(side, degree, mass, hop):
    blocks = side**3//(2*degree)
    labels = np.arange(degree)
    local = np.exp(2j*np.pi*np.outer(labels, labels)/degree)
    local[0, 0] = 0
    walk = np.kron(np.eye(blocks), local)
    starts = labels[0]+degree*np.arange(blocks)
    walk[starts, np.roll(starts, -1)] = 1
    sizes = np.count_nonzero(abs(walk)>0, axis=0), np.count_nonzero(abs(walk)>0, axis=1)
    assert all(np.all(size==degree) for size in sizes)
    adjacency = np.block([[np.zeros_like(walk), walk], [walk.T.conj(), np.zeros_like(walk)]])
    components, _ = connected_components(csr_matrix(abs(adjacency)), directed=False)
    spectrum = np.linalg.eigvalsh(adjacency)
    fourth = np.mean(spectrum**4)
    sixth = np.mean(spectrum**6)
    assert components==1
    assert abs(fourth-degree**2-4*(degree-1)/degree)<1e-12
    assert abs(sixth-degree**3-12*(degree-1))<5e-12
    return {"records": len(adjacency), "blocks": blocks, "connected_components": components,
            "fourth_moment": float(fourth), "sixth_moment": float(sixth),
            "matter_band_per_vertex": float(hopping_band(adjacency, degree, mass, hop)/len(adjacency))}


def chain_certificate(default_rewire):
    z, mass, hop, electric, rewire = 6, 1., .50, 1e-11, 1e-7
    q = mass**2+z*hop**2
    x = hop**2/q
    max_eigenvalue_squared = z+2*np.sqrt(z-1)
    leading_advantage = (5/128)*np.sqrt(q)*x**4*(z-4*(z-1)/z)
    higher_loop_bound = ((21/1024)*np.sqrt(q)*x**6*(z**3+12*(z-1))
                         /(1-x*x*max_eigenvalue_squared))
    band_advantage = leading_advantage-higher_loop_bound
    m = 150_000  # Exact cos^(2m) probability density for each short chord angle.
    phase_price = np.sqrt(q)*even_trace_series_bound(4, z*x, 2)/(m+1)
    unshifted_electric_variance = (z-2)*m*m/(2*m-1)+40*z*(hop/mass)**2
    electric_price = electric/2*unshifted_electric_variance
    rewire_price = rewire*z/2
    side = 6
    chain = realized_chain(side, z, mass, hop)
    shortest_wrap = 4*chain["blocks"]
    wrap_price = 2*np.sqrt(q)*binomial_weight(shortest_wrap)*(z*x)**shortest_wrap/(1-z*x)
    margin = band_advantage-phase_price-electric_price-rewire_price-wrap_price
    assert margin > 0
    circulation = 250_000
    loaded_electric = 1e-18
    loaded_electric_cost = loaded_electric/2*(unshifted_electric_variance+z*circulation**2)
    loaded_rewiring_cost = default_rewire*unshifted_electric_variance/(2*circulation**2)
    loaded_margin = band_advantage-phase_price-loaded_electric_cost-loaded_rewiring_cost-wrap_price
    assert loaded_margin > 0
    return {"degree": z, "mass": mass, "hop": hop, "electric": electric, "rewire": rewire,
            "cubic_side": side, "short_chord_packet_power": m,
            "leading_band_advantage_per_vertex": float(leading_advantage),
            "higher_loop_bound_per_vertex": float(higher_loop_bound),
            "arbitrary_cubic_flux_band_advantage_lower_bound": float(band_advantage),
            "finite_chord_spread_energy_upper_bound": float(phase_price),
            "electric_energy_upper_bound": float(electric_price),
            "rewiring_energy_upper_bound": rewire_price,
            "unresolved_ring_holonomy_energy_upper_bound": float(wrap_price),
            "certified_chain_advantage_per_vertex": float(margin),
            "pinned_rewire_rate_control": {
                "electric": loaded_electric, "rewire": default_rewire,
                "divergence_free_integer_circulation_magnitude": circulation,
                "shifted_electric_energy_upper_bound": loaded_electric_cost,
                "suppressed_rewire_energy_upper_bound": loaded_rewiring_cost,
                "certified_chain_advantage_per_vertex": float(loaded_margin)},
            "explicit_native_graph": chain}


def native_magnetic_defect_bound():
    rows = []
    z = 6
    for hop in (.0075, .015, .03, .05):
        scale = np.hypot(1., np.sqrt(z)*hop)
        x = hop**2/scale**2
        leading = 8*binomial_weight(4)*scale*x**4
        error = (scale/4)*even_trace_series_bound(6, z*x, 4)
        rows.append({"hop_over_mass": hop, "leading_plaquette_coefficient": float(leading),
                     "contractible_loop_remainder_over_coefficient": float(error/leading),
                     "lower_defect_energy_per_unit_monopole_square": float(2*(leading-error)/3)})
    assert rows[1]["contractible_loop_remainder_over_coefficient"]<.06
    return rows


def cube_edges(side):
    shape = (side, side, side)
    sites = np.arange(side**3)
    position = np.column_stack(np.unravel_index(sites, shape))
    target = np.concatenate([np.ravel_multi_index(((position+axis) % side).T, shape)
                             for axis in np.eye(3, dtype=int)])
    start = np.tile(sites, 3)
    orientation = np.repeat(np.arange(3), len(sites))
    centers = position[start]+np.eye(3)[orientation]/2
    signs = np.concatenate([(-1.)**position[:, :i].sum(axis=1) for i in range(3)])
    return start, target, orientation, centers, signs


def cubic_stiffness(side, mass=1., hop=.5):
    start, target, orientation, centers, signs = cube_edges(side)
    adjacency = np.zeros((side**3, side**3))
    adjacency[start, target] = adjacency[target, start] = signs
    eigenvalues, eigenvectors = np.linalg.eigh(adjacency)
    radicand_root = np.sqrt(mass**2+hop**2*(6-eigenvalues))
    a, b = radicand_root[:, None], radicand_root[None, :]
    curvature_weight = hop**4/(2*a*b*(a+b))
    slope = hop**2/(2*radicand_root)
    wave = 2*np.pi/side
    donors = np.cos(wave*centers[:, 2])
    readout = []
    for direction in range(3):
        displacement = donors*(orientation==direction)
        first = np.zeros_like(adjacency)
        second = np.zeros_like(adjacency)
        first[start, target], first[target, start] = signs*displacement, -signs*displacement
        second[start, target] = second[target, start] = -signs*displacement**2
        projected = eigenvectors.T @ first @ eigenvectors
        trace = slope @ np.sum(eigenvectors*(second @ eigenvectors), axis=0)
        hessian = float((trace+np.sum(curvature_weight*projected**2))/(displacement@displacement))
        readout.append(hessian)
    momentum = 2*np.sin(wave/2)
    coefficient = np.mean(readout[:2])/momentum**2
    leading = 5*hop**8/(16*(mass**2+6*hop**2)**3.5)
    assert abs(readout[2]) < 3e-13 and abs(readout[0]-readout[1])<3e-13 and coefficient>0
    return {"side": side, "vertices": side**3, "wave_number": float(wave),
            "two_transverse_hessian_values": readout[:2], "pure_gauge_hessian_value": readout[2],
            "magnetic_coefficient_per_gradient_squared": float(coefficient),
            "ratio_to_small_hopping_coefficient": float(coefficient/leading),
            "harmonic_photon_frequency_over_sqrt_2epsilon": np.sqrt(readout[:2]).tolist()}


def gaussian_flux_control():
    rows = []
    for side, radius in ((48, 4), (96, 6), (192, 8)):
        coordinate = 4*np.sin(np.pi*np.arange(side)/side)**2
        denominator = coordinate[:, None, None]+coordinate[None, :, None]+coordinate[None, None, :]
        denominator[0, 0, 0] = np.inf
        source = 1/denominator
        # Sum the transverse momenta to obtain the Green function restricted to the z axis.
        trace = np.fft.ifft(source.mean(axis=(0, 1))).real
        inverse_r_ratio = 8*np.pi*radius*(trace[radius]-trace[2*radius])
        assert abs(inverse_r_ratio-1)<.04
        rows.append({"side": side, "probe_range": [radius, 2*radius],
                     "Coulomb_coefficient_over_electric_div_2pi": float(inverse_r_ratio),
                     "electric_winding_energy_times_side_over_electric": 1.})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cp12-model", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    native = load_cp12(args.cp12_model)
    fock = matter_cell_check(native)
    stiffness = [cubic_stiffness(side) for side in (6, 8, 10, 12)]
    graphs = [graph_energies(dimension, 1., hop, 64 if dimension<4 else 32)
              for dimension in (2, 3, 4) for hop in (.2, .5, 1.)]
    assert all(row["grid_minus_chain"]>0 for row in graphs)
    assert abs(stiffness[-1]["magnetic_coefficient_per_gradient_squared"]
               /stiffness[-2]["magnetic_coefficient_per_gradient_squared"]-1)<.02
    result = {"fock_checks": fock, "square_cosine": square_cosine(), "static_graph_comparison": graphs,
              "positive_coupling_graph_certificate": chain_certificate(native.GAMMA),
              "held_cube_magnetic_band": stiffness,
              "native_static_magnetic_defect_bound": native_magnetic_defect_bound(),
              "gaussian_electric_flux_control": gaussian_flux_control()}
    args.output.write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
