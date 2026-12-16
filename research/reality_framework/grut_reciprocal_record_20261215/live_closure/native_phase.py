"""Native CP-12 phase selection on a held theta graph and its rotor comparison."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import roots_legendre


CUBE_PATHS = ((0, 1, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7))
HINGE_PATHS = ((0, 1), (0, 2, 3, 1), (0, 4, 5, 1))


def filled_band(paths, angles, mass):
    """Diagonalize the signed CP-12 vertex–bond incidence block independently."""
    order = max(max(path) for path in paths) + 1
    matrix = np.zeros((order, sum(len(path) - 1 for path in paths)), dtype=complex)
    column = 0
    for path, phase in zip(paths, angles):
        for i, (left, right) in enumerate(zip(path, path[1:])):
            matrix[left, column] = 1.
            matrix[right, column] = -np.exp(1j * phase) if i == 0 else -1.
            column += 1
    eigen = eigvalsh(matrix @ matrix.conj().T)
    return float(-np.sum(eigen / (mass + np.sqrt(mass**2 + eigen))))


class PhaseBand:
    def __init__(self, mass):
        nodes, weights = roots_legendre(120)
        z = (1 + nodes) / 2
        frequency = mass * z / (1 - z)
        s = mass**2 + frequency**2
        b = s + 2
        determinant = b**2 - 1
        self.weights = (weights / 2) * mass / ((1 - z)**2 * np.pi)
        self.c = 1 / determinant
        self.d = s + 3 - 3 * b / determinant
        self.ratio = (self.c / self.d)**2
        self.curvature = 3 * np.dot(self.weights, self.ratio)
        hinge_d = s + 3 - 2 * b / determinant
        self.hinge_lock = -np.dot(self.weights, 2 * self.c**2 / (hinge_d**2 - (1 - 2 * self.c)**2))

    def difference(self, phasor_squared):
        squared = np.asarray(phasor_squared)
        return -np.sum(np.log1p(-squared[..., None] * self.ratio) * self.weights, axis=-1)


def phase_band_checks():
    rng = np.random.default_rng(83436)
    rows = []
    phase_min = np.array([2 * np.pi / 3, -2 * np.pi / 3, 0.])
    isolated_phase_min = (0., np.pi, np.pi)
    direction = np.array([1., -1., 0.]) / np.sqrt(2.)
    for mass in (1., 2., 4., 8.):
        band = PhaseBand(mass)
        minimum = filled_band(CUBE_PATHS, phase_min, mass)
        errors = []
        for angles in list(rng.uniform(-np.pi, np.pi, size=(12, 3))) + [np.zeros(3), -phase_min]:
            exact = filled_band(CUBE_PATHS, angles, mass) - minimum
            from_elimination = band.difference(abs(np.exp(1j * angles).sum())**2)
            errors.append(abs(exact - from_elimination))
        step = .05
        hessian = (filled_band(CUBE_PATHS, phase_min + step * direction, mass)
                   + filled_band(CUBE_PATHS, phase_min - step * direction, mass) - 2 * minimum) / step**2
        hinge = 0.
        for a in (-1, 1):
            for b in (-1, 1):
                angles = np.array(isolated_phase_min) + step * np.array([0., a, b])
                hinge -= a * b * filled_band(HINGE_PATHS, angles, mass) / (4 * step**2)
        assert max(errors) < 3e-13 and hessian > 0 and hinge < 0
        rows.append({"mass": mass, "max_exact_band_error": float(max(errors)),
                     "theta_phase_curvature": float(band.curvature),
                     "independent_theta_phase_curvature": float(hessian),
                     "hinge_connected_phase_lock": float(band.hinge_lock),
                     "independent_hinge_phase_lock": float(hinge),
                     "barrier_aligned_to_chiral_minimum": float(band.difference(9.)),
                     "leading_simple_cycle_hopping_coefficient": 63 / (512 * mass**11)})
    return rows


def angle_operators(band, count):
    p = np.arange(count) * (2 * np.pi / count)
    a, b = np.meshgrid(p, p, indexing="ij")
    x = abs(1. + np.exp(1j * a) + np.exp(1j * b))**2
    value = band.difference(x) / band.curvature
    chirality = 2 * (np.sin(a - b) + np.sin(b) - np.sin(a)) / (3 * np.sqrt(3.))
    return a, b, value, chirality


class Rotor:
    def __init__(self, band, electric_over_lock, cutoff):
        self.cutoff = cutoff
        self.size = (2 * cutoff + 1)**2
        self.grid = 4 * cutoff + 4
        n = np.arange(-cutoff, cutoff + 1)
        a, b = np.meshgrid(n, n, indexing="ij")
        self.modes = (a.ravel() % self.grid, b.ravel() % self.grid)
        self.kinetic = (3 * electric_over_lock * (a*a + b*b + (a+b)**2)).ravel()
        _, _, self.potential, self.chirality = angle_operators(band, self.grid)

    def angle(self, packet):
        array = np.zeros((self.grid, self.grid), dtype=complex)
        array[self.modes] = packet
        return np.fft.ifft2(array, norm="ortho")

    def apply(self, packet):
        action = np.fft.fft2(self.potential * self.angle(packet), norm="ortho")
        return self.kinetic * packet + action[self.modes].real

    def sector(self, parity):
        half = self.size // 2
        size = half + (parity > 0)

        def spread(packet):
            full = np.zeros(self.size)
            full[:half] = packet[:half] / np.sqrt(2)
            full[half+1:] = parity * full[:half][::-1]
            if parity > 0:
                full[half] = packet[-1]
            return full

        def action(packet):
            out = self.apply(spread(packet))
            weighted = (out[:half] + parity * out[half+1:][::-1]) / np.sqrt(2)
            return np.r_[weighted, out[half]] if parity > 0 else weighted

        linear = LinearOperator((size, size), matvec=action, dtype=float)
        # A central block avoids very remote electric rungs dominating the iteration.
        initial = np.random.default_rng(524 + parity).normal(size=size)
        values, vectors = eigsh(linear, which="SA", k=1, v0=initial, tol=3e-12)
        state = spread(vectors[:, 0])
        defect = np.linalg.norm(self.apply(state) - values[0] * state)
        return float(values[0]), state, float(defect)

    def polarized_pair(self):
        energy_even, even, even_defect = self.sector(1)
        energy_odd, odd, odd_defect = self.sector(-1)
        e = self.angle(even)
        o = self.angle(odd)
        variance = np.linalg.norm(self.chirality * e)**2
        amplitude = np.vdot(o, self.chirality * e)
        if amplitude.imag < 0:
            odd = -odd
            amplitude = -amplitude
        plus, minus = (even + 1j * odd) / np.sqrt(2), (even - 1j * odd) / np.sqrt(2)
        contrast = [float(np.sum(self.chirality * abs(self.angle(state))**2)) for state in (plus, minus)]
        signed_error = abs(contrast[0] + contrast[1])
        count_error = np.max(abs(abs(plus)**2 - abs(minus)**2))
        assert signed_error < 1e-12 and count_error == 0.
        return {"cutoff": self.cutoff, "odd_gap_over_lock": energy_odd - energy_even,
                "max_eigenvector_norm_residual": max(even_defect, odd_defect),
                "even_ground_chirality_variance": float(variance),
                "first_odd_chiral_weight_fraction": float(abs(amplitude)**2 / variance),
                "signed_equal_count_chiralities": contrast, "maximum_count_discrepancy": float(count_error)}


def rotor_cases():
    rows = []
    for mass in (1., 4.):
        band = PhaseBand(mass)
        for electric, cutoff in ((.25, 4), (.01 * band.curvature, 10), (.0001 * band.curvature, 20)):
            ratio = electric / band.curvature
            first = Rotor(band, ratio, cutoff).polarized_pair()
            refined = Rotor(band, ratio, cutoff + 4).polarized_pair()
            assert abs(first["even_ground_chirality_variance"]
                       - refined["even_ground_chirality_variance"]) < .02
            splitting = refined["odd_gap_over_lock"]
            resolved = (splitting > 100 * refined["max_eigenvector_norm_residual"]
                        and abs(first["odd_gap_over_lock"] - splitting) < .02 * splitting)
            rows.append({"mass": mass, "electric_coefficient": electric, "electric_over_lock": ratio,
                         "base": first, "refined": refined, "odd_gap_resolved": resolved})
    return rows


def directional_release(count, steps):
    band = PhaseBand(1.)
    electric_over_lock = 1e-4
    a, b, potential, chirality = angle_operators(band, count)
    momenta = np.fft.fftfreq(count, d=1. / count)
    n, m = np.meshgrid(momenta, momenta, indexing="ij")
    kinetic = 3 * electric_over_lock * (n * n + m * m + (n + m)**2)
    duration = 3.
    dt = duration / steps / np.sqrt(electric_over_lock)
    drift = np.exp(-1j * dt * kinetic)
    kick = np.exp(-.5j * dt * potential)
    seed = round(np.sqrt(.2 / (6 * electric_over_lock)))
    envelope = np.exp(-(2 - np.cos(a) - np.cos(b)) / .25**2)
    bank = np.array([envelope * np.exp(1j * s * (a - b)) for s in (-seed, 0, seed)])
    bank /= np.linalg.norm(envelope)
    maximum_energy_error = maximum_edge_tail = 0.
    edge_zone = np.maximum(abs(n), abs(m)) >= .45 * count

    def energy(v):
        fourier = np.fft.fft2(v, axes=(-2, -1), norm="ortho")
        power = abs(fourier)**2
        return (np.sum(kinetic * power + potential * abs(v)**2, axis=(1, 2)),
                float(np.max(power[:, edge_zone].sum(axis=1))))

    nominal = energy(bank)[0]
    windows = []
    stride = steps // 600
    assert steps % 600 == 0
    for i in range(steps + 1):
        if i % stride == 0:
            windows.append(np.sum(chirality * abs(bank)**2, axis=(1, 2)))
            now, tail = energy(bank)
            maximum_energy_error = max(maximum_energy_error, float(np.max(abs(now - nominal))))
            maximum_edge_tail = max(maximum_edge_tail, tail)
        if i < steps:
            fourier = np.fft.fft2(kick * bank, axes=(-2, -1), norm="ortho")
            bank = kick * np.fft.ifft2(drift * fourier, axes=(-2, -1), norm="ortho")
    samples = np.asarray(windows)
    strongest = int(np.argmax(abs(samples[:, 2])))
    assert np.max(abs(samples[:, 1])) < 1e-11 and np.max(abs(samples[:, 0] + samples[:, 2])) < 1e-11
    return {"angle_grid": count, "steps": steps, "pairwise_neutral_seed_currents": [-seed, 0, seed],
            "initial_chirality": samples[0].tolist(),
            "first_strongest_sample_time_in_sqrt_electric_lock_units": strongest * duration / 600,
            "chiralities_at_that_time": samples[strongest].tolist(),
            "maximum_energy_error_in_lock_units": maximum_energy_error,
            "maximum_edge_momentum_weight": maximum_edge_tail}, samples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = {"held_graph_bands": phase_band_checks(), "finite_electric_rotors": rotor_cases()}
    coarse, a = directional_release(112, 1200)
    next_coarse, b = directional_release(152, 2400)
    refined, c = directional_release(240, 4800)
    confirmation, e = directional_release(288, 7200)
    waveform_error = float(np.max(abs(c - e)))
    assert waveform_error < .003
    data["directional_writes"] = {"coarse": coarse, "next_coarse": next_coarse,
                                  "coarse_waveform_disagreement": float(np.max(abs(a - b))),
                                  "refined": refined, "confirmation": confirmation,
                                  "refined_waveform_disagreement": waveform_error}
    args.output.write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
