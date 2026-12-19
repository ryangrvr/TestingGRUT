"""Score occupation conservation separately from the tensor spectral residue."""

import argparse
import json
from pathlib import Path

import numpy as np


def face_change():
    # Each layer contains the four edge slots of one xy face. The
    # elementary move takes two x bonds into two y bonds, or the reverse.
    return np.array([-1, -1, 1, 1])


def fourier_controls():
    patterns = {"one_face": [1], "opposite_faces": [1, -1],
                "quadrupole_pair": [1, -1, -1, 1]}
    values = []
    for name, profile in patterns.items():
        layers = np.arange(len(profile))
        displacement = np.outer(profile, face_change())
        assert np.all(displacement.sum(axis=1)==0)
        plus = np.array([1., 1., -1., -1.])
        change = displacement @ plus
        uniform = float(np.sum(change))
        dipole = float(layers @ change)
        assert (uniform==0)==(name!="one_face")
        assert (dipole==0)==(name!="opposite_faces")
        rows = []
        for side in (16, 32, 64, 128):
            phase = 2*np.pi/side
            signal = np.sum(change*np.exp(1j*phase*layers))
            rows.append({"side": side, "wave_number": phase,
                         "local_oscillator_weight_factor": float(abs(signal)**2)})
        values.append({"move": name, "homogeneous_quadrupole_change": uniform,
                       "first_moment_change": dipole,
                       "wave_readouts": rows,
                       "weight_ratio_on_halving_smallest_sampled_k": (
                           rows[-2]["local_oscillator_weight_factor"]/rows[-1]["local_oscillator_weight_factor"])})
    return values


def harmonic_controls():
    """For a quadratic oscillator the coordinate's energy-weighted residue is its kinetic coefficient."""
    rows = []
    for k in 2*np.pi/np.array([32, 64, 128, 256]):
        differences = []
        for name, a, b in (
            ("conserved_occupation_two_derivative_stiffness", k*k, k*k),
            ("conserved_occupation_with_uniform_static_cost", k*k, 1.),
            ("conserved_momentum_and_independent_coordinate", 1., k*k),
        ):
            omega = np.sqrt(a*b)
            coordinate_element_squared = a/(2*omega)
            differences.append({"arm": name, "frequency": float(omega),
                                "static_stiffness": float(b),
                                "coordinate_energy_weight_residue": float(
                                    2*omega*coordinate_element_squared)})
        rows.append({"wave_number": float(k), "controls": differences})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = {"balanced_face_moves": fourier_controls(), "canonical_role_controls": harmonic_controls()}
    args.output.write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
