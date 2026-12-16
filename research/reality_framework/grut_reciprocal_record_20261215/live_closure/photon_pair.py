"""Photon-coupled record benchmarks and the coherence test for opposite parities."""

import argparse
import json
import math
from pathlib import Path

from scipy import constants
from scipy.integrate import quad


HBARC = constants.hbar * constants.c / (1e9 * constants.electron_volt)


def benchmark(gap, coupling, lab_energy=None):
    width = coupling**2 * gap**3 / (64 * math.pi)
    out = {"gap_GeV": gap, "each_photon_coupling_per_GeV": coupling,
           "sqrt_field_scale_GeV": math.sqrt(gap / coupling),
           "each_two_photon_width_GeV": width, "proper_decay_length_m": HBARC / width,
           "single_resonance_rate_equivalent_coupling_if_prompt_per_GeV": math.sqrt(2) * coupling,
           "single_resonance_rate_equivalent_coupling_if_very_long_lived_per_GeV": 2**.25 * coupling}
    if lab_energy:
        out.update(lab_energy_GeV=lab_energy,
                   boosted_mean_decay_length_m=HBARC * math.sqrt((lab_energy / gap)**2 - 1) / width)
    return out


def polarization_overlap(ratio):
    # Integrate the overlap of two equal-width poles in the narrow-gap limit.
    def product(x):
        return 1 / ((x + ratio + 1j) * (x - ratio - 1j))

    z = sum(quad(lambda x: product(x).real, a, b, epsabs=1e-11)[0]
            + 1j * quad(lambda x: product(x).imag, a, b, epsabs=1e-11)[0]
            for a, b in ((-math.inf, 0.), (0., math.inf))) / math.pi
    expected = 1 / (1 - 1j * ratio)
    assert abs(z - expected) < 2e-10
    return {"mass_splitting_over_individual_width": ratio, "real_overlap": expected.real,
            "overlap_magnitude": abs(expected),
            "probability_outgoing_plus_plus_given_incoming_plus_plus": (1 + expected.real) / 2,
            "independent_integration_absolute_defect": abs(z - expected)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    resonance = benchmark(10., 2e-5)
    resonance["mass_splitting_eV_at_ninety_percent_real_overlap"] = 1e9 * resonance["each_two_photon_width_GeV"] / 3
    data = {"prompt_10_GeV_reference": resonance,
            "illustrative_100_MeV_beam_dump_geometry": benchmark(.1, 2e-5, 100.),
            "single_pseudoscalar_benchmark_mappings": [
                {"search": "Belle II approximate prompt scale", **benchmark(1., 1e-3)},
                {"search": "CAST solar production", **benchmark(1e-11, 5.8e-11)},
                {"search": "SN1987A photon-only ultralight conversion", **benchmark(1e-22, 5e-12)}],
            "two_parity_coherence": [polarization_overlap(q) for q in (0., 1 / 3, 1., 3., 10.)]}
    args.output.write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
