"""Exact proportional-vacuum and tensor-source checks for two coupled metrics."""

from fractions import Fraction
import json
from math import exp


REFERENCE_BETA = (Fraction(5, 2), Fraction(1), Fraction(0), Fraction(1), Fraction(5, 2))
CURVATURE_CONTROL_BETA = (Fraction(25, 8), Fraction(1, 2), Fraction(5, 8), Fraction(1, 2), Fraction(25, 8))


def cosmological_terms(ratio, beta):
    b0, b1, b2, b3, b4 = beta
    q = Fraction(ratio)
    lambda_g = b0 + 3 * b1 * q + 3 * b2 * q**2 + b3 * q**3
    lambda_f = b4 + 3 * b3 / q + 3 * b2 / q**2 + b1 / q**3
    return lambda_g, lambda_f


def residue_matrices(q):
    """TT source response in units of M^-2 and common g-coordinate volume."""
    q = Fraction(q)
    norm = 1 + q**2
    same = 1 / norm
    return (
        ((same, same), (same, same)),
        ((q**2 * same, -same), (-same, same / q**2)),
    )


def proportional_branch(ratio, beta=REFERENCE_BETA):
    q = Fraction(ratio)
    first, second = cosmological_terms(q, beta)
    if first != q**2 * second or min(first, second) <= 0:
        raise ValueError("This replay requires a positive proportional de Sitter branch.")
    _, b1, b2, b3, _ = beta
    mu_sq = (1 + 1 / q**2) * (b1 * q + 2 * b2 * q**2 + b3 * q**3)
    hubble_sq = first / 3
    common, relative = residue_matrices(q)
    return {
        "metric_ratio_q": q,
        "hubble_g_squared_over_m_squared": hubble_sq,
        "hubble_f_squared_over_m_squared": second / 3,
        "fp_mass_squared_over_m_squared": mu_sq,
        "higuchi_margin_over_m_squared": mu_sq - 2 * hubble_sq,
        "passes_de_sitter_higuchi": mu_sq > 2 * hubble_sq,
        "relative_mode_frequency_squared_over_hubble_squared": mu_sq / hubble_sq - Fraction(9, 4),
        "common_tensor_source_residue": common, "relative_tensor_source_residue": relative,
        "g_and_f_relative_to_common_tt_residue_ratios": (relative[0][0] / common[0][0], relative[1][1] / common[1][1]),
    }


def replay():
    return {
        "reference_beta": REFERENCE_BETA,
        "proportional_branches": [proportional_branch(q) for q in (Fraction(1, 2), Fraction(1), Fraction(2))],
        "relative_envelope_after_four_e_folds": exp(-6),
        "same_mass_and_mixing_different_curvature_beta": CURVATURE_CONTROL_BETA,
        "same_mass_and_mixing_different_curvature_branch": proportional_branch(2, CURVATURE_CONTROL_BETA),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, sort_keys=True, default=str, allow_nan=False))
