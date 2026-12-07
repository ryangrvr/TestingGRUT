"""Scalar checks of the two frozen bimetric actions and the GR trace test."""

from fractions import Fraction
import json

import sympy as sp

from two_metric_replay import CURVATURE_CONTROL_BETA, REFERENCE_BETA, proportional_branch


Y = sp.Symbol("y", positive=True)
MODELS = {"reference": REFERENCE_BETA, "matched_curvature_control": CURVATURE_CONTROL_BETA}
VACUUM_RATIOS = (Fraction(1, 2), Fraction(1), Fraction(2))


def vacuum_scalar_response(q, beta):
    background = proportional_branch(q, beta)
    q = background["metric_ratio_q"]
    hubble = background["hubble_g_squared_over_m_squared"]
    mass = background["fp_mass_squared_over_m_squared"]
    margin = mass - 2 * hubble
    result = {
        "y": q,
        "hubble_squared_over_m_squared": hubble,
        "mass_squared_over_m_squared": mass,
        "higuchi_margin_over_m_squared": margin,
        "scalar_kinetic_coefficient_over_M_minus_squared_m_fourth": 3 * mass * margin / 4,
        "formal_scalar_characteristic_speed_squared": 1,
        "linear_scalar_vacuum_pass": margin > 0,
    }
    if margin > 0:
        # Source only g. GR uses the same background and common tensor pole.
        common_curvature = -1 / (1 + q**2)
        total_curvature = common_curvature + q**2 * 2 * hubble / ((1 + q**2) * margin)
        result.update({
            "relative_metric_trace_per_source_trace_over_M_squared_m_squared": -2 / (3 * margin),
            "g_curvature_per_source_trace_over_M_squared": total_curvature,
            "gr_curvature_per_source_trace_over_M_squared": common_curvature,
            "g_to_gr_curvature_response_ratio": total_curvature / common_curvature,
        })
    return result


def general_scalar_speed(y, j, dj, relative_lapse, kinetic, hubble_squared):
    """De Felice et al. Eq. (4.46) with equal Planck masses and zero spatial curvature."""
    gamma = y * j + (relative_lapse - 1) * y**2 * dj / 2
    interaction = (1 + 1 / y**2) * (4 * gamma - y * j * (relative_lapse + 1))
    return interaction / (3 * kinetic) + (relative_lapse - 4 * hubble_squared * gamma / (y * j * kinetic)) / 3


def one_matter_background(beta):
    b0, b1, b2, b3, b4 = map(sp.Rational, beta)
    j = b1 + 2 * b2 * Y + b3 * Y**2
    f_term = b4 * Y**2 + 3 * b3 * Y + 3 * b2 + b1 / Y
    g_term = b0 + 3 * b1 * Y + 3 * b2 * Y**2 + b3 * Y**3
    density = sp.factor(f_term - g_term)
    density_derivative = sp.diff(density, Y)
    hubble = f_term / 3
    y_prime = -3 * density / density_derivative
    lapse = 1 + y_prime / Y
    kinetic = -Y * density_derivative / 3
    assert sp.cancel(kinetic - ((Y + 1 / Y) * j - 2 * hubble)) == 0
    # Substitute the dust continuity equation into Eq. (38) of Akrami et al.
    # The rewritten square-over-density term also has a regular vacuum limit.
    first = 1 + (j + Y * sp.diff(j, Y)) * y_prime / (3 * Y * j)
    second = (1 + Y**2) * (b1 - b3 * Y**2) * 3 * density / (Y**3 * density_derivative**2)
    speed = sp.factor(first - second)
    independent = general_scalar_speed(Y, j, sp.diff(j, Y), lapse, kinetic, hubble)
    assert sp.cancel(speed - independent) == 0
    return {
        "density": density, "density_derivative": density_derivative, "hubble": hubble,
        "relative_lapse": lapse, "kinetic": kinetic, "scalar_speed": speed,
    }


def isolated_root(expression, lower, upper):
    numerator, denominator = sp.cancel(expression).as_numer_denom()
    poly = sp.Poly(numerator, Y)
    assert poly.count_roots(lower, upper) == 1
    assert sp.Poly(denominator, Y).count_roots(lower, upper) == 0
    brackets = poly.intervals(inf=lower, sup=upper, eps=sp.Rational(1, 10**22))
    ((left, right), multiplicity), = brackets
    assert multiplicity == 1
    return (left + right) / 2


def one_matter_checks(beta):
    model = one_matter_background(beta)
    crossing = isolated_root(model["scalar_speed"], 0, sp.Rational(1, 2))
    # The stationary point bounds the large-y continuation of the q=2 vacuum.
    fold = isolated_root(model["density_derivative"], sp.Rational(5, 4), 2)
    samples = []
    for y in (sp.Rational(1, 10), sp.Rational(1, 4), sp.Rational(7, 4)):
        samples.append({"y": str(y), **{name: str(expr.subs(Y, y)) for name, expr in model.items()
                                       if name in ("density", "hubble", "kinetic", "scalar_speed")}})
    return {
        "density_polynomial": str(model["density"]),
        "gradient_expression": str(model["scalar_speed"]),
        "early_dust_speed_squared_limit": str(sp.limit(model["scalar_speed"], Y, 0, dir="+")),
        "scalar_speed_at_each_positive_margin_vacuum": [
            str(model["scalar_speed"].subs(Y, q)) for q in (sp.Rational(1, 2), sp.Integer(2))
        ],
        "gradient_zero_small_y": float(crossing),
        "gradient_zero_small_y_density_over_m_squared_M_squared": float(model["density"].subs(Y, crossing)),
        "gradient_zero_small_y_hubble_squared_over_m_squared": float(model["hubble"].subs(Y, crossing)),
        "large_y_maximum_density_y": float(fold),
        "large_y_maximum_density_over_m_squared_M_squared": float(model["density"].subs(Y, fold)),
        "large_y_fold_hubble_squared_over_m_squared": float(model["hubble"].subs(Y, fold)),
        "large_y_fold_hubble_squared_slope_in_y": float(sp.diff(model["hubble"], Y).subs(Y, fold)),
        "two_gradient_formulas_agree_symbolically": True,
        "samples": samples,
    }


def matched_two_matter_check(q, beta, w):
    """Exactly proportional backgrounds with matched fluids and constant y."""
    q, w = Fraction(q), Fraction(w)
    vacuum = proportional_branch(q, beta)
    h0 = vacuum["hubble_g_squared_over_m_squared"]
    margin = vacuum["higuchi_margin_over_m_squared"]
    assert margin > 0 and 0 <= w < 1
    # rho_f=rho_g/q^2 and p_f=w*rho_f. Use the regular B in De Felice
    # Eq. (4.42), which avoids the zero/zero quotient at common lapse.
    x = sp.Symbol("x", positive=True)
    kinetic = margin + (Fraction(1, 3) + w) * x
    simplest = (3 * margin + (w - 1) * x) / (3 * margin + (1 + 3 * w) * x)
    j = beta[1] + 2 * beta[2] * q + beta[3] * q**2
    independent = general_scalar_speed(q, j, 2 * beta[2] + 2 * beta[3] * q, 1, kinetic, h0 + x / 3)
    assert sp.cancel(simplest - independent) == 0
    witness = 9 * margin
    return {
        "y": q,
        "w": w,
        "critical_density_over_m_squared_M_squared": 3 * margin / (1 - w),
        "limiting_scalar_speed_squared": (w - 1) / (1 + 3 * w),
        "witness_density_over_m_squared_M_squared": witness,
        "witness_hubble_squared_over_m_squared": h0 + witness / 3,
        "witness_kinetic_over_m_squared": str(kinetic.subs(x, witness)),
        "witness_scalar_speed_squared": str(simplest.subs(x, witness)),
    }


def consistent_thermal_lapse_check():
    # Different proper lapses for the two source sectors on a proportional
    # background. Compare consistently converted heat and temperature.
    beta_killing, heat_killing = Fraction(2, 3), Fraction(9, 8)
    lapse_g = (Fraction(3, 5), Fraction(4, 5))
    q = Fraction(2)
    lapse_f = tuple(q * lapse for lapse in lapse_g)
    def normalize(lapse):
        return (beta_killing * lapse) * (heat_killing / lapse)

    return {
        "q": q,
        "g_normalized_costs": tuple(normalize(lapse) for lapse in lapse_g),
        "f_normalized_costs": tuple(normalize(lapse) for lapse in lapse_f),
        "mixed_clock_and_heat_normalized_costs": tuple(
            (beta_killing * g) * (heat_killing / f) for g, f in zip(lapse_g, lapse_f, strict=True)
        ),
        "clock_double_ratio_outer_over_inner": (lapse_f[1] / lapse_g[1]) / (lapse_f[0] / lapse_g[0]),
    }


def run():
    return {
        "models": {
            name: {
                "beta": beta,
                "vacuum_scalar": [vacuum_scalar_response(q, beta) for q in VACUUM_RATIOS],
                "g_only_dust": one_matter_checks(beta),
                "matched_two_sector_fluids": [
                    matched_two_matter_check(q, beta, w) for q in (Fraction(1, 2), Fraction(2))
                    for w in (Fraction(0), Fraction(1, 3))
                ],
            }
            for name, beta in MODELS.items()
        },
        "operational_thermal_lapse_control": consistent_thermal_lapse_check(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), default=str, indent=2, sort_keys=True, allow_nan=False))
