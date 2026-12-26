#!/usr/bin/env python3
"""Exact arithmetic replay for the four-law contribution.

This producer verifies identities in Q(sqrt(30)), the scalar Euler
normalisation, all four frozen row diameters and radius constants, and
rational decimal enclosures. It does not certify the nonlinear Einstein
development or the physical posterior-limit theorem.

Run:
    python constants_producer.py

The default output is constants_results.json beside this script.
No external files or network sources are read.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s


def exact_zero(expr: s.Expr) -> None:
    assert s.simplify(expr) == 0, expr


def exact_positive(expr: s.Expr) -> None:
    assert s.simplify(expr).is_positive is True, expr


def decimal_bracket(fourth_power: s.Expr, digits: int = 16) -> dict:
    """Certify by rational fourth/eighth powers, not float comparisons."""
    value = s.N(fourth_power ** s.Rational(1, 4), digits + 60)
    scale = 10**digits
    base = int(s.floor(value * scale))
    lo = s.Rational(base, scale)
    hi = s.Rational(base + 1, scale)
    if fourth_power.is_Rational:
        low_residual = fourth_power - lo**4
        high_residual = hi**4 - fourth_power
        exact_positive(low_residual)
        exact_positive(high_residual)
        certificate_kind = "rational fourth powers"
    else:
        coefficient = s.simplify(fourth_power / s.sqrt(3))
        assert coefficient.is_Rational
        low_residual = 3 * coefficient**2 - lo**8
        high_residual = hi**8 - 3 * coefficient**2
        exact_positive(low_residual)
        exact_positive(high_residual)
        certificate_kind = "rational eighth powers"
    return {
        "lower": f"{base // scale}.{base % scale:0{digits}d}",
        "upper": f"{(base + 1) // scale}.{(base + 1) % scale:0{digits}d}",
        "width": str(s.Rational(1, scale)),
        "certificate": certificate_kind,
        "lower_positive_residual": str(low_residual),
        "upper_positive_residual": str(high_residual),
    }


def produce() -> dict:
    t, x, z = s.symbols("t x z", real=True)
    r = -11 + 2 * s.sqrt(30)
    alpha = 3 * (3 - r) / (21 + r)
    beta = 3 * (1 - r) ** 2 / (21 + r)
    p = -t**3 / (21 + r) + (17 + r) * t / (2 * (21 + r)) - s.Rational(1, 2)
    q_piece = (1 - r) / (2 * (21 + r)) * (
        x**3 - 3 * (1 + r) / (1 - r) * x**2 + 2 * x
    )

    exact_zero(r**2 + 22 * r + 1)
    exact_positive(-r)
    exact_positive(1 + r)
    exact_positive(alpha)
    exact_positive(beta)
    match_checks = []
    for order in range(3):
        exact_zero(s.diff(p, t, order).subs(t, 1) - s.diff(q_piece, x, order).subs(x, -1))
        exact_zero(
            r * s.diff(q_piece, x, order).subs(x, -1)
            - s.diff(q_piece, x, order).subs(x, 1)
        )
        match_checks.append(f"C^{order} at first and repeated knots")
    exact_zero(s.diff(q_piece, x, 3) - s.diff(p, t, 3) - alpha)
    exact_zero((r - 1) * s.diff(q_piece, x, 3) + beta)
    exact_zero(2 * p.subs(t, 0) + 1)
    exact_zero(s.diff(p, t, 2).subs(t, 0))

    # sum_{j>=1}(2j+1)^m z^{j-1}: repeatedly apply 2z d/dz+3.
    moment_series = 1 / (1 - z)
    moment_values = {}
    for order in range(1, 4):
        moment_series = s.simplify(2 * z * s.diff(moment_series, z) + 3 * moment_series)
        if order in (1, 3):
            moment_values[order] = s.simplify(
                2 * (-alpha + beta * moment_series.subs(z, r))
            )
    exact_zero(moment_values[1])
    exact_zero(moment_values[3] - 6)
    total_variation = s.simplify(2 * (alpha + beta / (1 + r)))
    exact_zero(total_variation - s.Rational(6, 5))
    kernel_norm = s.simplify(
        2
        * (
            -s.integrate(p, (t, 0, 1))
            + (
                -s.integrate(q_piece, (x, -1, 0))
                + s.integrate(q_piece, (x, 0, 1))
            )
            / (1 + r)
        )
    )
    exact_zero(kernel_norm - s.Rational(3, 4))
    sign_parameter = s.simplify(3 * (1 + r) / (1 - r))
    exact_positive(sign_parameter - 2)
    exact_positive(3 - sign_parameter)
    exact_positive(-p.subs(t, 1))
    exact_positive(s.diff(p, t).subs(t, 1))
    repair_matrix = s.Matrix([[1, 2, 3], [1, 4, 9], [1, 8, 27]])
    assert repair_matrix.det() == 12

    euler = t**3 / 6 - t**4 / 24 - t / 3
    euler_norm = s.Rational(5, 24)
    exact_zero(euler.subs(t, 0))
    exact_zero(euler.subs(t, 2))
    exact_zero(euler.subs(t, 1) + euler_norm)
    exact_zero(s.diff(euler, t, 3).subs(t, 0) - 1)
    exact_zero(s.diff(euler, t, 4) + 1)
    exact_zero(
        s.diff(euler, t) + (t - 1) * (t**2 - 2 * t - 2) / 6
    )
    exact_zero(euler_norm * total_variation - s.Rational(1, 4))
    exact_zero(euler_norm * total_variation + kernel_norm - 1)

    sig, tau, c = s.symbols("sigma tau c", positive=True)
    measured_coefficient = s.Rational(3, 10) * sig * tau
    optimum_fourth = s.Rational(6, 5) * sig * tau
    exact_zero(-3 * measured_coefficient + s.Rational(3, 4) * optimum_fourth)
    exact_zero(measured_coefficient / optimum_fourth - s.Rational(1, 4))
    exact_zero(measured_coefficient / optimum_fourth + s.Rational(3, 4) - 1)

    specifications = [
        ("fixed_axis", "One direction, one polarisation axis", s.Integer(1), s.Integer(1), s.Integer(2), "one_sense"),
        ("A", "One direction, arbitrary polarisation", s.Integer(1), 2 / s.sqrt(3), s.sqrt(3), "one_sense"),
        ("B", "Either sense on a line, or any plane direction", s.Integer(2), s.Integer(1), s.Integer(2), "opposite_senses"),
        ("C", "Collisions on one axis", s.Integer(2), 2 / s.sqrt(3), s.sqrt(3), "collision"),
    ]
    rows = []
    for key, label, sigma_value, tau_value, simplex_diameter, mechanism in specifications:
        fourth = s.simplify(optimum_fourth.subs({sig: sigma_value, tau: tau_value}))
        oscillation = s.simplify(s.Rational(5, 12) * fourth)
        if mechanism == "one_sense":
            row_diameter = s.simplify(2 * simplex_diameter * oscillation)
            physical_lower_fourth = s.simplify(2 / (4 * euler_norm * simplex_diameter))
        elif mechanism == "opposite_senses":
            row_diameter = s.simplify(2 * oscillation)
            physical_lower_fourth = s.simplify(2 / (4 * euler_norm))
        else:
            row_diameter = s.simplify(simplex_diameter * oscillation)
            physical_lower_fourth = s.simplify(2 / (2 * s.sqrt(3) * euler_norm))
        exact_zero(row_diameter - 2)
        exact_zero(physical_lower_fourth - fourth)
        rows.append(
            {
                "key": key,
                "class": label,
                "sigma": str(sigma_value),
                "tau": str(s.simplify(tau_value)),
                "fourth_power": str(fourth),
                "constant_60_digits": str(s.N(fourth ** s.Rational(1, 4), 60)),
                "upper_measured_coefficient": str(
                    s.simplify(measured_coefficient.subs({sig: sigma_value, tau: tau_value}))
                ),
                "upper_bias_coefficient": "3/4",
                "equality_row_diameter": str(row_diameter),
                "physical_lower_fourth_power": str(physical_lower_fourth),
                "decimal_enclosure": decimal_bracket(fourth),
            }
        )

    exact_positive(s.Rational(12, 5) - 4 * s.sqrt(3) / 5)
    exact_positive(s.Rational(12, 5) - s.Rational(32, 15))
    exact_zero(s.Rational(24, 5) / 4 - s.Rational(6, 5))
    return {
        "status": "PASS",
        "scope": "Exact scalar and four-row arithmetic only; analytic and physical proofs remain separate.",
        "scalar_rule": {
            "r": str(r),
            "positive_weight_constants": [str(s.simplify(alpha)), str(s.simplify(beta))],
            "matching_checks": match_checks,
            "moments_0_to_3": ["0", str(moment_values[1]), "0", str(moment_values[3])],
            "total_variation": str(total_variation),
            "kernel_L1_norm": str(kernel_norm),
            "moment_repair_determinant": str(repair_matrix.det()),
            "euler_sup_norm": str(euler_norm),
            "euler_third_derivative_at_zero": "1",
            "euler_fourth_derivative_absolute_value": "1",
            "measured_equality_contribution": "1/4",
            "bias_equality_contribution": "3/4",
            "scalar_constant_fourth_power": "24/5",
            "quartered_noise_fourth_power": "6/5",
        },
        "optimisation": {
            "radius_bound": "(3/10)*sigma*tau*c**(-3)+(3/4)*c",
            "optimal_scale_fourth_power": "(6/5)*sigma*tau",
            "optimal_value_equals_scale": True,
            "measured_fraction": "1/4",
            "bias_fraction": "3/4",
        },
        "rows": rows,
        "strict_common_direction_comparison": {
            "new_sharp_common_direction_fourth_power": "4*sqrt(3)/5",
            "older_pairwise_then_Jung_fourth_power": "32/15",
            "B_fourth_power": "12/5",
            "both_common_direction_bounds_strictly_below_B": True,
        },
        "interpretation": {
            "factors_are_independent_presence_flags": False,
            "factors_must_be_jointly_attained_in_one_compatible_cloud": True,
            "exactly_parallel_one_sense_row_is_wave_independent": True,
            "factor_two_response_is_near_aligned_fixed_phase_increment_limit": True,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or Path(__file__).with_name("constants_results.json")
    result = produce()
    result['si_example'] = {
        'D_per_second_cubed': '1/1000000000',
        'delta_seconds': '1/1000000000000000',
        'recovery_scale_seconds': 'sqrt(10)/100',
        'B_error_per_second_squared': '240**(1/4) * 10**(-11)',
        'B_error_mantissa_enclosure': decimal_bracket(s.Integer(240)),
        'timing_improvement_factor': '10000',
        'tide_improvement_factor': '10',
    }
    output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    print(f"PASS: scalar stencil, finite moments, four radius constants, four complete-row diameters.")
    print(f"Saved {output}")
    for row in result["rows"]:
        interval = row["decimal_enclosure"]
        print(f"{row['key']}: {interval['lower']} < C < {interval['upper']}")


if __name__ == "__main__":
    main()
