#!/usr/bin/env python3
"""Exact SymPy certificate for the qutrit CQC counterexample."""

from __future__ import annotations

import json
from fractions import Fraction

import sympy as sp


I = sp.I
Q = sp.Rational
sqrt = sp.sqrt


def assert_zero_matrix(matrix: sp.MatrixBase) -> None:
    simplified = matrix.applyfunc(sp.simplify)
    assert simplified == sp.zeros(*matrix.shape), simplified


def partial_traces(rho: sp.Matrix, d: int) -> tuple[sp.Matrix, sp.Matrix]:
    rho_a = sp.Matrix(
        d,
        d,
        lambda a, c: sp.simplify(
            sum(rho[a * d + b, c * d + b] for b in range(d))
        ),
    )
    rho_b = sp.Matrix(
        d,
        d,
        lambda b, e: sp.simplify(
            sum(rho[a * d + b, a * d + e] for a in range(d))
        ),
    )
    return rho_a, rho_b


def probability_table(
    rho: sp.Matrix,
    local_basis: sp.Matrix,
    d: int,
) -> sp.Matrix:
    product_basis = sp.kronecker_product(local_basis, local_basis)
    rotated = product_basis.conjugate().T * rho * product_basis
    return sp.Matrix(
        d,
        d,
        lambda a, b: sp.simplify(
            sp.expand_complex(rotated[a * d + b, a * d + b])
        ),
    )


def h2(value: sp.Rational) -> sp.Expr:
    return -value * sp.log(value, 2) - (1 - value) * sp.log(1 - value, 2)


def entropy(values: list[sp.Rational]) -> sp.Expr:
    return -sum(value * sp.log(value, 2) for value in values if value)


def classical_mi(table: sp.Matrix) -> sp.Expr:
    rows = [sum(table[row, col] for col in range(table.cols))
            for row in range(table.rows)]
    columns = [sum(table[row, col] for row in range(table.rows))
               for col in range(table.cols)]
    return sp.simplify(
        entropy(rows)
        + entropy(columns)
        - entropy(list(table))
    )


def entropy_power(
    values: list[Fraction], multiplier: int
) -> Fraction:
    """Return 2**(multiplier*H(values)) with integral exponents."""
    result = Fraction(1)
    for value in values:
        exponent = -multiplier * value
        assert exponent.denominator == 1
        result *= value ** exponent.numerator
    return result


def as_fraction(value: sp.Rational) -> Fraction:
    return Fraction(int(value.p), int(value.q))


def main() -> None:
    omega = -Q(1, 2) + I * sqrt(3) / 2
    v_a = sp.Matrix(
        [
            [1 / sqrt(2), 0],
            [0, 1],
            [omega / sqrt(2), 0],
        ]
    )
    v_b = sp.Matrix(
        [
            [1 / sqrt(2), 0],
            [1 / sqrt(2), 0],
            [0, 1],
        ]
    )
    assert_zero_matrix(v_a.conjugate().T * v_a - sp.eye(2))
    assert_zero_matrix(v_b.conjugate().T * v_b - sp.eye(2))

    sigma_x = sp.Matrix([[0, 1], [1, 0]])
    sigma_y = sp.Matrix([[0, -I], [I, 0]])
    sigma_z = sp.diag(1, -1)
    paulis = (sigma_x, sigma_y, sigma_z)

    u_rotation = sp.Matrix(
        [
            [-1 / (2 * sqrt(3)), -1 / sqrt(6), sqrt(3) / 2],
            [-Q(1, 2), -1 / sqrt(2), -Q(1, 2)],
            [sqrt(Q(2, 3)), -1 / sqrt(3), 0],
        ]
    )
    r_rotation = sp.Matrix(
        [
            [1 / sqrt(3), 0, sqrt(Q(2, 3))],
            [sqrt(Q(2, 3)), 0, -1 / sqrt(3)],
            [0, 1, 0],
        ]
    )
    assert_zero_matrix(u_rotation.T * u_rotation - sp.eye(3))
    assert_zero_matrix(r_rotation.T * r_rotation - sp.eye(3))
    assert sp.simplify(u_rotation.det()) == 1
    assert sp.simplify(r_rotation.det()) == 1

    diagonal_correlation = sp.diag(Q(3, 4), Q(1, 2), -Q(3, 8))
    correlation = (u_rotation * diagonal_correlation * r_rotation).applyfunc(
        sp.simplify
    )
    expected_correlation = sp.Matrix(
        [
            [-Q(7, 24), -3 * sqrt(3) / 16, -sqrt(2) / 24],
            [-7 * sqrt(3) / 24, Q(3, 16), -sqrt(6) / 24],
            [sqrt(2) / 12, 0, Q(2, 3)],
        ]
    )
    assert_zero_matrix(correlation - expected_correlation)

    tau = sp.eye(4)
    for row in range(3):
        for column in range(3):
            tau += correlation[row, column] * sp.kronecker_product(
                paulis[row], paulis[column]
            )
    tau = (tau / 4).applyfunc(sp.simplify)
    assert_zero_matrix(tau - tau.conjugate().T)
    assert sp.simplify(sp.trace(tau)) == 1

    variable = sp.symbols("lambda")
    spectrum = (Q(21, 32), Q(7, 32), Q(3, 32), Q(1, 32))
    expected_polynomial = sp.prod(variable - value for value in spectrum)
    characteristic = tau.charpoly(variable).as_expr()
    assert sp.simplify(characteristic - expected_polynomial) == 0

    embedding = sp.kronecker_product(v_a, v_b)
    assert_zero_matrix(embedding.conjugate().T * embedding - sp.eye(4))
    rho = (embedding * tau * embedding.conjugate().T).applyfunc(sp.simplify)
    assert_zero_matrix(rho - rho.conjugate().T)
    assert sp.simplify(sp.trace(rho)) == 1

    rho_a, rho_b = partial_traces(rho, 3)
    assert_zero_matrix(rho_a - v_a * v_a.conjugate().T / 2)
    assert_zero_matrix(rho_b - v_b * v_b.conjugate().T / 2)

    identity = sp.eye(3)
    fourier = sp.Matrix(
        3,
        3,
        lambda row, column: omega ** (row * column) / sqrt(3),
    )
    assert_zero_matrix(fourier.conjugate().T * fourier - sp.eye(3))
    for row in range(3):
        for column in range(3):
            assert sp.simplify(
                sp.expand_complex(
                    fourier[row, column]
                    * sp.conjugate(fourier[row, column])
                )
                - Q(1, 3)
            ) == 0

    p_z = probability_table(rho, identity, 3)
    p_x = probability_table(rho, fourier, 3)
    expected_z = sp.Matrix(
        [
            [Q(5, 48), Q(5, 48), Q(1, 24)],
            [Q(1, 24), Q(1, 24), Q(5, 12)],
            [Q(5, 48), Q(5, 48), Q(1, 24)],
        ]
    )
    expected_x = sp.Matrix(
        [
            [Q(1, 24), Q(5, 48), Q(5, 48)],
            [Q(1, 24), Q(5, 48), Q(5, 48)],
            [Q(5, 12), Q(1, 24), Q(1, 24)],
        ]
    )
    assert_zero_matrix(p_z - expected_z)
    assert_zero_matrix(p_x - expected_x)
    assert sp.simplify(sum(p_z)) == 1
    assert sp.simplify(sum(p_x)) == 1

    measured_mi = 1 - h2(Q(5, 6))
    assert sp.simplify(classical_mi(p_z) - measured_mi) == 0
    assert sp.simplify(classical_mi(p_x) - measured_mi) == 0
    quantum_mi = 2 - h2(Q(7, 8)) - h2(Q(3, 4))
    delta = sp.simplify(2 * measured_mi - quantum_mi)

    base_ratio = (
        entropy_power([Fraction(7, 8), Fraction(1, 8)], 24)
        * entropy_power([Fraction(3, 4), Fraction(1, 4)], 24)
        / entropy_power([Fraction(5, 6), Fraction(1, 6)], 48)
    )
    numerator = 2**72 * 5**40
    denominator = 3**66 * 7**21
    expected_base_ratio = Fraction(numerator, denominator)
    assert base_ratio == expected_base_ratio
    assert numerator > denominator

    # A full-rank exact variant removes any possible support objection.
    rho_full = (Q(9, 10) * rho + sp.eye(9) / 90).applyfunc(sp.simplify)
    assert_zero_matrix(rho_full - rho_full.conjugate().T)
    p_z_full = probability_table(rho_full, identity, 3)
    p_x_full = probability_table(rho_full, fourier, 3)
    expected_z_full = (Q(9, 10) * p_z + sp.ones(3) / 90).applyfunc(
        sp.simplify
    )
    expected_x_full = (Q(9, 10) * p_x + sp.ones(3) / 90).applyfunc(
        sp.simplify
    )
    assert_zero_matrix(p_z_full - expected_z_full)
    assert_zero_matrix(p_x_full - expected_x_full)

    full_spectrum = [
        Q(1733, 2880),
        Q(599, 2880),
        Q(275, 2880),
        Q(113, 2880),
    ] + [Q(1, 90)] * 5
    full_marginal = [Q(29, 60), Q(29, 60), Q(1, 30)]
    row_full = [sum(p_z_full[row, col] for col in range(3))
                for row in range(3)]
    col_full = [sum(p_z_full[row, col] for row in range(3))
                for col in range(3)]
    row_x_full = [sum(p_x_full[row, col] for col in range(3))
                  for row in range(3)]
    col_x_full = [sum(p_x_full[row, col] for row in range(3))
                  for col in range(3)]
    flat_full = list(p_z_full)
    assert sorted(row_full) == sorted(row_x_full)
    assert sorted(col_full) == sorted(col_x_full)
    assert sorted(flat_full) == sorted(list(p_x_full))

    # Keep these logarithmic expressions unevaluated.  The sign is certified
    # below by a rational power identity, avoiding symbolic-log heuristics.
    full_quantum_mi = (
        2 * entropy(full_marginal) - entropy(full_spectrum)
    )
    full_measured_mi = (
        entropy(row_full) + entropy(col_full) - entropy(flat_full)
    )
    full_delta = 2 * full_measured_mi - full_quantum_mi

    exponent = 2880
    full_ratio = (
        entropy_power([as_fraction(v) for v in row_full], 2 * exponent)
        * entropy_power([as_fraction(v) for v in col_full], 2 * exponent)
        * entropy_power([as_fraction(v) for v in full_spectrum], exponent)
        / entropy_power([as_fraction(v) for v in flat_full], 2 * exponent)
        / entropy_power([as_fraction(v) for v in full_marginal], 2 * exponent)
    )
    expected_full_ratio = Fraction(
        2**10912 * 5**3450 * 7**1120 * 139**2224 * 151**2416,
        11**275 * 31**5952 * 113**113 * 599**599 * 1733**1733,
    )
    assert full_ratio == expected_full_ratio
    assert full_ratio > 1

    report = {
        "status": "exact CQC counterexample verified",
        "dimension_A": 3,
        "dimension_B": 3,
        "nonzero_spectrum": [str(value) for value in spectrum],
        "P_Z": [
            [str(p_z[row, column]) for column in range(3)]
            for row in range(3)
        ],
        "P_X": [
            [str(p_x[row, column]) for column in range(3)]
            for row in range(3)
        ],
        "I_Z_bits": str(sp.N(measured_mi, 30)),
        "I_X_bits": str(sp.N(measured_mi, 30)),
        "I_quantum_bits": str(sp.N(quantum_mi, 30)),
        "violation_bits": str(sp.N(delta, 30)),
        "power_certificate": (
            "2^(24 Delta) = 2^72*5^40/(3^66*7^21)"
        ),
        "integer_numerator": str(numerator),
        "integer_denominator": str(denominator),
        "positive_integer_difference": str(numerator - denominator),
        "full_rank_violation_bits": str(sp.N(full_delta, 30)),
        "full_rank_power_certificate": (
            "2^(2880 Delta_full) = "
            "2^10912*5^3450*7^1120*139^2224*151^2416/"
            "(11^275*31^5952*113^113*599^599*1733^1733)"
        ),
        "full_rank_exact_ratio_greater_than_one": full_ratio > 1,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
