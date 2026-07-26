#!/usr/bin/env python3
"""Independent exact audit of a qutrit counterexample to the CQC conjecture.

The calculation is deliberately rebuilt from the two-qubit Pauli expansion;
it does not import any numerical-search code.
"""

from __future__ import annotations

import sympy as sp


def tensor(*matrices: sp.Matrix) -> sp.Matrix:
    result = sp.Matrix([[1]])
    for matrix in matrices:
        result = sp.kronecker_product(result, matrix)
    return result


def binary_entropy(argument: sp.Rational) -> sp.Expr:
    return -argument * sp.log(argument, 2) - (1 - argument) * sp.log(
        1 - argument, 2
    )


def classical_mutual_information(table: sp.Matrix) -> sp.Expr:
    rows = [sum(table[row, col] for col in range(table.cols))
            for row in range(table.rows)]
    columns = [sum(table[row, col] for row in range(table.rows))
               for col in range(table.cols)]
    return sp.simplify(
        sum(
            table[row, col]
            * sp.log(table[row, col] / (rows[row] * columns[col]), 2)
            for row in range(table.rows)
            for col in range(table.cols)
            if table[row, col] != 0
        )
    )


def measurement_table(
    state: sp.Matrix, basis_a: sp.Matrix, basis_b: sp.Matrix
) -> sp.Matrix:
    basis = tensor(basis_a, basis_b)
    rotated = sp.simplify(sp.conjugate(basis.T) * state * basis)
    return sp.Matrix(
        3,
        3,
        lambda row, col: sp.simplify(rotated[3 * row + col, 3 * row + col]),
    )


def main() -> None:
    sqrt = sp.sqrt
    imaginary = sp.I
    omega = (-1 + imaginary * sqrt(3)) / 2

    pauli_x = sp.Matrix([[0, 1], [1, 0]])
    pauli_y = sp.Matrix([[0, -imaginary], [imaginary, 0]])
    pauli_z = sp.diag(1, -1)
    paulis = (pauli_x, pauli_y, pauli_z)

    u_rotation = sp.Matrix(
        [
            [-1 / (2 * sqrt(3)), -1 / sqrt(6), sqrt(3) / 2],
            [-sp.Rational(1, 2), -1 / sqrt(2), -sp.Rational(1, 2)],
            [sqrt(sp.Rational(2, 3)), -1 / sqrt(3), 0],
        ]
    )
    r_rotation = sp.Matrix(
        [
            [1 / sqrt(3), 0, sqrt(sp.Rational(2, 3))],
            [sqrt(sp.Rational(2, 3)), 0, -1 / sqrt(3)],
            [0, 1, 0],
        ]
    )
    correlation = sp.simplify(
        u_rotation
        * sp.diag(sp.Rational(3, 4), sp.Rational(1, 2), -sp.Rational(3, 8))
        * r_rotation
    )

    tau = sp.eye(4)
    for row in range(3):
        for col in range(3):
            tau += correlation[row, col] * tensor(paulis[row], paulis[col])
    tau = sp.simplify(tau / 4)

    isometry_a = sp.Matrix(
        [
            [1 / sqrt(2), 0],
            [0, 1],
            [omega / sqrt(2), 0],
        ]
    )
    isometry_b = sp.Matrix(
        [
            [1 / sqrt(2), 0],
            [1 / sqrt(2), 0],
            [0, 1],
        ]
    )
    embedding = tensor(isometry_a, isometry_b)
    state = sp.simplify(embedding * tau * sp.conjugate(embedding.T))

    identity = sp.eye(3)
    fourier = sp.Matrix(
        3, 3, lambda row, col: omega ** (row * col) / sqrt(3)
    )
    table_z = measurement_table(state, identity, identity)
    table_x = measurement_table(state, fourier, fourier)

    target = sp.Matrix(
        [
            [sp.Rational(5, 48), sp.Rational(5, 48), sp.Rational(1, 24)],
            [sp.Rational(1, 24), sp.Rational(1, 24), sp.Rational(5, 12)],
            [sp.Rational(5, 48), sp.Rational(5, 48), sp.Rational(1, 24)],
        ]
    )

    assert sp.simplify(u_rotation * u_rotation.T) == sp.eye(3)
    assert sp.simplify(r_rotation * r_rotation.T) == sp.eye(3)
    assert sp.simplify(u_rotation.det()) == 1
    assert sp.simplify(r_rotation.det()) == 1
    assert sp.simplify(sp.conjugate(isometry_a.T) * isometry_a) == sp.eye(2)
    assert sp.simplify(sp.conjugate(isometry_b.T) * isometry_b) == sp.eye(2)
    assert sp.simplify(sp.trace(tau)) == 1
    assert sp.simplify(sp.trace(state)) == 1
    assert table_z == target

    # The Fourier table may differ only by relabelling its outcomes.
    sorted_z = sorted(sp.simplify(value) for value in table_z)
    sorted_x = sorted(sp.simplify(value) for value in table_x)
    assert sorted_x == sorted_z

    eigenvalues = sorted(
        [sp.Rational(21, 32), sp.Rational(7, 32),
         sp.Rational(3, 32), sp.Rational(1, 32)]
    )
    assert sorted(tau.eigenvals().keys()) == eigenvalues
    assert all(value >= 0 for value in eigenvalues)

    measured = sp.simplify(1 - binary_entropy(sp.Rational(5, 6)))
    assert sp.simplify(classical_mutual_information(table_z) - measured) == 0
    assert sp.simplify(classical_mutual_information(table_x) - measured) == 0

    quantum = sp.simplify(
        2
        - binary_entropy(sp.Rational(7, 8))
        - binary_entropy(sp.Rational(3, 4))
    )
    violation = sp.simplify(2 * measured - quantum)
    numerator = 2**72 * 5**40
    denominator = 3**66 * 7**21
    integer_margin = numerator - denominator
    assert integer_margin > 0

    print("T =")
    sp.print_latex(correlation)
    print("Z table =", table_z)
    print("X table =", table_x)
    print("nonzero spectrum =", eigenvalues)
    print("I_Z = I_X =", sp.N(measured, 18))
    print("I(A:B) =", sp.N(quantum, 18))
    print("CQC violation =", sp.N(violation, 18), "bits")
    print("2^(24*violation) numerator =", numerator)
    print("2^(24*violation) denominator =", denominator)
    print("integer margin =", integer_margin)


if __name__ == "__main__":
    main()
