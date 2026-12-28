"""Exact arithmetic for the fixed ``Z[sqrt(2)]`` Iwahori alphabet.

The symbolic global theorem is proved in
the accompanying paper.  This module supplies the
bounded quadratic-integer, complement, residue, and Smith regressions.
"""

from __future__ import annotations

from dataclasses import dataclass

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


@dataclass(frozen=True)
class QuadraticInteger:
    """An exact element ``a+b*sqrt(2)`` of ``Z[sqrt(2)]``."""

    a: int
    b: int = 0

    def __add__(self, other: "QuadraticInteger") -> "QuadraticInteger":
        return QuadraticInteger(self.a + other.a, self.b + other.b)

    def __neg__(self) -> "QuadraticInteger":
        return QuadraticInteger(-self.a, -self.b)

    def __sub__(self, other: "QuadraticInteger") -> "QuadraticInteger":
        return self + (-other)

    def __mul__(self, other: "QuadraticInteger") -> "QuadraticInteger":
        return QuadraticInteger(
            self.a * other.a + 2 * self.b * other.b,
            self.a * other.b + self.b * other.a,
        )

    def __pow__(self, exponent: int) -> "QuadraticInteger":
        if exponent < 0:
            raise ValueError("use unit_power for negative unit exponents")
        result = ONE
        base = self
        power = exponent
        while power:
            if power & 1:
                result = result * base
            base = base * base
            power //= 2
        return result

    @property
    def norm(self) -> int:
        """Return the field norm to ``Z``."""

        return self.a * self.a - 2 * self.b * self.b

    def evaluate_mod(self, root: int, modulus: int) -> int:
        """Evaluate at a chosen modular square root of two."""

        return (self.a + self.b * root) % modulus


ZERO = QuadraticInteger(0)
ONE = QuadraticInteger(1)
SQRT2 = QuadraticInteger(0, 1)
PI = QuadraticInteger(3, 1)
PI_CONJUGATE = QuadraticInteger(3, -1)
EPSILON = QuadraticInteger(1, 1)
EPSILON_INVERSE = QuadraticInteger(-1, 1)

IwahoriMatrix = tuple[
    QuadraticInteger,
    QuadraticInteger,
    QuadraticInteger,
    QuadraticInteger,
]


def unit_power(exponent: int) -> QuadraticInteger:
    """Return ``(1+sqrt(2))^exponent`` exactly for any integer exponent."""

    return EPSILON**exponent if exponent >= 0 else EPSILON_INVERSE ** (-exponent)


def hensel_sqrt2_mod_7_power(depth: int) -> int:
    """Return the root congruent to four modulo seven at precision ``7^depth``."""

    if depth < 1:
        raise ValueError("depth must be positive")
    root = 4
    modulus = 7
    for _ in range(1, depth):
        next_modulus = modulus * 7
        candidates = tuple(
            root + digit * modulus
            for digit in range(7)
            if (root + digit * modulus) ** 2 % next_modulus == 2
        )
        if len(candidates) != 1:
            raise AssertionError("Hensel root must lift uniquely")
        root = candidates[0]
        modulus = next_modulus
    return root


def multiplicative_order_mod(value: int, modulus: int) -> int:
    """Return the multiplicative order by a bounded exact loop."""

    if sp.gcd(value, modulus) != 1:
        raise ValueError("value must be a unit modulo the modulus")
    current = 1
    for order in range(1, modulus + 1):
        current = current * value % modulus
        if current == 1:
            return order
    raise AssertionError("multiplicative order exceeded finite group size")


def epsilon_order_mod_pi_power(depth: int) -> int:
    """Compute the order of epsilon in ``(O/(pi^depth))^x``."""

    modulus = 7**depth
    root = hensel_sqrt2_mod_7_power(depth)
    return multiplicative_order_mod(EPSILON.evaluate_mod(root, modulus), modulus)


def congruent_mod_pi_power(
    left: QuadraticInteger, right: QuadraticInteger, power: int
) -> bool:
    """Return whether two global integers agree modulo ``pi^power``."""

    if power < 1:
        raise ValueError("power must be positive")
    modulus = 7**power
    root = hensel_sqrt2_mod_7_power(power)
    return (left - right).evaluate_mod(root, modulus) == 0


def iwahori_multiply(left: IwahoriMatrix, right: IwahoriMatrix) -> IwahoriMatrix:
    """Multiply matrices stored as ``[[a,b],[pi*c,d]]``."""

    a, b, c, d = left
    e, f, g, h = right
    return (
        a * e + b * PI * g,
        a * f + b * h,
        c * e + d * g,
        PI * c * f + d * h,
    )


def iwahori_identity() -> IwahoriMatrix:
    """Return the identity in Iwahori coordinates."""

    return (ONE, ZERO, ZERO, ONE)


def iwahori_determinant(matrix: IwahoriMatrix) -> QuadraticInteger:
    """Return the determinant of ``[[a,b],[pi*c,d]]``."""

    a, b, c, d = matrix
    return a * d - b * PI * c


def global_affine_letter(digit: int) -> tuple[IwahoriMatrix, IwahoriMatrix]:
    """Return the noncanonical letter and normalized reverse complement."""

    if not 0 <= digit <= 6:
        raise ValueError("digit must lie between zero and six")
    a_unit = unit_power(digit)
    d_unit = unit_power(5 * digit)
    digit_element = QuadraticInteger(digit)
    letter = (
        PI * a_unit,
        d_unit * digit_element,
        ZERO,
        d_unit,
    )
    reverse = (
        unit_power(-digit),
        -(unit_power(-digit) * digit_element),
        ZERO,
        PI * unit_power(-5 * digit),
    )
    return letter, reverse


def word_and_reverse(digits: tuple[int, ...]) -> tuple[IwahoriMatrix, IwahoriMatrix]:
    """Return a word and its complement in the required reversed order."""

    word = iwahori_identity()
    reverse = iwahori_identity()
    for digit in digits:
        letter, complement = global_affine_letter(digit)
        word = iwahori_multiply(word, letter)
        reverse = iwahori_multiply(complement, reverse)
    return word, reverse


def divide_by_pi(value: QuadraticInteger) -> QuadraticInteger:
    """Divide an element of the principal ideal ``(pi)`` exactly by ``pi``."""

    numerator = value * PI_CONJUGATE
    if numerator.a % 7 or numerator.b % 7:
        raise ValueError("quadratic integer is not divisible by pi")
    return QuadraticInteger(numerator.a // 7, numerator.b // 7)


def _adapted_order_basis(
    a_multiplicity: int, d_multiplicity: int
) -> tuple[tuple[QuadraticInteger, ...], ...]:
    rank = a_multiplicity + d_multiplicity + 4
    matrix_offset = a_multiplicity + d_multiplicity
    columns: list[tuple[QuadraticInteger, ...]] = []

    a_anchor = [ZERO] * rank
    for index in range(a_multiplicity):
        a_anchor[index] = ONE
    a_anchor[matrix_offset] = ONE
    columns.append(tuple(a_anchor))
    for index in range(a_multiplicity):
        deviation = [ZERO] * rank
        deviation[index] = PI
        columns.append(tuple(deviation))

    d_anchor = [ZERO] * rank
    for index in range(d_multiplicity):
        d_anchor[a_multiplicity + index] = ONE
    d_anchor[matrix_offset + 3] = ONE
    columns.append(tuple(d_anchor))
    for index in range(d_multiplicity):
        deviation = [ZERO] * rank
        deviation[a_multiplicity + index] = PI
        columns.append(tuple(deviation))

    upper = [ZERO] * rank
    upper[matrix_offset + 1] = ONE
    columns.append(tuple(upper))
    lower = [ZERO] * rank
    lower[matrix_offset + 2] = ONE
    columns.append(tuple(lower))
    return tuple(columns)


def _to_adapted_coordinates(
    vector: tuple[QuadraticInteger, ...],
    a_multiplicity: int,
    d_multiplicity: int,
) -> tuple[QuadraticInteger, ...]:
    matrix_offset = a_multiplicity + d_multiplicity
    matrix_a = vector[matrix_offset]
    matrix_d = vector[matrix_offset + 3]
    coordinates = [matrix_a]
    for index in range(a_multiplicity):
        coordinates.append(divide_by_pi(vector[index] - matrix_a))
    coordinates.append(matrix_d)
    for index in range(d_multiplicity):
        coordinates.append(
            divide_by_pi(vector[a_multiplicity + index] - matrix_d)
        )
    coordinates.extend((vector[matrix_offset + 1], vector[matrix_offset + 2]))
    return tuple(coordinates)


def _expand_o_linear_matrix(entries: tuple[tuple[QuadraticInteger, ...], ...]) -> sp.ImmutableMatrix:
    """Expand an O-linear matrix in the integral basis ``(1,sqrt(2))``."""

    rank = len(entries)
    result = sp.zeros(2 * rank, 2 * rank)
    for row in range(rank):
        for column in range(rank):
            value = entries[row][column]
            block = ((value.a, 2 * value.b), (value.b, value.a))
            for block_row in range(2):
                for block_column in range(2):
                    result[2 * row + block_row, 2 * column + block_column] = block[
                        block_row
                    ][block_column]
    return sp.ImmutableMatrix(result)


def global_word_left_matrix(
    digits: tuple[int, ...], a_multiplicity: int, d_multiplicity: int
) -> sp.ImmutableMatrix:
    """Return the integral left-action matrix of one lifted affine word."""

    if not digits:
        raise ValueError("word must be nonempty")
    if a_multiplicity < 0 or d_multiplicity < 0:
        raise ValueError("multiplicities must be nonnegative")
    word, _ = word_and_reverse(digits)
    a_scalar = ONE
    d_scalar = ONE
    for digit in digits:
        a_scalar = a_scalar * PI * unit_power(digit)
        d_scalar = d_scalar * unit_power(5 * digit)

    basis = _adapted_order_basis(a_multiplicity, d_multiplicity)
    matrix_offset = a_multiplicity + d_multiplicity
    o_columns: list[tuple[QuadraticInteger, ...]] = []
    for basis_vector in basis:
        matrix_input = tuple(basis_vector[matrix_offset:])
        matrix_output = iwahori_multiply(word, matrix_input)  # type: ignore[arg-type]
        output = [ZERO] * len(basis_vector)
        for index in range(a_multiplicity):
            output[index] = a_scalar * basis_vector[index]
        for index in range(d_multiplicity):
            ambient_index = a_multiplicity + index
            output[ambient_index] = d_scalar * basis_vector[ambient_index]
        output[matrix_offset:] = matrix_output
        o_columns.append(
            _to_adapted_coordinates(
                tuple(output), a_multiplicity, d_multiplicity
            )
        )
    entries = tuple(
        tuple(o_columns[column][row] for column in range(len(o_columns)))
        for row in range(len(o_columns))
    )
    return _expand_o_linear_matrix(entries)


def global_word_smith_diagonal(
    digits: tuple[int, ...], a_multiplicity: int, d_multiplicity: int
) -> tuple[int, ...]:
    """Return the abelian Smith diagonal of the lifted word cokernel."""

    matrix = global_word_left_matrix(digits, a_multiplicity, d_multiplicity)
    smith = smith_normal_form(matrix, domain=sp.ZZ)
    return tuple(abs(int(smith[index, index])) for index in range(smith.rows))


def expected_global_word_smith_diagonal(
    depth: int, a_multiplicity: int, d_multiplicity: int
) -> tuple[int, ...]:
    """Return the predicted diagonal for ``(O/(pi^b))^(2+m_a)``."""

    if depth < 1:
        raise ValueError("depth must be positive")
    rank_over_o = 4 + a_multiplicity + d_multiplicity
    nontrivial = 2 + a_multiplicity
    return (1,) * (2 * rank_over_o - nontrivial) + (7**depth,) * nontrivial
