"""Fixed exact audit for the conductor-three Iwahori digit alphabet.

The structural all-depth theorem is proved in
the accompanying paper.  This module only supplies a
bounded regression certificate for the canonical ``Z_3`` alphabet.
"""

from __future__ import annotations

from itertools import product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ


Matrix2 = tuple[tuple[int, int], tuple[int, int]]


def _multiply(left: Matrix2, right: Matrix2) -> Matrix2:
    return (
        (
            left[0][0] * right[0][0] + left[0][1] * right[1][0],
            left[0][0] * right[0][1] + left[0][1] * right[1][1],
        ),
        (
            left[1][0] * right[0][0] + left[1][1] * right[1][0],
            left[1][0] * right[0][1] + left[1][1] * right[1][1],
        ),
    )


def _power(matrix: Matrix2, exponent: int) -> Matrix2:
    answer: Matrix2 = ((1, 0), (0, 1))
    base = matrix
    remaining = exponent
    while remaining:
        if remaining & 1:
            answer = _multiply(answer, base)
        base = _multiply(base, base)
        remaining //= 2
    return answer


def _iwahori_left_matrix(word: Matrix2, prime: int) -> sp.ImmutableMatrix:
    """Left multiplication in the basis ``E11,E12,pE21,E22``."""

    a, b = word[0]
    lower, d = word[1]
    if lower % prime:
        raise ValueError("matrix is not in the integral Iwahori order")
    c = lower // prime
    return sp.ImmutableMatrix(
        (
            (a, 0, prime * b, 0),
            (0, a, 0, b),
            (c, 0, d, 0),
            (0, prime * c, 0, d),
        )
    )


def _smith_diagonal(matrix: sp.MatrixBase) -> tuple[int, ...]:
    smith = smith_normal_form(matrix, domain=ZZ)
    return tuple(
        abs(int(smith[index, index])) for index in range(min(smith.shape))
    )


def ternary_iwahori_digit_audit(
    max_word_depth: int = 5,
    application_depth: int = 12,
) -> dict[str, object]:
    """Audit the canonical three-letter Iwahori alphabet within fixed bounds."""

    word_depth = int(max_word_depth)
    app_depth = int(application_depth)
    if word_depth < 1 or word_depth > 7:
        raise ValueError("max_word_depth must be between one and seven")
    if app_depth < 1 or app_depth > 32:
        raise ValueError("application_depth must be between one and 32")

    prime = 3
    identity: Matrix2 = ((1, 0), (0, 1))
    letters: tuple[Matrix2, ...] = tuple(
        ((prime, digit), (0, 1)) for digit in range(prime)
    )
    reverse_letters: tuple[Matrix2, ...] = tuple(
        ((1, -digit), (0, prime)) for digit in range(prime)
    )
    infinity_letters: tuple[Matrix2, ...] = tuple(
        ((1, 0), (prime * digit, prime)) for digit in range(prime)
    )
    infinity_reverse_letters: tuple[Matrix2, ...] = tuple(
        ((prime, 0), (-prime * digit, 1)) for digit in range(prime)
    )

    scalar_prime: Matrix2 = ((prime, 0), (0, prime))
    letter_checks = []
    for digit, (letter, reverse) in enumerate(
        zip(letters, reverse_letters, strict=True)
    ):
        letter_checks.append(
            {
                "digit": digit,
                "in_iwahori_order": (
                    letter[1][0] % prime == 0
                    and reverse[1][0] % prime == 0
                ),
                "determinant": prime,
                "two_sided_reverse_complement": (
                    _multiply(letter, reverse) == scalar_prime
                    and _multiply(reverse, letter) == scalar_prime
                ),
                "residue_ball": digit,
            }
        )
    if not all(
        check["in_iwahori_order"] and check["two_sided_reverse_complement"]
        for check in letter_checks
    ):
        raise AssertionError("a ternary Iwahori letter check failed")

    levels: dict[int, dict[str, object]] = {}
    for length in range(1, word_depth + 1):
        modulus = prime**length
        residues: set[int] = set()
        smith_profiles: set[tuple[int, ...]] = set()
        infinity_smith_profiles: set[tuple[int, ...]] = set()
        reverse_failures = 0
        formula_failures = 0
        for digits in product(range(prime), repeat=length):
            word = identity
            for digit in digits:
                word = _multiply(word, letters[digit])
            reverse = identity
            for digit in reversed(digits):
                reverse = _multiply(reverse, reverse_letters[digit])

            residue = sum(
                digit * prime**index for index, digit in enumerate(digits)
            )
            residues.add(residue)
            expected_word: Matrix2 = ((modulus, residue), (0, 1))
            expected_reverse: Matrix2 = ((1, -residue), (0, modulus))
            scalar: Matrix2 = ((modulus, 0), (0, modulus))
            formula_failures += word != expected_word
            formula_failures += reverse != expected_reverse
            reverse_failures += _multiply(word, reverse) != scalar
            reverse_failures += _multiply(reverse, word) != scalar
            smith_profiles.add(_smith_diagonal(_iwahori_left_matrix(word, prime)))

            infinity_word = identity
            for digit in digits:
                infinity_word = _multiply(infinity_word, infinity_letters[digit])
            infinity_reverse = identity
            for digit in reversed(digits):
                infinity_reverse = _multiply(
                    infinity_reverse, infinity_reverse_letters[digit]
                )
            expected_infinity_word: Matrix2 = (
                (1, 0),
                (prime * residue, modulus),
            )
            expected_infinity_reverse: Matrix2 = (
                (modulus, 0),
                (-prime * residue, 1),
            )
            formula_failures += infinity_word != expected_infinity_word
            formula_failures += infinity_reverse != expected_infinity_reverse
            reverse_failures += _multiply(infinity_word, infinity_reverse) != scalar
            reverse_failures += _multiply(infinity_reverse, infinity_word) != scalar
            infinity_smith_profiles.add(
                _smith_diagonal(_iwahori_left_matrix(infinity_word, prime))
            )

        expected_residues = set(range(modulus))
        checks = {
            "complete_residue_partition": residues == expected_residues,
            "word_formulas": formula_failures == 0,
            "reverse_complements": reverse_failures == 0,
            "pure_primary_smith_profile": smith_profiles
            == {(1, 1, modulus, modulus)}
            and infinity_smith_profiles == {(1, 1, modulus, modulus)},
        }
        if not all(checks.values()):
            failed = tuple(name for name, passed in checks.items() if not passed)
            raise AssertionError(f"Iwahori word audit failed: {failed}")
        levels[length] = {
            "words_checked": prime**length,
            "distinct_residue_cells": len(residues),
            "expected_cells": modulus,
            "smith_profiles": tuple(sorted(smith_profiles)),
            "infinity_smith_profiles": tuple(sorted(infinity_smith_profiles)),
            "checks": checks,
        }

    stable_matrix: Matrix2 = ((3, 4), (0, 1))
    fixed_cokernel_class: Matrix2 = ((0, 1), (0, 0))
    application: dict[int, dict[str, object]] = {}
    for length in range(1, app_depth + 1):
        modulus = prime**length
        residue = modulus - 2
        digits = tuple((1,)) + tuple(2 for _ in range(length - 1))
        word: Matrix2 = ((modulus, residue), (0, 1))
        matrix_power = _power(stable_matrix, length)
        quotient: Matrix2 = ((1, 1), (0, 1))
        checks = {
            "stable_line_truncation": (-2 - residue) % modulus == 0,
            "digit_formula": residue
            == sum(digit * prime**index for index, digit in enumerate(digits)),
            "power_formula": matrix_power
            == ((modulus, 2 * modulus - 2), (0, 1)),
            "exact_iwahori_divisibility": _multiply(word, quotient)
            == matrix_power,
            "weak_not_strong": (
                _multiply(fixed_cokernel_class, stable_matrix)
                == fixed_cokernel_class
                and 1 % modulus != 0
            ),
        }
        if not all(checks.values()):
            failed = tuple(name for name, passed in checks.items() if not passed)
            raise AssertionError(f"Iwahori application audit failed: {failed}")
        application[length] = {
            "modulus": modulus,
            "digits_low_to_high": digits,
            "stable_line_residue": residue,
            "word": word,
            "matrix_power": matrix_power,
            "quotient": quotient,
            "checks": checks,
        }

    return {
        "schema_version": 1,
        "purpose": "bounded regression for the canonical Iwahori alphabet",
        "resource_ceiling": {
            "maximum_word_depth": word_depth,
            "words_at_largest_depth": prime**word_depth,
            "maximum_application_depth": app_depth,
            "maximum_matrix_size": 4,
            "order_or_host_enumeration": False,
        },
        "integral_order": "{[[a,b],[3c,d]]: a,b,c,d in Z}",
        "local_order": "{[[a,b],[c,d]] in M_2(Z_3): c in 3Z_3}",
        "digit_alphabet": tuple(range(prime)),
        "letters": letters,
        "reverse_letters": reverse_letters,
        "infinity_letters": infinity_letters,
        "infinity_reverse_letters": infinity_reverse_letters,
        "letter_checks": tuple(letter_checks),
        "levels": levels,
        "stable_application": {
            "matrix_b": stable_matrix,
            "eigenvalues": (1, 3),
            "unit_eigenline": (-2, 1),
            "fixed_cokernel_class": fixed_cokernel_class,
            "levels": application,
        },
    }
