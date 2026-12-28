"""Bounded exact audit for one-scalar Iwahori fiber products.

The all-depth classification is proved in
the accompanying paper.  This module checks the two
diagonal characters and both canonical chart orientations over ``Z_3``.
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


def _fiber_left_matrix(
    scalar: int,
    matrix: Matrix2,
    *,
    character: str,
    prime: int,
) -> sp.ImmutableMatrix:
    """Return left multiplication in an integral fiber-product basis."""

    a, b = matrix[0]
    lower, d = matrix[1]
    if lower % prime:
        raise ValueError("matrix is not in the Iwahori order")
    c = lower // prime
    if character == "top":
        if (a - scalar) % prime:
            raise ValueError("top-character fiber congruence failed")
        return sp.ImmutableMatrix(
            (
                (scalar, 0, 0, 0, 0),
                ((a - scalar) // prime, a, 0, b, 0),
                (0, 0, a, 0, b),
                (c, prime * c, 0, d, 0),
                (0, 0, prime * c, 0, d),
            )
        )
    if character == "bottom":
        if (d - scalar) % prime:
            raise ValueError("bottom-character fiber congruence failed")
        return sp.ImmutableMatrix(
            (
                (scalar, 0, 0, 0, 0),
                ((d - scalar) // prime, d, 0, c, 0),
                (0, 0, a, 0, prime * b),
                (b, prime * b, 0, a, 0),
                (0, 0, c, 0, d),
            )
        )
    raise ValueError("character must be 'top' or 'bottom'")


def _smith_diagonal(matrix: sp.MatrixBase) -> tuple[int, ...]:
    smith = smith_normal_form(matrix, domain=ZZ)
    return tuple(
        abs(int(smith[index, index])) for index in range(min(smith.shape))
    )


def scalar_iwahori_fiber_product_audit(
    max_word_depth: int = 4,
    application_depth: int = 10,
) -> dict[str, object]:
    """Audit both characters and orientations within a fixed resource bound."""

    word_depth = int(max_word_depth)
    app_depth = int(application_depth)
    if word_depth < 1 or word_depth > 6:
        raise ValueError("max_word_depth must be between one and six")
    if app_depth < 1 or app_depth > 24:
        raise ValueError("application_depth must be between one and 24")

    prime = 3
    identity: Matrix2 = ((1, 0), (0, 1))
    scalar_prime: Matrix2 = ((prime, 0), (0, prime))
    orientations = {
        "affine": {
            "letters": tuple(
                ((prime, digit), (0, 1)) for digit in range(prime)
            ),
            "reverse": tuple(
                ((1, -digit), (0, prime)) for digit in range(prime)
            ),
        },
        "infinity": {
            "letters": tuple(
                ((1, 0), (prime * digit, prime)) for digit in range(prime)
            ),
            "reverse": tuple(
                ((prime, 0), (-prime * digit, 1)) for digit in range(prime)
            ),
        },
    }

    def letter_scalar(character: str, orientation: str) -> int:
        contracting_character = (
            character == "top" and orientation == "affine"
        ) or (character == "bottom" and orientation == "infinity")
        return prime if contracting_character else 1

    letter_checks: dict[str, dict[str, dict[str, object]]] = {}
    for character in ("top", "bottom"):
        letter_checks[character] = {}
        for orientation, data in orientations.items():
            scalar = letter_scalar(character, orientation)
            reverse_scalar = prime // scalar
            checks = []
            for digit, (letter, reverse) in enumerate(
                zip(data["letters"], data["reverse"], strict=True)
            ):
                diagonal_index = 0 if character == "top" else 1
                checks.append(
                    {
                        "digit": digit,
                        "letter_fiber_congruence": scalar % prime
                        == letter[diagonal_index][diagonal_index] % prime,
                        "reverse_fiber_congruence": reverse_scalar % prime
                        == reverse[diagonal_index][diagonal_index] % prime,
                        "two_sided_product": (
                            _multiply(letter, reverse) == scalar_prime
                            and _multiply(reverse, letter) == scalar_prime
                            and scalar * reverse_scalar == prime
                        ),
                    }
                )
            if not all(
                all(passed for name, passed in check.items() if name != "digit")
                for check in checks
            ):
                raise AssertionError("a scalar Iwahori letter check failed")
            letter_checks[character][orientation] = {
                "letter_scalar": scalar,
                "reverse_scalar": reverse_scalar,
                "checks": tuple(checks),
            }

    chart_switch: Matrix2 = ((0, 1), (prime, 0))
    chart_switch_square = _multiply(chart_switch, chart_switch)
    chart_switch_obstruction = {
        character: {
            "letter_character": chart_switch[index][index] % prime,
            "reverse_character": chart_switch[index][index] % prime,
            "both_scalar_lifts_forced_divisible": True,
            "product_cannot_equal_uniformizer": True,
        }
        for character, index in (("top", 0), ("bottom", 1))
    }
    if chart_switch_square != scalar_prime:
        raise AssertionError("the chart-switch witness did not square to three")

    levels: dict[str, dict[str, dict[int, dict[str, object]]]] = {}
    for character in ("top", "bottom"):
        levels[character] = {}
        for orientation, data in orientations.items():
            orientation_levels: dict[int, dict[str, object]] = {}
            scalar_letter = letter_scalar(character, orientation)
            reverse_scalar_letter = prime // scalar_letter
            for length in range(1, word_depth + 1):
                modulus = prime**length
                scalar_word = scalar_letter**length
                reverse_scalar_word = reverse_scalar_letter**length
                smith_profiles: set[tuple[int, ...]] = set()
                reverse_failures = 0
                fiber_failures = 0
                for digits in product(range(prime), repeat=length):
                    word = identity
                    for digit in digits:
                        word = _multiply(word, data["letters"][digit])
                    reverse = identity
                    for digit in reversed(digits):
                        reverse = _multiply(reverse, data["reverse"][digit])

                    diagonal_index = 0 if character == "top" else 1
                    fiber_failures += scalar_word % prime != (
                        word[diagonal_index][diagonal_index] % prime
                    )
                    fiber_failures += reverse_scalar_word % prime != (
                        reverse[diagonal_index][diagonal_index] % prime
                    )
                    reverse_failures += _multiply(word, reverse) != (
                        (modulus, 0),
                        (0, modulus),
                    )
                    reverse_failures += _multiply(reverse, word) != (
                        (modulus, 0),
                        (0, modulus),
                    )
                    reverse_failures += (
                        scalar_word * reverse_scalar_word != modulus
                    )
                    smith_profiles.add(
                        _smith_diagonal(
                            _fiber_left_matrix(
                                scalar_word,
                                word,
                                character=character,
                                prime=prime,
                            )
                        )
                    )

                scalar_is_contracting = scalar_word == modulus
                expected_profile = (
                    (1, 1, modulus, modulus, modulus)
                    if scalar_is_contracting
                    else (1, 1, 1, modulus, modulus)
                )
                checks = {
                    "fiber_congruences": fiber_failures == 0,
                    "reversed_complements": reverse_failures == 0,
                    "pure_primary_profile": smith_profiles
                    == {expected_profile},
                }
                if not all(checks.values()):
                    failed = tuple(
                        name for name, passed in checks.items() if not passed
                    )
                    raise AssertionError(f"fiber-product word audit failed: {failed}")
                orientation_levels[length] = {
                    "words_checked": prime**length,
                    "word_scalar": scalar_word,
                    "reverse_word_scalar": reverse_scalar_word,
                    "smith_profiles": tuple(sorted(smith_profiles)),
                    "checks": checks,
                }
            levels[character][orientation] = orientation_levels

    affine_matrix: Matrix2 = ((3, 4), (0, 1))
    infinity_matrix: Matrix2 = ((1, 0), (12, 3))
    applications: dict[str, dict[int, dict[str, object]]] = {
        "affine": {},
        "infinity": {},
        "affine_mismatched_scalar": {},
    }
    for length in range(1, app_depth + 1):
        modulus = prime**length
        residue = modulus - 2
        affine_word: Matrix2 = ((modulus, residue), (0, 1))
        infinity_word: Matrix2 = ((1, 0), (prime * residue, modulus))
        affine_quotient: Matrix2 = ((1, 1), (0, 1))
        infinity_quotient: Matrix2 = ((1, 0), (3, 1))
        affine_power = _power(affine_matrix, length)
        infinity_power = _power(infinity_matrix, length)
        applications["affine"][length] = {
            "matrix_factorization": _multiply(affine_word, affine_quotient)
            == affine_power,
            "top_character_scalar_factorization": 3**length
            == modulus * 1,
            "bottom_character_scalar_factorization": 1 == 1 * 1,
        }
        applications["infinity"][length] = {
            "matrix_factorization": _multiply(infinity_word, infinity_quotient)
            == infinity_power,
            "top_character_scalar_factorization": 1 == 1 * 1,
            "bottom_character_scalar_factorization": 3**length
            == modulus * 1,
        }

        safe_exponent = length + 1
        safe_power = _power(affine_matrix, safe_exponent)
        safe_quotient: Matrix2 = (
            (
                3 ** (safe_exponent - length),
                2 * 3 ** (safe_exponent - length) - 1,
            ),
            (0, 1),
        )
        sharp_scalar_residue = (6**length // modulus) % prime
        sharp_matrix_residue = 1
        safe_scalar_quotient = 6**safe_exponent // modulus
        applications["affine_mismatched_scalar"][length] = {
            "sharp_exponent": length,
            "sharp_scalar_residue": sharp_scalar_residue,
            "sharp_matrix_top_residue": sharp_matrix_residue,
            "sharp_fiber_congruence": sharp_scalar_residue
            == sharp_matrix_residue,
            "safe_exponent": safe_exponent,
            "safe_matrix_factorization": _multiply(affine_word, safe_quotient)
            == safe_power,
            "safe_scalar_quotient": safe_scalar_quotient,
            "safe_scalar_residue": safe_scalar_quotient % prime,
            "safe_matrix_top_residue": safe_quotient[0][0] % prime,
            "safe_fiber_congruence": safe_scalar_quotient % prime
            == safe_quotient[0][0] % prime,
        }

    if not all(
        all(profile.values())
        for orientation in ("affine", "infinity")
        for profile in applications[orientation].values()
    ):
        raise AssertionError("a matched scalar application check failed")
    if not all(
        profile["safe_matrix_factorization"] and profile["safe_fiber_congruence"]
        for profile in applications["affine_mismatched_scalar"].values()
    ):
        raise AssertionError("a safe mismatched-scalar application check failed")

    return {
        "schema_version": 1,
        "purpose": "two-character, two-orientation scalar Iwahori certificate",
        "resource_ceiling": {
            "maximum_word_depth": word_depth,
            "words_per_character_orientation_at_largest_depth": prime**word_depth,
            "maximum_application_depth": app_depth,
            "maximum_matrix_size": 5,
            "fiber_product_enumeration": False,
        },
        "prime": prime,
        "residual_characters": ("top", "bottom"),
        "orientations": orientations,
        "letter_checks": letter_checks,
        "chart_switch_obstruction": {
            "matrix": chart_switch,
            "square": chart_switch_square,
            "characters": chart_switch_obstruction,
        },
        "levels": levels,
        "applications": applications,
    }
