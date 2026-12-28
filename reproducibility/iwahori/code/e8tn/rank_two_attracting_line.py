"""Exact audit for a rank-two adic attracting-line extractor.

The all-depth result is proved in
the accompanying paper.  This module checks one
fixed non-``S3`` full-matrix-order example.  It performs no search.
"""

from __future__ import annotations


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


def binary_full_matrix_attracting_line_audit(
    max_depth: int = 16,
) -> dict[str, object]:
    """Audit the fixed ``M_2(Z_2)`` attracting-line example through a ceiling.

    The matrix ``B=[[2,5],[0,1]]`` has unit eigenline ``Z_2*(-5,1)`` and
    contracting eigenvalue two.  The two extractor letters are the standard
    binary affine digits.  Depth is bounded by 32; the report supplies the
    all-depth proof.
    """

    depth = int(max_depth)
    if depth < 1 or depth > 32:
        raise ValueError("max_depth must be between one and 32")

    identity: Matrix2 = ((1, 0), (0, 1))
    zero: Matrix2 = ((0, 0), (0, 0))
    matrix_b: Matrix2 = ((2, 5), (0, 1))
    theta = -5
    line = (theta, 1)
    letters: tuple[Matrix2, ...] = (((2, 0), (0, 1)), ((2, 1), (0, 1)))
    reverse_letters: tuple[Matrix2, ...] = (
        ((1, 0), (0, 2)),
        ((1, -1), (0, 2)),
    )
    fixed_class: Matrix2 = ((0, 1), (0, 0))

    letter_failures = 0
    for letter, reverse in zip(letters, reverse_letters, strict=True):
        scalar = ((2, 0), (0, 2))
        letter_failures += _multiply(letter, reverse) != scalar
        letter_failures += _multiply(reverse, letter) != scalar

    levels: dict[int, dict[str, object]] = {}
    previous_residue = 0
    for length in range(1, depth + 1):
        modulus = 2**length
        residue = theta % modulus
        digits = tuple((residue >> index) & 1 for index in range(length))

        word = identity
        for digit in digits:
            word = _multiply(word, letters[digit])
        reverse = identity
        for digit in reversed(digits):
            reverse = _multiply(reverse, reverse_letters[digit])

        expected_word: Matrix2 = ((modulus, residue), (0, 1))
        expected_reverse: Matrix2 = ((1, -residue), (0, modulus))
        scalar: Matrix2 = ((modulus, 0), (0, modulus))
        matrix_power = _power(matrix_b, length)
        expected_power: Matrix2 = (
            (modulus, 5 * (modulus - 1)),
            (0, 1),
        )
        quotient_numerator = 5 * (modulus - 1) - residue
        if quotient_numerator % modulus:
            raise AssertionError("the selected word does not divide the power")
        quotient: Matrix2 = (
            (1, quotient_numerator // modulus),
            (0, 1),
        )

        checks = {
            "word_formula": word == expected_word,
            "reverse_formula": reverse == expected_reverse,
            "reverse_complement": (
                _multiply(word, reverse) == scalar
                and _multiply(reverse, word) == scalar
            ),
            "line_truncation": (line[0] - residue * line[1]) % modulus == 0,
            "prefix_nesting": (
                length == 1 or residue % (modulus // 2) == previous_residue
            ),
            "power_formula": matrix_power == expected_power,
            "exact_weak_divisibility": _multiply(word, quotient) == matrix_power,
            "fixed_nonzero_cokernel_class": (
                _multiply(fixed_class, matrix_b) == fixed_class
                and 1 % modulus != 0
            ),
        }
        if not all(checks.values()):
            failed = tuple(name for name, passed in checks.items() if not passed)
            raise AssertionError(f"binary attracting-line audit failed: {failed}")

        levels[length] = {
            "modulus": modulus,
            "digits_low_to_high": digits,
            "line_residue": residue,
            "word": word,
            "reverse_complement_matrix": reverse,
            "matrix_power": matrix_power,
            "quotient": quotient,
            "left_cokernel_smith_diagonal": (1, 1, modulus, modulus),
            "weak": True,
            "strong": False,
            "checks": checks,
        }
        previous_residue = residue

    return {
        "schema_version": 1,
        "purpose": "fixed non-S3 rank-two attracting-line certificate",
        "resource_ceiling": {
            "maximum_depth": depth,
            "maximum_matrix_size": 2,
            "word_enumeration": False,
        },
        "local_order": "M_2(Z_2)",
        "uniformizer": 2,
        "digit_alphabet": (0, 1),
        "digit_maps": ("g_0(t)=2t", "g_1(t)=1+2t"),
        "projective_recurrence": "H(t)=2t+5",
        "contraction_factor": 2,
        "fixed_slope": theta,
        "matrix_b": matrix_b,
        "eigenvalues": (1, 2),
        "unit_eigenline": line,
        "letter_matrices": letters,
        "reverse_letter_matrices": reverse_letters,
        "letter_failures": letter_failures,
        "fixed_nonzero_cokernel_class": fixed_class,
        "zero_matrix": zero,
        "levels": levels,
    }
