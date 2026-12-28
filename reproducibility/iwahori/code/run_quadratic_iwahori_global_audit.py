"""Generate the fixed ``Z[sqrt(2)]`` global-Iwahori certificate."""

from __future__ import annotations

from itertools import product
import json
from pathlib import Path

from e8tn.quadratic_iwahori_global import (
    EPSILON,
    PI,
    ZERO,
    congruent_mod_pi_power,
    epsilon_order_mod_pi_power,
    expected_global_word_smith_diagonal,
    global_affine_letter,
    global_word_smith_diagonal,
    hensel_sqrt2_mod_7_power,
    iwahori_determinant,
    iwahori_multiply,
    unit_power,
    word_and_reverse,
)


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results" / "quadratic_iwahori_global_certificate.json"


def _pair(value) -> tuple[int, int]:
    return (value.a, value.b)


def build_certificate() -> dict[str, object]:
    """Return the deterministic bounded certificate."""

    root_mod_7 = hensel_sqrt2_mod_7_power(1)
    a_residues = []
    d_residues = []
    digit_residues = []
    letter_data = []
    for digit in range(7):
        letter, reverse = global_affine_letter(digit)
        a_unit = unit_power(digit)
        d_unit = unit_power(5 * digit)
        delta = a_unit * d_unit
        expected_determinant = PI * delta
        target = (PI, ZERO, ZERO, PI)
        if iwahori_determinant(letter) != expected_determinant:
            raise AssertionError("letter determinant failed")
        if iwahori_multiply(letter, reverse) != target:
            raise AssertionError("right complement failed")
        if iwahori_multiply(reverse, letter) != target:
            raise AssertionError("left complement failed")
        a_residue = a_unit.evaluate_mod(root_mod_7, 7)
        d_residue = d_unit.evaluate_mod(root_mod_7, 7)
        digit_residue = (
            letter[1].evaluate_mod(root_mod_7, 7)
            * pow(letter[3].evaluate_mod(root_mod_7, 7), -1, 7)
            % 7
        )
        a_residues.append(a_residue)
        d_residues.append(d_residue)
        digit_residues.append(digit_residue)
        letter_data.append(
            {
                "digit": digit,
                "A": _pair(a_unit),
                "D": _pair(d_unit),
                "delta": _pair(delta),
                "determinant": _pair(expected_determinant),
                "projective_residue": digit_residue,
            }
        )
    if set(a_residues) != set(range(1, 7)):
        raise AssertionError("A-unit residues are incomplete")
    if set(d_residues) != set(range(1, 7)):
        raise AssertionError("D-unit residues are incomplete")
    if digit_residues != list(range(7)):
        raise AssertionError("projective digits are incomplete")

    word_counts = {}
    for depth in range(1, 4):
        count = 0
        scalar = PI**depth
        target = (scalar, ZERO, ZERO, scalar)
        for digits in product(range(7), repeat=depth):
            word, reverse = word_and_reverse(tuple(digits))
            if iwahori_multiply(word, reverse) != target:
                raise AssertionError("word reverse complement failed")
            if iwahori_multiply(reverse, word) != target:
                raise AssertionError("reverse word complement failed")
            count += 1
        word_counts[str(depth)] = count

    smith_cases = []
    for a_multiplicity in range(3):
        for d_multiplicity in range(3):
            for depth in range(1, 4):
                digits = tuple(range(depth))
                actual = global_word_smith_diagonal(
                    digits, a_multiplicity, d_multiplicity
                )
                expected = expected_global_word_smith_diagonal(
                    depth, a_multiplicity, d_multiplicity
                )
                if actual != expected:
                    raise AssertionError("global Smith profile failed")
                smith_cases.append(
                    {
                        "a_multiplicity": a_multiplicity,
                        "d_multiplicity": d_multiplicity,
                        "depth": depth,
                        "smith_diagonal": actual,
                    }
                )

    beta = PI
    matched_scalar = PI
    mismatched_scalar = PI * EPSILON
    matched = congruent_mod_pi_power(matched_scalar, beta, 2)
    mismatched = congruent_mod_pi_power(mismatched_scalar, beta, 2)
    spare_matched = congruent_mod_pi_power(
        mismatched_scalar**2, beta**2, 2
    )
    if not matched or mismatched or not spare_matched:
        raise AssertionError("sharp/spare residue boundary failed")

    roots = tuple(hensel_sqrt2_mod_7_power(depth) for depth in range(1, 6))
    orders = tuple(epsilon_order_mod_pi_power(depth) for depth in range(1, 6))
    expected_orders = tuple(6 * 7 ** (depth - 1) for depth in range(1, 6))
    if orders != expected_orders:
        raise AssertionError("finite-level unit surjectivity failed")

    return {
        "status": "EXACT COMPUTATIONAL CERTIFICATE",
        "purpose": "bounded regression for the fixed global family theorem",
        "resource_ceiling": {
            "word_depth_max": 3,
            "word_count": sum(word_counts.values()),
            "a_multiplicity_max": 2,
            "d_multiplicity_max": 2,
            "smith_case_count": len(smith_cases),
            "largest_integer_smith_matrix": 16,
            "unit_quotient_depth_max": 5,
        },
        "prime": {"pi": _pair(PI), "norm": PI.norm, "sqrt2_mod_pi": 4},
        "unit_residues": {
            "epsilon_mod_pi": 5,
            "A": a_residues,
            "D": d_residues,
        },
        "hensel_roots": roots,
        "epsilon_orders": orders,
        "letters": letter_data,
        "word_counts": word_counts,
        "smith_cases": smith_cases,
        "contracting_boundary": {
            "matched_sharp": matched,
            "mismatched_sharp": mismatched,
            "mismatched_one_spare_digit": spare_matched,
        },
    }


def main() -> None:
    """Write the exact certificate with forced LF newlines."""

    with OUTPUT.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(build_certificate(), handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
