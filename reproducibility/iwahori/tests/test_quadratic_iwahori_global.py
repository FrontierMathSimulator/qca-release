import unittest

from e8tn.quadratic_iwahori_global import (
    EPSILON,
    ONE,
    PI,
    SQRT2,
    ZERO,
    congruent_mod_pi_power,
    epsilon_order_mod_pi_power,
    expected_global_word_smith_diagonal,
    global_affine_letter,
    global_word_smith_diagonal,
    hensel_sqrt2_mod_7_power,
    iwahori_identity,
    iwahori_multiply,
    unit_power,
    word_and_reverse,
)


class QuadraticIwahoriGlobalTests(unittest.TestCase):
    def test_residue_and_all_finite_unit_orders(self) -> None:
        self.assertEqual(SQRT2.evaluate_mod(4, 7), 4)
        self.assertEqual(EPSILON.evaluate_mod(4, 7), 5)
        self.assertEqual(
            tuple(epsilon_order_mod_pi_power(depth) for depth in range(1, 5)),
            (6, 42, 294, 2058),
        )

    def test_hensel_root_at_pi_squared(self) -> None:
        self.assertEqual(hensel_sqrt2_mod_7_power(2), 39)

    def test_all_letters_have_exact_two_sided_complements(self) -> None:
        for digit in range(7):
            letter, reverse = global_affine_letter(digit)
            target = (PI, ZERO, ZERO, PI)
            self.assertEqual(iwahori_multiply(letter, reverse), target)
            self.assertEqual(iwahori_multiply(reverse, letter), target)

    def test_projective_digits_cover_f7(self) -> None:
        residues = []
        a_residues = []
        d_residues = []
        for digit in range(7):
            letter, _ = global_affine_letter(digit)
            residues.append(
                letter[1].evaluate_mod(4, 7)
                * pow(letter[3].evaluate_mod(4, 7), -1, 7)
                % 7
            )
            a_residues.append(unit_power(digit).evaluate_mod(4, 7))
            d_residues.append(unit_power(5 * digit).evaluate_mod(4, 7))
        self.assertEqual(tuple(residues), tuple(range(7)))
        self.assertEqual(set(a_residues), set(range(1, 7)))
        self.assertEqual(set(d_residues), set(range(1, 7)))

    def test_reversed_word_complement(self) -> None:
        digits = (0, 3, 6, 2)
        word, reverse = word_and_reverse(digits)
        scalar = PI ** len(digits)
        target = (scalar, ONE - ONE, ONE - ONE, scalar)
        self.assertEqual(iwahori_multiply(word, reverse), target)
        self.assertEqual(iwahori_multiply(reverse, word), target)

    def test_sharp_residue_failure_and_spare_digit_repair(self) -> None:
        matched = PI
        mismatched = PI * EPSILON
        beta = PI
        self.assertTrue(congruent_mod_pi_power(matched, beta, 2))
        self.assertFalse(congruent_mod_pi_power(mismatched, beta, 2))
        self.assertTrue(
            congruent_mod_pi_power(mismatched**2, beta**2, 2)
        )

    def test_global_smith_profiles(self) -> None:
        for a_multiplicity in range(3):
            for d_multiplicity in range(3):
                for depth in range(1, 4):
                    digits = tuple(range(depth))
                    self.assertEqual(
                        global_word_smith_diagonal(
                            digits, a_multiplicity, d_multiplicity
                        ),
                        expected_global_word_smith_diagonal(
                            depth, a_multiplicity, d_multiplicity
                        ),
                    )

    def test_identity_helper(self) -> None:
        self.assertEqual(
            iwahori_multiply(iwahori_identity(), iwahori_identity()),
            iwahori_identity(),
        )


if __name__ == "__main__":
    unittest.main()
