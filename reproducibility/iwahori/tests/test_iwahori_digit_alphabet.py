from __future__ import annotations

import unittest

from e8tn.iwahori_digit_alphabet import ternary_iwahori_digit_audit


class IwahoriDigitAlphabetTests(unittest.TestCase):
    def test_canonical_ternary_alphabet(self):
        audit = ternary_iwahori_digit_audit(5, 12)
        self.assertEqual(audit["digit_alphabet"], (0, 1, 2))
        for check in audit["letter_checks"]:
            self.assertTrue(check["in_iwahori_order"])
            self.assertTrue(check["two_sided_reverse_complement"])
        for length, profile in audit["levels"].items():
            self.assertEqual(profile["words_checked"], 3**length)
            self.assertEqual(profile["distinct_residue_cells"], 3**length)
            self.assertEqual(
                profile["smith_profiles"], ((1, 1, 3**length, 3**length),)
            )
            self.assertEqual(
                profile["infinity_smith_profiles"],
                ((1, 1, 3**length, 3**length),),
            )
            self.assertTrue(all(profile["checks"].values()))
        for profile in audit["stable_application"]["levels"].values():
            self.assertTrue(all(profile["checks"].values()))

    def test_resource_ceilings(self):
        with self.assertRaises(ValueError):
            ternary_iwahori_digit_audit(8, 12)
        with self.assertRaises(ValueError):
            ternary_iwahori_digit_audit(5, 33)


if __name__ == "__main__":
    unittest.main()
