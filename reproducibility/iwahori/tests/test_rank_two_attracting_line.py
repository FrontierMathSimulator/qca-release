from __future__ import annotations

import unittest

from e8tn.rank_two_attracting_line import binary_full_matrix_attracting_line_audit


class RankTwoAttractingLineTests(unittest.TestCase):
    def test_binary_full_matrix_example(self):
        audit = binary_full_matrix_attracting_line_audit(16)
        self.assertEqual(audit["local_order"], "M_2(Z_2)")
        self.assertEqual(audit["fixed_slope"], -5)
        self.assertEqual(audit["letter_failures"], 0)
        self.assertEqual(len(audit["levels"]), 16)
        for length, profile in audit["levels"].items():
            self.assertEqual(profile["modulus"], 2**length)
            self.assertTrue(profile["weak"])
            self.assertFalse(profile["strong"])
            self.assertTrue(all(profile["checks"].values()))
            self.assertEqual(
                profile["left_cokernel_smith_diagonal"],
                (1, 1, 2**length, 2**length),
            )

    def test_resource_ceiling(self):
        with self.assertRaises(ValueError):
            binary_full_matrix_attracting_line_audit(33)


if __name__ == "__main__":
    unittest.main()
