from __future__ import annotations

import unittest

from e8tn.scalar_iwahori_fiber_product import scalar_iwahori_fiber_product_audit


class ScalarIwahoriFiberProductTests(unittest.TestCase):
    def test_two_characters_and_orientations(self):
        audit = scalar_iwahori_fiber_product_audit(4, 10)
        self.assertEqual(audit["residual_characters"], ("top", "bottom"))
        for obstruction in audit["chart_switch_obstruction"]["characters"].values():
            self.assertEqual(obstruction["letter_character"], 0)
            self.assertEqual(obstruction["reverse_character"], 0)
            self.assertTrue(obstruction["product_cannot_equal_uniformizer"])
        for character in audit["residual_characters"]:
            for orientation in ("affine", "infinity"):
                for profile in audit["levels"][character][orientation].values():
                    self.assertTrue(all(profile["checks"].values()))
        for orientation in ("affine", "infinity"):
            for profile in audit["applications"][orientation].values():
                self.assertTrue(all(profile.values()))
        mismatched = audit["applications"]["affine_mismatched_scalar"]
        self.assertFalse(mismatched[1]["sharp_fiber_congruence"])
        self.assertTrue(mismatched[2]["sharp_fiber_congruence"])
        for profile in mismatched.values():
            self.assertTrue(profile["safe_matrix_factorization"])
            self.assertTrue(profile["safe_fiber_congruence"])

    def test_resource_ceilings(self):
        with self.assertRaises(ValueError):
            scalar_iwahori_fiber_product_audit(7, 10)
        with self.assertRaises(ValueError):
            scalar_iwahori_fiber_product_audit(4, 25)


if __name__ == "__main__":
    unittest.main()
