import unittest

from e8tn.multiscalar_iwahori_fiber_product import (
    alignment_profile,
    canonical_smith_diagonal,
    contracting_residue_gates,
    expected_smith_diagonal,
    type_c_scalar_lift_exists,
)


class MultiScalarIwahoriFiberProductTests(unittest.TestCase):
    def test_family_smith_profiles_on_fixed_bounded_grid(self) -> None:
        for a_multiplicity in range(3):
            for d_multiplicity in range(3):
                for chart in ("affine", "infinity"):
                    for depth in range(1, 4):
                        self.assertEqual(
                            canonical_smith_diagonal(
                                3,
                                depth,
                                a_multiplicity,
                                d_multiplicity,
                                chart,
                            ),
                            expected_smith_diagonal(
                                3,
                                depth,
                                a_multiplicity,
                                d_multiplicity,
                                chart,
                            ),
                        )

    def test_alignment_counts_include_zero_contracting_case(self) -> None:
        affine = alignment_profile(0, 3, "affine")
        infinity = alignment_profile(2, 0, "infinity")
        self.assertEqual(affine.contracting_multiplicity, 0)
        self.assertEqual(affine.cokernel_factor_count, 2)
        self.assertEqual(infinity.contracting_multiplicity, 0)
        self.assertEqual(infinity.cokernel_factor_count, 2)

    def test_one_scalar_theorem_is_recovered(self) -> None:
        self.assertEqual(alignment_profile(1, 0, "affine").cokernel_factor_count, 3)
        self.assertEqual(alignment_profile(1, 0, "infinity").cokernel_factor_count, 2)
        self.assertEqual(alignment_profile(0, 1, "affine").cokernel_factor_count, 2)
        self.assertEqual(alignment_profile(0, 1, "infinity").cokernel_factor_count, 3)

    def test_two_character_s3_profile_is_recovered(self) -> None:
        self.assertEqual(alignment_profile(1, 1, "affine").cokernel_factor_count, 3)
        self.assertEqual(alignment_profile(1, 1, "infinity").cokernel_factor_count, 3)

    def test_simultaneous_contracting_residue_gates(self) -> None:
        self.assertEqual(
            contracting_residue_gates(3, 1, 1, 3, (3, 6), (3, 3)),
            (True, False),
        )
        self.assertEqual(
            contracting_residue_gates(3, 1, 2, 3, (3, 6), (3, 3)),
            (True, True),
        )
        self.assertEqual(contracting_residue_gates(3, 2, 2, 3, (), ()), ())

    def test_contracting_word_requires_exact_depth_valuation(self) -> None:
        with self.assertRaisesRegex(ValueError, "exact valuation"):
            contracting_residue_gates(3, 1, 2, 3, (3,), (9,))
        with self.assertRaisesRegex(ValueError, "exact valuation"):
            contracting_residue_gates(3, 1, 2, 3, (3,), (0,))

    def test_type_c_closed_door_needs_a_scalar_coordinate(self) -> None:
        self.assertTrue(type_c_scalar_lift_exists(0, 0))
        self.assertFalse(type_c_scalar_lift_exists(1, 0))
        self.assertFalse(type_c_scalar_lift_exists(0, 1))


if __name__ == "__main__":
    unittest.main()
