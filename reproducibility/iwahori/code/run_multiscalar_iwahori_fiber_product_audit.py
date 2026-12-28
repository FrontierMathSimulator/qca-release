"""Generate the bounded multi-scalar Iwahori regression certificate."""

from __future__ import annotations

import json
from pathlib import Path

from e8tn.multiscalar_iwahori_fiber_product import (
    alignment_profile,
    canonical_smith_diagonal,
    contracting_residue_gates,
    expected_smith_diagonal,
    type_c_scalar_lift_exists,
)


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results" / "multiscalar_iwahori_fiber_product_certificate.json"


def build_certificate() -> dict[str, object]:
    """Return a deterministic certificate on the declared finite grid."""

    prime = 3
    cases = []
    for a_multiplicity in range(3):
        for d_multiplicity in range(3):
            for chart in ("affine", "infinity"):
                profile = alignment_profile(a_multiplicity, d_multiplicity, chart)
                for depth in range(1, 4):
                    actual = canonical_smith_diagonal(
                        prime, depth, a_multiplicity, d_multiplicity, chart
                    )
                    expected = expected_smith_diagonal(
                        prime, depth, a_multiplicity, d_multiplicity, chart
                    )
                    if actual != expected:
                        raise AssertionError("multi-scalar Smith profile failed")
                    cases.append(
                        {
                            "a_multiplicity": a_multiplicity,
                            "d_multiplicity": d_multiplicity,
                            "chart": chart,
                            "depth": depth,
                            "contracting_multiplicity": profile.contracting_multiplicity,
                            "smith_diagonal": actual,
                        }
                    )

    sharp_gates = contracting_residue_gates(3, 1, 1, 3, (3, 6), (3, 3))
    spare_gates = contracting_residue_gates(3, 1, 2, 3, (3, 6), (3, 3))
    if sharp_gates != (True, False) or spare_gates != (True, True):
        raise AssertionError("simultaneous residue-gate regression failed")

    return {
        "status": "EXACT COMPUTATIONAL CERTIFICATE",
        "purpose": "bounded regression for the symbolic family theorem",
        "resource_ceiling": {
            "prime": prime,
            "a_multiplicity_max": 2,
            "d_multiplicity_max": 2,
            "depth_max": 3,
            "case_count": len(cases),
            "largest_smith_matrix": 8,
        },
        "smith_cases": cases,
        "one_scalar_factor_counts": {
            "a_affine": alignment_profile(1, 0, "affine").cokernel_factor_count,
            "a_infinity": alignment_profile(1, 0, "infinity").cokernel_factor_count,
            "d_affine": alignment_profile(0, 1, "affine").cokernel_factor_count,
            "d_infinity": alignment_profile(0, 1, "infinity").cokernel_factor_count,
        },
        "simultaneous_a_d_factor_counts": {
            "affine": alignment_profile(1, 1, "affine").cokernel_factor_count,
            "infinity": alignment_profile(1, 1, "infinity").cokernel_factor_count,
        },
        "sharp_residue_gates": sharp_gates,
        "one_spare_digit_gates": spare_gates,
        "type_c": {
            "no_scalar": type_c_scalar_lift_exists(0, 0),
            "one_a_scalar": type_c_scalar_lift_exists(1, 0),
            "one_d_scalar": type_c_scalar_lift_exists(0, 1),
        },
    }


def main() -> None:
    """Write the certificate with forced LF newlines."""

    certificate = build_certificate()
    with OUTPUT.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(certificate, handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
