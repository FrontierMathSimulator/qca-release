"""Write the fixed one-scalar Iwahori fiber-product certificate."""

from __future__ import annotations

import json
from pathlib import Path

from e8tn.scalar_iwahori_fiber_product import scalar_iwahori_fiber_product_audit


OUTPUT = Path("results/scalar_iwahori_fiber_product_certificate.json")


def main() -> None:
    certificate = scalar_iwahori_fiber_product_audit(4, 10)
    with OUTPUT.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(certificate, stream, indent=2)
        stream.write("\n")
    print(OUTPUT)


if __name__ == "__main__":
    main()
