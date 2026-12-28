"""Write the fixed conductor-three Iwahori alphabet certificate."""

from __future__ import annotations

import json
from pathlib import Path

from e8tn.iwahori_digit_alphabet import ternary_iwahori_digit_audit


OUTPUT = Path("results/iwahori_digit_alphabet_certificate.json")


def main() -> None:
    certificate = ternary_iwahori_digit_audit(5, 12)
    with OUTPUT.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(certificate, stream, indent=2)
        stream.write("\n")
    print(OUTPUT)


if __name__ == "__main__":
    main()
