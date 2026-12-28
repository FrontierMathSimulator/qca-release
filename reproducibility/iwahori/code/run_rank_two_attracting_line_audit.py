"""Write the fixed rank-two attracting-line certificate."""

from __future__ import annotations

import json
from pathlib import Path

from e8tn.rank_two_attracting_line import binary_full_matrix_attracting_line_audit


OUTPUT = Path("results/rank_two_attracting_line_certificate.json")


def main() -> None:
    certificate = binary_full_matrix_attracting_line_audit(16)
    OUTPUT.write_text(
        json.dumps(certificate, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(OUTPUT)


if __name__ == "__main__":
    main()
