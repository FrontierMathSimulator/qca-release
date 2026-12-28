"""Run focused tests and compare all regenerated regression snapshots."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


REPRO = Path(__file__).resolve().parent
ROOT = REPRO.parents[1]
CODE = REPRO / "code"
TESTS = REPRO / "tests"
EXPECTED = REPRO / "expected"
GENERATED = ROOT / ".scratch" / "reproduction"


def normalized(value: object) -> object:
    return json.loads(json.dumps(value, sort_keys=True))


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8", newline="\n")


def main() -> int:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(CODE)
    tests = subprocess.run(
        [sys.executable, "-m", "unittest", "discover", "-s", str(TESTS), "-v"],
        cwd=ROOT,
        env=env,
        check=False,
    )
    if tests.returncode:
        return tests.returncode

    sys.path.insert(0, str(CODE))
    from e8tn.iwahori_digit_alphabet import ternary_iwahori_digit_audit
    from e8tn.rank_two_attracting_line import binary_full_matrix_attracting_line_audit
    from e8tn.scalar_iwahori_fiber_product import scalar_iwahori_fiber_product_audit
    from run_multiscalar_iwahori_fiber_product_audit import build_certificate as multiscalar
    from run_quadratic_iwahori_global_audit import build_certificate as quadratic

    snapshots = {
        "rank_two_attracting_line_certificate.json": binary_full_matrix_attracting_line_audit(16),
        "iwahori_digit_alphabet_certificate.json": ternary_iwahori_digit_audit(5, 12),
        "scalar_iwahori_fiber_product_certificate.json": scalar_iwahori_fiber_product_audit(4, 10),
        "multiscalar_iwahori_fiber_product_certificate.json": multiscalar(),
        "quadratic_iwahori_global_certificate.json": quadratic(),
    }

    GENERATED.mkdir(parents=True, exist_ok=True)
    for name, value in snapshots.items():
        output = GENERATED / name
        write_json(output, value)
        expected_path = EXPECTED / name
        expected = json.loads(expected_path.read_text(encoding="utf-8"))
        actual = normalized(value)
        if actual != expected:
            raise AssertionError(f"regression snapshot mismatch: {name}")
        print(f"verified {name}: {output.stat().st_size} bytes, sha256 {digest(output)}")

    print(f"Verified {len(snapshots)} exact regression snapshots and all focused tests.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
