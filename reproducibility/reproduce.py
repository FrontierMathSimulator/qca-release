"""Run the exact finite calculations for one subject or the entire collection."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
GROUPS = {
    "quaternion": [
        ("verify.py", "9"),
        ("frontier_checks.py",),
        ("test_frontier.py",),
        ("test_cut.py",),
    ],
    "chains": [("verify.py",), ("check_cyclic.py",)],
    "circuits": [
        ("verify_flow.py",), ("verify_regroup.py",),
        ("check_priority.py",), ("check_valuation.py",),
        ("check_kernel.py",), ("check_support.py",), ("check_forms.py",),
        ("check_stable.py",), ("check_resolution.py",),
        ("check_chiral.py",), ("check_hidden_flow.py",),
        ("check_local_determination.py",), ("check_entropy_gap.py",),
        ("check_chiral_phases.py",),
    ],
    "transport": [
        ("check_free.py", "10"), ("check_window.py",),
        ("check_window.py", "--matrix", "alpha-radius-one.json", "--spread", "1"),
        ("membership.py",),
        ("check_height.py",), ("check_spread.py",), ("check_resource.py",), ("check_padding.py",),
    ],
    "iwahori": [("reproduce.py",)],
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("group", nargs="?", choices=list(GROUPS))
    ap.add_argument("--list", action="store_true", help="Show the commands without executing them")
    args = ap.parse_args()
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    for group in ([args.group] if args.group else GROUPS):
        for command in GROUPS[group]:
            folder = HERE / group
            if not (folder / command[0]).is_file():
                raise FileNotFoundError(folder / command[0])
            print(f"[{group}] python -B {' '.join(command)}", flush=True)
            if not args.list:
                subprocess.run([sys.executable, "-B", *command], cwd=folder, env=env, check=True)


if __name__ == "__main__":
    main()
