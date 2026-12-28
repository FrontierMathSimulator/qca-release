#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
py="${PYTHON_BIN:-$root/.venv/bin/python}"
if [[ ! -x "$py" ]]; then py="${PYTHON_BIN:-python3}"; fi
exec "$py" -B reproducibility/reproduce.py "$@"
