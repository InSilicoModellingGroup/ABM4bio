#!/usr/bin/env bash
# Create / refresh the Python virtualenv used by SA, Optuna calibration and UQ.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
venv="${VENV_DIR:-$repo/.venv}"

python3 -m venv "$venv"
# shellcheck disable=SC1091
source "$venv/bin/activate"
python -m pip install --upgrade pip
python -m pip install -r "$repo/calibration/requirements.txt"

printf '\nVirtualenv ready: %s\n' "$venv"
printf 'Activate with:\n  source %s/bin/activate\n' "$venv"
printf 'Then verify:\n  bash %s/calibration/check_prerequisites.sh\n' "$repo"
