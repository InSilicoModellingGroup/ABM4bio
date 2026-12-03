#!/usr/bin/env bash
# Resolve a Python interpreter for SA / Optuna / UQ launchers.
# Preference: PYTHON env → active virtualenv → repo .venv → python3 on PATH.
set -euo pipefail

calibration_python() {
  local repo_root="$1"
  if [[ -n "${PYTHON:-}" ]]; then
    printf '%s\n' "$PYTHON"
    return 0
  fi
  if [[ -n "${VIRTUAL_ENV:-}" && -x "${VIRTUAL_ENV}/bin/python" ]]; then
    printf '%s\n' "${VIRTUAL_ENV}/bin/python"
    return 0
  fi
  if [[ -x "${repo_root}/.venv/bin/python" ]]; then
    printf '%s\n' "${repo_root}/.venv/bin/python"
    return 0
  fi
  command -v python3
}
