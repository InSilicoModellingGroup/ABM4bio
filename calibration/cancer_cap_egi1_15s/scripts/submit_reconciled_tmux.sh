#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
session="${SESSION:-egi1_timed_cycle}"
if tmux has-session -t "$session" 2>/dev/null; then
  echo "Session $session already exists; refusing duplicate submission." >&2
  exit 1
fi
# Prefer PYTHON, then active/.venv, then python3 on PATH (no machine-specific paths).
# shellcheck source=../../../lib/python_env.sh
source "$repo/calibration/lib/python_env.sh"
python_bin="$(calibration_python "$repo")"
run_root="${RUN_ROOT:-${repo}_runs/timed_cycle}"
mkdir -p "$run_root"

# Build reconciled targets and per-condition inputs before launching.
"$python_bin" -B "$root/scripts/run.py" prepare
for case in control 15s 60s 240s; do
  "$python_bin" -B "$root/scripts/run_conditions.py" prepare --case "$case"
done

# Keep one shared PDF for all four newly calibrated conditions.
printf -v command 'env PYTHON=%q RUN_ROOT=%q CASE_WORKERS=%q bash %q > %q 2>&1' \
  "$python_bin" "$run_root" "${CASE_WORKERS:-12}" "$root/scripts/reconciled_batch.sh" "$run_root/batch.log"
tmux new-session -d -s "$session" "$command"
printf 'Submitted %s. All four conditions (control+15s+60s+240s); PDF: %s/reports/EGI1_CAP_calibration_report.pdf\n' \
  "$session" "${repo}_runs"
printf '  out: %s/total/egi1_{control,15s,60s,240s}\n  log: %s/batch.log\n  attach: tmux attach -t %s\n' \
  "$run_root" "$run_root" "$session"
