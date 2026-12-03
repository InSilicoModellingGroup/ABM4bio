#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
session="${SESSION:-cancer_cap_egi1_conditions}"
if tmux has-session -t "$session" 2>/dev/null; then
  echo "Session $session already exists; refusing duplicate submission." >&2
  exit 1
fi
python_bin="${PYTHON:-$(command -v python3)}"
run_root="${RUN_ROOT:-${repo}_runs/timed_cycle/total}"
mkdir -p "$run_root/reports"
printf -v command 'env PYTHON=%q RUN_ROOT=%q CASE_WORKERS=%q bash %q > %q 2>&1' \
  "$python_bin" "$run_root" "${CASE_WORKERS:-4}" "$root/scripts/conditions_batch.sh" \
  "$run_root/reports/conditions_batch.log"
tmux new-session -d -s "$session" "$command"
printf 'Submitted %s. PDF: %s/reports/EGI1_CAP_calibration_report.pdf\n' "$session" "$run_root"
