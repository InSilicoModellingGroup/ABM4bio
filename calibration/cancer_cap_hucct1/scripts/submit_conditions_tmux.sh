#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
session="${SESSION:-hucct1_conditions}"
if tmux has-session -t "$session" 2>/dev/null; then
  echo "Session $session already exists; refusing duplicate submission." >&2
  exit 1
fi
# shellcheck source=../../../lib/python_env.sh
source "$repo/calibration/lib/python_env.sh"
python_bin="$(calibration_python "$repo")"
run_root="${RUN_ROOT:-${repo}_runs/hucct1_initial/total}"
mkdir -p "$run_root"
printf -v command 'env PYTHON=%q RUN_ROOT=%q CASE_WORKERS=%q bash %q > %q 2>&1' \
  "$python_bin" "$run_root" "${CASE_WORKERS:-4}" "$root/scripts/conditions_batch.sh" \
  "$run_root/../logs/conditions_batch.log"
mkdir -p "$run_root/../logs"
tmux new-session -d -s "$session" "$command"
printf 'Submitted %s. PDF: %s/reports/HuCCT1_CAP_calibration_report.pdf\n' "$session" "${repo}_runs"
