#!/usr/bin/env bash
# Focused recalibration of treated EGI1 cases only (15s, 60s, 240s).
# Reuses archived timed_cycle SA decisions; does not touch published timed_cycle outputs.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
session="${SESSION:-egi1_treated_refit}"
if tmux has-session -t "$session" 2>/dev/null; then
  echo "Session $session already exists; refusing duplicate submission." >&2
  exit 1
fi

# Prefer PYTHON, then active/.venv, then python3 on PATH (no machine-specific paths).
# shellcheck source=../../../lib/python_env.sh
source "$repo/calibration/lib/python_env.sh"
python_bin="$(calibration_python "$repo")"

run_root="${RUN_ROOT:-${repo}_runs/treated_refit_20261124}"
inputs="${INPUTS:-$run_root/inputs}"
out_root="${OUT_ROOT:-$run_root/runs}"
local_trials="${LOCAL_TRIALS:-1500}"
global_trials="${GLOBAL_TRIALS:-2200}"
case_workers="${CASE_WORKERS:-16}"

mkdir -p "$out_root" "$run_root/logs"
cat > "$run_root/launch_manifest.json" <<EOF
{
  "session": "$session",
  "inputs": "$inputs",
  "out_root": "$out_root",
  "cases": ["15s", "60s", "240s"],
  "local_trials": $local_trials,
  "global_trials": $global_trials,
  "case_workers": $case_workers,
  "concurrent_trials": 4,
  "train_seeds": [1101, 1102, 1103, 1104],
  "note": "control/untreated left unchanged; calibration-only (no SA/UQ rewrite of published fits)"
}
EOF

tmux new-session -d -s "$session" \
  "export PYTHON='$python_bin' INPUTS='$inputs' OUT_ROOT='$out_root' LOCAL_TRIALS='$local_trials' GLOBAL_TRIALS='$global_trials' CASE_WORKERS='$case_workers' OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TBB_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 TZ=Asia/Nicosia; bash '$root/scripts/treated_refit_batch.sh' > '$run_root/logs/batch.log' 2>&1"

printf 'Submitted %s\n  inputs: %s\n  outs:   %s/{15s,60s,240s}\n  trials: local=%s global=%s workers/case=%s\n  log:    %s/logs/batch.log\n' \
  "$session" "$inputs" "$out_root" "$local_trials" "$global_trials" "$case_workers" "$run_root"
