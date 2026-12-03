#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
export PYTHON="${PYTHON:-$(command -v python3)}"
export OUT_DIR="${OUT_DIR:-${repo}_runs/timed_cycle/total/egi1_15s}"
session="${SESSION:-cancer_cap_egi1_15s}"
if tmux has-session -t "$session" 2>/dev/null; then
  echo "Session $session already exists; no duplicate submitted." >&2
  exit 1
fi
mkdir -p "$OUT_DIR/logs"
printf -v command 'env PYTHON=%q OUT_DIR=%q WORKERS=%q bash %q > %q 2>&1' \
  "$PYTHON" "$OUT_DIR" "${WORKERS:-8}" "$root/scripts/batch.sh" "$OUT_DIR/logs/pipeline.log"
tmux new-session -d -s "$session" "$command"
printf 'Submitted tmux session %s. Log: %s/logs/pipeline.log\n' "$session" "$OUT_DIR"
