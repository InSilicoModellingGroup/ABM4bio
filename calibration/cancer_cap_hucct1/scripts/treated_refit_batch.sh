#!/usr/bin/env bash
# Parallel treated-only recalibration: 15s, 60s (1 min), 240s (4 min).
set -euo pipefail
scripts="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python_bin="${PYTHON:-python3}"
inputs="${INPUTS:?INPUTS required}"
out_root="${OUT_ROOT:?OUT_ROOT required}"
local_trials="${LOCAL_TRIALS:-1500}"
global_trials="${GLOBAL_TRIALS:-2200}"
case_workers="${CASE_WORKERS:-16}"

export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 TBB_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 TZ=Asia/Nicosia

mkdir -p "$out_root"
pids=()
for case in 15s 60s 240s; do
  out="$out_root/$case"
  mkdir -p "$out/logs"
  (
    set +e
    # CASE_WORKERS is recorded in the refit manifest; ConditionRunner uses 16
    # inside refit_treated.py. Keep the env var for bookkeeping / future hooks.
    "$python_bin" -B "$scripts/refit_treated.py" \
      --case "$case" \
      --inputs "$inputs" \
      --out "$out" \
      --local-trials "$local_trials" \
      --global-trials "$global_trials" \
      --rank-seeds 16 \
      --check-seeds 40
    rc=$?
    printf 'exit_code=%s\n' "$rc" > "$out/logs/exit_status.txt"
    exit "$rc"
  ) > "$out/logs/pipeline.log" 2>&1 &
  pids+=("$!")
  printf 'launched %s pid=%s out=%s\n' "$case" "${pids[-1]}" "$out"
done

rc=0
for pid in "${pids[@]}"; do
  wait "$pid" || rc=1
done
printf 'exit_code=%s\n' "$rc" > "$out_root/exit_status.txt"
# Lightweight completion stamp for monitoring.
"$python_bin" - <<PY
import json, time
from pathlib import Path
root = Path(r"""$out_root""")
summary = {"finished_unix": time.time(), "cases": {}}
for case in ("15s", "60s", "240s"):
    out = root / case
    status = out / "status.json"
    exit_complete = out / "exit_complete.json"
    exit_txt = out / "logs" / "exit_status.txt"
    summary["cases"][case] = {
        "status": json.loads(status.read_text()) if status.exists() else None,
        "exit_complete": json.loads(exit_complete.read_text()) if exit_complete.exists() else None,
        "exit_status_txt": exit_txt.read_text().strip() if exit_txt.exists() else None,
    }
(root / "batch_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
PY
exit "$rc"
