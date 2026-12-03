#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
python_bin="${PYTHON:-python3}"
run_root="${RUN_ROOT:-${repo}_runs/timed_cycle/total}"
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 TBB_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 TZ=Asia/Nicosia
mkdir -p "$run_root/reports"
pids=()
for condition in control 60s 240s; do
  out="$run_root/egi1_$condition"
  mkdir -p "$out/logs"
  (
    set +e
    "$python_bin" "$root/scripts/run_conditions.py" all --case "$condition" \
      --out "$out" --workers "${CASE_WORKERS:-4}"
    rc=$?
    printf 'exit_code=%s\n' "$rc" > "$out/logs/exit_status.txt"
    exit "$rc"
  ) > "$out/logs/pipeline.log" 2>&1 &
  pids+=("$!")
done
while true; do
  active=0
  for pid in "${pids[@]}"; do
    if kill -0 "$pid" 2>/dev/null; then active=1; fi
  done
  # Keep refreshing until the existing 15 s run has also reached a terminal state.
  if "$python_bin" -c 'import json,sys,pathlib;p=pathlib.Path(sys.argv[1]);s=json.loads(p.read_text()).get("stage") if p.exists() else "not started";sys.exit(0 if s not in ("complete","failed","not started") else 1)' \
      "$run_root/egi1_15s/status.json"; then active=1; fi
  "$python_bin" "$root/scripts/report_pdf.py" --root "$run_root" || true
  if [[ "$active" == 0 ]]; then break; fi
  sleep 60
done
rc=0
for pid in "${pids[@]}"; do
  wait "$pid" || rc=1
done
"$python_bin" "$root/scripts/report_pdf.py" --root "$run_root"
exit "$rc"
