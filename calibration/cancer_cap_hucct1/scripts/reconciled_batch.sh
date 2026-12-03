#!/usr/bin/env bash
# HuCCT1 four-condition Morris → Optuna → UQ batch (total OD proxy).
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
python_bin="${PYTHON:-python3}"
run_root="${RUN_ROOT:-${repo}_runs/hucct1_initial}"
pdf="${PDF:-${repo}_runs/reports/HuCCT1_CAP_calibration_report.pdf}"
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 TBB_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 TZ=Asia/Nicosia
mkdir -p "$run_root/total" "$(dirname "$pdf")"

pids=()
for condition in control 15s 60s 240s; do
  out="$run_root/total/hucct1_$condition"
  mkdir -p "$out/logs"
  (
    set +e
    "$python_bin" -B "$root/scripts/run_conditions.py" all --case "$condition" \
      --od-proxy total --out "$out" --workers "${CASE_WORKERS:-12}"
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
  "$python_bin" -B "$root/scripts/report_pdf.py" --root "$run_root/total" --pdf "$pdf" || true
  if [[ "$active" == 0 ]]; then break; fi
  sleep 120
done
rc=0
for pid in "${pids[@]}"; do wait "$pid" || rc=1; done
"$python_bin" -B "$root/scripts/report_pdf.py" --root "$run_root/total" --pdf "$pdf"
printf 'exit_code=%s\n' "$rc" > "$run_root/exit_status.txt"
exit "$rc"
