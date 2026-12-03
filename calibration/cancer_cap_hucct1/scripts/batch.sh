#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
python_bin="${PYTHON:-python3}"
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 TBB_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1
export PYTHONDONTWRITEBYTECODE=1
export TZ=Asia/Nicosia
out="${OUT_DIR:-${repo}_runs/hucct1_initial/total/hucct1_15s}"
finish() {
  rc=$?
  trap - EXIT
  "$python_bin" "$root/scripts/report.py" "$out" || true
  printf 'exit_code=%s\n' "$rc" > "$out/logs/exit_status.txt"
  exit "$rc"
}
trap finish EXIT
mkdir -p "$out/logs"
cd "$repo"
"$python_bin" "$root/scripts/run.py" all --out "$out" --workers "${WORKERS:-8}"
