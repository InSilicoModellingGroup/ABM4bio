#!/usr/bin/env bash
# One HuCCT1 condition: Morris → Sobol → calibrate → UQ.
set -uo pipefail
scripts="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python_bin="${PYTHON:-python3}"
out_root="${OUT_ROOT:?OUT_ROOT required}"
case="${1:?case required}"
case_workers="${CASE_WORKERS:-16}"
trajectories="${MORRIS_TRAJECTORIES:-20}"
n_saltelli="${N_SALTELLI:-64}"
trials="${CALIBRATION_TRIALS:-800}"
uq_draws="${UQ_DRAWS:-64}"
bootstrap_refits="${BOOTSTRAP_REFITS:-20}"
bootstrap_trials="${BOOTSTRAP_TRIALS:-120}"

export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 TBB_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 TZ=Asia/Nicosia

out="$out_root/total/hucct1_$case"
mkdir -p "$out/logs"
log="$out/logs/pipeline.log"
set +e
{
  echo "=== $(date -Is) START HuCCT1 $case ==="

  if [[ ! -f "$out/fix_free.json" ]]; then
    "$python_bin" -B "$scripts/run_conditions.py" sa --case "$case" --od-proxy total \
      --out "$out" --workers "$case_workers" --trajectories "$trajectories"
  else
    echo "Morris already present; skipping"
  fi
  rc=$?; if [[ $rc -ne 0 ]]; then echo "Morris failed rc=$rc"; printf 'exit_code=%s\n' "$rc" >"$out/logs/exit_status.txt"; exit "$rc"; fi

  if [[ ! -f "$out/sobol.json" ]]; then
    "$python_bin" -B "$scripts/sobol_sa.py" --case "$case" --out "$out" \
      --workers "$case_workers" --n-saltelli "$n_saltelli"
  else
    echo "Sobol already present; skipping"
  fi
  rc=$?; if [[ $rc -ne 0 ]]; then echo "Sobol failed rc=$rc"; printf 'exit_code=%s\n' "$rc" >"$out/logs/exit_status.txt"; exit "$rc"; fi

  if [[ ! -f "$out/calibration_best.json" ]]; then
    "$python_bin" -B "$scripts/run_conditions.py" calibrate --case "$case" --od-proxy total \
      --out "$out" --workers "$case_workers" --trials "$trials" --optuna-jobs 4
  else
    echo "Calibration already present; skipping"
  fi
  rc=$?; if [[ $rc -ne 0 ]]; then echo "Calibration failed rc=$rc"; printf 'exit_code=%s\n' "$rc" >"$out/logs/exit_status.txt"; exit "$rc"; fi

  if [[ ! -f "$out/uq.json" ]]; then
    "$python_bin" -B "$scripts/run_conditions.py" uq --case "$case" --od-proxy total \
      --out "$out" --workers "$case_workers" --uq-draws "$uq_draws" \
      --bootstrap-refits "$bootstrap_refits" --bootstrap-trials "$bootstrap_trials" \
      --optuna-jobs 4
  else
    echo "UQ already present; skipping"
  fi
  rc=$?
  echo "=== $(date -Is) DONE HuCCT1 $case rc=$rc ==="
  printf 'exit_code=%s\n' "$rc" >"$out/logs/exit_status.txt"
  exit "$rc"
} >"$log" 2>&1
exit $?
