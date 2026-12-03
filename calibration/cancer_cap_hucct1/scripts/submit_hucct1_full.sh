#!/usr/bin/env bash
# HuCCT1 full pipeline: Morris + Sobol SA, calibration, UQ for control/15s/60s/240s.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
session="${SESSION:-hucct1_full}"
if tmux has-session -t "$session" 2>/dev/null; then
  echo "Session $session already exists; refusing duplicate submission." >&2
  exit 1
fi

# Prefer PYTHON, then active/.venv, then python3 on PATH (no machine-specific paths).
# shellcheck source=../../../lib/python_env.sh
source "$repo/calibration/lib/python_env.sh"
python_bin="$(calibration_python "$repo")"

out_root="${OUT_ROOT:-${repo}_runs/hucct1_initial}"
case_workers="${CASE_WORKERS:-16}"          # 4×16 = 64 cores; leaves headroom on 112-core host
trajectories="${MORRIS_TRAJECTORIES:-20}"
n_saltelli="${N_SALTELLI:-64}"
trials="${CALIBRATION_TRIALS:-800}"
pdf="${PDF:-${repo}_runs/reports/HuCCT1_CAP_calibration_report.pdf}"

mkdir -p "$out_root/logs" "$out_root/total" "$(dirname "$pdf")"

# Build reconciled HuCCT1 targets from the shared workbook.
"$python_bin" -B "$root/scripts/prepare.py"

cat >"$out_root/launch_manifest.json" <<EOF
{
  "session": "$session",
  "cell_line": "HuCCT1",
  "out_root": "$out_root",
  "cases": ["control", "15s", "60s", "240s"],
  "stages": ["morris", "sobol", "calibrate", "uq"],
  "morris_trajectories": $trajectories,
  "n_saltelli": $n_saltelli,
  "calibration_trials": $trials,
  "case_workers": $case_workers,
  "pdf": "$pdf"
}
EOF

wrapper="$out_root/logs/launch_cases.sh"
cat >"$wrapper" <<EOF
#!/usr/bin/env bash
set -u
export PYTHON='$python_bin'
export OUT_ROOT='$out_root'
export CASE_WORKERS='$case_workers'
export MORRIS_TRAJECTORIES='$trajectories'
export N_SALTELLI='$n_saltelli'
export CALIBRATION_TRIALS='$trials'
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1 TZ=Asia/Nicosia
pids=()
for case in control 15s 60s 240s; do
  bash '$root/scripts/hucct1_case_batch.sh' "\$case" &
  pids+=("\$!")
  echo "launched \$case pid=\$!"
done
# Refresh PDF every 3 minutes while work is running.
(
  while true; do
    sleep 180
    "$python_bin" -B '$root/scripts/report_pdf.py' --root '$out_root/total' --pdf '$pdf' || true
    alive=0
    for pid in "\${pids[@]}"; do
      kill -0 "\$pid" 2>/dev/null && alive=1
    done
    [[ "\$alive" == 0 ]] && break
  done
) &
watch_pid=\$!
rc=0
for pid in "\${pids[@]}"; do
  wait "\$pid" || rc=1
done
wait "\$watch_pid" 2>/dev/null || true
"$python_bin" -B '$root/scripts/report_pdf.py' --root '$out_root/total' --pdf '$pdf' || true
printf 'exit_code=%s\n' "\$rc" > '$out_root/exit_status.txt'
exit "\$rc"
EOF
chmod +x "$wrapper" "$root/scripts/hucct1_case_batch.sh"

tmux new-session -d -s "$session" "bash '$wrapper' > '$out_root/logs/batch.log' 2>&1"

printf 'Submitted %s\n  cell line: HuCCT1\n  out: %s/total/hucct1_{control,15s,60s,240s}\n  stages: Morris → Sobol → calibrate → UQ\n  trials=%s  Morris traj=%s  Sobol N=%s  workers/case=%s\n  PDF: %s\n  log: %s/logs/batch.log\n' \
  "$session" "$out_root" "$trials" "$trajectories" "$n_saltelli" "$case_workers" "$pdf" "$out_root"
