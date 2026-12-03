#!/usr/bin/env bash
# Launch Morris → Sobol → UQ for treated cases after the new calibrations.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
session="${SESSION:-hucct1_post_cal_sa_uq}"
if tmux has-session -t "$session" 2>/dev/null; then
  echo "Session $session already exists; refusing duplicate submission." >&2
  exit 1
fi

# Prefer PYTHON, then active/.venv, then python3 on PATH (no machine-specific paths).
# shellcheck source=../../../lib/python_env.sh
source "$repo/calibration/lib/python_env.sh"
python_bin="$(calibration_python "$repo")"

refit_root="${REFIT_ROOT:-${repo}_runs/hucct1_refit_latest}"
out_root="${OUT_ROOT:-${repo}_runs/hucct1_refit_latest/post_cal_sa_uq}"
case_workers="${CASE_WORKERS:-16}"
trajectories="${MORRIS_TRAJECTORIES:-20}"
n_saltelli="${N_SALTELLI:-64}"

mkdir -p "$out_root/logs" "$out_root/total"

"$python_bin" -B "$root/scripts/prepare_post_cal_analysis.py" \
  --refit-root "$refit_root" \
  --out-root "$out_root" \
  --workers 4

if [[ ! -e "$out_root/total/hucct1_control" ]]; then
  ln -sfn "${repo}_runs/hucct1_initial/total/hucct1_control" "$out_root/total/hucct1_control"
fi

cat >"$out_root/launch_manifest.json" <<EOF
{
  "session": "$session",
  "refit_root": "$refit_root",
  "out_root": "$out_root",
  "cases": ["15s", "60s", "240s"],
  "morris_trajectories": $trajectories,
  "n_saltelli": $n_saltelli,
  "case_workers": $case_workers,
  "note": "Morris SA then Sobol on free factors then UQ with new treated calibration_best; control symlink for comparisons"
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
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1 TZ=Asia/Nicosia
pids=()
for case in 15s 60s 240s; do
  bash '$root/scripts/post_cal_sa_uq_batch.sh' "\$case" &
  pids+=("\$!")
  echo "launched \$case pid=\$!"
done
rc=0
for pid in "\${pids[@]}"; do
  wait "\$pid" || rc=1
done
printf 'exit_code=%s\n' "\$rc" > '$out_root/exit_status.txt'
# Refresh the canonical PDF with per-case SA/UQ pages and cross-case comparisons.
"$python_bin" -B '$root/scripts/report_pdf.py' \
  --root '$out_root/total' \
  --pdf '${repo}_runs/reports/HuCCT1_CAP_calibration_report.pdf' \
  || true
exit "\$rc"
EOF
chmod +x "$wrapper" "$root/scripts/post_cal_sa_uq_batch.sh" "$root/scripts/submit_post_cal_sa_uq.sh"

tmux new-session -d -s "$session" "bash '$wrapper' > '$out_root/logs/batch.log' 2>&1"

printf 'Submitted %s\n  out: %s/total/hucct1_{15s,60s,240s}\n  Morris traj=%s  Sobol N=%s  workers/case=%s\n  log: %s/logs/batch.log\n' \
  "$session" "$out_root" "$trajectories" "$n_saltelli" "$case_workers" "$out_root"
