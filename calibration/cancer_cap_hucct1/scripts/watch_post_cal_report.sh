#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="$(cd "$root/../.." && pwd)"
# shellcheck source=../../../lib/python_env.sh
source "$repo/calibration/lib/python_env.sh"
python_bin="$(calibration_python "$repo")"
out_root="${OUT_ROOT:-${repo}_runs/hucct1_refit_latest/post_cal_sa_uq}"
pdf="${PDF:-${repo}_runs/reports/HuCCT1_CAP_calibration_report.pdf}"
mkdir -p "$(dirname "$pdf")"
while true; do
  "$python_bin" -B "$root/scripts/report_pdf.py" --root "$out_root/total" --pdf "$pdf" || true
  sleep 120
done
