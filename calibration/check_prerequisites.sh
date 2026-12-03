#!/usr/bin/env bash
# Verify that a freshly cloned marion_cap checkout can run the Optuna pipeline.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=lib/python_env.sh
source "$repo/calibration/lib/python_env.sh"

ok=0
fail=0
note() { printf '  - %s\n' "$*"; }
pass() { printf '[OK] %s\n' "$*"; ok=$((ok+1)); }
warn() { printf '[WARN] %s\n' "$*"; }
bad()  { printf '[FAIL] %s\n' "$*"; fail=$((fail+1)); }

printf 'ABM4bio calibration prerequisites (%s)\n' "$repo"

if [[ -x "$repo/build/ABM4bio" && -f "$repo/build/libABM4bio.so" ]]; then
  pass "engine build/ABM4bio (+ libABM4bio.so)"
else
  bad "missing build/ABM4bio or libABM4bio.so — run: cmake --build build -j\$(nproc)"
fi

python_bin="$(calibration_python "$repo")"
if "$python_bin" - <<'PY' >/dev/null 2>&1
import numpy, optuna, matplotlib, openpyxl
PY
then
  pass "Python deps via $python_bin (numpy, optuna, matplotlib, openpyxl)"
else
  bad "Python packages missing for $python_bin — create .venv and pip install -r calibration/requirements.txt"
fi

if command -v tmux >/dev/null 2>&1; then
  pass "tmux available"
else
  warn "tmux not found — full four-condition launcher needs tmux; single-case scripts still work"
fi

if [[ -n "${BDMSYS:-}" && -d "${BDMSYS}" ]]; then
  pass "BDMSYS=$BDMSYS"
elif [[ -f "$repo/build/CMakeCache.txt" ]]; then
  bdm=""
  if grep -q '^BDMSYS:PATH=' "$repo/build/CMakeCache.txt"; then
    bdm="$(sed -n 's/^BDMSYS:PATH=//p' "$repo/build/CMakeCache.txt" | head -1)"
  elif grep -q '^BioDynaMo_DIR:PATH=' "$repo/build/CMakeCache.txt"; then
    # share/cmake → install prefix
    cmake_dir="$(sed -n 's/^BioDynaMo_DIR:PATH=//p' "$repo/build/CMakeCache.txt" | head -1)"
    bdm="$(cd "${cmake_dir}/../.." 2>/dev/null && pwd || true)"
  elif grep -q '^BDM_USE_FILE:FILEPATH=' "$repo/build/CMakeCache.txt"; then
    use_file="$(sed -n 's/^BDM_USE_FILE:FILEPATH=//p' "$repo/build/CMakeCache.txt" | head -1)"
    bdm="$(cd "$(dirname "$use_file")/../.." 2>/dev/null && pwd || true)"
  fi
  if [[ -n "$bdm" && -d "$bdm" ]]; then
    pass "BioDynaMo from CMakeCache: $bdm"
  else
    bad "CMakeCache present but BioDynaMo path could not be resolved"
  fi
else
  bad "BioDynaMo environment not found — source thisbdm.sh or build so CMakeCache records BDMSYS / BioDynaMo_DIR"
fi

for pkg in cancer_cap_egi1_15s cancer_cap_hucct1; do
  if [[ -f "$repo/calibration/$pkg/data/source/chemistry_summary.csv" ]]; then
    pass "experimental chemistry present ($pkg)"
  else
    bad "missing calibration/$pkg/data/source/chemistry_summary.csv"
  fi
done

printf '\nSummary: %s passed, %s failed\n' "$ok" "$fail"
if [[ "$fail" -gt 0 ]]; then
  note "See calibration/README.md for the full clone → run sequence."
  exit 1
fi
exit 0
