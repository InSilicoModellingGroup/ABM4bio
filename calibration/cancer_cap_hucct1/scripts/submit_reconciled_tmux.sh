#!/usr/bin/env bash
# Convenience alias: full HuCCT1 SA → Optuna → UQ for all four conditions.
# Prefer submit_hucct1_full.sh for the documented Morris/Sobol-aware launcher.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec bash "$here/submit_hucct1_full.sh" "$@"
