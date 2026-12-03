#!/usr/bin/env bash
# Canonical EGI1 launcher name (parity with submit_hucct1_full.sh).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec bash "$here/submit_reconciled_tmux.sh" "$@"
