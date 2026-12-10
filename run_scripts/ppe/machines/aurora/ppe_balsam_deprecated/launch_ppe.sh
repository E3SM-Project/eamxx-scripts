#!/bin/bash
# Usage: ./launch_ppe.sh [ppe_config.yaml]
#   START_SITE=1 ./launch_ppe.sh     also run `balsam site start` first
#   DRY=1 ./launch_ppe.sh            print commands, change nothing
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CFG="${1:-$HERE/ppe_config.yaml}"

# Load modules + virtual env from $PPE_VENV / $PPE_MODULES (see ppe_env.sh).
# Skip with SKIP_ENV=1 if you have already activated an environment yourself.
if [ "${SKIP_ENV:-0}" != 1 ]; then
  # shellcheck disable=SC1091
  source "$HERE/ppe_env.sh"
fi

run() { echo "+ $*"; [ "${DRY:-0}" = 1 ] || "$@"; }

[ "${START_SITE:-0}" = 1 ] && run balsam site start
run balsam site ls
run python3 "$HERE/make_job_template.py" -c "$CFG"
if [ "${DRY:-0}" = 1 ]; then
  python3 "$HERE/ppe.py" -c "$CFG" --dry-run
else
  python3 "$HERE/ppe.py" -c "$CFG"
fi
run balsam app ls

SUBMIT="$(python3 "$HERE/ppe.py" -c "$CFG" --print-submit)"
run $SUBMIT
run balsam job ls
