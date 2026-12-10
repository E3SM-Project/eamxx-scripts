#!/bin/bash
# Source this file (don't execute it) to load the Python environment for the PPE scripts:
#
#     source ppe_env.sh
#
# Controlled by environment variables (set them in your shell or ~/.bashrc):
#   PPE_VENV      virtual env directory        (default: $HOME/el_env)
#   PPE_MODULES   space-separated modules      (default: "frameworks"; set to "" for none)
#
# Example:
#   export PPE_VENV=/lus/flare/projects/E3SM_Dec/2026-2027-PPE/el_env
#   export PPE_MODULES="frameworks"
#   source ppe_env.sh

: "${PPE_VENV:=$HOME/el_env}"
: "${PPE_MODULES=frameworks}"
export PPE_VENV PPE_MODULES

for m in $PPE_MODULES; do
  module load "$m" || echo "ppe_env.sh: WARNING: could not load module $m" >&2
done

if [ ! -f "$PPE_VENV/bin/activate" ]; then
  echo "ppe_env.sh: no virtual env at $PPE_VENV -- run ./setup_venv.sh first" >&2
  return 1 2>/dev/null || exit 1
fi
# shellcheck disable=SC1091
source "$PPE_VENV/bin/activate"
if python3 -c "import ensemble_launcher" 2>/dev/null; then
  el_status="importable"
else
  el_status="NOT FOUND"
fi
echo "ppe_env.sh: using $(command -v python3); ensemble_launcher: ${el_status}"
