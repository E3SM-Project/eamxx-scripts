#!/bin/bash
# Create a virtual environment and install Balsam + PyYAML into it. Run once on a login node.
#
#   export PPE_VENV=/path/to/new/venv        # optional, default $HOME/balsam_env
#   export PPE_MODULES="frameworks"          # optional, default "frameworks"
#   ./setup_venv.sh
#
# Uses the Python from the loaded modules, which is what ALCF's Balsam guide does.
set -euo pipefail

: "${PPE_VENV:=$HOME/balsam_env}"
: "${PPE_MODULES=frameworks}"

for m in $PPE_MODULES; do module load "$m"; done

if [ -e "$PPE_VENV" ]; then
  echo "$PPE_VENV already exists. Remove it or choose another PPE_VENV." >&2
  exit 1
fi

echo "Python: $(command -v python3) ($(python3 --version))"
python3 -m venv "$PPE_VENV"
# shellcheck disable=SC1091
source "$PPE_VENV/bin/activate"
pip install --upgrade pip
pip install setuptools        # Python >= 3.12 dropped distutils; Balsam's CLI still imports it
pip install --pre balsam      # --pre: Balsam's releases are tagged as pre-releases
pip install pyyaml            # needed by the ppe_bundle scripts

echo
balsam --help | head -5
echo "Done. In each new shell:  export PPE_VENV=$PPE_VENV; source ppe_env.sh"
