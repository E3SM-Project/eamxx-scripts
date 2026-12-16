#!/bin/bash
# Create a virtual environment with Ensemble Launcher + PyYAML. Run once on a login node.
#
#   export PPE_VENV=/path/to/new/venv        # optional, default $HOME/el_env
#   export PPE_MODULES="frameworks"          # optional, default "frameworks"
#   export PPE_PROXY=http://proxy.alcf.anl.gov:3128   # optional; set if pip can't reach the internet
#   ./setup_venv.sh
set -euo pipefail

: "${PPE_VENV:=$HOME/el_env}"
: "${PPE_MODULES=frameworks}"

if [ -n "${PPE_PROXY:-}" ]; then
  export HTTP_PROXY="$PPE_PROXY" HTTPS_PROXY="$PPE_PROXY" http_proxy="$PPE_PROXY" https_proxy="$PPE_PROXY"
fi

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
pip install "ensemble_launcher[all]"
pip install pyyaml

echo
python3 -c "import ensemble_launcher; print('ensemble_launcher imported from', ensemble_launcher.__file__)"
echo "Done. In each new shell:  export PPE_VENV=$PPE_VENV; source ppe_env.sh"
