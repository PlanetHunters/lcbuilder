#!/bin/bash
# After a release: installs the PUBLISHED version from PyPI in a clean virtual environment and checks it.
# Usage: tools/verify_release.sh VERSION [python]
set -e
VERSION="${1:?Usage: tools/verify_release.sh VERSION [python]}"
PYTHON="${2:-python3}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "${WORK}"' EXIT

"${PYTHON}" -m venv "${WORK}/venv"
# --no-cache-dir: the index of pip can be stale right after an upload
"${WORK}/venv/bin/python" -m pip install -q --no-cache-dir "lcbuilder==${VERSION}" > "${WORK}/install.log" 2>&1 \
  || { tail -30 "${WORK}/install.log"; exit 1; }
cd "${WORK}"
export MPLBACKEND=Agg
"${WORK}/venv/bin/python" -W ignore "${ROOT}/tools/check_installed.py" "${VERSION}"
"${WORK}/venv/bin/python" -m pip check || echo "pip check reported conflicts (above): record the intentional ones"
echo "release ${VERSION} verified"
