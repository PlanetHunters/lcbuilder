#!/bin/bash

set -e

run_tests=false
git_tag=""
for arg in "$@"; do
  if [[ "${arg}" == "--tests" ]]; then
    run_tests=true
  elif [[ -z "${git_tag}" ]]; then
    git_tag="${arg}"
  else
    echo "Unknown argument: ${arg}" >&2
    exit 1
  fi
done
if [[ -z "${git_tag}" ]]; then
  echo "Usage: $0 VERSION [--tests]" >&2
  exit 1
fi

CONDA_EXE="${CONDA_EXE:-$(command -v conda || true)}"
if [[ -z "${CONDA_EXE}" ]]; then
  echo "Could not find conda. Set CONDA_EXE before running this script." >&2
  exit 1
fi
CONDA_BASE="$(${CONDA_EXE} info --base)"
export CONDA_EXE
export PATH="${CONDA_BASE}/condabin:${CONDA_BASE}/bin:${PATH}"

rm -f tests.log
rm -rf dist* .tox .pytest_cache build lcbuilder-reqs *egg-info
conda env remove -n lcbuilder-reqs -y 2>/dev/null || true
tests_results="skipped"
if [[ "${run_tests}" == true ]]; then
  python -m tox -r > tests.log
  tests_results=$(grep "congratulations" tests.log || true)
else
  echo "Skipping tests (use --tests to run them)."
fi
if [[ "${run_tests}" != true || -n "${tests_results}" ]]; then
  echo "Building"
  set +e
  rm -rf dist* .tox .pytest_cache build lcbuilder-reqs
  conda env remove -n lcbuilder-reqs -y 2>/dev/null || true
  set -e
  conda create --override-channels -c conda-forge -n lcbuilder-reqs python=3.11 -y
  RELEASE_PYTHON="${CONDA_BASE}/envs/lcbuilder-reqs/bin/python"
  "${RELEASE_PYTHON}" -m pip install pip setuptools Cython extension-helpers numpy==2.1.1 pybind11
  "${RELEASE_PYTHON}" -m pip install .
  # what the tests of the source tree cannot see: the built package, installed in a clean environment (tools/check_installed.py)
  if [[ -f tools/verify_package.sh ]]; then
    bash tools/verify_package.sh "${RELEASE_PYTHON}"
  fi
  "${RELEASE_PYTHON}" -m pip list --format=freeze > requirements.txt
  git pull
  sed -i '5s/.*/version = "'${git_tag}'"/' setup.py
  git add requirements.txt
  git add setup.py
  git commit -m "Preparing release ${git_tag}"
  git tag ${git_tag} -m "New release"
  git push && git push --tags
else
  echo "Tests failed; release aborted."
  exit 1
fi
set +e
rm -rf lcbuilder-reqs dist* .tox .pytest_cache build *egg-info
conda env remove -n lcbuilder-reqs -y 2>/dev/null || true
set -e
