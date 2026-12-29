# AGENTS.md — lcbuilder

> Agent-facing guide for the `lcbuilder` project.

## Read the `docs/` folder first

The `docs/` folder says how the project is meant to be worked on. Before anything beyond a trivial edit, read what applies, and
update it in the same change when you change what it describes:

| When you... | Read |
|---|---|
| write, change, run or fix tests; decide where a check belongs; touch the CI, `tox.ini` or `release.sh` | `docs/TESTING.md`: the types of test, what runs at each stage of the life of a change (pull request, night, release, after the release), what a test may do |
| use lcbuilder from your own code or from an agent | `docs/AGENTS_USER.md`, the guide that users copy as their `AGENTS.md` |

## Before Making Changes

Always understand the user's question or command fully before writing any code. If there is any ambiguity or doubt about what to change, ask clarifying questions. Only make edits when the action is clear and unambiguous. Do not assume intent — confirm it.

## Project Intent

**lcbuilder** is a Python library for building and preprocessing photometric light curves from space-based missions (TESS, Kepler, K2). It orchestrates data retrieval from MAST, star catalog lookups, outlier removal, detrending, stellar oscillation reduction, and produces standardized outputs for downstream transit search (e.g., SHERLOCK).

- **Package:** `lcbuilder`
- **Version:** `0.26.0`
- **Author:** M. Dévora-Pajares
- **Repository:** https://github.com/PlanetHunders/lcbuilder

## Architecture

```
lcbuilder/
├── lcbuilder_class.py          # LcBuilder — main orchestrator
├── LcBuild.py                  # Output data container
├── helper.py                   # LcbuilderHelper — static utilities
├── HarmonicSelector.py         # Harmonic period detection
├── eleanor_manager.py          # Eleanor submodule manager
├── objectinfo/                 # Target definitions
│   ├── ObjectInfo.py           # Abstract base
│   ├── MissionObjectInfo.py    # TESS/Kepler/K2 targets
│   ├── MissionInputObjectInfo.py
│   ├── InputObjectInfo.py      # User-provided CSV input
│   └── preparer/
│       ├── LightcurveBuilder.py
│       ├── MissionLightcurveBuilder.py
│       └── mission_data_preparer.py
├── star/                       # Star catalog lookups
│   ├── starinfo.py
│   ├── StarCatalog.py
│   ├── TicStarCatalog.py
│   ├── KicStarCatalog.py
│   ├── EpicStarCatalog.py
│   └── HabitabilityCalculator.py
├── curve_preparer/
│   ├── CurvePreparer.py
│   └── Flattener.py
├── photometry/
│   └── aperture_extractor.py
├── eleanorSub/                 # Git submodule: forked eleanor
└── tests/
```

### Key Classes

| Class | Role |
|-------|------|
| `LcBuilder` | Main orchestrator. Dispatches to `LightcurveBuilder` based on `ObjectInfo` type. |
| `MissionObjectInfo` | Target from TESS/Kepler/K2 missions. |
| `InputObjectInfo` | Target from a user-provided CSV file (`time, flux, flux_err`). |
| `MissionLightcurveBuilder` | Fetches data via `lightkurve`, `eleanor`, or `everest`. |
| `LcBuild` | Output container holding processed `LightCurve`, metadata, and `StarInfo`. |
| `LcbuilderHelper` | Static utilities for binning, masking, detrending, period grids. |

### Execution Flow

1. User creates an `ObjectInfo` subclass instance.
2. Calls `LcBuilder.build(object_info, output_dir)`.
3. Data is fetched from MAST, preprocessed (outliers, detrending, oscillation reduction). For every author of the object and
   every cadence the archive is searched and the files downloaded; **authors that cannot have data of the mission are skipped**
   (`Kepler` for a TIC or an EPIC; `K2` and `EVEREST` for a TIC or a KIC), because the search takes seconds and can only come back empty.
   The listing of everything the archives hold for the target (all authors, cadences and sectors: three searches of the whole
   archive, 10 to 35 s) is **only written to the log and is off by default**: `LcBuilder.build(..., log_available_data=True)`.
4. Results saved to `output_dir` (`lc.csv`, `params_star.csv`, `apertures.yaml`, plots).
5. `LcBuild` object is returned.

## Entrypoints

This is a **Python library only** — no CLI or `console_scripts`.

```python
from lcbuilder.lcbuilder_class import LcBuilder
from lcbuilder.objectinfo.MissionObjectInfo import MissionObjectInfo
from lcbuilder.objectinfo.InputObjectInfo import InputObjectInfo
from lcbuilder import constants

builder = LcBuilder()
object_info = MissionObjectInfo(
    sectors=[1, 2],                # or "all"
    mission_id="TIC 352315023",
    author=[constants.SPOC_AUTHOR],
    cadence=[120]
)
lc_build = builder.build(object_info, "./output/")

# Access results
print(lc_build.lc)        # lightkurve.LightCurve
print(lc_build.star_info) # StarInfo (mass, radius, teff, LD coeffs)
```

## Environment Setup

### Prerequisites

- Python `>= 3.11`
- `conda` (recommended, or `python3.11` venv)

### Option A: Conda (recommended)

```bash
cd /path/to/lcbuilder
conda env create -f environment.yml
conda activate lcbuilder
```

The `environment.yml` defines `python=3.11` and includes build tools (`compilers`, `cython`, `pybind11`).

### Option B: pip in a fresh venv

```bash
python3.11 -m venv venv
source venv/bin/activate
pip install -e .
```

### Key Dependencies

| Package | Purpose |
|---------|---------|
| `lightkurve==2.5.0` | Download mission data |
| `astropy==7.0.1` | Astronomical computations |
| `numpy==2.1.1` | Core numerics |
| `pandas==2.2.3` | Data handling |
| `matplotlib==3.10.1` | Plotting |
| `photutils==2.2.0` | Photometry utilities |
| `wotan==2.1.6` | Detrending |
| `transitleastsquares==2.5.1` | Transit search (used by helper) |
| `Cython==3.0.6`, `pybind11==2.11.1` | Compiled extensions |

## Build & Test

The scheme is the one of SHERLOCK (`docs/TESTING.md` here and there): every test has a **type** (`unit` by default, `integration`,
`e2e`, `smoke`, `regression`, `perf`) and may have **conditions** (`network`, `slow`), and the stages of the life of a change pick
them with `-m`. A test that needs MAST is marked `network`: it is skipped, not failed, when the service cannot be reached or answers
an error (`conftest.py`, `lcbuilder/tests/service_errors.py`), and it never runs in a pull request.

### Run Tests (tox)

```bash
tox -e py311-gha        # what the CI runs on every pull request: offline and not slow (~10 s), no sockets allowed
tox -e py311-local      # what the release adds: the tests that need MAST or Vizier (minutes)
tox -e py311-nightly    # the network tests, retried twice (what the night runs)
tox                     # gha and local: what release.sh runs
bash tools/verify_package.sh   # build the wheel, install it in a clean environment, import every module, build a light curve from a file
```

### Run Tests (pytest directly)

```bash
pytest -n 4 --dist loadfile --disable-socket --allow-unix-socket -m "not network and not slow" lcbuilder/tests   # the pull request gate
pytest -m "network" lcbuilder/tests                                                                              # the online tests
pytest lcbuilder/tests/test_helper.py -x                                                                         # while developing: stop at the first
```

`-x` is for the loop of one developer, never for a gate: a gate reports everything that fails. A CI that ends in 10 seconds is not
running tests: read the number of tests of a run, not its colour (this one used to provision `tox-conda`, fail to find conda and
end green without running a single test).

### Test Markers

| Marker | Meaning |
|--------|---------|
| `unit` | the default (`conftest.py` adds it): one function or class with its inputs made by the test |
| `integration` | several modules together on small data (`LcBuilder.build` on a light curve read from a file) |
| `e2e` | `build` run to the end on a real target (MAST) |
| `smoke` | what the installed package promises: every module imports |
| `regression` | a validated result that must not change without a decision |
| `perf` | time and scaling: never assert seconds, compare with an alternative measured in the same process |
| `network` | needs MAST or Vizier; skipped when it cannot be reached |
| `slow` | about a minute or more |

The tests work in a temporary directory (`TestsLcBuilderAbstract.setUp`): `build` writes `lc.csv`, `params_star.csv` and plots into the
directory it is given, and the tests used to give it `./`, which left `flux_diff/` and `periodicity/` in the repository.

## Execution Recipes

### Use Case A: Import as a Library (Standard)

```python
from lcbuilder.lcbuilder_class import LcBuilder
from lcbuilder.objectinfo.MissionObjectInfo import MissionObjectInfo
from lcbuilder import constants

builder = LcBuilder()
object_info = MissionObjectInfo(
    sectors="all",
    mission_id="TIC 352315023",
    author=[constants.SPOC_AUTHOR],
    cadence=[120]
)
lc_build = builder.build(object_info, "./output_dir/")
```

### Use Case B: User-Provided Input File

```python
from lcbuilder.lcbuilder_class import LcBuilder
from lcbuilder.objectinfo.InputObjectInfo import InputObjectInfo

builder = LcBuilder()
object_info = InputObjectInfo("path/to/my_lightcurve.csv")
lc_build = builder.build(object_info, "./output/")
```

### Use Case C: Coordinates-Based Target (TESS FFI via Eleanor)

```python
object_info = MissionObjectInfo(
    sectors="all",
    mission_id=None,
    ra=300.47,
    dec=-71.96,
    author=[constants.ELEANOR_AUTHOR],
    cadence=[600]
)
lc_build = LcBuilder().build(object_info, "./output/")
```

### Important Notes

- **Cache directories**: `.lightkurve-cache/` and `.eleanor/` are created under `~/` by default.
- **Internet required**: For `MissionObjectInfo`, live MAST/TESS data downloads are needed unless cached.
- **No CLI**: All interaction is via Python imports.
- The `release.sh` script runs `tox -r > tests.log` (the `gha` and the `local` stage) and only proceeds if every test passes; then it
  builds the package and runs `tools/verify_package.sh` on it before it commits and tags. After the release, `tools/verify_release.sh VERSION`
  installs the published version from PyPI in a clean environment and checks it.
- MAST and Vizier can be down or throttled: that is a skip of a `network` test, not a failure of the change. The tests of Kepler and K2
  stars read their parameters from Vizier and skip themselves when it answers nothing (`skip_unless_vizier`).

## Documentation goes in the same pull request

**Every pull request updates the documentation that its change touches, everywhere it is written, in that same pull request**:
`README.md`, this file, `docs/TESTING.md`, `docs/AGENTS_USER.md`, `CHANGELOG.md` (under *Unreleased*), the docstrings and the examples. Performance changes included: a default, a log line, a file or a
limitation that changed (the listing of the available data went from always on to opt-in in 0.28.0, and this file said nothing
until now). Search the documents for the old behaviour before you open the pull request (`grep -rn`), and put a `Docs` section in
the description with what you updated or why nothing needed to be. When SHERLOCK shows or depends on the change, the pull request
that bumps the pin there updates its documents. Numbers in documents say where they come from (target, machine, repetitions) and
are ratios, not promises in seconds.
