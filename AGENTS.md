# AGENTS.md — lcbuilder

> Agent-facing guide for the `lcbuilder` project.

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
| `wotan==1.9` | Detrending |
| `foldedleastsquares==1.1.11` | Transit search (used by helper) |
| `Cython==3.0.6`, `pybind11==2.11.1` | Compiled extensions |

## Build & Test

### Run Tests (tox — primary method)

```bash
# All tests (unit + regression)
tox

# Unit tests only (fast, no external API calls)
tox -e unit

# Regression tests (live data downloads)
tox -e regression
```

### Run Tests (pytest directly)

```bash
# All tests
pytest --forked -n 1 -v -x lcbuilder/tests/

# Unit tests only
pytest --forked -n 1 -v -x -m unit lcbuilder/tests/

# Regression/network tests
pytest --forked -n 1 -v -x -m "regression or network" lcbuilder/tests/
```

### Test Markers

| Marker | Meaning |
|--------|---------|
| `unit` | Fast tests with no external dependencies (run in CI) |
| `regression` | Tests hitting live APIs and downloading astronomical data |
| `network` | Tests requiring live internet access |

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
- The `release.sh` script runs `tox -r > tests.log` and only proceeds to release if tests pass.

## Documentation goes in the same pull request

**Every pull request updates the documentation that its change touches, everywhere it is written, in that same pull request**:
`README.md`, this file, the docstrings and the examples. Performance changes included: a default, a log line, a file or a
limitation that changed (the listing of the available data went from always on to opt-in in 0.28.0, and this file said nothing
until now). Search the documents for the old behaviour before you open the pull request (`grep -rn`), and put a `Docs` section in
the description with what you updated or why nothing needed to be. When SHERLOCK shows or depends on the change, the pull request
that bumps the pin there updates its documents. Numbers in documents say where they come from (target, machine, repetitions) and
are ratios, not promises in seconds.
