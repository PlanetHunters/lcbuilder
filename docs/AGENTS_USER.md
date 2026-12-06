# lcbuilder, for people and agents that use it

Copy this file as the `AGENTS.md` of your project if you use `lcbuilder`. It says what the library does, how to call it and what
to ask the user before an agent runs it. Every block of code below that is marked `offline` is executed by the tests of the repository
(`test_docs_examples.py`), and every import of the others is checked to exist.

## What it is

`lcbuilder` builds a **light curve** (time, flux, flux error) ready for a transit search, from a TESS, Kepler or K2 target (it
downloads from MAST) or from a csv file of yours. It removes outliers, can mask noisy stretches and known transits, detrend, and
reduce stellar oscillations, looks up the star (mass, radius, effective temperature, limb darkening) and writes the files and diagnostic plots.
It is the first step of SHERLOCK. Python 3.11 or newer: `pip install lcbuilder`.

## The call

```python offline
import numpy as np
from lcbuilder.lcbuilder_class import LcBuilder
from lcbuilder.objectinfo.InputObjectInfo import InputObjectInfo

# a csv with the columns time, flux, flux_err (header included)
time = np.arange(0, 20, 2 / 1440.0)
flux = 1 + 5e-4 * np.random.default_rng(0).standard_normal(len(time))
np.savetxt("curve.csv", np.column_stack([time, flux, np.full(len(time), 5e-4)]), delimiter=",",
           header="time,flux,flux_err", comments="")

build = LcBuilder().build(InputObjectInfo("curve.csv"), "output/", plots=False)
print(len(build.lc), "points,", build.cadence, "s cadence, star assumed:", build.star_info.mass_assumed)
```

`build(object_info, object_dir, caches_root_dir=~/, cpus=..., plots=True, log_available_data=False)` writes into `object_dir`
(create it first, or use a temporary directory) and returns an `LcBuild` with `lc` (the light curve), `lc_data` (the light curve with the
columns of the mission files, for a mission target), `star_info`, `cadence`, `sectors`, `tpf_apertures`, `detrend_period` and others.

Three kinds of `ObjectInfo` say where the data comes from:

| Class | Data | Network |
|---|---|---|
| `InputObjectInfo(input_file, ...)` | your csv; the star is assumed (`star_info.mass_assumed` is true) unless you give `star_info` | no |
| `MissionInputObjectInfo(mission_id, input_file, ...)` | your csv for a TIC, KIC or EPIC id; the star is looked up in the catalogs | yes (the star) |
| `MissionObjectInfo(sectors, mission_id, ..., author, cadence, ...)` | the archive: `sectors` is a list of sectors, quarters or campaigns, or `'all'`; `author` and `cadence` are lists | yes |

```python
from lcbuilder import constants
from lcbuilder.lcbuilder_class import LcBuilder
from lcbuilder.objectinfo.MissionObjectInfo import MissionObjectInfo

# TESS sector 13 of TIC 352315023, SPOC authors, 120 s cadence
object_info = MissionObjectInfo([13], "TIC 352315023", author=[constants.SPOC_AUTHOR], cadence=[120])
build = LcBuilder().build(object_info, "output/", log_available_data=True)
```

## Files written to `object_dir`

`lc.csv`, `params_star.csv`, and the diagnostic plots in `flux_diff/`, `periodicity/` and `rms_mask/` (not with `plots=False`). A mission
target also writes `apertures.yaml` and keeps the target pixel files in `tpfs/`.

## What an agent must ask or check before it runs this

1. **A mission target downloads from MAST.** Say it, and ask before a target with many sectors (each sector is a download and the files go to
   `~/.lightkurve-cache`). Use `InputObjectInfo` when the user already has the curve.
2. **The list of what the archives hold is off by default** (it takes 10 to 35 s and only writes to the log). Ask for it with
   `log_available_data=True` when the user has to choose sectors, authors or cadences.
3. **`author` must fit the mission.** The `Kepler` author has data of KIC targets only and `K2`/`EVEREST` of EPIC targets only; for the
   others lcbuilder skips them (it logs `Skipping author`). SPOC (120 s, 20 s) and TESS-SPOC (600 s, 1800 s) are TESS authors.
4. **Vizier is used for the star parameters of Kepler and K2 targets.** If it is down the build of those targets fails: say so, do not
   retry in a loop.
5. **Do not give `build` the directory of your project as `object_dir` without looking:** it writes there. Use a directory of its own.
6. `plots=False` skips the diagnostic plots; the light curve is the same.

## Errors you will meet

| You see | It is |
|---|---|
| `RemoteServiceError`, timeouts, `SearchError` | MAST or Vizier down or throttling: wait, do not loop |
| `No data for author X and cadence Y` | that author has nothing for the target and cadence: try another author or cadence |
| `ObjectProcessingError` | the target has no data for the sectors, authors and cadence you asked |
