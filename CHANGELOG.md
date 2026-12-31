# Changelog

## Unreleased

### Fixed

- `LcbuilderHelper.mask_transits_dict` (used by SHERLOCK for `INITIAL_OIS_MASK`) replaced all the flux errors by NaN.
- The automatic detrending took almost any curve, pure noise included, as periodic: it compared the position of the
  highest periodogram peak with 0.0008 instead of its amplitude. Now the amplitude of the peak has to exceed 0.0008
  (800 ppm) and its Lomb-Scargle false alarm probability has to be below 0.001.

### Breaking (1.0.0)

- The transit search is now `transitleastsquares` 2.5.2, the upstream package, instead of the `foldedleastsquares` fork.
  Code that imports `foldedleastsquares` through lcbuilder's dependencies has to import `transitleastsquares`.
- The `search_engine` argument of `ObjectInfo`, its subclasses and `LcBuilder` is gone: there is no GPU search.
- Stellar parameters come from the catalog query of `transitleastsquares`, which reads the TIC columns by name.
- `wotan` 2.1.6 (was 1.9). Biweight and cosine trends differ by less than 1 ppm in the median (up to some tens of ppm in
  single points). Its Gaussian process only clips outliers when asked to, so it is now called with `robust=True`; without
  it the trend follows the transits.

### Fixed

- `LcbuilderHelper.correct_epoch` moved Kepler and K2 epochs given in BJD to the TESS time (BJD - 2457000) instead of BKJD
  (BJD - 2454833), 2167 d off. SHERLOCK uses it to mask the KOIs and K2 objects of interest (`INITIAL_OIS_MASK`), which
  were masked at the wrong phase; WATSON uses it for the epoch of its Kepler and K2 vetting. Epochs already in the mission
  time are unchanged, as before, and `correct_epoch` is now the inverse of `normalize_mission_epoch` (tested for the three
  missions).

### Changed

- `foldedleastsquares` 1.1.15: the same results, with the work after the period search (final epoch fit, pink noise, data
  cleaning) much faster.
- The tests are organised in types (`unit`, `integration`, `e2e`, `smoke`, `regression`, `perf`) and conditions (`network`, `slow`), as
  in SHERLOCK (`docs/TESTING.md`). The 13 tests that need MAST or Vizier are marked `network`: they are skipped, not failed, when the
  service cannot be reached or answers an error, and they do not run in a pull request.
- `tox` has the stages `py311-gha` (offline and not slow, no sockets: 36 tests in ~14 s), `py311-local` (the network tests) and
  `py311-nightly` (the network tests, retried). `tox` runs `gha` and `local`, which is what `release.sh` ran before as one
  stage. The tests run in parallel and the gate no longer stops at the first failure (`-x`) nor uses `--forked`.
- The tests work in a temporary directory: they gave `build` the directory `./`, so `flux_diff/` and `periodicity/` appeared in the
  repository.
- `release.sh` builds the package and runs `tools/verify_package.sh` on it before it commits and tags.

### Added

- A CI that runs tests. The workflow ran `tox`, which provisioned `tox-conda`, failed with `Cannot locate the conda executable` and
  still ended green without running a single test. It now runs `py311-gha` and a `package` job, and a nightly workflow runs the
  network tests.
- `tools/verify_package.sh`, `tools/verify_release.sh` and `tools/check_installed.py`: the built package (or the version published
  on PyPI) installed in a clean environment, every module imported and a light curve built from a file.
- Offline tests of `LcBuilder.build` on a light curve read from a file, and a smoke test that every module imports.
- `docs/TESTING.md`, `docs/AGENTS_USER.md`, and the rule in `AGENTS.md` that every pull request updates the documents it touches.

### Performance (0.28.0)

- `build()` does not list everything the archives hold for the target unless asked (`log_available_data=True`; 10 to 35 s of the ~50 s
  of a build, only written to the log) and skips the authors that cannot have data of the mission.
