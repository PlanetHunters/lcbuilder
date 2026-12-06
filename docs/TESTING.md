# Testing lcbuilder

How the tests are organised, when each kind runs in the life of a change and of a release, and what a new test has to
declare. The commands are in the "Testing" section of `AGENTS.md`; this page is the reasoning. The same scheme is used in SHERLOCK
(`docs/TESTING.md` there).

## The two axes

Every test has a **type**, which says what it checks and decides *when* it runs, and it may have **conditions**, which say what it
needs and decide *where* it can run. They are independent.

| Type (marker) | What it checks | Offline | Example |
|---|---|---|---|
| `unit` (the default) | One function or class with its inputs made by the test. | yes | `author_matches_mission`, the habitability calculator, the harmonics. |
| `integration` | Several modules together on small data, through their Python interfaces. | yes when the data is stored | `LcBuilder.build` on a light curve read from a file. |
| `e2e` | `LcBuilder.build` run to the end on a real target, checking the light curve and the star parameters. | no | TIC, KIC and EPIC targets from MAST. |
| `smoke` | That what the package promises exists once installed: every module imports, a light curve is built from a file. | yes | `tools/check_installed.py`. |
| `regression` | A result that was validated once and must not change without a decision (a number of points, a star parameter). | no | the length of the light curve of a TESS sector. |
| `perf` | Time and scaling. Compare with an alternative measured in the same process; never assert seconds. | yes | none yet |

| Condition (marker) | Meaning |
|---|---|
| `network` | Needs MAST or Vizier. **Skipped, not failed, when the service cannot be reached**, with the reason in the report. |
| `slow` | More than about a minute. Keeps a test out of the fast gates, never out of the release. |

A test with no type marker is a `unit` (`conftest.py` adds it).

## The life of a change

| Stage | Runs | Where | Blocks |
|---|---|---|---|
| **While developing** | the tests of what you touch, `pytest path -n 4` | your machine | nothing |
| **Pull request and merge** | `py311-gha`: everything offline and not slow, **and** the build and clean installation of the package (`tools/verify_package.sh`) | GitHub Actions | the merge |
| **Every night** | `py311-nightly`: the `network` tests, retried twice | GitHub Actions, scheduled | nothing, it reports |
| **Release** (`release.sh --tests`) | `py311-gha` and `py311-local` (`network` and `slow`), then `tools/verify_package.sh` | the machine of the release | the release |
| **After the release** | `tools/verify_release.sh VERSION`: the published version installed from PyPI in a clean environment | any machine | the announcement |

Two rules make the stages worth something:

1. **The gate reports everything that fails, it does not stop at the first.** `-x` is for the loop of one developer.
2. **A skip is not a pass.** `-ra` lists what was skipped and why. A release made with the network tests skipped because MAST was
   down says so, and the owner decides.

A CI that finishes in 10 seconds is not running tests. Before this scheme the workflow ran `tox`, which provisioned `tox-conda`, failed
with `Cannot locate the conda executable` and still ended green: read the number of tests of a run, not its colour.

## Tests that need the network

MAST and Vizier are shared services, and the machines of GitHub Actions are sometimes slowed or refused by them.

1. **The pull request gate cannot reach the network**: `py311-gha` deselects `network` and `slow` and runs with
   `--disable-socket --allow-unix-socket` (pytest-socket). A test with no `network` marker that touches a socket fails at once.
2. **Network tests run at night and in the release, and only inform.**
3. **A service error is a skip, not a failure** (`tests/service_errors.py`, applied in `conftest.py`): connection errors, timeouts,
   429, 5xx, `RemoteServiceError`, a `SearchError` of lightkurve. An assertion or any other error of the code still fails.
4. **The tests of Kepler and K2 stars read their parameters from Vizier** and skip themselves when it answers nothing
   (`skip_unless_vizier`): that service was down in December 2026.
5. The night retries (`--reruns 2 --reruns-delay 60`) and waits `LCBUILDER_TEST_NETWORK_DELAY` seconds (2) before a network test.

## What the tests may and may not do

- Work in a temporary directory (`TestsLcBuilderAbstract.setUp` changes into one): `build` writes `lc.csv`, `params_star.csv` and
  plots into the directory it is given, and the tests used to give it `./`, the repository.
- Be deterministic: seeded random numbers.
- Never assert a number of seconds: it describes the machine that runs the test.
- Ask of another package only what its documentation promises, not the incidental.

## Where things live

- `lcbuilder/tests/`: the tests, one file per module. `lcbuilder/tests/resources/`: stored light curves.
- `lcbuilder/tests/service_errors.py`: which exceptions are "the service".
- `tools/check_installed.py`, `tools/verify_package.sh`, `tools/verify_release.sh`: the installed package, before and after the release.
- `conftest.py` (root) defines the rules above, `pytest.ini` the markers, `tox.ini` the stages, `.github/workflows` the CI and the night.
