"""Checks an INSTALLED lcbuilder (run it with the python of a clean environment, from a directory that is not the checkout).

What the tests of the repository cannot see, because they run on the source tree: a module that only imports from the
checkout, a dependency that is not declared, a package that does not build a light curve once installed.
Usage: check_installed.py [EXPECTED_VERSION]
"""
import importlib
import importlib.metadata
import os
import pkgutil
import sys
import tempfile

import numpy as np

import lcbuilder

root = os.path.dirname(lcbuilder.__file__)
assert "site-packages" in root, f"imported from {root}, not from the installation"
expected = sys.argv[1] if len(sys.argv) > 1 else None
installed = importlib.metadata.version("lcbuilder")
assert expected is None or installed == expected, f"installed {installed}, expected {expected}"
print("lcbuilder", installed, "installed in", root)

failed = []
count = 0
for module in pkgutil.walk_packages(lcbuilder.__path__, "lcbuilder."):
    if ".tests" in module.name:
        continue
    try:
        importlib.import_module(module.name)
        count += 1
    except Exception as error:  # an import that fails only once installed is exactly what this looks for
        failed.append(f"{module.name}: {type(error).__name__}: {error}")
assert not failed, "modules that do not import:\n" + "\n".join(failed)
print(count, "modules import")

# A light curve built from a file, with no network: the whole path of build() that does not need an archive.
from lcbuilder.lcbuilder_class import LcBuilder
from lcbuilder.objectinfo.InputObjectInfo import InputObjectInfo

with tempfile.TemporaryDirectory() as directory:
    time = np.arange(0, 20, 2 / 1440.0)
    flux = 1 + 5e-4 * np.random.default_rng(0).standard_normal(len(time))
    flux[((time - 3.0) % 5.0) < 0.1] -= 0.003
    path = os.path.join(directory, "lc.csv")
    np.savetxt(path, np.column_stack([time, flux, np.full(len(time), 5e-4)]), delimiter=",",
               header="time,flux,flux_err", comments="")
    build = LcBuilder().build(InputObjectInfo(path), directory + "/", plots=False)
    assert len(build.lc) > 10000 and build.cadence == 120, (len(build.lc), build.cadence)
    assert build.star_info.mass_assumed and build.star_info.radius_assumed
    assert os.path.exists(os.path.join(directory, "lc.csv"))
print("a light curve built from a file:", len(build.lc), "points,", build.cadence, "s cadence")
print("installed package verified")
