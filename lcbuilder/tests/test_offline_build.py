"""LcBuilder.build on a light curve that is read from a file: the path of the package that does not need an archive, so the
pull request gate (which has no network) runs it."""
import glob
import importlib
import os
import pkgutil

import numpy as np
import pytest

import lcbuilder
from lcbuilder.lcbuilder_class import LcBuilder
from lcbuilder.objectinfo.InputObjectInfo import InputObjectInfo
from lcbuilder.tests.test_lcbuilder_abstract import TestsLcBuilderAbstract


class TestsOfflineBuild(TestsLcBuilderAbstract):
    def _write_curve(self, transit_depth=0.003):
        time = np.arange(0, 20, 2 / 1440.0)
        flux = 1 + 5e-4 * np.random.default_rng(0).standard_normal(len(time))
        flux[((time - 3.0) % 5.0) < 0.1] -= transit_depth
        path = os.path.join(self.workdir, "curve.csv")
        np.savetxt(path, np.column_stack([time, flux, np.full(len(time), 5e-4)]), delimiter=",",
                   header="time,flux,flux_err", comments="")
        return path, len(time)

    @pytest.mark.integration
    def test_a_light_curve_read_from_a_file_is_built_without_the_network(self):
        path, points = self._write_curve()
        build = LcBuilder().build(InputObjectInfo(path), self.workdir + "/", plots=False)
        self.assertEqual(120, build.cadence)
        # points can be dropped (outliers, noisy stretches) but never added, and most of the curve is kept
        self.assertGreater(len(build.lc), 0.9 * points)
        self.assertLessEqual(len(build.lc), points)
        # no catalog was asked, so the star is the assumed one
        self.assertTrue(build.star_info.mass_assumed)
        self.assertTrue(build.star_info.radius_assumed)
        for written in ("lc.csv", "params_star.csv"):
            self.assertTrue(os.path.exists(os.path.join(self.workdir, written)), written)

    @pytest.mark.integration
    def test_the_diagnostic_plots_are_only_written_when_asked_for(self):
        path, _ = self._write_curve()
        without = os.path.join(self.workdir, "without")
        os.mkdir(without)
        LcBuilder().build(InputObjectInfo(path), without + "/", plots=False)
        self.assertEqual([], glob.glob(without + "/**/*.png", recursive=True))
        with_plots = os.path.join(self.workdir, "with")
        os.mkdir(with_plots)
        LcBuilder().build(InputObjectInfo(path), with_plots + "/")
        self.assertGreater(len(glob.glob(with_plots + "/**/*.png", recursive=True)), 0)


@pytest.mark.smoke
def test_every_module_of_the_package_imports():
    failed = []
    for module in pkgutil.walk_packages(lcbuilder.__path__, "lcbuilder."):
        if ".tests" in module.name:
            continue
        try:
            importlib.import_module(module.name)
        except Exception as error:
            failed.append(f"{module.name}: {type(error).__name__}: {error}")
    assert not failed, "\n".join(failed)
