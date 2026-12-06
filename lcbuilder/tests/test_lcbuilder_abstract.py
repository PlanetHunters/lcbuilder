import os
import shutil
import tempfile
import unittest


_VIZIER_ANSWERS = None


def vizier_answers():
    """True when Vizier returns data for a known KIC star. Kepler and K2 targets read their star parameters from
    Vizier, so a service that is down or answers nothing must skip those tests instead of failing the suite (and
    blocking a release)."""
    global _VIZIER_ANSWERS
    if _VIZIER_ANSWERS is None:
        try:
            from astroquery.vizier import Vizier
            result = Vizier(columns=["RAJ2000"]).query_constraints(KIC="12557548", catalog="V/133")
            _VIZIER_ANSWERS = result is not None and len(result) > 0
        except Exception:
            _VIZIER_ANSWERS = False
    return _VIZIER_ANSWERS


class TestsLcBuilderAbstract(unittest.TestCase):
    def setUp(self):
        """Every test works in a directory of its own: build() writes lc.csv, params_star.csv and the plots into the directory
        it is given, and the tests give it "./". The files used to land in the repository and tearDown looked for them by
        the names of the files of the tests directory."""
        super().setUp()
        previous = os.getcwd()
        self.workdir = tempfile.mkdtemp(prefix="lcbuilder-test-")
        os.chdir(self.workdir)
        self.addCleanup(shutil.rmtree, self.workdir, ignore_errors=True)
        self.addCleanup(os.chdir, previous)

    def skip_unless_vizier(self):
        if not vizier_answers():
            self.skipTest("Vizier returned no data, so the Kepler and K2 star parameters cannot be checked")

    def _get_test_resource_file(self, file_name):
        return os.path.dirname(__file__) + "/resources/" + file_name

    def _test_tess_star_params(self, star_info):
        self.assertAlmostEqual(star_info.mass, 0.47, 1)
        self.assertAlmostEqual(star_info.mass_min, 0.44, 2)
        self.assertAlmostEqual(star_info.mass_max, 0.5, 1)
        self.assertAlmostEqual(star_info.radius, 0.18, 1)
        self.assertAlmostEqual(star_info.radius_min, 0.076, 3)
        self.assertAlmostEqual(star_info.radius_max, 0.284, 3)
        self.assertEqual(star_info.teff, 31000)
        self.assertAlmostEqual(star_info.ra, 300.47, 2)
        self.assertAlmostEqual(star_info.dec, -71.96, 2)

    def _test_kepler_star_params(self, star_info):
        self.assertAlmostEqual(star_info.mass, 0.72, 2)
        self.assertAlmostEqual(star_info.mass_min, 0.22, 2)
        self.assertAlmostEqual(star_info.mass_max, 1.22, 2)
        self.assertAlmostEqual(star_info.radius, 0.734, 2)
        self.assertAlmostEqual(star_info.radius_min, 0.234, 2)
        self.assertAlmostEqual(star_info.radius_max, 1.234, 2)
        self.assertEqual(star_info.teff, 4571)
        self.assertAlmostEqual(star_info.ra, 290.966, 3)
        self.assertAlmostEqual(star_info.dec, 51.50472, 3)

    def _test_k2_star_params(self, star_info):
        self.assertAlmostEqual(star_info.mass, 1.102, 3)
        self.assertAlmostEqual(star_info.mass_min, 0.989, 3)
        self.assertAlmostEqual(star_info.mass_max, 1.215, 3)
        self.assertAlmostEqual(star_info.radius, 1.251, 2)
        self.assertAlmostEqual(star_info.radius_min, 1.012, 3)
        self.assertAlmostEqual(star_info.radius_max, 1.613, 3)
        self.assertEqual(star_info.teff, 6043)
        self.assertAlmostEqual(star_info.ra, 136.573975, 3)
        self.assertAlmostEqual(star_info.dec, 19.402252, 3)
