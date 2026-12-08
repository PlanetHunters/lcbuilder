import types
import unittest

from lcbuilder import constants
from lcbuilder.helper import LcbuilderHelper

from lcbuilder.HarmonicSelector import HarmonicSelector
from astropy import units as u
import numpy as np

from lcbuilder.tests.test_lcbuilder_abstract import TestsLcBuilderAbstract


class TestsHarmonics(TestsLcBuilderAbstract):
    def test_convert_from_to(self):
        mass = 1 # solar radius
        mass = LcbuilderHelper.convert_from_to(mass, u.M_sun, u.M_earth)
        self.assertAlmostEqual(332946, mass, 0)

    def test_periods_matching(self):
        assert HarmonicSelector.multiple_of(1, 3)
        assert HarmonicSelector.multiple_of(1, 2)
        assert HarmonicSelector.multiple_of(1, 1)
        assert HarmonicSelector.multiple_of(3, 1)
        assert HarmonicSelector.multiple_of(2, 1)
        assert HarmonicSelector.multiple_of(1, 3.01)
        assert HarmonicSelector.multiple_of(1, 2.01)
        assert HarmonicSelector.multiple_of(1.01, 1)
        assert HarmonicSelector.multiple_of(2.01, 1)
        assert HarmonicSelector.multiple_of(1.01, 1.02)
        assert not HarmonicSelector.multiple_of(3, 2)
        assert not HarmonicSelector.multiple_of(2, 3)
        assert not HarmonicSelector.multiple_of(1.99, 4.06)

    def test_harmonic(self):
        assert HarmonicSelector.is_harmonic(1000.0, 1002.0, 4, 2)
        assert HarmonicSelector.is_harmonic(1000.0, 1004.0, 6, 2)
        assert HarmonicSelector.is_harmonic(1002.0, 1004.0, 2, 4)
        assert HarmonicSelector.is_harmonic(1004.0, 1000.0, 2, 6)
        assert HarmonicSelector.is_harmonic(1000.0, 999.99, 2, 2)
        assert not HarmonicSelector.is_harmonic(1000.0, 996.99, 2, 2)
        assert not HarmonicSelector.is_harmonic(1000.0, 996.99, 2, 4)
        assert HarmonicSelector.is_harmonic(1548.2578492081934, 1548.2588680913175, 7.5, 14.999495533860332)

    def test_sector_extract(self):
        sector = 2
        expected_sectors = np.array(sector)
        lightkurve_item = types.SimpleNamespace()
        lightkurve_item.sector = sector
        name, sectors = LcbuilderHelper.mission_lightkurve_sector_extraction(constants.MISSION_TESS, lightkurve_item)
        self.assertEqual(expected_sectors, sectors)
        lightkurve_item.sector = [sector]
        name, sectors = LcbuilderHelper.mission_lightkurve_sector_extraction(constants.MISSION_TESS, lightkurve_item)
        self.assertEqual(expected_sectors, sectors)
        lightkurve_item.campaign = sector
        name, sectors = LcbuilderHelper.mission_lightkurve_sector_extraction(constants.MISSION_K2, lightkurve_item)
        self.assertEqual(expected_sectors, sectors)
        lightkurve_item.campaign = [sector]
        name, sectors = LcbuilderHelper.mission_lightkurve_sector_extraction(constants.MISSION_K2, lightkurve_item)
        self.assertEqual(expected_sectors, sectors)
        lightkurve_item.quarter = sector
        name, sectors = LcbuilderHelper.mission_lightkurve_sector_extraction(constants.MISSION_KEPLER, lightkurve_item)
        self.assertEqual(expected_sectors, sectors)
        lightkurve_item.quarter = [sector]
        name, sectors = LcbuilderHelper.mission_lightkurve_sector_extraction(constants.MISSION_KEPLER, lightkurve_item)
        self.assertEqual(expected_sectors, sectors)
        sector = [2, 3]
        expected_sectors = np.array(sector)
        lightkurve_item.sector = sector
        name, sectors = LcbuilderHelper.mission_lightkurve_sector_extraction(constants.MISSION_TESS, lightkurve_item)
        self.assertTrue(np.array_equal(expected_sectors, sectors))
        sector = np.array([2, 3])
        lightkurve_item.sector = sector
        name, sectors = LcbuilderHelper.mission_lightkurve_sector_extraction(constants.MISSION_TESS, lightkurve_item)
        self.assertTrue(np.array_equal(expected_sectors, sectors))


if __name__ == '__main__':
    unittest.main()


class TestsMissionEpochs(unittest.TestCase):
    def test_correct_epoch_moves_bjd_to_the_time_of_each_mission(self):
        self.assertAlmostEqual(1355.25, LcbuilderHelper.correct_epoch(constants.MISSION_TESS, 2458355.25), 6)
        # Kepler and K2 light curves are in BKJD (BJD - 2454833), not in BTJD
        self.assertAlmostEqual(120.5, LcbuilderHelper.correct_epoch(constants.MISSION_KEPLER, 2454953.5), 6)
        self.assertAlmostEqual(2140.0, LcbuilderHelper.correct_epoch(constants.MISSION_K2, 2456973.0), 6)

    def test_correct_epoch_leaves_an_epoch_already_in_mission_time(self):
        self.assertEqual(1355.25, LcbuilderHelper.correct_epoch(constants.MISSION_TESS, 1355.25))
        self.assertEqual(120.5, LcbuilderHelper.correct_epoch(constants.MISSION_KEPLER, 120.5))

    def test_correct_epoch_is_the_inverse_of_normalize_mission_epoch(self):
        for mission, epoch in ((constants.MISSION_TESS, 1355.25), (constants.MISSION_KEPLER, 120.5),
                               (constants.MISSION_K2, 2140.0)):
            bjd = LcbuilderHelper.normalize_mission_epoch(mission, epoch)
            self.assertAlmostEqual(epoch, LcbuilderHelper.correct_epoch(mission, bjd), 6)
