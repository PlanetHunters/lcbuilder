import unittest
import pandas as pd
import numpy as np
from lightkurve import KeplerLightCurve

from lcbuilder.objectinfo.preparer.MissionLightcurveBuilder import MissionLightcurveBuilder

class TestMissionLightcurveBuilder(unittest.TestCase):
    def setUp(self):
        self.builder = MissionLightcurveBuilder()

    def test_append_lc_data(self):
        author = "test_author"
        cadence = 120
        lc = None
        lc_data = None
        sources = None
        apertures = {}
        sectors = []
        sectors_to_start_end_times = {}
        new_lc = KeplerLightCurve(time=[0.5, 1.5], flux=[0.05, 0.15])
        new_lc_data = pd.DataFrame({'time': [1, 2, 3], 'flux': [0.1, 0.2, 0.3]})
        new_source = "new_source"
        new_apertures = {'aperture1': np.array([1, 2, 3])}
        new_sectors = [1, 2]
        new_sectors_to_start_end_times = {1: {author: {cadence: (0, 1)}}, 2: {author: {cadence: (1, 2)}}}
        lc, lc_data, sources, apertures, sectors, sectors_to_start_end_times = self.builder._append_lc_data(
            author, cadence, lc, lc_data, sources, apertures, sectors, sectors_to_start_end_times,
            new_lc, new_lc_data, new_source, new_apertures, new_sectors, new_sectors_to_start_end_times
        )
        self.assertIsNotNone(lc)
        self.assertIsNotNone(lc_data)
        self.assertEqual(sources, ["new_source"])
        self.assertIn('aperture1', apertures)
        self.assertEqual(sectors, {1, 2})
        self.assertIn(1, sectors_to_start_end_times)
        self.assertIn(2, sectors_to_start_end_times)
        self.assertTrue((lc.time == sorted(lc.time)).all())
        self.assertTrue((lc_data['time'] == sorted(lc_data['time'])).all())

    def test_append_lc_data_with_existing_data(self):
        author = "test_author"
        cadence = 120
        lc = KeplerLightCurve(time=[4.5, 5.5], flux=[0.05, 0.15])
        lc_data = pd.DataFrame({'time': [4.5, 5.5], 'flux': [0.05, 0.15]})
        sources = ["existing_source"]
        apertures = {1: {author: {cadence: [0, 1, 2]}}}
        sectors = {1}
        sectors_to_start_end_times = {2: {author: {cadence: (0, 100)}}}
        new_lc = KeplerLightCurve(time=[1, 2, 3], flux=[0.1, 0.2, 0.3])
        new_lc_data = pd.DataFrame({'time': [1, 2, 3], 'flux': [0.1, 0.2, 0.3]})
        new_source = "new_source"
        new_apertures = {2: np.array([1, 2, 3])}
        new_sectors = [2]
        new_sectors_to_start_end_times = {1: {author: {cadence: (0, 1)}}, 2: {author: {cadence: (1, 2)}}}
        lc, lc_data, sources, apertures, sectors, sectors_to_start_end_times = self.builder._append_lc_data(
            author, cadence, lc, lc_data, sources, apertures, sectors, sectors_to_start_end_times,
            new_lc, new_lc_data, new_source, new_apertures, new_sectors, new_sectors_to_start_end_times
        )
        self.assertIsNotNone(lc)
        self.assertIsNotNone(lc_data)
        self.assertEqual(sources, ["existing_source", "new_source"])
        self.assertIn(1, apertures)
        self.assertIn(2, apertures)
        self.assertEqual(sectors, {1, 2})
        self.assertIn(1, sectors_to_start_end_times)
        self.assertIn(2, sectors_to_start_end_times)
        self.assertTrue((lc.time == sorted(lc.time)).all())
        self.assertTrue((lc_data['time'] == sorted(lc_data['time'])).all())

if __name__ == '__main__':
    unittest.main()

class TestSkippedSearches(unittest.TestCase):
    """The archives are only asked for what can come back with data."""

    def test_kepler_and_k2_authors_have_no_data_for_tess_targets(self):
        matches = MissionLightcurveBuilder.author_matches_mission
        self.assertTrue(matches("SPOC", "TIC"))
        self.assertTrue(matches("TESS-SPOC", "TIC"))
        self.assertTrue(matches("QLP", "TIC"))
        self.assertFalse(matches("Kepler", "TIC"))
        self.assertFalse(matches("K2", "TIC"))
        self.assertFalse(matches("EVEREST", "TIC"))

    def test_kepler_and_k2_authors_keep_their_own_targets(self):
        matches = MissionLightcurveBuilder.author_matches_mission
        self.assertTrue(matches("Kepler", "KIC"))
        self.assertTrue(matches("K2", "EPIC"))
        self.assertTrue(matches("EVEREST", "EPIC"))
        self.assertFalse(matches("Kepler", "EPIC"))
        # an author that the rule does not know is never skipped
        self.assertTrue(matches("SPOC", "KIC"))
        self.assertTrue(matches("SPOC", "EPIC"))

    def _build_with_mocks(self, authors, **kwargs):
        from unittest import mock
        from lcbuilder.objectinfo.MissionObjectInfo import MissionObjectInfo
        builder = MissionLightcurveBuilder()
        asked = []

        def get_data(author, cadence, *args, **kw):
            asked.append(author)
            from lcbuilder.objectinfo.ObjectProcessingError import ObjectProcessingError
            raise ObjectProcessingError("no data in this test")
        object_info = MissionObjectInfo([2], "TIC 1", author=authors, cadence=[120])
        with mock.patch.object(builder, "get_star_info", return_value=None), \
                mock.patch.object(builder, "log_available_data") as log_available_data, \
                mock.patch.object(builder, "get_data", side_effect=get_data), \
                mock.patch("os.path.exists", return_value=True):
            builder.build(object_info, "/tmp/unused", "/tmp/unused", **kwargs)
        return asked, log_available_data

    def test_a_tess_target_is_not_searched_with_the_kepler_author(self):
        asked, _ = self._build_with_mocks(["SPOC", "TESS-SPOC", "Kepler"])
        self.assertEqual(asked, ["SPOC", "TESS-SPOC"])

    def test_the_listing_of_everything_available_is_off_unless_asked(self):
        _, log_available_data = self._build_with_mocks(["SPOC"])
        log_available_data.assert_not_called()
        _, log_available_data = self._build_with_mocks(["SPOC"], log_available_data=True)
        log_available_data.assert_called_once()
