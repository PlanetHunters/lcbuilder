"""What lcbuilder takes from transitleastsquares: the period grid, the transit mask and the search itself."""
import types

import numpy as np
import transitleastsquares

from lcbuilder.helper import LcbuilderHelper


def _sun():
    return types.SimpleNamespace(radius=1.0, mass=1.0)


def test_the_period_grid_is_the_one_the_search_uses():
    time = np.arange(0, 27, 30 / 1440)
    flux = 1 + np.random.default_rng(1).normal(0, 1e-4, time.size)
    grid, oversampling = LcbuilderHelper.calculate_period_grid(time, 1, 10, 3, _sun(), 2)
    results = transitleastsquares.transitleastsquares(time, flux, verbose=False).power(
        period_min=1, period_max=10, n_transits_min=2, oversampling_factor=oversampling, use_threads=1,
        show_progress_bar=False)
    np.testing.assert_allclose(np.sort(results.periods), np.sort(grid))


def test_periods_inside_three_stellar_radii_are_not_in_the_grid():
    time = np.arange(0, 27, 30 / 1440)
    grid, _ = LcbuilderHelper.calculate_period_grid(time, 0.3, 10, 3, _sun(), 2)
    assert 0.55 < np.min(grid) < 0.65


def test_mask_transits_removes_the_points_in_transit():
    time = np.arange(0, 10, 0.01)
    masked_time, masked_flux, masked_err = LcbuilderHelper.mask_transits(
        time, np.ones(time.size), 2.0, 0.2, 1.0, np.ones(time.size))
    distance = np.abs((masked_time - 1.0 + 1.0) % 2.0 - 1.0)
    assert 0 < masked_time.size < time.size
    assert np.min(distance) >= 0.1 - 1e-9
    assert masked_flux.size == masked_err.size == masked_time.size


def test_the_gaussian_process_trend_does_not_follow_a_transit():
    from lcbuilder.curve_preparer.Flattener import Flattener, FlattenInput
    time = np.arange(0, 10, 30 / 1440)
    in_transit = np.abs(time - 5) < 0.1
    flux = 1 + np.random.default_rng(1).normal(0, 2e-4, time.size) - 3e-3 * in_transit
    trend = Flattener().flatten_gp(FlattenInput(time, flux, 1.0, 10))[1]
    assert np.abs(np.median(trend[in_transit]) - 1) < 5e-4
