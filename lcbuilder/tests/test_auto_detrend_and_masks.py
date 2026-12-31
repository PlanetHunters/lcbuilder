import lightkurve
import numpy as np
import pytest

from lcbuilder.helper import LcbuilderHelper
from lcbuilder.lcbuilder_class import LcBuilder


def _light_curve(noise, cadence_minutes, days=27, amplitude=0.0, period=2.3, seed=1):
    time = np.arange(0, days, cadence_minutes / 1440)
    flux = 1 + np.random.default_rng(seed).normal(0, noise, len(time)) + amplitude * np.sin(2 * np.pi * time / period)
    return lightkurve.LightCurve(time=time, flux=flux, flux_err=np.full(len(time), noise))


def _detrend_period(lc):
    builder = LcBuilder()
    periodogram = builder._LcBuilder__periodogram(lc, 0.05, 15, 10)
    return builder._LcBuilder__calculate_max_significant_period(lc, periodogram)


@pytest.mark.parametrize("noise,cadence_minutes", [(1e-4, 2), (1e-3, 2), (1e-2, 30), (3e-2, 30)])
def test_no_strong_period_in_white_noise(noise, cadence_minutes):
    assert [_detrend_period(_light_curve(noise, cadence_minutes, seed=seed)) for seed in range(5)] == [None] * 5


@pytest.mark.parametrize("noise,cadence_minutes,amplitude", [(1e-3, 2, 3e-3), (1e-2, 30, 1e-2)])
def test_strong_period_is_found(noise, cadence_minutes, amplitude):
    assert _detrend_period(_light_curve(noise, cadence_minutes, amplitude=amplitude)) == pytest.approx(2.3, rel=0.01)


def test_weak_periodicity_is_ignored():
    assert _detrend_period(_light_curve(1e-4, 2, amplitude=2e-4)) is None


def test_masking_transits_keeps_the_flux_errors():
    lc = _light_curve(1e-3, 2)
    masked = LcbuilderHelper.mask_transits_dict(lc, [{"P": 5.0, "T0": 1.0, "D": 120},
                                                     {"P": 7.0, "T0": 2.0, "D": 90}])
    assert len(masked) < len(lc)
    assert np.all(masked.flux_err.value == 1e-3)
