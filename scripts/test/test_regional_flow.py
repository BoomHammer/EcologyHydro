"""Tests for the SWAT annual regional calibration."""

import numpy as np
import pandas as pd
import pytest

from ecologyhydro.stage4.regional_flow import choose, differences, fit, predict


def test_fit_only_uses_historical_years():
    years = list(range(2014, 2025))
    x = pd.DataFrame({"a": np.arange(11) + 1.0, "b": np.arange(11) + 2.0}, index=years)
    cost = x * 0.1
    obs = (x * 0.5 - cost).cumsum(axis=1)
    obs.loc[2018] = np.nan
    a, b = choose({"supply": x}, obs, cost)
    x.loc[2020:] *= 30
    obs.loc[2020:] *= 20
    cost.loc[2020:] *= 2
    aa, bb = choose({"supply": x}, obs, cost)
    pd.testing.assert_frame_equal(a, aa)
    pd.testing.assert_frame_equal(b, bb)
    assert np.allclose(b.gain, 0.5)
    with pytest.raises(ValueError, match="window"):
        fit(x, obs, 0.5)


def test_net_local_cost_once_and_propagate_gaps():
    x = pd.DataFrame([[10.0, 20.0, 30.0]] * 4, index=range(2014, 2018))
    cost = x * 0.1
    params = fit(x, x, 0)
    cost.loc[2014, 1] = np.nan
    flow = predict(x, params, cost)
    assert flow.loc[2014, 0] == 9
    assert flow.loc[2014, 1:].isna().all()
    assert flow.loc[2015].tolist() == [9, 27, 54]
    assert differences(flow).loc[2016].tolist() == [9, 18, 27]


def test_negative_gain_prohibited():
    x = pd.DataFrame({"a": [10, 20, 30, 40]}, index=range(2014, 2018))
    assert fit(x, 100 - x, 0).gain.item() == 0
    assert fit(x, 2 * x, 0).gain.item() == 1
