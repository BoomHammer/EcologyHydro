import numpy as np
import pandas as pd
import pytest

from ecologyhydro.stage4.ensemble import MEMBERS, apply_members, fit_members
from ecologyhydro.stage4.regional_flow import STATIONS, TRAIN, predict
from ecologyhydro.stage4.response import rounding_bound


def test_fixed_average():
    x = pd.DataFrame(np.arange(49).reshape(7, 7) + 5.0, index=[*TRAIN, 2020], columns=STATIONS)
    cost = x * 0.01
    storage = x["贵德"] ** 2 / 100
    obs = x.cumsum(axis=1) * 0.6
    fit = fit_members(x, obs, cost, storage, TRAIN)
    obs.loc[2020] *= 1000
    pd.testing.assert_frame_equal(fit, fit_members(x, obs, cost, storage, TRAIN))
    expected = []
    for method, fraction in MEMBERS:
        params = fit[(fit.method == method) & (fit.fraction == fraction)].set_index("station")
        shifted = x.copy()
        shifted["贵德"] += fraction * storage
        expected.append(predict(shifted, params, cost))
    pd.testing.assert_frame_equal(apply_members(x, cost, storage, fit), sum(expected) / 6)
    with pytest.raises(ValueError, match="Incomplete"):
        apply_members(x, cost, storage, fit.iloc[1:])


def test_rounding_bound():
    seconds = np.array([365, 366]) * 86400
    volumes = pd.DataFrame(
        {"a": 1000 * seconds.astype(float) / 1e8, "b": 999 * seconds.astype(float) / 1e8},
        index=[2023, 2024],
    )
    bound = rounding_bound(volumes)
    np.testing.assert_allclose(bound.a, 0.5 * seconds / 1e8)
    np.testing.assert_allclose(bound.b, 0.05 * seconds / 1e8)
