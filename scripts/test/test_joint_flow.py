"""Check bounded joint calibration and sample isolation."""

import numpy as np
import pandas as pd
import pytest

from ecologyhydro.stage4.joint_flow import fit_joint, select


def inputs():
    years = list(range(2014, 2025))
    x = pd.DataFrame(
        {"贵德": np.arange(1, 12, dtype=float), "b": np.arange(2, 13, dtype=float) ** 2},
        index=years,
    )
    cost = x * 0.1
    y = (0.6 * x + 5 - cost).cumsum(axis=1)
    return x, y, cost


def test_joint_known_coefficients_and_missing_intermediate_account():
    x, y, c = [v.loc[:2019].copy() for v in inputs()]
    c.loc[2016, "贵德"] = np.nan
    params = fit_joint(x, y, c)
    assert np.allclose(params.gain, 0.6)
    assert np.allclose(params.offset, 5)
    assert params.n.tolist() == [5, 6]


def test_no_target_leakage():
    x, y, c = inputs()
    storage = x["贵德"].copy() ** 2
    a, b = select(x, y, c, storage)
    for obj in (x, y, c, storage):
        obj.loc[2020:] *= 30
    aa, bb = select(x, y, c, storage)
    pd.testing.assert_frame_equal(a, aa)
    pd.testing.assert_frame_equal(b, bb)
    with pytest.raises(ValueError, match="Calibration years"):
        fit_joint(x, y, c)


def test_boundary_refits_offsets():
    x, _, c = [v.loc[:2019] for v in inputs()]
    for coefficient, expected in [(-0.5, 0.0), (1.5, 1.0)]:
        observed = (x * coefficient + 100 - c).cumsum(axis=1)
        p = fit_joint(x, observed, c)
        assert p.gain.eq(expected).all()
        assert np.isfinite(p.offset).all()
