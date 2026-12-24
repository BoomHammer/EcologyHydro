"""Historical metric and tributary cut regression tests."""

import pandas as pd
import pytest

from ecologyhydro.stage4.benchmark import STATIONS, YEARS, partition, relative_scores


def test_relative_scores_preserve_full_panel():
    panel = pd.MultiIndex.from_product([YEARS, STATIONS], names=["year", "station"]).to_frame(
        index=False
    )
    panel["observed"] = 100.0
    panel["predicted"] = 100.0
    panel.loc[0, "predicted"] = 110.0
    assert relative_scores(panel, ["predicted"]).at["overall", "predicted"] == pytest.approx(
        10 / 21**0.5
    )
    with pytest.raises(ValueError, match="seven stations"):
        relative_scores(panel.iloc[1:], ["predicted"])


def test_nested_outlets_cannot_be_added_twice():
    links = {1: 4, 2: 3, 3: 4, 4: -1}
    sites = {"up": 1, "nested": 2, "tributary": 3, "down": 4}
    assert partition(links, sites, "up", "down", ["tributary"]) == {
        "tributary": {2, 3},
        "其余区间": {4},
    }
    with pytest.raises(ValueError, match="Nested"):
        partition(links, sites, "up", "down", ["nested", "tributary"])
