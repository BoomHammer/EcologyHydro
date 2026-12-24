"""Regression coverage for regional and reservoir isolation."""

import pandas as pd
import pytest

from ecologyhydro.stage4 import regional_report
from ecologyhydro.stage4.regional import lake_inputs, replace_k, zones


def test_mainstem_breaks():
    sites = pd.DataFrame(
        dict(
            station=["a", "b", "c", "d"],
            candidate_taudem_link=[10, 30, 40, 50],
            swat_channel_id=[1, 3, 4, 5],
        )
    )
    reaches = pd.DataFrame(
        dict(
            link=[10, 20, 30, 40, 50, 60],
            downstream=[20, 30, 40, 50, -1, 20],
            swat_channel_id=[1, 2, 3, 4, 5, 6],
        )
    )
    assert zones(sites, reaches, sites.station.tolist()) == {2: 0, 3: 0, 4: 1, 5: 2}
    reaches.loc[reaches.link.eq(40), "downstream"] = 20
    with pytest.raises(ValueError):
        zones(sites, reaches, sites.station.tolist())


def test_only_target_conductivities_change():
    raw = b"title\nname wd k eq_slp\nc1 12 1 .75\nc2 10 1 .75\nc3 8 1 .75\nc4 7 1 .75\n"
    new = replace_k(raw, [0.45, 0.25, 1.5], {2: 0, 3: 1, 4: 2})
    assert new.splitlines()[2:] == [
        b"c1 12 1 .75",
        b"c2 10 0.45 .75",
        b"c3 8 0.25 .75",
        b"c4 7 1.5 .75",
    ]
    with pytest.raises(ValueError):
        replace_k(raw, [0, 0.25, 0.5], {2: 1})


def test_one_reservoir(tmp_path):
    (tmp_path / "sediment.res").write_text("title\nname sed_amt d50 carbon\nlakesed 1 10 0\n")
    reservoir = (
        "title\nid name init hydro sediment\n3 lake105 x hy105 lakesed\n4 lake116 x hy116 lakesed\n"
    )
    (tmp_path / "reservoir.res").write_text(reservoir)
    result = lake_inputs(tmp_path, {"sed_amt": 300, "d50": 10})
    assert result["reservoir.res"].splitlines()[-2:] == [
        b"3 lake105 x hy105 lakesed",
        b"4 lake116 x hy116 ljxsed",
    ]
    assert result["sediment.res"].splitlines()[-2:] == [b"lakesed 1 10 0", b"ljxsed 300 10 0"]
    assert (tmp_path / "reservoir.res").read_text() == reservoir


def test_same_year_pass_through_does_not_double_count_release(monkeypatch):
    def observed(period):
        return pd.DataFrame(
            {
                "station": ["a"],
                "year": [2018 if period == "calibration" else 2022],
                "observed": [9600],
                "metric": ["sediment"],
            }
        )

    def reservoir(name):
        return pd.DataFrame(
            {
                "gis_id": [116, 116],
                "yr": [2018, 2022],
                "sed_in": [2792, 2792],
                "sed_out": [18.96, 18.96] if name == "water" else [100, 100],
                "apparent_retention_t": [0, 0],
                "out_in_pct": [0, 0],
            }
        )

    monkeypatch.setattr(regional_report, "observations", observed)
    monkeypatch.setattr(regional_report, "GAUGES", ["a"])
    monkeypatch.setattr(regional_report, "reservoir_table", reservoir)
    monkeypatch.setattr(
        regional_report, "series", lambda rows, name, metric: 957.9 if name == "water" else 1000
    )
    result = regional_report.sediment_budget("water", "sediment")
    assert result.remaining_gap_t.tolist() == pytest.approx([5869.06, 5869.06])
