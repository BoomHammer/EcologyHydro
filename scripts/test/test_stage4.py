"""Small deterministic regression cases. No SWAT execution or network access."""

import numpy as np
import pandas as pd
import pytest

from ecologyhydro.stage4 import calibration, charts, evaluation, report
from ecologyhydro.stage4.evaluation import scores
from ecologyhydro.stage4.simulation import patch_inputs


def test_scores():
    exact = scores([1, 2, 3], [1, 2, 3])
    assert exact["nse"] == pytest.approx(1)
    assert exact["kge"] == pytest.approx(1)
    high = scores([1, 2, 3], [2, 4, 6])
    assert high["kge"] == pytest.approx(1 - np.sqrt(2))
    assert high["pbias_pct"] == pytest.approx(100)
    assert high["rmse"] == pytest.approx(np.sqrt(14 / 3))
    assert high["nse"] == pytest.approx(-6)
    assert scores([1, 2, 3], [2, 2, 2])["nse"] == 0
    assert np.isnan(scores([1, 2, 3], [2, 2, 2])["kge"])
    for metric in ["nse", "kge", "pbias_pct"]:
        assert np.isnan(scores([0, 0], [1, 1])[metric])


@pytest.mark.parametrize("bad", [[], [1], [1, np.nan], [1, np.inf]])
def test_missing_pairs(bad):
    with pytest.raises(ValueError):
        scores([1, 2], bad)


def test_parameter_isolation(tmp_path):
    file = tmp_path / "hyd-sed-lte.cha"
    original = "title\nname k eq_slp\nc1 1 0.001\nc2 1 0.001\n"
    file.write_text(original)
    result = patch_inputs(tmp_path, {"k": 0.5, "eq_slp": 1.0})[file.name]
    assert result.decode().splitlines()[2:] == ["c1 0.5 1.0", "c2 0.5 1.0"]
    assert file.read_text() == original
    for value in [-1, np.nan, 20]:
        with pytest.raises(ValueError):
            patch_inputs(tmp_path, {"k": value})


def test_layer_and_group_scope(tmp_path):
    (tmp_path / "hydrology.hyd").write_text("title\nname esco\nhyd1 0.95\nhyd2 0.95\n")
    (tmp_path / "soils.sol").write_text("title\nname nly dp bd usle_k\nA 2\n1 2 0.3\n2 2 0.2\n")
    data = patch_inputs(tmp_path, {"esco": 0.8, "usle_k_scale": 0.8})
    assert data["hydrology.hyd"].splitlines()[-2:] == [b"hyd1 0.8", b"hyd2 0.95"]
    assert data["soils.sol"].splitlines()[-2:] == [b"1 2 0.24000000", b"2 2 0.2"]


def test_freeze(tmp_path, monkeypatch):
    monkeypatch.setattr(calibration, "OUT", tmp_path)
    calibration.lock("fit.json", {"k": 1})
    calibration.lock("fit.json", {"k": 1})
    with pytest.raises(ValueError):
        calibration.lock("fit.json", {"k": 0.8})


def test_no_leakage(tmp_path, monkeypatch):
    cfg = {
        "calibration": [2014, 2019],
        "backtest": [2020, 2024],
        "station": "a",
        "observations": "data.csv",
    }
    monkeypatch.setattr(evaluation, "ROOT", tmp_path)
    monkeypatch.setattr(evaluation, "CFG", cfg)
    rows = pd.DataFrame(
        dict(
            year=[2013, 2014, 2015, 2016, 2017, 2020, 2024],
            station="a",
            metric="runoff",
            source_check=["yellow_river_bulletin"] * 4
            + ["pending"]
            + ["yellow_river_bulletin"] * 2,
            period=["calibration"] * 5 + ["development_comparison"] * 2,
            station_relocation_year=[False] * 6 + [True],
            routing_check=[True, True, False, True, True, True, True],
            calibration_candidate=[True, True, True, False, True, True, True],
            value_m3_or_t=10,
            candidate_m3_or_t=10,
            supplement_m3_or_t=np.nan,
        )
    )
    rows.to_csv(tmp_path / "data.csv", index=False)
    assert evaluation.observations("calibration").year.tolist() == [2014]
    assert evaluation.observations("backtest").year.tolist() == [2020]
    cfg["backtest"] = [2019, 2024]
    with pytest.raises(ValueError):
        evaluation.observations("calibration")


def test_comparison_excludes_future_means(monkeypatch):
    rows = pd.DataFrame(
        dict(
            station=["a"] * 4 + ["b"],
            metric="runoff",
            unit="m3",
            period=["calibration"] * 3 + ["backtest"] * 2,
            year=[2014, 2015, 2016, 2020, 2020],
            observed=[1, 2, 3, 100, 500],
        )
    )
    monkeypatch.setattr(report, "CFG", {"station": "a"})
    monkeypatch.setattr(report, "frozen", lambda _: {"selected": "x", "members": ["x", "y"]})
    monkeypatch.setattr(
        report,
        "predictions",
        lambda rows, name: rows.observed.to_numpy() + {"x": 1, "y": -1, "reference": 2}[name],
    )
    annual = report.compare(rows, "runoff")
    assert annual.training_mean.iloc[3] == 2
    assert np.isnan(annual.training_mean.iloc[4])
    assert annual.error.eq(1).all()
    result = report.evaluate(annual)
    assert result.better_than_reference.all()
    assert result.member_range_hits.sum() == len(rows)
    assert result.loc[result.station.eq("b"), "mean_comparison"].item() == "unavailable"
    assert len(report.omission_scores(annual[annual.station.eq("a")])) == 3


def test_chart_marks_only_available_years(monkeypatch):
    monkeypatch.setattr(charts, "CFG", {"calibration": [2014, 2015], "backtest": [2016, 2017]})
    available = pd.DataFrame(dict(station="a", year=[2014, 2017], observed=[2e8, 4e8]))
    data = pd.DataFrame(dict(station="a", yr=[2014, 2015, 2016, 2017], volume_m3=[1e8] * 4))
    graphic = charts.chart(available, "runoff", [data, data])
    assert graphic.count("<circle") == 2
    assert graphic.count("无可用观测") == 2


def test_refinement_uses_largest_distinct_fields():
    params = {"reference": {}, "a": {"k": 0.5}, "b": {"k": 1.5}, "c": {"esco": 0.80}}
    obs = pd.DataFrame({"observed": [10.0, 12.0]})
    values = {
        key: np.array([11.0, 13.0]) + shift
        for key, shift in zip(params, [0, 2, -2, 1], strict=True)
    }
    order = pd.DataFrame(dict(run=list(params), rms_change_pct=[0, 20, 20, 10]))
    trials = calibration.refine(obs, params, order, values)
    assert trials["combined"]["k"] == pytest.approx(1.25)
    assert 0.7 <= trials["combined"]["esco"] <= 1.0
    assert len(trials) == 3


def test_sediment_cannot_win_by_changing_flow(monkeypatch, tmp_path):
    monkeypatch.setattr(calibration, "OUT", tmp_path)
    water = {"selected": "ref", "training_rmse": 0, "members": {"ref": {"changes": {}}}}
    monkeypatch.setattr(calibration, "frozen", lambda _: water)
    monkeypatch.setattr(calibration, "training", lambda _: pd.DataFrame({"observed": [1, 2, 3]}))
    monkeypatch.setattr(calibration, "run_trials", lambda *args: None)
    monkeypatch.setattr(calibration, "folder_for", lambda name: name)
    monkeypatch.setattr(
        calibration,
        "check_run",
        lambda name: pd.DataFrame(
            {"id": [1], "yr": [2015], "volume_m3": [2 if name == "hillslope" else 1]}
        ),
    )
    order = ["hillslope", "ref", "bank_anchor", "settling", "bank_lower"]
    monkeypatch.setattr(calibration, "rank", lambda *_: (pd.DataFrame({"run": order}), None))
    monkeypatch.setattr(calibration, "freeze", lambda _f, _t, r: r.iloc[0].run)
    calibration.calibrate_sediment(None, None)
    table = pd.read_csv(tmp_path / "sediment_search.csv")
    assert table.loc[table.candidate, "run"].tolist() == order[2:]
    assert table.iloc[0].decision == "rejected_flow_changed"
