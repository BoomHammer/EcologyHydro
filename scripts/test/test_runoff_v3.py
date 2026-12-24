"""Routing geometry, accounting and training isolation."""

import numpy as np
import pandas as pd
import pytest

from ecologyhydro.stage3.domain import aggregate_routes
from ecologyhydro.stage4.regional import GAUGES
from ecologyhydro.stage4.runoff import evaluation_tables, reach_training
from ecologyhydro.stage4.water_use import OUTLETS, apply_balance


def network():
    return pd.DataFrame(
        dict(
            downstream_link=[3, 3, 4, -1],
            local_mapped_km2=[10, 30, 4, 1],
            upstream_mapped_km2=[10, 30, 44, 45],
            length_m=[900, 1000, 500, 800],
            drop_m=[200, 1, 5, 0],
        ),
        index=[1, 2, 3, 4],
    )


def test_aggregate_uses_same_parent_and_stops_at_gauge():
    routes, owners, _ = aggregate_routes(network(), {3}, 3000)
    assert owners == {1: 3, 2: 3, 3: 3, 4: 4}
    assert routes.at[3, "length_m"] == 1500
    assert routes.at[3, "path_slope"] == pytest.approx(6 / 1500)
    assert routes.at[4, "drop_m"] == 0
    assert routes.at[4, "length_m"] == 800


def test_mainstem_break_discards_smaller_tributary_path():
    routes, _, _ = aggregate_routes(network(), {3}, 25)
    assert routes.at[3, "length_m"] == 500
    assert routes.at[3, "drop_m"] == 5
    assert routes.at[3, "path_slope"] == pytest.approx(0.01)


def test_invalid_input():
    net = network()
    net.loc[1, "drop_m"] = np.nan
    with pytest.raises(ValueError, match="geometry"):
        aggregate_routes(net, set(), 100)


def test_balance_replaces_stock_and_counts_consumption_once():
    df = pd.DataFrame(
        dict(
            station=["up", "up", "down", "down"],
            year=[2018, 2019] * 2,
            raw_m3=[100, 100, 150, 150],
            model_storage_change_m3=[5, 5, 0, 0],
            regional_storage_change_m3=[1, -1, 1, 6],
            consumption_total_m3=[np.nan, 10, 30, 30],
            consumption_export_m3=[np.nan, 4, 5, 5],
            ground_consumption_m3=[15] * 4,
        )
    )
    out = apply_balance(df)
    assert out.managed_m3.isna().tolist() == [True, False, True, False]
    assert out.loc[1, "managed_m3"] == 96
    assert out.loc[3, "managed_m3"] == 110
    df.loc[1, "consumption_total_m3"] = 120
    out = apply_balance(df)
    assert out.loc[1, "balance_m3"] == -14
    assert out.loc[3, "infeasible"]
    assert pd.isna(out.loc[3, "managed_m3"])


def test_reach_fit_uses_only_local_increments_and_rejects_backtest():
    rows = pd.MultiIndex.from_product([OUTLETS, [2014, 2015, 2016]], names=["station", "year"])
    ledger = rows.to_frame(index=False)
    ledger["raw_m3"] = 1000.0
    ledger["local_adjustment_m3"] = 0.0
    ledger.loc[ledger.station.eq("头道拐"), "local_adjustment_m3"] = 20
    ledger.loc[ledger.station.eq("龙门"), "local_adjustment_m3"] = -20
    obs = ledger[ledger.station.isin(GAUGES)].assign(observed=500.0)
    _, fit = reach_training(obs, ledger, [1.0, 1.0, 1.0])
    assert fit.potential_k_mm_h.iloc[0] == pytest.approx(20 * 1096 / (365**2 * 2 + 366**2))
    assert fit.potential_k_mm_h.iloc[1:].eq(0).all()
    ledger.loc[ledger.year.eq(2015), "local_adjustment_m3"] = np.nan
    _, fit = reach_training(obs, ledger, [1.0, 1.0, 1.0])
    assert fit.status.eq("insufficient_pairs").all()
    with pytest.raises(ValueError, match="Non-training"):
        reach_training(obs.assign(year=2021), ledger, [1.0, 1.0, 1.0])


def test_like_for_like_scores_and_no_differencing_across_years():
    frame = pd.MultiIndex.from_product(
        [OUTLETS[1:] + ["唐乃亥"], [2021, 2022]], names=["station", "year"]
    ).to_frame(index=False)
    frame = frame.assign(observed=100.0, reference=110.0, slope=108.0, managed=105.0)
    frame.loc[frame.station.eq("唐乃亥"), "managed"] = np.nan
    frame.loc[frame.station.eq("兰州") & frame.year.eq(2022), "managed"] = np.nan
    metrics, increments = evaluation_tables(frame)
    common = metrics[(metrics.scope == "common") & metrics.station.eq("全部")]
    assert common.n.tolist() == [11] * 3
    assert common.mae.tolist() == [10.0, 8.0, 5.0]
    assert increments[increments.upstream.eq("兰州")].year.tolist() == [2021]
    assert increments.managed.eq(0).all()
