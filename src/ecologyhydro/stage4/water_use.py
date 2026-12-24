"""Annual surface-water accounting for a SWAT+ run with internal irrigation disabled.

The bulletin reports 1e8 m³. Exports are part of totals. Supply minus consumption
is an accounting difference, not measured daily return flow. Groundwater pumping
is reported separately because its effect on river baseflow is unknown.
"""

import numpy as np
import pandas as pd

from ecologyhydro.stage3.irrigation import ANCHORS

from .forcing import BULLETIN
from .simulation import check_run

REGIONS = list(ANCHORS.values())
OUTLETS = ["龙羊峡出库", *list(ANCHORS)[1:]]
YEARS = list(range(2011, 2025))


def annual_constraints():
    surface, ground = [
        pd.read_csv(BULLETIN / f"{source}供耗水流域内外2011-2024.csv", index_col=[0, 1, 2])
        for source in ("地表水", "地下水")
    ]
    storage = pd.read_csv(BULLETIN / "大中型水库年蓄水变化量2011-2024.csv", index_col=0)
    years = list(map(str, YEARS))

    def values(table, *keys):
        if keys:
            table = table.xs(keys, level=[1, 2])
        return table.loc[REGIONS, years].to_numpy(dtype=float).ravel() * 1e8

    result = pd.MultiIndex.from_product([REGIONS, YEARS], names=["region", "year"]).to_frame(
        index=False
    )
    result["station"] = np.repeat(OUTLETS, len(YEARS))
    for label, field in [("供水量", "supply"), ("耗水量", "consumption")]:
        for scope, suffix in [("合计", "total"), ("调出流域", "export"), ("流域内", "local")]:
            result[f"{field}_{suffix}_m3"] = values(surface, label, scope)
        total = result[f"{field}_total_m3"]
        components = result[f"{field}_export_m3"] + result[f"{field}_local_m3"]
        if (total < 0).any() or (total - components).abs().gt(1).any():
            raise ValueError("Inconsistent surface water totals")
        result[f"ground_{field}_m3"] = values(ground, label, "流域内")
    result["supply_less_consumption_m3"] = result.supply_total_m3 - result.consumption_total_m3
    if (result.supply_less_consumption_m3 < -1).any():
        raise ValueError("Consumption exceeds supply")
    result["regional_storage_change_m3"] = values(storage)
    return result


def apply_balance(ledger):
    """Replace modeled reservoir stock changes once. Do not replace natural lakes."""
    ledger = ledger.copy()
    if ledger.duplicated(["station", "year"]).any():
        raise ValueError("Duplicate annual water balance")
    if "region" in ledger:
        expected = pd.MultiIndex.from_product([REGIONS, YEARS])
        if not expected.equals(pd.MultiIndex.from_frame(ledger[["region", "year"]])):
            raise ValueError("Expected complete upstream-to-downstream regional ledger")
    adjustment = (
        ledger.model_storage_change_m3
        - ledger.regional_storage_change_m3
        - ledger.consumption_total_m3
    )
    ledger["local_adjustment_m3"] = adjustment
    # Rows are in river order. Unknown inputs propagate downstream, never across years.
    cumulative = adjustment.groupby(ledger.year, sort=False).cumsum(skipna=False)
    ledger["balance_m3"] = ledger.raw_m3 + cumulative
    ledger["incomplete"] = cumulative.isna()
    deficit = ledger.balance_m3.lt(0)
    ledger["infeasible"] = deficit.groupby(ledger.year, sort=False).cummax()
    ledger["managed_m3"] = ledger.balance_m3.mask(ledger.infeasible)
    return ledger


def managed_ledger(folder):
    sites = check_run(folder)
    annual = pd.read_csv(folder / "annual_audit.csv")
    if not annual.irr.eq(0).all():
        raise ValueError("External accounting would double-count internal irrigation")
    model = sites.set_index(["station", "yr"]).volume_m3
    lakes = pd.read_csv(folder / "lake_audit.csv").set_index(["gis_id", "yr"])
    frame = annual_constraints()
    frame["model_storage_change_m3"] = 0.0
    for station, lid in [("龙羊峡出库", 105), ("兰州", 116)]:
        rows = frame.station.eq(station)
        frame.loc[rows, "model_storage_change_m3"] = (
            lakes.loc[lid].loc[YEARS, "storage_change_m3"].to_numpy()
        )
    frame["raw_m3"] = model.loc[pd.MultiIndex.from_frame(frame[["station", "year"]])].to_numpy()
    if not np.isfinite(frame[["raw_m3", "model_storage_change_m3"]]).all().all():
        raise ValueError("Missing simulation results")
    return apply_balance(frame)
