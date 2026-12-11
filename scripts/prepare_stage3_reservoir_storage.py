"""Prepare monthly reservoir storage constraints on the fixed stage-3 station inventory."""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/Preprocessed"


def prepare():
    source = ROOT / "data/Hydrology/黄河水文站逐日数据/蓄水量_亿立方米.csv"
    readings = pd.read_csv(source, index_col="日期", parse_dates=True)
    if not readings.index.is_unique or (readings < 0).any().any():
        raise ValueError("Duplicate dates or negative storage observations")
    sites = pd.read_csv(DATA / "stage3/basin/station_routes.csv").set_index("station")
    dates = pd.date_range("2010-12-31", "2024-12-31", freq="ME")
    counts = readings.resample("ME").count().reindex(dates, fill_value=0)
    storage = readings.reindex(dates) * 1e8
    rows = []
    for station in readings:
        site = sites.loc[station]
        if site.status not in {"lake_state_record", "lake_location_review"}:
            raise ValueError(f"Missing lake station association: {station}")
        rows.append(
            pd.DataFrame(
                {
                    "station": station,
                    "candidate_lake_id": site.lake_id,
                    "location_status": site.status,
                    "month_end": dates,
                    "observed_days": counts[station].to_numpy(),
                    "month_end_storage_m3": storage[station].to_numpy(),
                    "change_since_previous_month_end_m3": storage[station].diff().to_numpy(),
                }
            ).iloc[1:]
        )
    pd.concat(rows).to_csv(DATA / "stage3/basin/reservoir_storage_monthly.csv", index=False)


if __name__ == "__main__":
    prepare()
