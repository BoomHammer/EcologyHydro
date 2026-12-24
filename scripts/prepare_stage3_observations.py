"""Screen gauge matches against the routed basin and retain observation provenance."""

from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/Preprocessed"


def screen(obs, sites, cfg):
    keys = ["station", "year", "metric"]
    if obs.duplicated(keys).any():
        raise ValueError("Duplicate station-year observation")
    gauges = sites.loc[sites.station.isin(obs.station.unique())].copy()
    gauges["mapped_error_pct"] = 100 * (gauges.reach_end_mapped_km2 / gauges.reference_area_km2 - 1)
    gauges["routing_check"] = (
        gauges.mapped_error_pct.abs().le(5)
        & gauges.snap_distance_m.le(cfg["terrain"]["station_search_m"])
        & gauges.edge_contaminated.eq(0)
        & gauges.corridor_buffer_fallback.eq(0)
        & gauges.shared_candidate.eq(False)
        & gauges.swat_channel_id.notna()
    )
    fields = [
        "station",
        "swat_channel_id",
        "reference_area_km2",
        "reach_end_mapped_km2",
        "area_error_pct",
        "mapped_error_pct",
        "status",
        "routing_check",
    ]
    result = obs.merge(
        gauges[fields].rename(columns={"status": "original_spatial_status"}),
        how="left",
        on="station",
        validate="many_to_one",
    )
    result["period"] = np.select(
        [
            result.year.between(2011, 2013),
            result.year.between(2014, 2019),
            result.year.between(2020, 2024),
        ],
        ["warmup", "calibration", "development_comparison"],
        default="outside",
    )
    ref = cfg["annual_crosscheck"]
    result["supplement_m3_or_t"] = np.nan
    result["supplement_source"] = ""
    for year, entry in ref["records"].items():
        for metric, factor in [("runoff", 1e8), ("sediment", 1e4)]:
            mask = (
                result.station.eq(ref["station"]) & result.year.eq(year) & result.metric.eq(metric)
            )
            if mask.sum() != 1:
                raise ValueError(f"Missing crosscheck row for {year} {metric}")
            result.loc[mask, "supplement_m3_or_t"] = entry[metric] * factor
            result.loc[mask, "supplement_source"] = (
                f"{ref['sources'][entry['source']]} 表{entry['table']}"
            )
    # Compare rounded runoff volumes to 0.1 亿 m³ and sediment to 0.001 亿 t.
    tolerance = result.metric.map({"runoff": 5e6, "sediment": 5e4})
    supplied = result.supplement_m3_or_t.notna()
    conflict = supplied & ~result.supplement_m3_or_t.sub(result.value_m3_or_t).abs().le(tolerance)
    result["source_check"] = np.select(
        [conflict, result.source_verified, supplied],
        ["conflict", "yellow_river_bulletin", "provincial_bulletin"],
        default="pending",
    )
    result["calibration_candidate"] = (
        result.period.eq("calibration")
        & result.routing_check.eq(True)
        & ~result.station_relocation_year
        & result.source_check.isin(["yellow_river_bulletin", "provincial_bulletin"])
    )
    result["candidate_m3_or_t"] = result.value_m3_or_t.where(
        result.source_verified, result.supplement_m3_or_t
    ).where(result.calibration_candidate)
    return result


def main():
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))
    obs = pd.read_csv(DATA / "hydrology/annual_observations.csv")
    sites = pd.read_csv(ROOT / "project/stage3/baseline/station_outputs.csv")
    result = screen(obs, sites, cfg)
    result.to_csv(DATA / "stage3/annual_screen.csv", index=False, encoding="utf-8-sig")
    print(result.groupby(["period", "metric"]).calibration_candidate.agg(["size", "sum"]))


if __name__ == "__main__":
    main()
