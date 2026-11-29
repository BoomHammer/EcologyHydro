"""Compare fixed-time hydrologic reports with official annual totals.

Hypothetical daily-mean integration is a diagnostic, never a replacement observation.
Only complete calendar years get a comparable annual proxy. Missing days stay missing.
All reconciliation evidence goes to project/, not data/Preprocessed/.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
HYDRO = DATA / "Preprocessed/hydrology"
REVIEW = ROOT / "project/data_review/hydrology"
DAILY = DATA / "Hydrology/黄河水文站逐日数据"


def reconcile(annual, flow, concentration):
    rows = []
    for row in annual.itertuples():
        if row.station not in flow:
            continue
        year = row.year
        axis = pd.date_range(f"{year}-01-01", f"{year}-12-31")
        q = flow[row.station].reindex(axis)
        if row.metric == "runoff":
            values = q
            multiplier = 86400 / 1e8  # m3/s to hundred-million m3, IF daily mean.
        elif row.station in concentration:
            values = q * concentration[row.station].reindex(axis)
            multiplier = 86400 / 1000 / 1e8  # kg/s to hundred-million tonnes, IF valid means.
        else:
            continue
        count = int(values.count())
        partial = values.sum(min_count=1) * multiplier
        complete = count == len(axis)
        proxy = partial if complete else np.nan
        reference = row.reviewed_value
        error = (proxy / reference - 1) * 100 if reference > 0 else np.nan
        rows.append(
            {
                "station": row.station,
                "metric": row.metric,
                "year": year,
                "valid_days": count,
                "calendar_days": len(axis),
                "coverage": count / len(axis),
                "complete_year": complete,
                "reference_value": reference,
                "reference_unit": row.unit,
                "reference_verified": row.source_verified,
                "partial_day_sum_diagnostic": partial,
                "complete_year_proxy": proxy,
                "relative_error_pct": error,
                "absolute_error_pct": abs(error),
                "status": "diagnostic_only" if complete else "not_comparable_missing_days",
                "reference_status": row.status,
            }
        )
    return pd.DataFrame(rows)


def official_samples(flow):
    base = "https://slt.nx.gov.cn/xxgk_281/fdzdgknr/sqslyq/hhsq/"
    blocks = [
        (
            "2023-05-09",
            [
                956,
                1140,
                1060,
                1290,
                1370,
                1140,
                1150,
                878,
                1000,
                1070,
                931,
                855,
                816,
                861,
                477,
                700,
                866,
                730,
                810,
                690,
            ],
            "index_31.html",
        ),
        (
            "2023-06-18",
            [
                1160,
                1100,
                1090,
                1270,
                1180,
                1200,
                1360,
                1160,
                1280,
                1210,
                1390,
                1160,
                1180,
                1240,
                1170,
                1160,
                1160,
                1190,
                1190,
                1040,
            ],
            "index_29.html",
        ),
    ]
    references = []
    for start, values, page in blocks:
        for date, value in zip(pd.date_range(start, periods=len(values)), values, strict=True):
            references.append((date, "下河沿", value, base + page))
    flood_source = "https://slt.nx.gov.cn/slxc/zwxx/nxslxx/202104/t20210409_2714972.html"
    references.extend(
        [
            (pd.Timestamp("2018-07-25"), "下河沿", 1480, flood_source),
            (pd.Timestamp("2018-07-25"), "石嘴山", 2170, flood_source),
        ]
    )
    return pd.DataFrame(
        [
            {
                "date": str(date.date()),
                "station": station,
                "official_08h_m3_s": value,
                "local_value_m3_s": flow.loc[date, station],
                "source_url": source,
                "exact_match": bool(flow.loc[date, station] == value),
                "official_semantics": "08:00 fixed-time flow; 2018 report explicitly instantaneous",
            }
            for date, station, value, source in references
        ]
    )


def main():
    REVIEW.mkdir(parents=True, exist_ok=True)
    annual = pd.read_csv(HYDRO / "annual_observations.csv")
    flow = pd.read_csv(DAILY / "流量_立方米每秒.csv", index_col=0, parse_dates=True)
    sediment = pd.read_csv(DAILY / "含沙量_千克每立方米.csv", index_col=0, parse_dates=True)
    if flow.index.duplicated().any() or sediment.index.duplicated().any():
        raise ValueError("Duplicate dates cannot be reconciled")
    result = reconcile(annual, flow, sediment)
    result.to_csv(REVIEW / "annual_reconciliation.csv", index=False, encoding="utf-8-sig")
    samples = official_samples(flow)
    samples.to_csv(REVIEW / "official_08h_comparison.csv", index=False, encoding="utf-8-sig")
    if not samples.exact_match.all():
        raise ValueError(
            "Source values changed; review official comparisons before updating policy"
        )
    verified = result.query("metric == 'runoff' and complete_year and reference_verified")
    station_summary = verified.groupby("station").agg(
        n=("year", "size"),
        bias_min_pct=("relative_error_pct", "min"),
        bias_max_pct=("relative_error_pct", "max"),
        median_absolute_error_pct=("absolute_error_pct", "median"),
    )
    station_summary.to_csv(REVIEW / "station_reconciliation.csv", encoding="utf-8-sig")
    summary = {
        "date": "2026-11-29",
        "official_samples": len(samples),
        "exact_matches": int(samples.exact_match.sum()),
        "complete_flow_station_years": int(
            ((result.metric == "runoff") & result.complete_year).sum()
        ),
        "verified_complete_flow_station_years": len(verified),
        "median_absolute_error_pct_verified": float(verified.absolute_error_pct.median()),
        "maximum_absolute_error_pct_verified": float(verified.absolute_error_pct.max()),
        "complete_sediment_station_years": int(
            ((result.metric == "sediment") & result.complete_year).sum()
        ),
    }
    (REVIEW / "reconciliation_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    policy = {
        "decision_date": "2026-11-29",
        "daily_flow_classification": "fixed_time_report_not_daily_mean",
        "operational_time": "08:00 China standard time (UTC+08:00)",
        "basis": "42 local station-day values match official 08h reports; project classification",
        "scope": "Direct checks cover Xiaheyan and Shizuishan; dataset-wide use rule is inferred",
        "daily_flow_allowed_use": [
            "hydrograph exploration",
            "timing diagnostics",
            "explicitly labelled approximate-flow sensitivity analysis",
        ],
        "daily_flow_as_formal_daily_mean": False,
        "daily_sum_as_official_annual_volume": False,
        "annual_calibration_source": "annual_observations.csv reviewed_value, with source flags",
        "sediment_calibration_source": "bulletin annual suspended-load totals",
        "daily_sediment_integration": False,
        "water_level_and_storage": "state observations, not flow or daily water volume",
        "source_and_calculation_record": "project/data_review/hydrology/OBSERVATION_DECISION.md",
    }
    (HYDRO / "observation_policy.json").write_text(
        json.dumps(policy, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(station_summary.round(3).to_string())


if __name__ == "__main__":
    main()
