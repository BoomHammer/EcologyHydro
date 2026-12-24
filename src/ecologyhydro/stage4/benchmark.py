"""Compare the archived InVEST protocol and trace non-overlapping tributary budgets."""

from graphlib import TopologicalSorter

import numpy as np
import pandas as pd

from .simulation import ROOT

# Git 801462e: long_record.STATIONS, accuracy_goals.assess, docs/UPDATED_FINE_20261022.md.
STATIONS = ["贵德", "兰州", "头道拐", "龙门", "三门峡", "花园口", "利津"]
YEARS = [2022, 2023, 2024]
TRIBUTARIES = {
    "三门峡": ("龙门", ["河津", "状头", "华县(二)"]),
    "花园口": ("三门峡", ["黑石关", "武陟"]),
}


def relative_scores(frame, columns):
    matrix = frame.set_index(["year", "station"])
    expected = pd.MultiIndex.from_product([YEARS, STATIONS])
    if not matrix.index.is_unique or set(matrix.index) != set(expected):
        raise ValueError("Expected seven stations in each target year")
    if not np.isfinite(matrix[["observed", *columns]]).all().all() or (matrix.observed <= 0).any():
        raise ValueError("Missing or invalid volume")
    squared = matrix[columns].div(matrix.observed, axis=0).sub(1).pow(2)
    out = squared.groupby(level="year").mean()
    out.loc["overall"] = squared.mean()
    return np.sqrt(out) * 100


def benchmark(dest):
    rows = pd.read_csv(dest / "runoff_m3.csv")
    rows = rows[rows.station.isin(STATIONS) & rows.year.isin(YEARS)].copy()
    ledger = pd.read_csv(dest / "water_ledger.csv")
    raw = pd.read_csv(dest / "unallocated/station_annual.csv")
    raw = raw[raw.station.eq("贵德")].set_index("yr").volume_m3
    # Legacy convention puts the Longyangxia region at Guide. Apply its balance only
    # in this comparison and leave downstream cumulative corrections untouched.
    first = ledger[ledger.station.eq("龙羊峡出库")].set_index("year")
    guide = rows.station.eq("贵德")
    rows.loc[guide, "managed"] = rows.loc[guide, "year"].map(raw + first.managed_m3 - first.raw_m3)
    rows = rows[["station", "year", "observed", "reference", "slope", "managed"]]
    result = relative_scores(rows, ["reference", "slope", "managed"])
    result["invest_shared_archive"] = [8.577525, 10.329034, 14.679757, 11.485616]
    result["invest_separate_archive"] = [7.625607, 6.681956, 18.343934, 12.100941]
    rows["managed_error_pct"] = 100 * (rows.managed / rows.observed - 1)
    sq = rows.managed_error_pct**2
    rows["squared_error_share_pct"] = 100 * sq / sq.sum() if sq.sum() > 0 else 0.0
    rows.to_csv(dest / "legacy_window_m3.csv", index=False)
    result.to_csv(dest / "legacy_relative_rmse_pct.csv")
    # The 2024 relocation breaks the old Tangnaihai series. Never backfill it.
    screen = pd.read_csv(dest / "runoff_m3.csv")
    tang = screen[screen.station.eq("唐乃亥")].set_index("year").observed
    simulated = pd.read_csv(dest / "unallocated/station_annual.csv")
    tang_raw = simulated[simulated.station.eq("唐乃亥")].set_index("yr").volume_m3
    errors = rows.assign(error=rows.managed - rows.observed).pivot(
        index="year", columns="station", values="error"
    )[STATIONS]
    errors.insert(0, "唐乃亥", tang_raw - tang)
    delta = errors.diff(axis=1).iloc[:, 1:].copy()
    delta.columns = [
        f"{a}至{b}" for a, b in zip(errors.columns[:-1], errors.columns[1:], strict=True)
    ]
    delta.insert(0, "唐乃亥", errors["唐乃亥"])
    delta.to_csv(dest / "increment_error_m3.csv")


def partition(links, sites, start, end, gauges):
    """Make a disjoint cut. Nested outlets would count the same water twice."""
    parents = {link: set() for link in links}
    for link, down in links.items():
        if down >= 0:
            parents[down].add(link)
    upstream = {}
    for k in TopologicalSorter(parents).static_order():
        upstream[k] = {k}.union(*(upstream[p] for p in parents[k]))
    remaining = upstream[sites[end]] - upstream[sites[start]]
    if not upstream[sites[start]] < upstream[sites[end]]:
        raise ValueError("Unconnected main-stem stations")
    parts = {}
    for name in gauges:
        branch = upstream[sites[name]]
        if not branch <= remaining or sites[end] in branch:
            raise ValueError("Nested or misplaced tributary")
        parts[name] = branch
        remaining = remaining - branch
    parts["其余区间"] = remaining
    return parts


def tributaries(dest, project):
    links = pd.read_csv(project / "channels.csv").set_index("link").downstream.to_dict()
    sites = pd.read_csv(project / "station_outputs.csv").set_index("station")
    daily = pd.read_csv(
        ROOT / "data/Hydrology/黄河水文站逐日数据/流量_立方米每秒.csv",
        index_col="日期",
        parse_dates=True,
    )
    if not daily.index.is_unique:
        raise ValueError("Duplicate observation date")
    folder = dest / "unallocated"
    water = pd.read_csv(folder / "channel_water_audit.csv")
    volumes = pd.read_csv(folder / "station_annual.csv").pivot(
        index="yr", columns="station", values="volume_m3"
    )
    records = []
    for end, (start, gauges) in TRIBUTARIES.items():
        parts = partition(links, sites.candidate_taudem_link.to_dict(), start, end, gauges)
        for name, ids in parts.items():
            group = water[water.gis_id.isin(ids)]
            for year in range(2014, 2025):
                annual = group[group.yr.eq(year)]
                if len(annual) != len(ids) or set(annual.gis_id) != ids:
                    raise ValueError("Incomplete channel-year coverage")
                if name == "其余区间":
                    out = (
                        volumes.at[year, end]
                        - volumes.at[year, start]
                        - volumes.loc[year, gauges].sum()
                    )
                    sample = pd.Series(dtype=float)
                else:
                    out = volumes.at[year, name]
                    sample = daily.loc[str(year), name].dropna()
                    sample = sample[sample >= 0]
                seep = annual.seep.sum()
                change = annual.storage_change_m3.sum()
                lateral = out + seep + annual.evap.sum() - annual.precip.sum() + change
                lateral += annual.unaccounted_m3.sum()
                records.append(
                    dict(
                        start=start,
                        end=end,
                        station=name,
                        year=year,
                        channels=len(ids),
                        net_m3=out,
                        seep_m3=seep,
                        lateral_m3=lateral,
                        channel_change_m3=change,
                        days_08h=len(sample),
                        mean_08h_cms=sample.mean(),
                        model_mean_cms=out
                        / (86400 * (365 + int(pd.Timestamp(year, 1, 1).is_leap_year)))
                        if name in gauges
                        else np.nan,
                    )
                )
    pd.DataFrame(records).to_csv(dest / "tributaries.csv", index=False)
