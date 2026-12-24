"""Annual scores and source filtering. A station-year is the sampling unit."""

import numpy as np
import pandas as pd

from .simulation import CFG, ROOT, check_run, folder_for

UNITS = {"runoff": "m3", "sediment": "t"}
KEY = ["station", "year", "metric"]


def scores(observed, simulated):
    """NSE = 1-SSE/SST. KGE 2009 uses Pearson r, SD ratio and mean ratio.
    PBIAS = 100*sum(sim-obs)/sum(obs), positive for overprediction.
    RMSE = sqrt(mean((sim-obs)^2)). Undefined scores are NaN, never imputed.
    """
    obs, sim = np.asarray(observed, dtype=float), np.asarray(simulated, dtype=float)
    if (
        obs.ndim != 1
        or obs.size == 0
        or obs.shape != sim.shape
        or not np.isfinite([obs, sim]).all()
    ):
        raise ValueError("Scores need complete paired finite values")
    diff = sim - obs
    mse = np.mean(diff**2)
    variable = np.ptp(obs) > 0
    kge = np.nan
    if variable and np.ptp(sim) > 0 and obs.mean() != 0:
        r = np.mean((obs - obs.mean()) * (sim - sim.mean())) / (obs.std() * sim.std())
        kge = 1 - np.sqrt(
            (r - 1) ** 2 + (sim.std() / obs.std() - 1) ** 2 + (sim.mean() / obs.mean() - 1) ** 2
        )
    return dict(
        n=obs.size,
        nse=1 - mse / obs.var() if variable else np.nan,
        kge=kge,
        pbias_pct=100 * diff.sum() / obs.sum() if obs.sum() != 0 else np.nan,
        rmse=np.sqrt(mse),
        mae=np.mean(np.abs(diff)),
    )


def observations(period):
    """Keep calibration and already-examined backtest years disjoint."""
    data = pd.read_csv(ROOT / CFG["observations"])
    a, b = CFG["calibration"]
    c, d = CFG["backtest"]
    if not 2011 < a <= b < c <= d <= 2024 or data.duplicated(KEY).any():
        raise ValueError("Overlapping periods, unsupported years or duplicate observations")
    valid = (
        data.routing_check.eq(True)
        & data.station_relocation_year.eq(False)
        & data.source_check.isin(["yellow_river_bulletin", "provincial_bulletin"])
        & data.metric.isin(UNITS)
    )
    if period == "calibration":
        keep = valid & data.year.between(a, b) & data.calibration_candidate.eq(True)
        keep &= data.period.eq("calibration") & data.station.eq(CFG["station"])
    elif period == "backtest":
        keep = valid & data.year.between(c, d) & data.period.eq("development_comparison")
    else:
        raise ValueError(period)
    rows = data[keep].copy()
    rows["observed"] = rows.value_m3_or_t.where(
        rows.source_check.eq("yellow_river_bulletin"), rows.supplement_m3_or_t
    )
    if rows.empty or not np.isfinite(rows.observed).all() or rows.observed.min() < 0:
        raise ValueError("No usable observations or invalid units")
    if period == "calibration" and not np.allclose(rows.observed, rows.candidate_m3_or_t):
        raise ValueError("Rebuild the stage-three observation screen")
    rows["period"] = period
    rows["unit"] = rows.metric.map(UNITS)
    return rows[[*KEY, "unit", "source_check", "observed", "period"]].sort_values(KEY)


def predictions(rows, name, start=2011, end=2024):
    sites = check_run(folder_for(name), start, end)
    by_site = sites.set_index(["station", "yr"])
    idx = pd.MultiIndex.from_frame(rows[["station", "year"]])
    if not by_site.index.is_unique or not idx.isin(by_site.index).all():
        raise ValueError(f"Unmatched or duplicate station in {name}")
    aligned = by_site.reindex(idx)
    return np.where(rows.metric.eq("runoff"), aligned.volume_m3, aligned.sediment_t)


def training(metric):
    rows = observations("calibration")
    rows = rows.loc[rows.metric.eq(metric)]
    if len(rows) < 3 or rows.observed.nunique() < 2:
        raise ValueError(f"Insufficient variable {metric} records for a pilot fit")
    return rows


def rank(rows, designs):
    values = {name: predictions(rows, name) for name in designs}
    ref = values.get("reference")
    records = []
    for name, pred in values.items():
        record = dict(run=name, **designs[name], **scores(rows.observed, pred))
        if ref is not None:
            record["rms_change_pct"] = (
                100 * np.sqrt(np.mean((pred - ref) ** 2)) / rows.observed.mean()
            )
        records.append(record)
    return pd.DataFrame(records).sort_values(["rmse", "run"]), values
