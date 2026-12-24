"""Fixed equal-weight annual correction and temporal robustness diagnostics."""

from itertools import product

import numpy as np
import pandas as pd

from .benchmark import STATIONS, relative_scores
from .joint_flow import calibrate, calibration_data
from .regional_flow import TRAIN, predict

MEMBERS = tuple(product(("local", "joint"), (0.0, 0.5, 1.0)))


def fit_members(x, obs, cost, storage, dates):
    """Fit only on explicitly supplied historical years. Never drop a member."""
    params = []
    for method, fraction in MEMBERS:
        adjusted = x.loc[dates].copy()
        adjusted["贵德"] += fraction * storage.loc[dates]
        par = calibrate(adjusted, obs, cost, method, dates)
        params.append(par.assign(method=method, fraction=fraction))
    return pd.concat(params).rename_axis("station").reset_index()


def coefficients(members):
    """Collapse the six affine corrections, keeping the gain-storage interaction."""
    if not members.station.isin(STATIONS).all() or len(members) != len(STATIONS) * len(MEMBERS):
        raise ValueError("Incomplete ensemble")
    if members.duplicated(["method", "fraction", "station"]).any():
        raise ValueError("Duplicate member")
    grouped = members.groupby(["method", "fraction"])
    if set(grouped.groups) != set(MEMBERS) or not grouped.station.nunique().eq(len(STATIONS)).all():
        raise ValueError("Incomplete ensemble")
    if not np.isfinite(members[["gain", "offset"]]).all().all():
        raise ValueError("Invalid ensemble")
    table = members.assign(storage_gain=members.gain * members.fraction)
    return table.groupby("station")[["gain", "offset", "storage_gain"]].mean().loc[STATIONS]


def apply_members(x, cost, storage, members):
    par = coefficients(members)
    y = predict(x, par, cost)
    return y.add(storage * par.at["贵德", "storage_gain"], axis=0)


def evaluate(old, v5, dest):
    x, obs, cost, storage = calibration_data(old)
    early = list(range(2014, 2018))
    shifted = x.copy()
    shifted["贵德"] += storage
    forward = {
        "v4": predict(x, calibrate(x, obs, cost, "local", early), cost),
        "v5": predict(shifted, calibrate(shifted, obs, cost, "joint", early), cost),
        "v6": apply_members(x, cost, storage, fit_members(x, obs, cost, storage, early)),
    }
    errors = pd.DataFrame({k: 100 * (v.loc[2019] / obs.loc[2019] - 1) for k, v in forward.items()})
    if not np.isfinite(errors).all().all():
        raise ValueError("Incomplete 2019 comparison")
    errors.loc["rmse"] = np.sqrt(errors.pow(2).mean())
    errors.to_csv(dest / "forward_2019_pct.csv")
    members = fit_members(x, obs, cost, storage, TRAIN)
    members.to_csv(dest / "members.csv", index=False)
    coefficients(members).to_csv(dest / "parameters.csv")
    pred = apply_members(x, cost, storage, members)
    pred.loc[2014:].to_csv(dest / "annual_balance.csv")
    held = []
    sensitivity = []
    for year in TRAIN:
        subset = [k for k in TRAIN if k != year]
        sample = fit_members(x, obs, cost, storage, subset)
        volume = apply_members(x, cost, storage, sample)
        held.append(volume.loc[[year]])
        if not cost.loc[year].notna().any():
            continue
        for label in ("v6", "v5"):
            if label == "v5":
                adjusted = x.copy()
                adjusted["贵德"] += storage
                alt = predict(adjusted, calibrate(adjusted, obs, cost, "joint", subset), cost)
            else:
                alt = volume
            frame = pd.read_csv(v5 / "comparison_m3.csv")
            attach(frame, alt, "variant")
            score = relative_scores(frame, ["variant"]).at["overall", "variant"]
            sensitivity.append(dict(year_omitted=year, model=label, relative_pct=score))
    pd.DataFrame(sensitivity).to_csv(dest / "sensitivity.csv", index=False)
    cv = pd.concat(held)
    checks = []
    for kind, model in [("station", cv), ("increment", cv.diff(axis=1))]:
        error = model - obs if kind == "station" else model - obs.diff(axis=1)
        if kind == "increment":
            error["贵德"] = cv["贵德"] - obs["贵德"]
        checks.append(
            (100 * error / obs).stack().rename("relative_pct").reset_index().assign(kind=kind)
        )
    cv_table = pd.concat(checks).dropna(subset=["relative_pct"])
    cv_table.to_csv(dest / "held_errors.csv", index=False)
    print(cv_table.groupby("kind").relative_pct.agg(lambda a: np.sqrt((a * a).mean())))
    for filename in ("comparison_m3.csv", "paired_backtest_m3.csv"):
        frame = pd.read_csv(v5 / filename)
        attach(frame, pred, "v6")
        frame["v6_error"] = frame.v6 - frame.observed
        frame["v6_error_pct"] = 100 * frame.v6_error / frame.observed
        frame.to_csv(dest / filename, index=False)
        if filename == "comparison_m3.csv":
            metrics = relative_scores(frame, ["v4", "v5", "v6"])
            metrics.to_csv(dest / "relative_rmse_pct.csv")
            relative = frame[["v4", "v5", "v6"]].div(frame.observed, axis=0) - 1
            by_station = np.sqrt(relative.pow(2).groupby(frame.station).mean()) * 100
            by_station.loc[STATIONS].to_csv(dest / "station_rmse_pct.csv")
            print(metrics)
    return members


def attach(frame, annual, name):
    keys = pd.MultiIndex.from_frame(frame[["year", "station"]])
    frame[name] = annual.stack().reindex(keys).to_numpy() * 1e8
    if not np.isfinite(frame[name]).all() or frame[name].lt(0).any():
        raise ValueError("Missing or infeasible annual estimate")
