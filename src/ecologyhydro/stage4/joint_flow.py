"""Annual statistical calibration, retaining the original seven reach boundaries.

One common gain in [0,1], seven reach offsets. Fit station and incremental water
volumes simultaneously. Volumes are in 1e8 m³ unless a column explicitly says m3.
"""

import numpy as np
import pandas as pd

from ecologyhydro.swat.runner import write_json

from .benchmark import STATIONS, YEARS, relative_scores
from .regional_flow import TRAIN, differences, fit, predict
from .simulation import check_run
from .water_use import REGIONS, annual_constraints


def fit_joint(x, obs, cost):
    """Joint weighted least squares with equal budgets for stations and reaches."""
    for frame in (x, obs, cost):
        if not frame.index.equals(x.index) or not frame.columns.equals(x.columns):
            raise ValueError("Misaligned station-year inputs")
    if not x.index.is_unique or not x.index.isin(TRAIN).all():
        raise ValueError("Calibration years only")
    if not np.isfinite(x).all().all() or (obs <= 0).any().any():
        raise ValueError("Invalid modeled volume or observation")
    local = differences(obs) + cost
    if (local.count() < 3).any():
        raise ValueError("Too few paired training years")
    # Scale both errors by the downstream annual observation. The local net
    # contribution may be negative or near zero, so is unsuitable as denominator.
    designs, targets = [], []
    for cumulative in (False, True):
        target = obs + cost.cumsum(axis=1, skipna=False) if cumulative else local
        matrix = np.eye(len(x.columns))
        if cumulative:
            matrix = matrix.cumsum(axis=0)
        i, j = np.nonzero(target.notna().to_numpy())
        rows = matrix[j]
        flux = (x.to_numpy()[i] * rows).sum(axis=1)
        scale = obs.to_numpy()[i, j] * np.sqrt(len(i))
        designs.append(np.column_stack([flux, rows]) / scale[:, None])
        targets.append(target.to_numpy()[i, j] / scale)
    a, b = np.vstack(designs), np.concatenate(targets)
    # With a single bounded coefficient, the optimum is the unconstrained
    # coefficient clipped to its interval, then a refit of the free offsets.
    z = a[:, 1:]
    if np.linalg.matrix_rank(a) != a.shape[1]:
        raise ValueError("Unidentified joint fit")
    gain = np.clip(np.linalg.lstsq(a, b, rcond=None)[0][0], 0, 1)
    offsets = np.linalg.lstsq(z, b - a[:, 0] * gain, rcond=None)[0]
    return pd.DataFrame(dict(n=local.count(), gain=gain, offset=offsets))


def historical_check(x, obs, cost):
    """Score the two fixed methods on identical held-out years, never filling gaps."""
    rows = []
    for year in TRAIN:
        train = [y for y in TRAIN if y != year]
        inputs = (x.loc[train], obs.loc[train], cost.loc[train])
        models = {
            "local": fit(inputs[0], differences(inputs[1]) + inputs[2], 1.0),
            "joint": fit_joint(*inputs),
        }
        for name, params in models.items():
            q = predict(x.loc[[year]], params, cost.loc[[year]])
            o = obs.loc[[year]]
            for kind, error in [("station", q - o), ("increment", differences(q) - differences(o))]:
                for station, value in error.iloc[0].dropna().items():
                    rows.append(
                        dict(
                            held=year,
                            model=name,
                            kind=kind,
                            station=station,
                            error=value,
                            relative_pct=100 * value / o.at[year, station],
                        )
                    )
    return pd.DataFrame(rows)


def select(x, obs, cost, storage):
    """Rank only on historical station errors, tracking reach errors separately."""
    a, b, c = [f.loc[TRAIN].copy() for f in (x, obs, cost)]
    folds = []
    for fraction in (0.0, 0.5, 1.0):
        adjusted = a.copy()
        adjusted["贵德"] += fraction * storage.loc[TRAIN]
        folds.append(historical_check(adjusted, b, c).assign(fraction=fraction))
    cv = pd.concat(folds, ignore_index=True)
    ranking = (
        cv.assign(square=cv.relative_pct**2)
        .groupby(["model", "fraction", "kind"])
        .square.mean()
        .pow(0.5)
        .unstack()
        .reset_index()
        .sort_values(["station", "fraction"])
    )
    return ranking, cv


def calibrate(x, obs, cost, model, dates):
    a, b, c = [f.loc[dates] for f in (x, obs, cost)]
    if model == "local":
        return fit(a, differences(b) + c, 1.0)
    if model != "joint":
        raise ValueError("Unknown objective")
    return fit_joint(a, b, c)


def routed_flow(folder):
    sites = check_run(folder)
    raw = sites.pivot(index="yr", columns="station", values="volume_m3")[STATIONS] / 1e8
    lakes = (
        pd.read_csv(folder / "lake_audit.csv").pivot(
            index="yr", columns="gis_id", values="storage_change_m3"
        )
        / 1e8
    )
    x = differences(raw)
    x["贵德"] += lakes[105]
    x["兰州"] += lakes[116]
    return raw, x


def head_storage(budget):
    head = budget[budget.zone.isin(["唐乃亥", "贵德"])]
    if head.duplicated(["yr", "zone"]).any() or not head.groupby("yr").size().eq(2).all():
        raise ValueError("Incomplete headwater budget")
    return head.groupby("yr")[["sw_change", "snow_change"]].sum().sum(axis=1)


def calibration_data(old):
    _, x = routed_flow(old / "budget")
    accounts = annual_constraints()
    accounts["cost"] = (accounts.consumption_total_m3 + accounts.regional_storage_change_m3) / 1e8
    cost = accounts.pivot(index="year", columns="region", values="cost")[REGIONS].set_axis(
        STATIONS, axis=1
    )
    # Source budget splits the catchment above Guide into two disjoint areas.
    budget = pd.read_csv(old / "source_budget.csv")
    storage = head_storage(budget)
    obs = pd.read_csv(old / "training_inputs.csv").pivot(
        index="year", columns="station", values="value"
    )[STATIONS]
    original = pd.read_csv(old / "parameters.csv", index_col=0)
    baseline = predict(x, original, cost)
    archived = pd.read_csv(old / "annual_balance.csv", index_col=0)
    np.testing.assert_allclose(
        baseline.loc[archived.index, STATIONS], archived[STATIONS], atol=1e-8, rtol=0
    )
    return x, obs, cost, storage


def report(old, dest):
    dest.mkdir(parents=True, exist_ok=True)
    x, obs, cost, storage = calibration_data(old)
    ranking, cv = select(x, obs, cost, storage)
    ranking.to_csv(dest / "historical_cv.csv", index=False)
    cv.to_csv(dest / "held_errors.csv", index=False)
    best = ranking.iloc[0]
    x["贵德"] += best.fraction * storage
    params = calibrate(x, obs, cost, best.model, TRAIN)
    params.to_csv(dest / "parameters.csv")
    write_json(
        dest / "selection.json",
        dict(
            objective=best.model,
            storage_fraction=best.fraction,
            training=TRAIN,
            selection="minimum historical held station RMS percentage error",
            status="exploratory annual postprocessing only",
            independent=False,
        ),
    )
    q = predict(x, params, cost)
    q.loc[TRAIN[0] :].to_csv(dest / "annual_balance.csv")
    frame = pd.read_csv(old / "comparison_m3.csv")
    paired = pd.read_csv(old / "paired_backtest_m3.csv")
    for table, name in [(frame, "comparison_m3"), (paired, "paired_backtest_m3")]:
        idx = pd.MultiIndex.from_frame(table[["year", "station"]])
        table["v5"] = q.stack().reindex(idx).to_numpy() * 1e8
        if not np.isfinite(table.v5).all() or table.v5.lt(0).any():
            raise ValueError("Missing or infeasible flow")
        table["v5_error"] = table.v5 - table.observed
        table["v5_error_pct"] = table.v5_error / table.observed * 100
        table.to_csv(dest / f"{name}.csv", index=False)
    result = relative_scores(frame, ["managed", "historical_mean", "v4", "v5"])
    result.to_csv(dest / "relative_rmse_pct.csv")
    stability = []
    for year in TRAIN:
        subset = [k for k in TRAIN if k != year]
        par = calibrate(x, obs, cost, best.model, subset)
        volume = predict(x, par, cost).loc[YEARS].stack()
        outcome = frame.copy()
        outcome["check"] = (
            volume.reindex(pd.MultiIndex.from_frame(outcome[["year", "station"]])).to_numpy() * 1e8
        )
        stability.append(
            dict(
                omitted=year,
                gain=par.gain.iloc[0],
                relative_pct=relative_scores(outcome, ["check"]).at["overall", "check"],
            )
        )
    pd.DataFrame(stability).to_csv(dest / "training_sensitivity.csv", index=False)
    print(result.to_string())
