"""Seven-reach annual SWAT+ postprocessor. Internal volumes are in 1e8 m³."""

import numpy as np
import pandas as pd

from ecologyhydro.stage3.irrigation import drainage_regions
from ecologyhydro.swat.runner import write_json

from .benchmark import STATIONS, YEARS, relative_scores
from .simulation import CFG, ROOT, check_run
from .water_use import REGIONS, annual_constraints

LABELS = ["唐乃亥", *STATIONS]
TRAIN = list(range(2014, 2020))


def differences(frame):
    out = frame.diff(axis=1)
    out.iloc[:, 0] = frame.iloc[:, 0]
    return out


def source_budget(project, folder):
    """Partition at actual gauge links. Keep Tangnaihai separate within the first region."""
    sites = pd.read_csv(project / "station_outputs.csv").set_index("station")
    reaches = pd.read_csv(project / "channels.csv").set_index("link")
    sites.loc["龙羊峡入库", "candidate_taudem_link"] = sites.at["贵德", "candidate_taudem_link"]
    groups = drainage_regions(sites, reaches)
    labels = {
        link: dict(zip(REGIONS, STATIONS, strict=True)).get(region)
        for link, region in groups.items()
    }
    parents = reaches.groupby("downstream").groups
    pending = [int(sites.at["唐乃亥", "candidate_taudem_link"])]
    while pending:
        link = pending.pop()
        if labels[link] != "贵德":
            raise ValueError("Unexpected Tangnaihai drainage")
        labels[link] = "唐乃亥"
        pending.extend(parents.get(link, []))

    def read(name):
        return pd.read_csv(folder / "TxtInOut" / name, sep=r"\s+", skiprows=[0, 2])

    areas = pd.read_csv(project / "units.csv").set_index("hru_id")
    land = read("hru_wb_yr.txt")
    aqu = read("aquifer_yr.txt")
    # Variable-length downstream connections exceed the fixed header width.
    aq = pd.read_csv(
        project / "TxtInOut/aquifer.con",
        sep=r"\s+",
        skiprows=2,
        header=None,
        usecols=[0, 2, 3],
        names=["id", "gis_id", "area"],
    ).set_index("id")
    for frame, ids in [(land, areas.link), (aqu, aq.gis_id)]:
        expected = pd.MultiIndex.from_product([range(2011, 2025), ids.index])
        actual = pd.MultiIndex.from_frame(frame[["yr", "unit"]])
        if not actual.is_unique or len(actual) != len(expected) or not expected.isin(actual).all():
            raise ValueError("Incomplete annual source coverage")
        if not frame.gis_id.eq(frame.unit.map(ids)).all():
            raise ValueError("Routing/area mismatch")
        frame["zone"] = frame.gis_id.map(labels)

    land["snow_change"] = land.sno_final - land.sno_init
    land["area_km2"] = land.unit.map(areas.area_ha) / 100
    terms = ["precip", "snofall", "snomlt", "et", "sw_change", "snow_change", "perc", "wateryld"]
    fields = land[terms].mul(land.area_km2 / 1e5, axis=0)
    fields["surface_difference"] = (land.surq_cont - land.surq_gen) * land.area_km2 / 1e5
    fields["area_km2"] = land.area_km2
    keys = ["yr", "zone"]
    result = fields.groupby([land.yr, land.zone]).sum()
    aqu["baseflow"] = aqu.flo_cha * aqu.unit.map(aq.area) / 1e7
    result["baseflow"] = aqu.groupby(keys).baseflow.sum()
    result["generated"] = result.wateryld + result.baseflow
    result["residual"] = result.precip - result[
        ["et", "sw_change", "snow_change", "perc", "wateryld"]
    ].sum(axis=1)
    if not np.isfinite(result).all().all() or not land.irr.eq(0).all():
        raise ValueError("Nonfinite flux or active irrigation")
    # Keep both output conventions visible; no balancing term is fed into calibration.
    result["residual_mm"] = result.residual * 1e5 / result.area_km2
    result["contribution_residual_mm"] = (
        (result.residual - result.surface_difference) * 1e5 / result.area_km2
    )
    result["review"] = result.residual_mm.abs().gt(1)
    return result


def fit(x, y, pooling):
    """Fit a mean and bounded anomaly response per reach with optional pooling."""
    if not x.index.equals(y.index) or not x.columns.equals(y.columns):
        raise ValueError("Misaligned training pairs")
    if not x.index.isin(TRAIN).all() or not x.index.is_unique or not 0 <= pooling <= 1:
        raise ValueError("Invalid calibration window or pooling")
    x = x.where(y.notna())
    if (x.count() < 3).any() or not x.count().equals(y.count()):
        raise ValueError("Insufficient local training pairs")
    dx = x - x.mean()
    covariance = (dx * (y - y.mean())).sum()
    variance = (dx**2).sum()
    common = np.clip(covariance.sum() / variance.sum(), 0, 1) if variance.sum() > 0 else 0.0
    local = (covariance / variance.replace(0, np.nan)).fillna(common).clip(0, 1)
    gain = pooling * common + (1 - pooling) * local
    return pd.DataFrame(dict(n=x.count(), gain=gain, offset=y.mean() - gain * x.mean()))


def predict(x, params, cost):
    if not x.index.equals(cost.index) or not x.columns.equals(cost.columns):
        raise ValueError("Unaligned water accounts")
    gross = x.mul(params.gain, axis=1).add(params.offset, axis=1)
    return (gross - cost).cumsum(axis=1, skipna=False)


def choose(features, obs, cost):
    """Select on equal-weight held-out station-year relative errors only."""
    obs = obs.loc[TRAIN]
    cost = cost.loc[TRAIN]
    target = differences(obs) + cost
    history = []
    for source, values in features.items():
        x = values.loc[TRAIN]
        for pool in (1.0, 0.5, 0.0):
            held = []
            for year in TRAIN:
                params = fit(x.drop(year), target.drop(year), pool)
                q = predict(x.loc[[year]], params, cost.loc[[year]])
                held.append(q)
            errors = pd.concat(held) / obs - 1
            valid = cost.notna().cummin(axis=1) & obs.notna()
            values_cv = errors.to_numpy()[valid.to_numpy()]
            if not len(values_cv) or not np.isfinite(values_cv).all():
                raise ValueError("Missing cross-validation predictions")
            history.append(
                dict(
                    source=source,
                    pooling=pool,
                    n=len(values_cv),
                    relative_rmse_pct=100 * np.sqrt(np.mean(values_cv**2)),
                )
            )
    ranking = pd.DataFrame(history).sort_values("relative_rmse_pct", kind="stable")
    best = ranking.iloc[0]
    return ranking, fit(features[best.source].loc[TRAIN], target, best.pooling)


def report_v4(project, dest, v3):
    folder = dest / "budget"
    simulated = check_run(folder)
    previous = check_run(v3 / "unallocated")
    pd.testing.assert_frame_equal(simulated, previous, check_exact=True)
    budget = source_budget(project, folder)
    budget.to_csv(dest / "source_budget.csv")
    supply = budget.generated.unstack()
    supply["贵德"] += supply["唐乃亥"]
    raw = simulated.pivot(index="yr", columns="station", values="volume_m3")[STATIONS] / 1e8
    change = (
        pd.read_csv(folder / "lake_audit.csv").pivot(
            index="yr", columns="gis_id", values="storage_change_m3"
        )
        / 1e8
    )
    routed = differences(raw)
    routed["贵德"] += change[105]
    routed["兰州"] += change[116]
    constraints = annual_constraints()
    constraints["cost"] = constraints.consumption_total_m3 + constraints.regional_storage_change_m3
    cost = (
        constraints.pivot(index="year", columns="region", values="cost")[REGIONS].set_axis(
            STATIONS, axis=1
        )
        / 1e8
    )
    rows = pd.read_csv(ROOT / CFG["observations"])
    rows = rows[
        rows.metric.eq("runoff")
        & rows.station.isin(STATIONS)
        & rows.routing_check
        & ~rows.station_relocation_year
        & rows.source_check.ne("conflict")
    ].copy()
    rows["value"] = rows.supplement_m3_or_t.fillna(rows.value_m3_or_t) / 1e8
    obs = rows.pivot(index="year", columns="station", values="value")[STATIONS]
    features = {"local_supply": supply[STATIONS], "routed": routed}
    ranking, params = choose(features, obs, cost)
    ranking.to_csv(dest / "historical_cv.csv", index=False)
    params.to_csv(dest / "parameters.csv")
    source = ranking.iloc[0].source
    write_json(
        dest / "method.json",
        dict(
            training=TRAIN,
            source=source,
            pooling=float(ranking.iloc[0].pooling),
            units="100 million m3",
            independent=False,
            warning="Exploratory historical bulletin data include pending source checks",
        ),
    )
    pred = predict(features[source], params, cost)
    pred.loc[TRAIN[0] :].to_csv(dest / "annual_balance.csv")
    annual = pd.read_csv(v3 / "runoff_m3.csv").dropna(subset=["managed"]).copy()
    keys = pd.MultiIndex.from_frame(annual[["year", "station"]])
    annual["v4"] = pred.stack().reindex(keys).to_numpy() * 1e8
    if not np.isfinite(annual.v4).all() or (annual.v4 < 0).any():
        raise ValueError("Incomplete six-station backtest")
    annual["v4_error"] = annual.v4 - annual.observed
    annual.to_csv(dest / "paired_backtest_m3.csv", index=False)
    observed_tang = pd.read_csv(v3 / "runoff_m3.csv")
    observed_tang = observed_tang[observed_tang.station.eq("唐乃亥")].set_index("year")
    head = budget.xs("唐乃亥", level="zone").copy()
    head["simulated"] = simulated[simulated.station.eq("唐乃亥")].set_index("yr").volume_m3 / 1e8
    head["observed"] = observed_tang.observed / 1e8
    head["error"] = head.simulated - head.observed
    head["routing_difference"] = head.generated - head.simulated
    head.to_csv(dest / "headwater_budget.csv")
    rows[rows.year.isin(TRAIN)][["station", "year", "value", "source_check"]].to_csv(
        dest / "training_inputs.csv", index=False
    )
    frame = pd.read_csv(v3 / "legacy_window_m3.csv")
    index = pd.MultiIndex.from_frame(frame[["year", "station"]])
    frame["v4"] = pred.loc[YEARS].stack().reindex(index).to_numpy() * 1e8
    # Fixed local historical mean with the same external water accounts.
    mean = (differences(obs.loc[TRAIN]) + cost.loc[TRAIN]).mean()
    baseline = (mean - cost.loc[YEARS]).cumsum(axis=1, skipna=False)
    frame["historical_mean"] = baseline.stack().reindex(index).to_numpy() * 1e8
    if (frame.v4 < 0).any() or not np.allclose(
        frame.observed, obs.loc[YEARS].stack().reindex(index).to_numpy() * 1e8
    ):
        raise ValueError("Invalid prediction or inconsistent observed volume")
    frame["v4_error_pct"] = 100 * (frame.v4 / frame.observed - 1)
    frame.drop(columns="squared_error_share_pct").to_csv(dest / "comparison_m3.csv", index=False)
    scores = relative_scores(frame, ["reference", "slope", "managed", "historical_mean", "v4"])
    scores.to_csv(dest / "relative_rmse_pct.csv")
    print(ranking.to_string(index=False))
    print(scores.to_string())
