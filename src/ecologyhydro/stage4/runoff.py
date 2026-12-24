"""Evaluate annual flow at outlets and across independent accounting reaches."""

from itertools import pairwise

import numpy as np
import pandas as pd

from ecologyhydro.stage3.irrigation import drainage_regions
from ecologyhydro.swat.runner import sha256, write_json

from .evaluation import observations, scores, training
from .regional import GAUGES, regional_training, zones
from .simulation import BASE, CFG, check_run, read_json
from .water_use import OUTLETS, REGIONS, managed_ledger

KEY = ["station", "year"]


def verify_inputs(dest, slope, external):
    """Allow only the intended differences between the archived SWAT inputs."""
    name = "hyd-sed-lte.cha"
    allowed = {name, "hru-data.hru", "landuse.lum", "lum.dtl", "management.sch"}

    def manifest(folder):
        return {r["name"]: r["sha256"] for r in read_json(folder / "inputs.json")}

    before = manifest(BASE)
    original = pd.read_csv(BASE / "TxtInOut" / name, sep=r"\s+", skiprows=1)
    for label, project in [("slope", slope), ("unallocated", external)]:
        folder = dest / label
        files = manifest(folder)
        changed = {k for k in files if files[k] != before.get(k)}
        if set(files) != set(before) or changed != ({name} if label == "slope" else allowed):
            raise ValueError(f"Unexpected input changes for {label}: {changed}")
        for key in changed:
            if any(sha256(p / "TxtInOut" / key) != files[key] for p in (folder, project)):
                raise ValueError(f"Modified archived input {key}")
        geo = pd.read_csv(folder / "TxtInOut" / name, sep=r"\s+", skiprows=1)
        ch = pd.read_csv(project / "channels.csv").sort_values("swat_channel_id")
        expected = (ch.drop_m / ch.length_m).clip(lower=1e-5)
        if not np.allclose(geo.slp, expected, rtol=1e-8, atol=1e-12):
            raise ValueError("Inconsistent aggregated slope")
        if label == "slope":
            original["slp"] = geo.slp
        else:
            groups = zones(pd.read_csv(project / "station_outputs.csv"), ch, GAUGES)
            original.loc[original.name.isin([f"c{i}" for i in groups]), "k"] = 0.0
        if not geo.equals(original):
            raise ValueError(f"Invalid geometry in {label}")
        before = files


def gauge_volumes(folder):
    return check_run(folder).set_index(["station", "yr"]).volume_m3.rename_axis(KEY)


def capacity(project):
    """Potential volume in m³ per day per mm/h, using SWAT+ bankfull geometry."""
    reaches = pd.read_csv(project / "channels.csv")
    groups = zones(pd.read_csv(project / "station_outputs.csv"), reaches, GAUGES)
    selected = reaches[reaches.swat_channel_id.isin(groups)].copy()
    if not selected.applied_k_mm_h.eq(0).all():
        raise ValueError("Need a zero main-stem loss run to estimate potential losses")
    volume = 24 * selected.length_m / 1000 * selected.applied_width_m
    return volume.groupby(selected.swat_channel_id.map(groups)).sum()


def reach_training(frame, ledger, potential):
    """Estimate the loss supported by local increments, excluding upstream errors.

    A positive residual is necessary for a new sink. Never add water to fit a deficit.
    The potential approximation omits daily caps and storage feedback. A positive
    result would still need verification by the engine before adoption.
    """
    start, end = CFG["calibration"]
    if not frame.year.between(start, end).all():
        raise ValueError("Non-training observations in reach fit")
    observed = frame.pivot(index="year", columns="station", values="observed")
    ledger = ledger[ledger.year.between(start, end)]
    raw = ledger.pivot(index="year", columns="station", values="raw_m3")
    local = ledger.pivot(index="year", columns="station", values="local_adjustment_m3")
    pairs, fits = [], []
    for i, (up, down) in enumerate(pairwise(GAUGES)):
        regions = OUTLETS[OUTLETS.index(up) + 1 : OUTLETS.index(down) + 1]
        delta = raw[down] - raw[up] + local[regions].sum(axis=1, skipna=False)
        sample = pd.DataFrame(dict(model_m3=delta, observed_m3=observed[down] - observed[up]))
        sample["upstream"], sample["downstream"] = up, down
        sample["residual_m3"] = sample.model_m3 - sample.observed_m3
        pairs.append(sample)
        valid = sample.residual_m3.dropna()
        days = np.where(pd.to_datetime(valid.index.astype(str)).is_leap_year, 366, 365)
        x = days * potential[i]
        if not np.isfinite(x).all() or (x <= 0).any():
            raise ValueError("Invalid reach geometry")
        if len(valid) < 3:
            estimate, flag = np.nan, "insufficient_pairs"
        else:
            estimate = max(0.0, float(np.sum(valid * x) / np.sum(x * x)))
            flag = "no_positive_loss_supported" if estimate == 0 else "requires_swat_check"
        fits.append(
            dict(
                upstream=up,
                downstream=down,
                n=len(valid),
                years=",".join(map(str, valid.index)),
                potential_k_mm_h=estimate,
                status=flag,
            )
        )
    return pd.concat(pairs).reset_index(), pd.DataFrame(fits)


def comparison(rows, datasets):
    target = rows.set_index(KEY)[["observed", "source_check"]].copy()
    for name, values in datasets.items():
        target[name] = values
    if not np.isfinite(target[["observed", "reference", "slope"]]).all().all():
        raise ValueError("Missing reference or slope comparison")
    return target.reset_index()


def reach_budget(project, folder, ledger, intervals):
    """Resolve local channel terms for the five consecutive reporting intervals."""
    channels = pd.read_csv(project / "channels.csv").set_index("link")
    sites = pd.read_csv(project / "station_outputs.csv").set_index("station")
    regions = drainage_regions(sites, channels)
    water = pd.read_csv(folder / "channel_water_audit.csv")
    water["region"] = water.gis_id.map(regions)
    # Each interval includes the lateral subcatchments, not just the main stem.
    flux = (
        water.groupby(["region", "yr"])[
            ["seep", "evap", "precip", "storage_change_m3", "unaccounted_m3"]
        ]
        .sum(min_count=1)
        .rename_axis(["region", "year"])
        .reset_index()
    )
    steps = ledger.merge(flux, on=["region", "year"], validate="one_to_one")
    steps["upstream"] = steps.region.map(dict(zip(REGIONS[1:], OUTLETS[:-1], strict=True)))
    steps["raw_increment_m3"] = steps.raw_m3 - steps.groupby("year").raw_m3.shift()
    table = intervals.merge(
        steps,
        left_on=["upstream", "downstream", "year"],
        right_on=["upstream", "station", "year"],
        validate="one_to_one",
    )
    if not np.allclose(table.raw_increment_m3 + table.local_adjustment_m3, table.managed):
        raise ValueError("Regional balance and paired station increments disagree")
    if not table.model_storage_change_m3.eq(0).all():
        raise ValueError("Additional modeled reservoir inside the reporting reach")
    table["implied_lateral_m3"] = (
        table.raw_increment_m3
        + table.seep
        + table.evap
        - table.precip
        + table.storage_change_m3
        + table.unaccounted_m3
    )
    return table[
        [
            "upstream",
            "downstream",
            "year",
            "observed",
            "managed",
            "managed_error",
            "implied_lateral_m3",
            "precip",
            "evap",
            "seep",
            "storage_change_m3",
            "unaccounted_m3",
            "raw_increment_m3",
            "consumption_total_m3",
            "regional_storage_change_m3",
        ]
    ]


def evaluation_tables(frame):
    """Never compare means on different station-year subsets."""
    results, intervals = [], []
    for scope, data, models in [
        ("all", frame, ["reference", "slope"]),
        ("common", frame.dropna(subset=["managed"]), ["reference", "slope", "managed"]),
    ]:
        for name in models:
            for station, group in data.groupby("station"):
                record = scores(group.observed, group[name])
                results.append(dict(scope=scope, station=station, model=name, **record))
            diff = data[name] - data.observed
            results.append(
                dict(
                    scope=scope,
                    station="全部",
                    model=name,
                    n=len(data),
                    mae=diff.abs().mean(),
                    rmse=np.sqrt(np.mean(diff**2)),
                )
            )
    matched = frame.dropna(subset=["managed"])
    sections = list(pairwise(OUTLETS[1:]))
    for upstream, downstream in dict.fromkeys([*sections, *pairwise(GAUGES)]):
        block = matched[matched.station.isin([upstream, downstream])]
        if block.station.nunique() != 2:
            raise ValueError(f"No matched gauge years for {upstream} to {downstream}")
        year = block.pivot(
            index="year", columns="station", values=["observed", "reference", "slope", "managed"]
        )
        inc = (year.xs(downstream, axis=1, level=1) - year.xs(upstream, axis=1, level=1)).dropna()
        inc["upstream"], inc["downstream"] = upstream, downstream
        for name in ["reference", "slope", "managed"]:
            inc[f"{name}_error"] = inc[name] - inc.observed
        intervals.append(inc)
    return pd.DataFrame(results), pd.concat(intervals).reset_index()


def stability(frame):
    """Use exactly the same station-years after dropping each backtest year."""
    matched = frame[frame.managed.notna()]
    rows = []
    for year in sorted(matched.year.unique()):
        keep = matched[matched.year.ne(year)]
        errors = keep[["reference", "slope", "managed"]].sub(keep.observed, axis=0)
        rows.append(dict(omitted_year=year, n=len(keep), **errors.abs().mean().to_dict()))
    return pd.DataFrame(rows)


def report(dest, project):
    ledger = managed_ledger(dest / "unallocated")
    ledger.to_csv(dest / "water_ledger.csv", index=False)
    train = pd.concat([training("runoff"), regional_training()], ignore_index=True)
    samples, fit = reach_training(train, ledger, capacity(project))
    samples.to_csv(dest / "reach_training.csv", index=False)
    fit.to_csv(dest / "loss_constraints.csv", index=False)
    frame = observations("backtest")
    data = comparison(
        frame[frame.metric.eq("runoff")],
        {
            "reference": gauge_volumes(BASE),
            "slope": gauge_volumes(dest / "slope"),
            "managed": ledger.set_index(KEY).managed_m3,
        },
    )
    metrics, intervals = evaluation_tables(data)
    data["managed_status"] = "outside_accounting_boundaries"
    supported = data.station.isin(OUTLETS)
    data.loc[supported, "managed_status"] = "available"
    bad = supported & data.managed.isna()
    data.loc[bad, "managed_status"] = "incomplete_or_infeasible"
    for model in ("reference", "slope", "managed"):
        data[f"{model}_error"] = data[model] - data.observed
    stability(data).to_csv(dest / "omit_year_mae_m3.csv", index=False)
    data.to_csv(dest / "runoff_m3.csv", index=False)
    metrics.to_csv(dest / "station_scores.csv", index=False)
    intervals.to_csv(dest / "increments_m3.csv", index=False)
    budget = reach_budget(project, dest / "unallocated", ledger, intervals)
    budget.to_csv(dest / "reach_budget_m3.csv", index=False)
    train[["station", "year", "observed", "source_check"]].to_csv(
        dest / "training_sources.csv", index=False
    )
    summaries = metrics[metrics.station.eq("全部")][["scope", "model", "n", "mae", "rmse"]]
    write_json(
        dest / "assessment.json",
        dict(
            status="diagnostic_only",
            surface_accounting="annual regional consumption includes exports",
            storage="replace managed changes with regional changes, natural lakes unchanged",
            groundwater="reported only; no direct debit to surface water",
            mainstem="K=0 downstream of Lanzhou is a no-loss boundary, not a calibrated estimate",
            precipitation="AgERA5 daily; no rainfall correction",
            invalid_balance_rows_after_warmup=int((ledger.infeasible & ledger.year.ge(2014)).sum()),
            missing_rows_after_warmup=int((ledger.incomplete & ledger.year.ge(2014)).sum()),
            scores_m3=summaries.to_dict(orient="records"),
            independent_validation=False,
            unscored_managed_boundary_years=int(bad.sum()),
        ),
    )
    print(summaries.to_string(index=False))
