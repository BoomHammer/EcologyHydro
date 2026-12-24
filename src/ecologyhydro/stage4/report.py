"""Report every supported gauge, including failures and temporal transfer limits."""

import numpy as np
import pandas as pd

from ecologyhydro.swat.runner import sha256, write_json

from .calibration import frozen, lock, save_table
from .evaluation import KEY, observations, predictions, scores
from .simulation import CFG, OUT, ROOT, check_run, folder_for, read_json


def compare(rows, metric):
    decision = frozen(metric)
    name = decision["selected"]
    part = rows[rows.metric.eq(metric)].copy()
    ensemble = pd.DataFrame({k: predictions(part, k) for k in decision["members"]})
    part["run"] = name
    part["simulated"] = ensemble[name].to_numpy()
    part["member_min"] = ensemble.min(axis=1).to_numpy()
    part["member_max"] = ensemble.max(axis=1).to_numpy()
    part["error"] = part.simulated - part.observed
    part["error_pct"] = 100 * part.error / part.observed.replace(0, np.nan)
    part["reference"] = predictions(part, "reference")
    if metric == "sediment":
        part["before_sediment_fit"] = predictions(part, frozen("runoff")["selected"])
    fit = part[part.period.eq("calibration")]
    part["training_mean"] = part.station.map(fit.groupby("station")["observed"].mean())
    part["scope"] = np.where(part.station.eq(CFG["station"]), "pilot", "spatial_transfer")
    return part


def evaluate(annual):
    """Mean prediction is only available with same-station training observations."""
    records = []
    for keys, group in annual.groupby(["station", "period", "metric", "scope", "unit"]):
        station, period, metric, scope, unit = keys
        result = dict(station=station, period=period, metric=metric, scope=scope, unit=unit)
        result.update(scores(group.observed, group.simulated))
        for col in ["reference", "training_mean"]:
            if group[col].notna().all():
                result.update(
                    {
                        f"{col}_{key}": value
                        for key, value in scores(group.observed, group[col]).items()
                        if key != "n"
                    }
                )
        result["better_than_reference"] = result["rmse"] < result["reference_rmse"]
        result["mean_comparison"] = (
            "unavailable"
            if "training_mean_rmse" not in result
            else "better"
            if result["rmse"] < result["training_mean_rmse"]
            else "no_gain"
        )
        result["member_range_hits"] = int(
            group.observed.between(group.member_min, group.member_max).sum()
        )
        records.append(result)
    return pd.DataFrame(records)


def diagnostic_tables():
    """Audit all simulations and retain basin and reservoir diagnostics for the final trial."""
    status = []
    water = []
    for name in ["reference", *sorted(d.name for d in (OUT / "runs").iterdir() if d.is_dir())]:
        folder = folder_for(name)
        meta = read_json(folder / "run.json")
        spec = (
            read_json(folder / "trial.json")
            if name != "reference"
            else {
                "start": 2011,
                "end": 2024,
                "parameters": {},
            }
        )
        sites = check_run(folder, spec["start"], spec["end"])
        annual = pd.read_csv(folder / "annual_audit.csv")
        channels = pd.read_csv(folder / "channel_water_audit.csv")
        annual["run"] = name
        annual["channel_seep_m3"] = annual.yr.map(channels.groupby("yr").seep.sum())
        annual["channel_evap_m3"] = annual.yr.map(channels.groupby("yr").evap.sum())
        annual["channel_abs_unaccounted_m3"] = annual.yr.map(
            channels.unaccounted_m3.abs().groupby(channels.yr).sum(min_count=1)
        )
        aqu = pd.read_csv(folder / "TxtInOut/basin_aqu_yr.txt", sep=r"\s+", skiprows=[0, 2])
        for col in ["stor", "flo", "rchrg", "revap"]:
            annual[f"aquifer_{col}_mm"] = annual.yr.map(aqu.set_index("yr")[col])
        water.append(annual)
        status.append(
            dict(
                run=name,
                **spec["parameters"],
                start=spec["start"],
                end=spec["end"],
                station_years=len(sites),
                max_land_residual_mm=annual.land_residual_mm.abs().max(),
                lake_years=len(pd.read_csv(folder / "lake_audit.csv")),
                elapsed_seconds=meta["elapsed_seconds"],
                peak_rss_bytes=meta["peak_rss_bytes"],
                input_manifest_sha256=sha256(folder / "inputs.json"),
                output_sha256=sha256(folder / "station_annual.csv"),
            )
        )
    save_table(pd.DataFrame(status), "run_log.csv")
    save_table(pd.concat(water), "water_balance.csv")
    folder = folder_for(frozen("sediment")["selected"])
    res = pd.read_csv(folder / "TxtInOut/reservoir_yr.txt", sep=r"\s+", skiprows=[0, 2])
    res = res[["yr", "gis_id", "sed_in", "sed_out", "sed_stor"]].copy()
    res["storage_change_t"] = res.groupby("gis_id").sed_stor.diff()
    res["net_retained_t"] = res.sed_in - res.sed_out - res.storage_change_t
    save_table(res, "reservoir_sediment.csv")


def omission_scores(pilot):
    """One-year omissions quantify score stability without re-fitting any parameter."""
    records = []
    for (period, metric), group in pilot.groupby(["period", "metric"]):
        if len(group) < 3:
            continue
        for year in group.year:
            subset = group[group.year.ne(year)]
            records.append(
                dict(
                    period=period,
                    metric=metric,
                    omitted_year=year,
                    **scores(subset.observed, subset.simulated),
                )
            )
    return pd.DataFrame(records)


def assessment(results):
    """Record comparison failures and source fingerprints with the diagnostic results."""
    findings = {}
    for metric, group in results[results.period.eq("backtest")].groupby("metric"):
        pilot = group[group.scope.eq("pilot")]
        findings[metric] = dict(
            pilot_mean_comparison=pilot.mean_comparison.iloc[0] if len(pilot) else "unavailable",
            stations_without_reference_gain=group.loc[
                ~group.better_than_reference, "station"
            ].tolist(),
            nonpositive_nse=group.loc[group.nse.le(0), "station"].tolist(),
            undefined_nse=group.loc[group.nse.isna(), "station"].tolist(),
        )
    files = [
        *sorted((ROOT / "src/ecologyhydro/stage4").glob("*.py")),
        ROOT / "scripts/run_stage4.py",
        ROOT / "scripts/run_stage3_tangnaihai.py",
        ROOT / "scripts/audit_stage3_basin.py",
        ROOT / "scripts/prepare_stage3_observations.py",
        ROOT / "src/ecologyhydro/stage3/diagnostics.py",
        ROOT / "src/ecologyhydro/swat/runner.py",
    ]
    write_json(
        OUT / "assessment.json",
        dict(
            scope="annual_pilot_and_spatial_transfer",
            independent_validation=False,
            basin_accepted=False,
            station=CFG["station"],
            backtest=findings,
            source_sha256={p.relative_to(ROOT).as_posix(): sha256(p) for p in files},
        ),
    )


def report():
    decisions = {key: frozen(key) for key in ["runoff", "sediment"]}
    lock("evaluation_lock.json", {key: sha256(OUT / f"frozen_{key}.json") for key in decisions})
    fit = observations("calibration")
    backtest = observations("backtest")
    rows = pd.concat([fit, backtest], ignore_index=True)
    annual = pd.concat([compare(rows, key) for key in decisions], ignore_index=True)
    if annual.duplicated(KEY).any() or len(annual) != len(rows):
        raise ValueError("Incomplete evaluation")
    flow = annual[annual.metric.eq("runoff")].copy()
    flow["water_year"] = np.select(
        [flow.observed.lt(flow.training_mean), flow.observed.ge(flow.training_mean)],
        ["below_training_mean", "at_or_above_training_mean"],
        default="unclassified",
    )
    annual = annual.merge(
        flow[["station", "year", "water_year"]],
        on=["station", "year"],
        how="left",
        validate="many_to_one",
    )
    annual["water_year"] = annual.water_year.fillna("unclassified")
    results = evaluate(annual)
    save_table(annual, "annual_errors.csv")
    save_table(results, "station_scores.csv")
    pilot = annual[annual.scope.eq("pilot")]
    save_table(omission_scores(pilot), "score_stability.csv")
    strata = pilot.groupby(["metric", "period", "water_year"]).error.agg(
        n="size", bias="mean", mae=lambda x: x.abs().mean()
    )
    save_table(strata.reset_index(), "water_years.csv")
    diagnostic_tables()
    assessment(results)
    print(results[results.scope.eq("pilot")].to_string(index=False))
    return annual, results
