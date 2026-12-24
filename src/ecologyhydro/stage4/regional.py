"""Exploratory downstream search and isolated Liujiaxia sediment experiments."""

from functools import cache

import numpy as np
import pandas as pd

from ecologyhydro.swat.runner import sha256, write_json

from .calibration import frozen
from .evaluation import scores, training
from .simulation import (
    CFG,
    CONFIG,
    OUT,
    PROJECT,
    ROOT,
    check_run,
    folder_for,
    patch_inputs,
    read_json,
    run_trials,
)

OPTIONS = CONFIG["stage4_regional"]
DEST = ROOT / OPTIONS["output"]
GAUGES = OPTIONS["anchors"]
RECON = ROOT / "project/data_review/hydrology/annual_reconciliation.csv"


def lock(name, payload):
    path = DEST / name
    if path.exists():
        if read_json(path) != payload:
            raise ValueError(f"{name} changed. Set a new stage4_regional.output.")
    else:
        write_json(path, payload)


def zones(sites, channels, gauges):
    """Assign each main-stem reach once, stopping at each actual gauge outlet."""
    sites = sites.set_index("station")
    links = channels.set_index("link")
    anchor = [int(sites.at[name, "candidate_taudem_link"]) for name in gauges]
    if len(set(anchor)) != len(anchor):
        raise ValueError("Shared regional outlet")
    current = anchor[0]
    seen = {current}
    mapping = {}
    for i, target in enumerate(anchor[1:]):
        while current != target:
            current = int(links.at[current, "downstream"])
            if current < 0 or current in seen:
                raise ValueError("Disconnected or cyclic regional route")
            seen.add(current)
            unit = int(links.at[current, "swat_channel_id"])
            mapping[unit] = i
        if unit != sites.at[gauges[i + 1], "swat_channel_id"]:
            raise ValueError("Gauge and channel IDs disagree")
    return mapping


@cache
def mapping():
    return zones(
        pd.read_csv(PROJECT / "station_outputs.csv"), pd.read_csv(PROJECT / "channels.csv"), GAUGES
    )


def replace_k(content, rates, groups):
    if len(rates) != 3 or not all(0.25 <= rate <= 2 for rate in rates):
        raise ValueError("Three bounded conductivities required")
    lines = content.decode("ascii").splitlines()
    pos = lines[1].split().index("k")
    for unit, group in groups.items():
        row = lines[unit + 1].split()
        if row[0] != f"c{unit}":
            raise ValueError(f"Channel mismatch at {unit}")
        row[pos] = str(rates[group])
        lines[unit + 1] = " ".join(row)
    return ("\r\n".join(lines) + "\r\n").encode("ascii")


@cache
def parent():
    decision = frozen("sediment")
    name = decision["selected"]
    params = decision["members"][name]["changes"]
    water = frozen("runoff")
    if not water["members"][water["selected"]]["changes"].items() <= params.items():
        raise ValueError("Sediment parent differs from frozen water run")
    return name, params


def patch(folder, design):
    changes = patch_inputs(folder, parent()[1])
    changes["hyd-sed-lte.cha"] = replace_k(changes["hyd-sed-lte.cha"], design["rates"], mapping())
    if "lake" in design:
        changes.update(lake_inputs(folder, design["lake"]))
    return changes


def prepare():
    if DEST.resolve() == OUT.resolve() or len(GAUGES) != 4 or GAUGES[0] != CFG["station"]:
        raise ValueError("Use a separate experiment starting at the calibrated station")
    DEST.mkdir(parents=True, exist_ok=True)
    lock(
        "plan.json",
        dict(
            options=OPTIONS,
            parent=parent()[0],
            parent_changes=parent()[1],
            parent_freeze=sha256(OUT / "frozen_sediment.json"),
            screened=sha256(ROOT / CFG["observations"]),
            reconciliation=sha256(RECON),
            mapping={str(k): v for k, v in mapping().items()},
            years=CFG["calibration"],
            backtest=CFG["backtest"],
            independent=False,
            objective="Mean of three station RMSEs normalized by their respective training means",
            scope="Exploratory only. Local annual series with complete 08h crosschecks.",
            budget="Four regional profiles, three isolated sediment perturbations",
        ),
    )


def simulate(designs, run, audit):
    run_trials(designs, run, audit, output=DEST, patcher=patch)


def screen(run, audit):
    prepare()
    designs = {name: dict(rates=rates) for name, rates in OPTIONS["profiles"].items()}
    simulate(designs, run, audit)


def lake_inputs(folder, lake):
    """Assign a distinct sediment record to lake116 only. Never edit the template."""
    if not 1 <= lake["sed_amt"] <= 5000 or not 1 <= lake["d50"] <= 20:
        raise ValueError("Reservoir trial out of bounds")
    reservoirs = (folder / "reservoir.res").read_text().splitlines()
    sediment = (folder / "sediment.res").read_text().splitlines()
    column = reservoirs[1].split().index("sediment")
    (i,) = [i for i, line in enumerate(reservoirs[2:], 2) if line.split()[1] == "lake116"]
    row = reservoirs[i].split()
    if row[0] != "4" or row[3] != "hy116" or row[column] != "lakesed":
        raise ValueError("Liujiaxia mapping changed")
    row[column] = "ljxsed"
    reservoirs[i] = " ".join(row)
    if len(sediment) != 3 or sediment[2].split()[0] != "lakesed":
        raise ValueError("Unexpected reservoir sediment template")
    record = sediment[2].split()
    record[0] = "ljxsed"
    for field in ["d50", "sed_amt"]:
        record[sediment[1].split().index(field)] = str(lake[field])
    sediment.append(" ".join(record))
    return {
        key: ("\r\n".join(lines) + "\r\n").encode("ascii")
        for key, lines in [("reservoir.res", reservoirs), ("sediment.res", sediment)]
    }


def regional_training():
    """Use the original local ANNUAL volumes only in a labelled exploratory comparison."""
    key = ["station", "year"]
    obs = pd.read_csv(ROOT / CFG["observations"])
    daily = pd.read_csv(RECON)
    start, end = CFG["calibration"]
    potential = obs[
        obs.station.isin(GAUGES[1:])
        & obs.year.between(start, end)
        & obs.metric.eq("runoff")
        & obs.routing_check.eq(True)
        & obs.station_relocation_year.eq(False)
        & obs.period.eq("calibration")
        & obs.source_check.ne("conflict")
    ].copy()
    cross = daily[daily.metric.eq("runoff") & daily.complete_year.eq(True)]
    frame = potential.merge(
        cross[key + ["reference_value", "absolute_error_pct"]], on=key, validate="one_to_one"
    )
    if not np.allclose(frame.reviewed_value, frame.reference_value) or not (
        np.isfinite(frame.absolute_error_pct).all() and frame.absolute_error_pct.le(5).all()
    ):
        raise ValueError("Recheck annual transcription against the 08h diagnostic")
    common = frame.groupby("year").station.nunique()
    frame = frame[frame.year.isin(common[common.eq(3)].index)].copy()
    if len(frame) < 9 or not frame.value_m3_or_t.gt(0).all():
        raise ValueError("Insufficient paired diagnostic years")
    frame["observed"] = frame.value_m3_or_t
    frame["use"] = "exploratory_only_annual_csv"
    return frame[key + ["observed", "source_check", "absolute_error_pct", "use"]]


def save(frame, name):
    frame.to_csv(DEST / name, index=False, encoding="utf-8-sig")


def location(name):
    if name == "pilot":
        return folder_for(parent()[0])
    if name == "reference":
        return folder_for("reference")
    if name not in OPTIONS["profiles"] and name not in OPTIONS["liujiaxia"]:
        raise ValueError("Unknown regional trial")
    return DEST / "runs" / name


def series(frame, name, metric):
    sites = check_run(location(name)).rename(columns={"yr": "year"})
    value = "volume_m3" if metric == "runoff" else "sediment_t"
    merged = frame.merge(
        sites[["station", "year", value]], how="left", on=["station", "year"], validate="one_to_one"
    )
    if merged[value].isna().any():
        raise ValueError(f"Missing observations or model records in {name}")
    return merged[value].to_numpy()


def select_profile():
    rows = regional_training()
    table = []
    baseline = check_run(location("pilot"))
    upstream = baseline[baseline.station.eq(GAUGES[0])].sort_values("yr")
    for name in ["pilot", *OPTIONS["profiles"]]:
        sites = check_run(location(name))
        outlet = sites[sites.station.eq(GAUGES[0])].sort_values("yr")
        if not np.array_equal(upstream.volume_m3.to_numpy(), outlet.volume_m3.to_numpy()):
            raise ValueError("Regional trial altered Lanzhou flow")
        rows[name] = series(rows, name, "runoff")
        errors = {}
        for station, group in rows.groupby("station"):
            errors[station] = scores(group.observed, group[name])["rmse"] / group.observed.mean()
        table.append({"name": name, "objective": float(np.mean(list(errors.values()))), **errors})
    ranking = pd.DataFrame(table).sort_values(["objective", "name"])
    winner = ranking.iloc[0]["name"]
    rates = OPTIONS["profiles"].get(winner, [parent()[1]["k"]] * 3)
    lock(
        "regional_fit.json",
        dict(
            selected=winner,
            rates=rates,
            training_years=sorted(rows.year.unique().tolist()),
            provisional=True,
            output=sha256(location(winner) / "station_annual.csv"),
        ),
    )
    save(ranking, "profile_search.csv")
    save(rows, "exploratory_training.csv")
    print(f"Provisional profile {winner} {rates}", flush=True)
    return winner, rates


def finish(run, audit):
    winner, rates = select_profile()
    experiments = {
        name: dict(rates=rates, lake=lake) for name, lake in OPTIONS["liujiaxia"].items()
    }
    simulate(experiments, run, audit)
    sediment = select_sediment(winner)
    report(winner, sediment)


def reservoir_table(name):
    data = pd.read_csv(location(name) / "TxtInOut/reservoir_yr.txt", sep=r"\s+", skiprows=[0, 2])
    data = data.sort_values(["gis_id", "yr"])[
        ["gis_id", "yr", "sed_in", "sed_out", "sed_stor", "flo_in", "flo_out", "flo_stor"]
    ].copy()
    if not np.isfinite(data).all().all() or (data < 0).any().any():
        raise ValueError(f"Invalid lake output {name}")
    data["run"] = name
    data["delta_store_t"] = data.groupby("gis_id").sed_stor.diff()
    data["apparent_retention_t"] = data.sed_in - data.sed_out - data.delta_store_t
    data["out_in_pct"] = 100 * data.sed_out / data.sed_in.replace(0, np.nan)
    return data.reset_index(drop=True)


def select_sediment(winner):
    rows = training("sediment").copy()
    table = []
    reservoirs = []
    original = check_run(location(winner)).set_index(["id", "yr"]).volume_m3.sort_index()
    control = reservoir_table(winner)
    for name in [winner, *OPTIONS["liujiaxia"]]:
        data = reservoir_table(name)
        reservoirs.append(data)
        untouched = data.gis_id.ne(116)
        shared = ["gis_id", "yr", "flo_in", "flo_out", "flo_stor", "sed_in"]
        if not data[shared].equals(control[shared]) or not data.loc[
            untouched, ["sed_out", "sed_stor"]
        ].equals(control.loc[untouched, ["sed_out", "sed_stor"]]):
            raise ValueError(f"Effect outside reservoir experiment in {name}")
        q = check_run(location(name)).set_index(["id", "yr"]).volume_m3.sort_index()
        if not q.index.equals(original.index):
            raise ValueError("Gauge mismatch")
        change = float((q - original).abs().max())
        rows[name] = series(rows, name, "sediment")
        table.append(
            dict(
                name=name,
                flow_change_m3=change,
                eligible=change == 0,
                **scores(rows.observed, rows[name]),
            )
        )
    ranking = pd.DataFrame(table).sort_values(["rmse", "name"])
    chosen = ranking[ranking.eligible].iloc[0]["name"]
    lock(
        "reservoir_fit.json",
        dict(
            selected=chosen,
            water=winner,
            parameters=OPTIONS["liujiaxia"].get(chosen, {"d50": 10, "sed_amt": 1}),
            output=sha256(location(chosen) / "station_annual.csv"),
            independent=False,
            training_beats_mean=bool(ranking[ranking.eligible].iloc[0].nse > 0),
        ),
    )
    save(ranking, "reservoir_search.csv")
    save(rows, "sediment_training.csv")
    save(pd.concat(reservoirs), "reservoir_check.csv")
    print(f"Frozen reservoir experiment {chosen}", flush=True)
    return chosen


def report(winner, sediment):
    from .regional_report import write_report

    write_report(winner, sediment)
