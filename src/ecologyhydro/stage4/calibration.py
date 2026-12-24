"""Deterministic local search and ordered, immutable fit decisions."""

from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime

import numpy as np
import pandas as pd

from ecologyhydro.swat.runner import sha256, write_json

from .evaluation import predictions, rank, training
from .simulation import (
    BASE,
    CFG,
    FIELDS,
    OUT,
    ROOT,
    check_run,
    folder_for,
    read_json,
    run_trials,
)


def save_table(frame, filename):
    frame.to_csv(OUT / filename, index=False, encoding="utf-8-sig")


def lock(filename, decision):
    """Refuse changed decisions in an existing experiment, including on resume."""
    path = OUT / filename
    if path.exists():
        old = read_json(path)
        old.pop("frozen_utc")
        if decision != old:
            raise ValueError(f"{filename} changed. Use a different stage4.output.")
    else:
        write_json(path, dict(frozen_utc=datetime.now(UTC).isoformat(), **decision))


def prepare():
    OUT.mkdir(parents=True, exist_ok=True)
    check_run(BASE)
    lock(
        "design.json",
        dict(
            config=CFG,
            executable=read_json(BASE / "run.json")["executable_sha256"],
            inputs_sha256=sha256(BASE / "inputs.json"),
            observation_sha256=sha256(ROOT / CFG["observations"]),
            template={k: v[1] for k, v in FIELDS.items()},
            selection="lowest training RMSE; runoff before sediment; no random sampling",
            refinement="two largest distinct single-factor RMS changes, local projection and pair",
            budget="4 screens + up to 3 refinements + 1 warmup + 4 sediment trials",
            backtest_independent=False,
        ),
    )


def refine(rows, screen, ordering, values):
    """Project the training residual onto each response, then verify with SWAT.

    Use at most one perturbation step from the template. For a field sampled
    in both directions use its central secant. Keep within project bounds.
    """
    chosen = {}
    residual = rows.observed.to_numpy() - values["reference"]
    ordered = ordering.sort_values("rms_change_pct", ascending=False)
    for item in ordered.itertuples():
        if item.run == "reference" or not item.rms_change_pct:
            continue
        (key,) = screen[item.run]
        if key in chosen:
            continue
        _, center, lower, upper = FIELDS[key]
        samples = [(p[key], values[name]) for name, p in screen.items() if key in p]
        samples.append((center, values["reference"]))
        x0, y0 = min(samples, key=lambda p: p[0])
        x1, y1 = max(samples, key=lambda p: p[0])
        slope = (y1 - y0) / (x1 - x0)
        if not slope.any():
            continue
        span = max(center - x0, x1 - center)
        step = np.sum(residual * slope) / np.sum(slope**2)
        target = round(
            float(np.clip(center + step, max(lower, center - span), min(upper, center + span))), 5
        )
        if target in {x for x, _ in samples}:
            target = (center + screen[item.run][key]) / 2
        chosen[key] = target
        if len(chosen) == 2:
            break
    refined = {f"refine_{key}": {key: val} for key, val in chosen.items()}
    if len(chosen) > 1:
        refined["combined"] = chosen
    return refined


def freeze(filename, designs, ranking):
    selected = ranking.iloc[0].run
    ensemble = ranking.head(3).run.tolist()
    entries = {}
    for name in ensemble:
        folder = folder_for(name)
        entries[name] = dict(
            changes=designs[name],
            parameters={k: designs[name].get(k, v[1]) for k, v in FIELDS.items()},
            inputs_sha256=sha256(folder / "inputs.json"),
            output_sha256=sha256(folder / "station_annual.csv"),
        )
    lock(
        filename,
        dict(
            selected=selected,
            members=entries,
            design_sha256=sha256(OUT / "design.json"),
            training_rmse=float(ranking.iloc[0].rmse),
        ),
    )
    return selected


def calibrate_water(run, audit, *, screen_only=False):
    rows = training("runoff")
    screen = {"reference": {}, **CFG["screen"]}
    if len(screen) != len(CFG["screen"]) + 1 or any(
        len(p) != 1 or not set(p) <= {"k", "esco", "cn3_swf"} for p in CFG["screen"].values()
    ):
        raise ValueError("Screen one hydraulic or soil parameter at a time")
    run_trials(CFG["screen"], run, audit)
    ordering, values = rank(rows, screen)
    save_table(ordering, "sensitivity.csv")
    if screen_only:
        return
    refined = refine(rows, screen, ordering, values)
    print(f"Refinement {refined}", flush=True)
    if len(refined) < CFG["workers"]:
        with ThreadPoolExecutor(max_workers=1) as pool:
            diagnostic = pool.submit(warmup, run, audit)
            run_trials(refined, run, audit)
            diagnostic.result()
    else:
        run_trials(refined, run, audit)
        warmup(run, audit)
    designs = {**screen, **refined}
    ranking, _ = rank(rows, designs)
    save_table(ranking, "runoff_search.csv")
    selected = freeze("frozen_runoff.json", designs, ranking)
    print(f"Frozen runoff {selected}", flush=True)


def warmup(run, audit):
    """Compare one and three warmup years on the same reference inputs."""
    _, end = CFG["calibration"]
    start = CFG["calibration"][0] - 1
    run_trials({"short_warmup": {}}, run, audit, start=start, end=end)
    rows = training("runoff")
    rows["three_years"] = predictions(rows, "reference")
    rows["one_year"] = predictions(rows, "short_warmup", start, end)
    rows["difference_m3"] = rows.one_year - rows.three_years
    for label, folder in [("long", BASE), ("short", folder_for("short_warmup"))]:
        aqu = pd.read_csv(folder / "TxtInOut/basin_aqu_yr.txt", sep=r"\s+", skiprows=[0, 2])
        water = pd.read_csv(folder / "annual_audit.csv")
        rows[f"{label}_aquifer_mm"] = rows.year.map(aqu.set_index("yr").stor)
        rows[f"{label}_soil_change_mm"] = rows.year.map(water.set_index("yr").sw_change)
    save_table(rows, "warmup.csv")


def frozen(metric):
    decision = read_json(OUT / f"frozen_{metric}.json")
    if decision["design_sha256"] != sha256(OUT / "design.json"):
        raise ValueError("Experiment configuration changed")
    for name, entry in decision["members"].items():
        folder = folder_for(name)
        if entry["inputs_sha256"] != sha256(folder / "inputs.json") or entry[
            "output_sha256"
        ] != sha256(folder / "station_annual.csv"):
            raise ValueError(f"Frozen inputs or output changed for {name}")
    return decision


def calibrate_sediment(run, audit):
    """Only try sediment changes after freezing a useful training flow simulation."""
    water = frozen("runoff")
    name = water["selected"]
    flow_obs = training("runoff")
    if water["training_rmse"] >= flow_obs.observed.std(ddof=0):
        raise ValueError("Runoff fails the training mean benchmark. Sediment fit blocked.")
    rows = training("sediment")
    params = water["members"][name]["changes"]
    # The historical eq_slp=0.001 is retained only as a comparison. In 62.0.1
    # this is a velocity multiplier, not slope. Use the documented scale ~1.
    anchor = {**params, "eq_slp": 1.0}
    trials = {
        "bank_anchor": anchor,
        "bank_lower": {**anchor, "eq_slp": 0.75},
        "hillslope": {**anchor, "usle_k_scale": 0.8},
        "settling": {**anchor, "d50": 5.0},
    }
    lock("sediment_design.json", dict(flow=name, trials=trials))
    run_trials(trials, run, audit)
    ranking, _ = rank(rows, {name: params, **trials})
    flow = check_run(folder_for(name)).set_index(["id", "yr"]).volume_m3.sort_index()
    # Reject sediment candidates which alter routed water, including at other sites.
    differences = {name: 0.0}
    for trial in trials:
        q = check_run(folder_for(trial)).set_index(["id", "yr"]).volume_m3.sort_index()
        if not q.index.equals(flow.index):
            raise ValueError(f"Missing frozen runoff rows in {trial}")
        differences[trial] = float((q - flow).abs().max())
    ranking["max_flow_change_m3"] = ranking.run.map(differences)
    ranking["candidate"] = ranking.run.ne(name) & ranking.max_flow_change_m3.eq(0)
    ranking["decision"] = np.select(
        [ranking.run.eq(name), ranking.max_flow_change_m3.gt(0)],
        ["historical_template_only", "rejected_flow_changed"],
        default="eligible",
    )
    save_table(ranking, "sediment_search.csv")
    if not ranking.candidate.any():
        raise ValueError("All sediment trials affected frozen runoff. No sediment fit.")
    selected = freeze("frozen_sediment.json", trials, ranking[ranking.candidate])
    print(f"Frozen sediment trial {selected}", flush=True)
