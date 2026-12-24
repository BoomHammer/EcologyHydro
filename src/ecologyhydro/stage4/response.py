"""A fixed, synthetic land-cover contrast with identical weather and management."""

import numpy as np
import pandas as pd

from .benchmark import STATIONS
from .ensemble import apply_members
from .joint_flow import calibration_data, head_storage, routed_flow
from .regional_flow import source_budget
from .simulation import read_json


def meadow_contrast(project):
    sites = pd.read_csv(project / "station_outputs.csv").set_index("station")
    parents = pd.read_csv(project / "channels.csv").groupby("downstream").link.agg(list)
    pending = [int(sites.at["唐乃亥", "candidate_taudem_link"])]
    basin = set()
    while pending:
        k = pending.pop()
        if k in basin:
            raise ValueError("Cycle in upper network")
        basin.add(k)
        pending.extend(parents.get(k, []))
    units = pd.read_csv(project / "units.csv")
    selection = units.loc[
        units.link.isin(basin)
        & units.fine_class.eq(36)
        & units.slope_band.eq(1)
        & units.link.isin(units[units.fine_class.eq(41)].link)
    ]
    lines = (project / "TxtInOut/hru-data.hru").read_text().splitlines()
    if selection.empty:
        raise ValueError("No mixed meadow-shrub reach")
    for idx in selection.hru_id:
        fields = lines[idx + 1].split()
        if fields[0] != str(idx) or fields[5] != "lu36":
            raise ValueError("HRU and land-use mismatch")
        fields[5] = "lu41"
        lines[idx + 1] = " ".join(fields)
    return selection, {"hru-data.hru": ("\r\n".join(lines) + "\r\n").encode("ascii")}


def rounding_bound(volume):
    """Half a last place in four-significant-digit channel output, in 1e8 m³."""
    seconds = np.where(pd.to_datetime(volume.index.astype(str)).is_leap_year, 366, 365) * 86400
    flow = volume.div(seconds, axis=0) * 1e8
    if not flow.gt(0).all().all():
        raise ValueError("Expected positive annual station flows")
    return (0.5 * 10.0 ** (np.floor(np.log10(flow.round(8))) - 3)).mul(seconds, axis=0) / 1e8


def response_report(project, old, dest, members):
    folder = dest / "contrast"
    base = old / "budget"

    def manifest(path):
        return {r["name"]: r["sha256"] for r in read_json(path / "inputs.json")}

    a, b = manifest(base), manifest(folder)
    if {k for k in a.keys() | b.keys() if a.get(k) != b.get(k)} != {"hru-data.hru"}:
        raise ValueError("Unexpected differences in SWAT inputs")
    selection, changes = meadow_contrast(project)
    if (folder / "TxtInOut/hru-data.hru").read_bytes() != changes["hru-data.hru"]:
        raise ValueError("Unexpected cover scenario")
    selection.to_csv(folder / "changed_units.csv", index=False)
    raw, x = routed_flow(base)
    alt, y = routed_flow(folder)
    _, _, cost, storage = calibration_data(old)
    budget = source_budget(project, folder)
    budget.to_csv(folder / "source_budget.csv")
    new_storage = head_storage(budget.reset_index())
    baseline = apply_members(x, cost, storage, members)
    scenario = apply_members(y, cost, new_storage, members)
    delta = (y - x).cumsum(axis=1, skipna=False)
    frames = {
        "raw_delta": alt - raw,
        "raw_rounding_bound": rounding_bound(raw) + rounding_bound(alt),
        "account_delta": delta,
        "baseline": baseline,
        "v6_delta": scenario - baseline,
        "fixed_scenario": baseline + delta,
    }
    table = pd.concat(
        [
            v.loc[2020:2024].rename_axis(index="year", columns="station").stack().rename(k)
            for k, v in frames.items()
        ],
        axis=1,
    )
    if len(table) != 5 * len(STATIONS) or not np.isfinite(table).all().all():
        raise ValueError("Incomplete response")
    table["raw_resolved"] = table.raw_delta.abs() > table.raw_rounding_bound + 1e-10
    table.to_csv(dest / "cover_response_1e8m3.csv")
    print("Above rounding bound:", table.raw_resolved.sum())
    print(table.groupby("station").mean().loc[STATIONS])
    print(table.v6_delta.abs().sum() / table.account_delta.abs().sum())
