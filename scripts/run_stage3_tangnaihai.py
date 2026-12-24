"""Run the pilot or basin network and extract annual gauge flow and sediment."""

import argparse
import calendar
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import yaml

from ecologyhydro.swat.runner import run_model

ROOT = Path(__file__).resolve().parents[1]


def share_archived_weather(dest, rain_directory=None):
    """After SWAT exits, retain identical archived weather via the preprocessing cache."""
    cache = ROOT / "data/Preprocessed/climate/swat"
    if not (dest / "run.json").is_file():
        raise ValueError("Archive only finished model runs")
    with TemporaryDirectory(dir=dest) as temp:
        for record in json.loads((dest / "inputs.json").read_text()):
            name = record["name"]
            if Path(name).name != name or Path(name).suffix not in {
                ".pcp",
                ".tmp",
                ".slr",
                ".hmd",
                ".wnd",
            }:
                continue
            copied = dest / "TxtInOut" / name
            original = cache / name
            if rain_directory and copied.suffix == ".pcp":
                original = rain_directory / name
            if copied.samefile(original):
                continue
            for path in (copied, original):
                with path.open("rb") as stream:
                    if hashlib.file_digest(stream, "sha256").hexdigest() != record["sha256"]:
                        raise ValueError(f"Archived weather checksum mismatch for {path}")
            link = Path(temp) / name
            os.link(original, link)
            os.replace(link, copied)


def run(
    project, dest, end, rain_directory=None, *, start=2011, replacements=None, regional_budget=False
):
    if not 2011 <= start <= end <= 2024:
        raise ValueError("Simulation dates outside the available weather record")
    replacements = replacements or {}
    if set(replacements) - {
        "hru-data.hru",
        "hydrology.hyd",
        "hyd-sed-lte.cha",
        "soils.sol",
        "sediment.res",
        "reservoir.res",
    }:
        raise ValueError("Unsupported input replacement")
    if replacements and any(not (project / "TxtInOut" / key).is_file() for key in replacements):
        raise FileNotFoundError("Replacement target missing from project")
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))["swat"]
    info = json.loads((project / "scenario.json").read_text())
    with TemporaryDirectory(dir=project) as tmp:
        src = Path(tmp)
        for path in (project / "TxtInOut").iterdir():
            if path.name in replacements:
                # Always write a new file. The other inputs can be hard links.
                (src / path.name).write_bytes(replacements[path.name])
            elif path.name == "time.sim":
                (src / path.name).write_text(
                    "\n".join(path.read_text().splitlines()[:2] + [f"0 {start} 0 {end} 0"]) + "\n"
                )
            elif path.name == "print.prt":
                lines = path.read_text().splitlines()
                yearly = {"basin_aqu"}
                if regional_budget:
                    yearly.update({"hru_wb", "aquifer"})
                (src / path.name).write_text(
                    "\n".join(
                        f"{line.split()[0]} n n y n"
                        if line.strip() and line.split()[0] in yearly
                        else line
                        for line in lines
                    )
                    + "\n"
                )
            elif rain_directory and path.suffix == ".pcp":
                os.link(rain_directory / path.name, src / path.name)
            else:
                os.link(path, src / path.name)
        checks = {
            "basin_aqu_yr.txt": dict(
                years=range(start, end + 1), units=[1], columns=["flo", "rchrg", "stor"]
            ),
            "channel_sd_yr.txt": dict(
                years=range(start, end + 1),
                units=range(1, info["counts"][3] + 1),
                columns=["flo_in", "flo_out", "sed_out", "evap", "seep"],
            ),
        }
        if info.get("reservoirs"):
            checks["reservoir_yr.txt"] = dict(
                years=range(start, end + 1),
                units=range(1, info["reservoirs"] + 1),
                columns=["flo_in", "flo_out", "flo_stor", "precip", "evap", "area"],
            )
        result = run_model(
            ROOT / cfg["executable"], cfg["sha256"], src, dest, timeout=7200, checks=checks
        )
    if result["status"] != "passed":
        raise ValueError(result["errors"])
    if info.get("reservoirs"):
        res = pd.read_csv(dest / "TxtInOut/reservoir_yr.txt", sep=r"\s+", skiprows=[0, 2])
        if (
            set(zip(res.unit, res.gis_id, strict=True))
            != set(enumerate(info.get("reservoir_ids", [155, 152]), 1))
            or (res[["flo_in", "precip", "evap", "area", "flo_stor"]] <= 0).any().any()
        ):
            raise ValueError("Reservoir identity, weather or routed inflow invalid")
    frame = pd.read_csv(dest / "TxtInOut/channel_sd_yr.txt", sep=r"\s+", skiprows=[0, 2])
    if info.get("domain") == "basin":
        sites = pd.read_csv(project / "station_outputs.csv").dropna(subset=["swat_channel_id"])
        outlet = sites.merge(frame, left_on="swat_channel_id", right_on="unit")
        if (
            len(outlet) != len(sites) * (end - start + 1)
            or not outlet.gis_id.eq(outlet.candidate_taudem_link).all()
        ):
            raise ValueError("Station ID or year coverage mismatch")
        fields = ["id", "station", "site_epoch", "status", "shared_candidate"]
        filename = "station_annual.csv"
    else:
        outlet = frame[frame.unit == info["outlet"]].copy()
        if not outlet.gis_id.eq(14230).all() or len(outlet) != end - start + 1:
            raise ValueError("Outlet ID or year coverage mismatch")
        fields = []
        filename = "terrestrial_contribution_annual.csv"
    seconds = np.array([86400 * (365 + calendar.isleap(year)) for year in outlet.yr])
    outlet["volume_m3"] = outlet.flo_out * seconds
    outlet["sediment_t"] = outlet.sed_out
    if info.get("domain") == "basin":
        outlet["output_object"] = "channel"
        outlet["output_unit"] = outlet.unit
        if info.get("reservoirs"):
            for station, lake in [("龙羊峡出库", 105), ("刘家峡出库", 116)]:
                mask = outlet.station.eq(station)
                releases = res[res.gis_id.eq(lake)].set_index("yr")
                outlet.loc[mask, "output_object"] = "reservoir"
                outlet.loc[mask, "output_unit"] = outlet.loc[mask, "yr"].map(releases.unit)
                outlet.loc[mask, "volume_m3"] = outlet.loc[mask, "yr"].map(releases.flo_out)
                outlet.loc[mask, "sediment_t"] = outlet.loc[mask, "yr"].map(releases.sed_out)
                outlet.loc[mask, "flo_out"] = outlet.loc[mask, "volume_m3"] / seconds[mask]
        fields.extend(["output_object", "output_unit"])
    values = outlet[["flo_out", "volume_m3", "sediment_t"]]
    if not np.isfinite(values).all().all() or (values < 0).any().any():
        raise ValueError("Invalid outlet discharge or sediment")
    outlet[[*fields, "yr", "unit", "gis_id", "flo_out", "volume_m3", "sediment_t"]].to_csv(
        dest / filename, index=False
    )
    share_archived_weather(dest, rain_directory)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("destination", type=Path)
    p.add_argument("--end", type=int, choices=range(2011, 2025), default=2024)
    p.add_argument("--rain-directory", type=Path, help="Prepared replacement daily .pcp files")
    args = p.parse_args()
    run(args.project, args.destination, args.end, args.rain_directory)
