"""Bounded SWAT+ experiments on the stage-three main-stem width scenario."""

import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from ecologyhydro.swat.runner import sha256, write_json

ROOT = Path(__file__).resolve().parents[3]
CONFIG = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))
CFG = CONFIG["stage4"]
OUT = ROOT / CFG["output"]
PROJECT = ROOT / CFG["project"]
BASE = ROOT / CFG["reference"]
# Project trial bounds, not universal physical limits. The historical eq_slp
# template is preserved only until the separate bank erosion experiment.
FIELDS = {
    "k": ("hyd-sed-lte.cha", 1.0, 0.25, 2.0),
    "esco": ("hydrology.hyd", 0.95, 0.7, 1.0),
    "cn3_swf": ("hydrology.hyd", 0.95, 0.6, 1.0),
    "eq_slp": ("hyd-sed-lte.cha", 0.001, 0.5, 1.5),
    "d50": ("sediment.res", 10.0, 5.0, 20.0),
    "usle_k_scale": ("soils.sol", 1.0, 0.8, 1.2),
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def patch_inputs(folder, params):
    """Replace named fields only, verifying the template values before each change."""
    result = {}
    for key, value in params.items():
        filename, expected, low, high = FIELDS[key]
        if not low <= value <= high:
            raise ValueError(f"{key}={value} outside the trial bounds")
        original = result.get(filename)
        lines = (original or (folder / filename).read_bytes()).decode("ascii").splitlines()
        if key == "usle_k_scale":
            # SWAT+ 62.0.1 uses the first soil layer for USLE erodibility.
            header = lines[1].split()
            index = header.index("usle_k") - header.index("dp")
            i = 2
            while i < len(lines):
                layers = int(lines[i].split()[1])
                if layers < 1 or i + layers >= len(lines):
                    raise ValueError("Invalid soil profile")
                row = lines[i + 1].split()
                row[index] = f"{float(row[index]) * value:.8f}"
                lines[i + 1] = " ".join(row)
                i += layers + 1
            result[filename] = ("\r\n".join(lines) + "\r\n").encode("ascii")
            continue
        index = lines[1].split().index(key)
        count = 0
        for i in range(2, len(lines)):
            row = lines[i].split()
            if not row or (filename == "hydrology.hyd" and row[0] != "hyd1"):
                continue
            if float(row[index]) != expected:
                raise ValueError(f"Unexpected {key} in {row[0]}")
            row[index] = str(value)
            lines[i] = " ".join(row)
            count += 1
        if not count:
            raise ValueError(f"No records for {key}")
        result[filename] = ("\r\n".join(lines) + "\r\n").encode("ascii")
    return result


def check_run(folder, start=2011, end=2024):
    report = read_json(folder / "run.json")
    if report["status"] != "passed" or report["executable_sha256"] != CONFIG["swat"]["sha256"]:
        raise ValueError(f"Invalid SWAT run {folder}")
    water = pd.read_csv(folder / "annual_audit.csv")
    lakes = pd.read_csv(folder / "lake_audit.csv")
    sites = pd.read_csv(folder / "station_annual.csv")
    expected = pd.read_csv(PROJECT / "station_outputs.csv").dropna(subset=["swat_channel_id"])
    years = list(range(start, end + 1))
    pairs = pd.MultiIndex.from_product([expected.id, years])
    reservoirs = read_json(PROJECT / "scenario.json")["reservoir_ids"]
    lake_pairs = pd.MultiIndex.from_product([reservoirs, years])
    values = sites[["volume_m3", "sediment_t"]].to_numpy()
    if (
        water.yr.tolist() != years
        or not water.land_residual_mm.abs().le(1).all()
        or len(lakes) != len(lake_pairs)
        or not lake_pairs.isin(pd.MultiIndex.from_frame(lakes[["gis_id", "yr"]])).all()
        or not lakes.within_output_precision.eq(True).all()
        or len(sites) != len(pairs)
        or not pairs.isin(pd.MultiIndex.from_frame(sites[["id", "yr"]])).all()
        or not sites.station.eq(sites.id.map(expected.set_index("id").station)).all()
        or not sites.unit.eq(sites.id.map(expected.set_index("id").swat_channel_id)).all()
        or not np.isfinite(values).all()
        or values.min() < 0
    ):
        raise ValueError(f"Annual coverage or water balance failed for {folder}")
    return sites


def folder_for(name):
    if not name.isidentifier():
        raise ValueError("Invalid trial name")
    return BASE if name == "reference" else OUT / "runs" / name


def run_trials(designs, run, audit, *, start=2011, end=2024, output=OUT, patcher=patch_inputs):
    """SWAT runs in independent processes with a single numerical thread each."""
    workers = CFG["workers"]
    if not 1 <= workers <= 4:
        raise ValueError("Use 1 to 4 simultaneous SWAT processes")
    check_run(BASE)
    reference = {r["name"]: r["sha256"] for r in read_json(BASE / "inputs.json")}
    for filename in {v[0] for v in FIELDS.values()}:
        if sha256(PROJECT / "TxtInOut" / filename) != reference[filename]:
            raise ValueError(f"Template input changed in {filename}")

    def execute(item):
        name, params = item
        if not name.isidentifier() or name == "reference":
            raise ValueError("Invalid or reserved run name")
        dest = output / "runs" / name
        spec = dict(parameters=params, start=start, end=end)
        saved = dest / "trial.json"
        replacements = patcher(PROJECT / "TxtInOut", params)
        if dest.exists():
            if not saved.exists() or read_json(saved) != spec:
                raise ValueError(f"Incomplete or changed run {name}. Use a new output directory.")
        else:
            print(f"Starting {name} {spec}", flush=True)
            run(PROJECT, dest, end, start=start, replacements=replacements)
            audit(dest, compare=False)
        actual = {r["name"]: r["sha256"] for r in read_json(dest / "inputs.json")}
        wanted = reference.copy()
        for filename, data in replacements.items():
            wanted[filename] = hashlib.sha256(data).hexdigest()
        if (start, end) != (2011, 2024):
            if (dest / "TxtInOut/time.sim").read_text().splitlines()[2].split() != [
                "0",
                str(start),
                "0",
                str(end),
                "0",
            ]:
                raise ValueError("Incorrect simulation period")
            wanted["time.sim"] = actual["time.sim"]
        if actual != wanted:
            raise ValueError(f"Unexpected model inputs in {name}")
        check_run(dest, start, end)
        if not saved.exists():
            write_json(saved, spec)
        print(f"Checked {name}", flush=True)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(execute, designs.items()))
