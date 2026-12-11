"""Build, smoke-test and run the stage-three basin baseline with annual audits."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from audit_stage3_basin import audit
from build_stage3_tangnaihai import build
from run_stage3_tangnaihai import run


def baseline(project, destination):
    if project.exists() or destination.exists():
        raise FileExistsError("Choose new project and experiment directories")
    destination.mkdir(parents=True)
    build(project, source_lakes=True, basin=True, irrigation=True, channel_k=1.0)
    for name, end in [("short", 2011), ("history", 2024)]:
        run(project, destination / name, end)
        audit(destination / name)
    history = destination / "history"
    sites = pd.read_csv(history / "station_annual.csv")
    expected = pd.read_csv(project / "station_outputs.csv").dropna(subset=["swat_channel_id"])
    required = {(site, year) for site in expected.id for year in range(2011, 2025)}
    if (
        set(zip(sites.id, sites.yr, strict=True)) != required
        or sites.duplicated(["id", "yr"]).any()
    ):
        raise ValueError("Station-year output coverage mismatch")
    values = sites[["volume_m3", "sediment_t"]]
    if not np.isfinite(values).all().all() or (values < 0).any().any():
        raise ValueError("Invalid station output")
    water = pd.read_csv(history / "annual_audit.csv")
    lakes = pd.read_csv(history / "lake_audit.csv")
    if water.land_residual_mm.abs().max() > 1 or not lakes.within_output_precision.all():
        raise ValueError("Baseline water-balance check failed")
    scenario = json.loads((project / "scenario.json").read_text())
    performance = json.loads((history / "run.json").read_text())
    summary = dict(
        status="engineering_baseline_passed",
        project=str(project.resolve()),
        history=str(history.resolve()),
        scenario=scenario,
        station_records=len(expected),
        station_year_rows=len(sites),
        years=[2011, 2024],
        warmup_years=[2011, 2013],
        elapsed_seconds=performance["elapsed_seconds"],
        peak_rss_bytes=performance["peak_rss_bytes"],
        max_land_residual_mm=float(water.land_residual_mm.abs().max()),
        calibrated=False,
        limitations=[
            "Compact network, representative soil and slope, excluded surfaces in project ledger",
            "Some station locations remain under review; preserve spatial flags",
            "Default crop dates retained for unmapped crops and conflicting rotations",
            "Two artificial reservoirs use monthly storage targets; other operations unresolved",
            "Agricultural withdrawals use regional proxies; other uses and exports unresolved",
            "Channel conductivity 1 mm/h is an uncalibrated template value",
            "Annual audits do not establish daily flow accuracy",
        ],
    )
    (destination / "acceptance.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    baseline(args.project, args.destination)
