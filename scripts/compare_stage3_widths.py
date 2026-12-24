"""Compare the matched basin experiments without using observations to fit parameters."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "experiments/stage3"


def main(runs):
    obs = pd.read_csv(ROOT / "data/Preprocessed/stage3/annual_screen.csv")
    rows = obs.loc[obs.metric.eq("runoff") & ~obs.station_relocation_year & obs.year.ge(2014)]
    cols = ["station", "year", "period", "source_check", "routing_check", "calibration_candidate"]
    comparison = rows[cols].copy()
    comparison["observed_1e8_m3"] = (
        rows.value_m3_or_t.where(rows.source_verified, rows.supplement_m3_or_t).where(
            rows.source_check.ne("conflict")
        )
        / 1e8
    )
    for name in ("baseline", "width_lower", "width_mainstem"):
        folder = (RUNS if name == "baseline" else runs) / name / "history"
        report = json.loads((folder / "run.json").read_text())
        water = pd.read_csv(folder / "annual_audit.csv")
        lakes = pd.read_csv(folder / "lake_audit.csv")
        if (
            report["status"] != "passed"
            or len(water) != 14
            or not water.land_residual_mm.abs().le(1).all()
            or len(lakes) != 56
            or not lakes.within_output_precision.eq(True).all()
        ):
            raise ValueError(f"Failed annual audit for {name}")
        inputs = json.loads((folder / "inputs.json").read_text())
        hashes = {item["name"]: item["sha256"] for item in inputs}
        del hashes["hyd-sed-lte.cha"]
        geometry = pd.read_csv(folder / "TxtInOut/hyd-sed-lte.cha", sep=r"\s+", skiprows=1)
        widths = geometry.pop("wd")
        if name == "baseline":
            original = hashes, geometry, widths
        else:
            if hashes != original[0] or not widths.lt(original[2]).any():
                raise ValueError(f"Unexpected inputs for {name}")
            pd.testing.assert_frame_equal(geometry, original[1], check_exact=True)
        sites = pd.read_csv(folder / "station_annual.csv").rename(columns={"yr": "year"})
        flow = sites.set_index(["station", "year"]).volume_m3 / 1e8
        if not flow.index.is_unique or not np.isfinite(flow).all() or flow.min() < 0:
            raise ValueError(f"Invalid annual flow for {name}")
        comparison = comparison.join(flow.rename(name), on=["station", "year"], validate="1:1")
        if comparison[name].isna().any():
            raise ValueError(f"Missing gauge for {name}")
    comparison.to_csv(runs / "width_comparison.csv", index=False, encoding="utf-8-sig")
    print(comparison[comparison.station.eq("利津")].round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=RUNS)
    main(parser.parse_args().runs)
