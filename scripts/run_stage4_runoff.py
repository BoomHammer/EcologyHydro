"""Build two isolated reconstruction inputs, then audit runoff without a parameter sweep."""

import argparse

from run_stage4 import configure_runtime


def main():
    _handle = configure_runtime()
    import pandas as pd
    from audit_stage3_basin import audit
    from build_stage3_tangnaihai import build
    from prepare_climate import cmfd_grids
    from run_stage3_tangnaihai import run

    from ecologyhydro.stage4.benchmark import benchmark, tributaries
    from ecologyhydro.stage4.forcing import compare_rain
    from ecologyhydro.stage4.regional import GAUGES, zones
    from ecologyhydro.stage4.runoff import report, verify_inputs
    from ecologyhydro.stage4.simulation import CONFIG, ROOT, read_json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-only", action="store_true", help="Never start SWAT+")
    args = parser.parse_args()
    cfg = CONFIG["stage4_runoff"]
    dest = ROOT / cfg["output"]
    slope = ROOT / cfg["slope_project"]
    external = ROOT / cfg["unallocated_project"]

    for name, project in [("slope", slope), ("unallocated", external)]:
        if not project.exists() and not args.report_only:
            rates = None
            if name == "unallocated":
                ch = pd.read_csv(slope / "channels.csv")
                groups = zones(pd.read_csv(slope / "station_outputs.csv"), ch, GAUGES)
                rates = {int(r.link): 0.0 for r in ch.itertuples() if r.swat_channel_id in groups}
            build(
                project,
                source_lakes=True,
                basin=True,
                irrigation=name == "slope",
                channel_k=1.0,
                width_mode="mainstem",
                mainstem_rates=rates,
            )
        scenario = read_json(project / "scenario.json")
        if (
            scenario.get("slope_method") != "main_path_drop_over_length"
            or scenario["width_mode"] != "mainstem"
            or ("irrigation" in scenario) != (name == "slope")
        ):
            raise ValueError(f"Incompatible inputs at {project}")
        folder = dest / name
        if not folder.exists() and not args.report_only:
            run(project, folder, 2024)
            audit(folder, compare=False)

    verify_inputs(dest, slope, external)
    rain = compare_rain(slope, cmfd_grids)
    rain.to_csv(dest / "precipitation.csv", index=False)
    report(dest, external)
    benchmark(dest)
    tributaries(dest, external)


if __name__ == "__main__":
    main()
