"""Evaluate six fixed corrections and a controlled meadow to shrub contrast."""

import argparse

from run_stage4 import configure_runtime


def main():
    handle = configure_runtime()
    from audit_stage3_basin import audit
    from run_stage3_tangnaihai import run

    from ecologyhydro.stage4.ensemble import evaluate
    from ecologyhydro.stage4.response import meadow_contrast, response_report
    from ecologyhydro.stage4.simulation import CONFIG, ROOT

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    config = CONFIG["stage4_runoff"]
    project = ROOT / config["unallocated_project"]
    old = ROOT / config["balance_output"]
    dest = ROOT / config["ensemble_output"]
    dest.mkdir(parents=True, exist_ok=True)
    members = evaluate(old, ROOT / config["joint_output"], dest)
    folder = dest / "contrast"
    if not args.report_only and not folder.exists():
        _, changes = meadow_contrast(project)
        run(project, folder, 2024, regional_budget=True, replacements=changes)
        audit(folder, compare=False)
    response_report(project, old, dest, members)
    del handle


if __name__ == "__main__":
    main()
