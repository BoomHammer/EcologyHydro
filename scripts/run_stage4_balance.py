"""Regenerate the annual regional flow report, reusing archived SWAT outputs."""

import argparse

from run_stage4 import configure_runtime


def main():
    handle = configure_runtime()
    from audit_stage3_basin import audit
    from run_stage3_tangnaihai import run

    from ecologyhydro.stage4.regional_flow import report_v4
    from ecologyhydro.stage4.simulation import CONFIG, ROOT

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    config = CONFIG["stage4_runoff"]
    project = ROOT / config["unallocated_project"]
    dest = ROOT / config["balance_output"]
    budget = dest / "budget"
    if not budget.exists() and not args.report_only:
        run(project, budget, 2024, regional_budget=True)
        audit(budget, compare=False)
    report_v4(project, dest, ROOT / config["output"])
    del handle


if __name__ == "__main__":
    main()
