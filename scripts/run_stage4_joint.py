"""Audit the frozen v4 series and evaluate an annual joint correction without rerunning SWAT+."""

from run_stage4 import configure_runtime

if __name__ == "__main__":
    handle = configure_runtime()
    from ecologyhydro.stage4.joint_flow import report
    from ecologyhydro.stage4.simulation import CONFIG, ROOT

    config = CONFIG["stage4_runoff"]
    report(ROOT / config["balance_output"], ROOT / config["joint_output"])
