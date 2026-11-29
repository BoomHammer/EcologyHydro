"""Configuration-driven SWAT+ command line interface."""

import argparse
from pathlib import Path

import yaml

from ecologyhydro.swat.runner import run_model


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config.yaml"))
    parser.add_argument("--run-dir", type=Path, required=True)
    args = parser.parse_args()
    config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    root = args.config.resolve().parent
    settings = config["swat"]
    reference = config["reference"]
    report = run_model(
        root / settings["executable"],
        settings["sha256"],
        root / reference["inputs"],
        args.run_dir,
        timeout=settings["timeout_seconds"],
        checks=reference["checks"],
    )
    print(f"{report['status']}: {args.run_dir / 'run.json'}")
    for error in report["errors"]:
        print(error)
    return 0 if report["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
