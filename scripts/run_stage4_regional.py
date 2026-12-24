"""Run exploratory regional and reservoir tests against a frozen pilot."""

import argparse

from run_stage4 import configure_runtime


def main():
    _handle = configure_runtime()
    from audit_stage3_basin import audit
    from run_stage3_tangnaihai import run

    from ecologyhydro.stage4 import regional

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["screen", "all"], default="all")
    args = parser.parse_args()
    regional.screen(run, audit)
    if args.step == "all":
        regional.finish(run, audit)


if __name__ == "__main__":
    main()
