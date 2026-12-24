"""Run bounded annual calibration and retrospective evaluation."""

import argparse
import os
import sys
from pathlib import Path


def configure_runtime():
    """Keep the numerical runtime local to this process and its SWAT children."""
    if sys.platform == "win32":
        import ctypes

        kernel = ctypes.WinDLL("kernel32")
        # Fail to stderr and the run log instead of blocking a batch on an OS dialog.
        kernel.SetErrorMode(kernel.GetErrorMode() | 0x0001 | 0x0002)
        folder = Path(sys.prefix) / "Library" / "bin"
        if folder.is_dir():
            os.environ["PATH"] = str(folder) + os.pathsep + os.environ["PATH"]
            os.environ["MKL_THREADING_LAYER"] = "SEQUENTIAL"
            os.environ["MKL_NUM_THREADS"] = "1"
            return os.add_dll_directory(str(folder))
    return None


def main():
    _dll_handle = configure_runtime()
    from audit_stage3_basin import audit
    from run_stage3_tangnaihai import run

    from ecologyhydro.stage4.calibration import calibrate_sediment, calibrate_water, prepare

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--step", choices=["screen", "runoff", "sediment", "report", "all"], default="all"
    )
    args = parser.parse_args()
    prepare()
    if args.step in {"runoff", "screen", "all"}:
        calibrate_water(run, audit, screen_only=args.step == "screen")
    if args.step in {"sediment", "all"}:
        calibrate_sediment(run, audit)
    if args.step in {"report", "all"}:
        from ecologyhydro.stage4.charts import render
        from ecologyhydro.stage4.report import report

        render(*report())


if __name__ == "__main__":
    main()
