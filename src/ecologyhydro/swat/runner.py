"""Execute a pinned SWAT+ binary in a fresh, isolated experiment directory."""

import hashlib
import json
import math
import os
import shutil
import subprocess
import time
from contextlib import suppress
from datetime import UTC, datetime
from pathlib import Path

import psutil

SUCCESS = "Execution successfully completed"


def sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")


def read_text(path):
    return Path(path).read_text(encoding="utf-8", errors="replace")


def validate_annual(path, years, units, columns):
    """Check one row per (year, unit), with finite requested measurements."""
    expected = {(year, unit) for year in years for unit in units}
    seen = set()
    header = None
    errors = []
    with path.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            tokens = line.split()
            if "yr" in tokens and "unit" in tokens:
                header = tokens
                continue
            if not tokens or not tokens[0].lstrip("-").isdigit():
                continue
            if header is None:
                errors.append("Data before header")
                break
            try:
                row = dict(zip(header, tokens, strict=True))
                key = (int(row["yr"]), int(row["unit"]))
                if key in seen:
                    raise ValueError(f"Duplicate year/unit {key}")
                seen.add(key)
                for column in columns:
                    value = float(row[column].replace("D", "E"))
                    if not math.isfinite(value):
                        raise ValueError(f"Non-finite {column} at {key}")
            except (ValueError, KeyError) as error:
                errors.append(str(error))
                break
    if seen != expected:
        errors.append(
            f"Coverage mismatch: missing={len(expected - seen)}, extra={len(seen - expected)}"
        )
    return {
        "rows": len(seen),
        "expected_rows": len(expected),
        "years": sorted({y for y, _ in seen}),
        "errors": errors,
    }


def terminate_tree(process):
    try:
        parent = psutil.Process(process.pid)
        children = parent.children(recursive=True)
        for child in children:
            with suppress(psutil.NoSuchProcess):
                child.kill()
        parent.kill()
        psutil.wait_procs([*children, parent], timeout=5)
    except psutil.NoSuchProcess:
        pass
    process.wait(timeout=10)


def run_model(executable, expected_hash, source, destination, *, timeout=300, checks=None):
    """Never reuse a run folder; report failures even when SWAT exits with code zero."""
    executable, source, destination = map(
        lambda p: Path(p).resolve(), (executable, source, destination)
    )
    if timeout <= 0:
        raise ValueError("Timeout must be positive")
    if destination == source or source in destination.parents:
        raise ValueError("Run directory must be outside the source inputs")
    destination.mkdir(parents=True, exist_ok=False)
    work = destination / "TxtInOut"
    work.mkdir()
    report = {
        "status": "failed",
        "started_utc": datetime.now(UTC).isoformat(),
        "executable": str(executable),
        "source": str(source),
        "workdir": str(work),
        "timeout_seconds": timeout,
        "returncode": None,
        "errors": [],
        "outputs": {},
        "peak_rss_bytes": 0,
    }
    started = time.monotonic()
    process = None
    try:
        actual_hash = sha256(executable)
        report["executable_sha256"] = actual_hash
        if actual_hash.lower() != expected_hash.lower():
            raise ValueError("Executable hash differs from the pinned environment")
        records = []
        for path in sorted(source.iterdir()):
            if not path.is_file() or path.is_symlink():
                raise ValueError(f"Inputs must be flat regular files: {path.name}")
            if path.suffix.lower() in {".out", ".fin", ".txt"}:
                raise ValueError(f"Possible stale output in input set: {path.name}")
            copied = work / path.name
            shutil.copyfile(path, copied)
            records.append(
                {
                    "name": path.name,
                    "sha256": sha256(copied),
                    "bytes": copied.stat().st_size,
                }
            )
        write_json(destination / "inputs.json", records)
        for name in ("file.cio", "object.cnt", "time.sim", "print.prt"):
            if not (work / name).is_file():
                raise ValueError(f"Missing required input: {name}")
        if not checks:
            raise ValueError("Explicit output checks are required")
        for name in checks:
            if Path(name).name != name or (work / name).exists():
                raise ValueError(f"Output must be a new basename: {name}")
        environment = os.environ.copy()
        environment.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        with (
            (destination / "stdout.log").open("wb") as stdout,
            (destination / "stderr.log").open("wb") as stderr,
        ):
            process = subprocess.Popen(
                [str(executable)],
                cwd=work,
                stdin=subprocess.DEVNULL,
                stdout=stdout,
                stderr=stderr,
                env=environment,
                creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0,
            )
            deadline = time.monotonic() + timeout
            while process.poll() is None:
                if time.monotonic() >= deadline:
                    terminate_tree(process)
                    raise TimeoutError(f"Simulation exceeded {timeout} seconds")
                try:
                    memory = psutil.Process(process.pid).memory_info().rss
                    report["peak_rss_bytes"] = max(report["peak_rss_bytes"], memory)
                except psutil.NoSuchProcess:
                    pass
                time.sleep(0.1)
        report["returncode"] = process.returncode
        if process.returncode != 0:
            report["errors"].append(f"Nonzero exit: {process.returncode}")
        for name in ("success.fin", "simulation.out"):
            found = False
            if (work / name).exists():
                with (work / name).open(encoding="utf-8", errors="replace") as stream:
                    found = any(SUCCESS in line for line in stream)
            if not found:
                report["errors"].append(f"Completion marker missing: {name}")
        for name, spec in checks.items():
            path = work / name
            if not path.exists() or path.stat().st_size == 0:
                report["errors"].append(f"Missing/empty output: {name}")
                continue
            validation = validate_annual(path, spec["years"], spec["units"], spec["columns"])
            report["outputs"][name] = {
                **validation,
                "sha256": sha256(path),
                "bytes": path.stat().st_size,
            }
            report["errors"].extend(f"{name}: {e}" for e in validation["errors"])
        for name in ("diagnostics.out", "checker.out", "stderr.log"):
            path = destination / name if name == "stderr.log" else work / name
            if path.exists():
                report[name] = read_text(path)
        if not report["errors"]:
            report["status"] = "passed"
    except (OSError, ValueError, TimeoutError, subprocess.SubprocessError) as error:
        report["errors"].append(f"{type(error).__name__}: {error}")
    finally:
        if process is not None:
            if process.poll() is None:
                terminate_tree(process)
            report["returncode"] = process.returncode
        report["elapsed_seconds"] = round(time.monotonic() - started, 3)
        report["finished_utc"] = datetime.now(UTC).isoformat()
        write_json(destination / "run.json", report)
    return report
