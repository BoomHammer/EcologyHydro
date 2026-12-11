"""Distribute monthly CMFD prec totals over the pilot's AgERA5 daily rainfall pattern."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ecologyhydro.stage3.diagnostics import cmfd_monthly

DATA = Path(__file__).resolve().parents[1] / "data/Preprocessed"


def prepare(project, destination):
    files = (project / "TxtInOut/pcp.cli").read_text().splitlines()[2:]
    stations = pd.read_csv(DATA / "climate/stations.csv").set_index("station")
    sites = stations.loc[[Path(name).stem for name in files]]
    days = pd.date_range("2011-01-01", "2024-12-31")
    months, groups = np.unique(days.to_numpy().astype("datetime64[M]"), return_inverse=True)
    targets = cmfd_monthly(sites, "prec").to_numpy()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        raise FileExistsError(destination)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        output = Path(tmp) / "rain"
        output.mkdir()
        uniform_months = []
        for j, name in enumerate(files):
            path = project / "TxtInOut" / name
            with path.open() as stream:
                header = [next(stream) for _ in range(3)]
                year, doy, rain = np.loadtxt(stream, unpack=True)
            if not np.array_equal(year, days.year) or not np.array_equal(doy, days.dayofyear):
                raise ValueError(f"Incomplete daily rainfall for {name}")
            if not np.isfinite(rain).all() or rain.min() < 0:
                raise ValueError(f"Invalid daily rainfall for {name}")
            totals = np.bincount(groups, rain)
            target = targets[:, j]
            factors = np.divide(target, totals, out=np.zeros_like(target), where=totals > 0)
            adjusted = rain * factors[groups]
            for month in np.flatnonzero((totals == 0) & (target > 0)):
                mask = groups == month
                adjusted[mask] = target[month] / mask.sum()
                uniform_months.append((name, str(months[month])))
            adjusted = adjusted.round(5)
            if not np.allclose(np.bincount(groups, adjusted), target, rtol=0, atol=0.00016):
                raise ValueError(f"Monthly precipitation mismatch for {name}")
            with (output / name).open("w") as stream:
                stream.writelines(["CMFD monthly prec with AgERA5 daily pattern\n", *header[1:]])
                np.savetxt(stream, np.column_stack((year, doy, adjusted)), fmt="%d %d %.5f")
        pd.DataFrame(uniform_months, columns=["station_file", "month"]).to_csv(
            output / "uniform_months.csv", index=False
        )
        output.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    prepare(args.project, args.destination)
