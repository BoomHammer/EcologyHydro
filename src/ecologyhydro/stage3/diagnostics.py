"""Reusable monthly precipitation extraction and reservoir balance audit."""

from pathlib import Path

import numpy as np
import pandas as pd
from netCDF4 import Dataset, num2date

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "data/Preprocessed"


def cmfd_monthly(sites, key):
    """Return nearest-cell monthly precipitation in mm for each requested station."""
    months = pd.date_range("2011-01-01", "2024-12-01", freq="MS")
    (source,) = (ROOT / "data/Climate/Data_forcing_01mo_010deg").glob(f"{key}_*.nc")
    targets = np.full((len(months), len(sites)), np.nan)
    with Dataset(source) as ds:
        var = ds[key]
        if var.units != "kg m-2 s-1" or ds.frequency != "mon":
            raise ValueError("Unexpected CMFD precipitation units or frequency")
        lat, lon = ds["lat"][:], ds["lon"][:]
        rows = np.abs(lat[:, None] - sites.latitude.to_numpy()).argmin(axis=0)
        cols = np.abs(lon[:, None] - sites.longitude.to_numpy()).argmin(axis=0)
        dates = num2date(ds["time"][:], ds["time"].units, ds["time"].calendar)
        for i, date in enumerate(dates):
            if 2011 <= date.year <= 2024:
                month = (date.year - 2011) * 12 + date.month - 1
                if np.isfinite(targets[month]).any():
                    raise ValueError("Repeated CMFD month")
                grid = var[i, rows.min() : rows.max() + 1, cols.min() : cols.max() + 1]
                values = grid[rows - rows.min(), cols - cols.min()].filled(np.nan)
                targets[month] = values.astype(float) * date.daysinmonth * 86400
    if not np.isfinite(targets).all() or targets.min() < 0:
        raise ValueError("Missing or negative CMFD precipitation")
    return pd.DataFrame(targets, index=months, columns=sites.index)


def audit_reservoirs(dest):
    folder = dest / "TxtInOut"
    if (folder / "reservoir_yr.txt").exists():
        lakes = pd.read_csv(folder / "reservoir_yr.txt", sep=r"\s+", skiprows=[0, 2])
        lakes = lakes.sort_values(["gis_id", "yr"])[
            ["yr", "gis_id", "area", "precip", "evap", "seep", "flo_in", "flo_out", "flo_stor"]
        ]
        hydro = pd.read_csv(folder / "hydrology.res", sep=r"\s+", skiprows=1)
        initial = dict(
            zip(hydro.name.str.removeprefix("hy").astype(int), hydro.vol_ps * 10000, strict=True)
        )
        previous = lakes.groupby("gis_id").flo_stor.shift().fillna(lakes.gis_id.map(initial))
        lakes["storage_change_m3"] = lakes.flo_stor - previous
        lakes["closure_residual_m3"] = (
            lakes.flo_in
            + lakes.precip
            - lakes.evap
            - lakes.seep
            - lakes.flo_out
            - lakes.storage_change_m3
        )

        # E15.4 in reservoir_output.f90 carries four significant digits.
        def half_step(values):
            positive = values.where(values > 0)
            return (0.5 * 10 ** (np.floor(np.log10(positive)) - 3)).fillna(0)

        fluxes = ["flo_in", "precip", "evap", "seep", "flo_out", "flo_stor"]
        uncertainty = lakes[fluxes].apply(half_step).sum(axis=1)
        previous_uncertainty = half_step(lakes.flo_stor).groupby(lakes.gis_id).shift().fillna(0)
        lakes["output_rounding_bound_m3"] = uncertainty + previous_uncertainty
        lakes["within_output_precision"] = (
            lakes.closure_residual_m3.abs() <= lakes.output_rounding_bound_m3
        )
        lakes.to_csv(dest / "lake_audit.csv", index=False)
