"""Check basin annual water terms and compare matched gauge records with the bulletin."""

import argparse
import calendar
from pathlib import Path

import numpy as np
import pandas as pd

from ecologyhydro.stage3.diagnostics import DATA, audit_reservoirs


def audit(dest, *, compare=True):
    folder = dest / "TxtInOut"
    wb = pd.read_csv(folder / "basin_wb_yr.txt", sep=r"\s+", skiprows=[0, 2]).set_index("yr")
    annual = wb[["precip", "irr", "et", "eplant", "wateryld", "perc", "sw_change"]].copy()
    annual["snow_change"] = wb.sno_final - wb.sno_init
    annual["land_residual_mm"] = (
        wb.precip + wb.irr - wb.et - wb.wateryld - wb.perc - wb.sw_change - annual.snow_change
    )
    channel = pd.read_csv(folder / "channel_sd_yr.txt", sep=r"\s+", skiprows=[0, 2])
    fluxes = channel[["flo_in", "flo_out", "seep", "evap", "sed_out"]]
    if not np.isfinite(fluxes).all().all() or (fluxes < 0).any().any():
        raise ValueError("Invalid annual channel flow, loss or sediment")
    channel = channel.sort_values(["unit", "yr"])
    seconds = channel.yr.map(lambda year: 86400 * (365 + calendar.isleap(year)))
    water = channel[["unit", "gis_id", "yr", "precip", "seep", "evap", "flo_stor"]].copy()
    water["inflow_m3"] = channel.flo_in * seconds
    water["outflow_m3"] = channel.flo_out * seconds
    # First-year initial channel storage and per-reach abstractions are unavailable here.
    water["storage_change_m3"] = channel.groupby("unit").flo_stor.diff()
    water["unaccounted_m3"] = (
        water.inflow_m3
        + water.precip
        - water.outflow_m3
        - water.seep
        - water.evap
        - water.storage_change_m3
    )
    water.to_csv(dest / "channel_water_audit.csv", index=False)
    annual["zero_annual_flow_channels"] = channel.flo_out.eq(0).groupby(channel.yr).sum()
    if not np.isfinite(annual).all().all():
        raise ValueError("Missing annual basin water term")
    annual.to_csv(dest / "annual_audit.csv")
    audit_reservoirs(dest)
    sites = pd.read_csv(dest / "station_annual.csv")
    if (
        set(wb.index) != set(sites.yr)
        or not wb.index.is_unique
        or sites.duplicated(["id", "yr"]).any()
        or not np.isfinite(sites[["volume_m3", "sediment_t", "flo_out"]]).all().all()
    ):
        raise ValueError("Incomplete or duplicate annual water or station results")
    if not compare:
        return
    obs = pd.read_csv(DATA / "hydrology/annual_observations.csv")
    obs = obs[obs.source_verified & ~obs.station_relocation_year & obs.year.ge(2014)]
    matches = sites.merge(obs, left_on=["yr", "station"], right_on=["year", "station"])
    matches = matches[matches.metric.isin(["runoff", "sediment"])].copy()
    matches["simulated_m3_or_t"] = matches.volume_m3.where(
        matches.metric.eq("runoff"), matches.sediment_t
    )
    matches.rename(columns={"status_x": "spatial_status", "value_m3_or_t": "observed_m3_or_t"})[
        [
            "station",
            "yr",
            "metric",
            "observed_m3_or_t",
            "simulated_m3_or_t",
            "spatial_status",
            "shared_candidate",
            "output_object",
            "output_unit",
        ]
    ].to_csv(dest / "station_comparison.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    audit(parser.parse_args().destination)
