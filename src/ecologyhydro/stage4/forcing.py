"""Matched-area precipitation diagnostics. Never write station forcing or fit runoff."""

import calendar

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from osgeo import gdal

from ecologyhydro.stage3.irrigation import ANCHORS, drainage_regions

from .simulation import ROOT

DATA = ROOT / "data/Preprocessed"
BULLETIN = ROOT / "data/Hydrology/黄河水文年报"


def annual_grid(path, years):
    with Dataset(path) as ds:
        ids = ds["cell_id"][:].astype(int)
        if ds["pcp"].units != "mm d-1":
            raise ValueError("Unexpected AgERA5 units")
        time = ds["time"]
        if time.units != f"days since {years[0]}-01-01" or not np.array_equal(
            time[:], np.arange(len(time))
        ):
            raise ValueError("Unexpected AgERA5 daily sequence")
        offset = 0
        totals = []
        for year in years:
            end = offset + 365 + calendar.isleap(year)
            rain = ds["pcp"][offset:end]
            if np.ma.is_masked(rain) or not np.isfinite(rain).all() or rain.min() < 0:
                raise ValueError("Invalid precipitation")
            totals.append(rain.sum(axis=0, dtype=float))
            offset = end
        if offset != len(ds["time"]):
            raise ValueError("Unexpected AgERA5 time coverage")
    return ids, np.array(totals)


def compare_rain(project, cmfd_grids):
    """Compare native products by area on exactly the same mapped subcatchment pixels."""
    gdal.UseExceptions()
    template = gdal.Open(str(DATA / "climate/climate_cells_300m.tif"))
    sub = gdal.Open(str(DATA / "terrain/subcatchments.tif"))
    if sub.GetGeoTransform() != template.GetGeoTransform() or not sub.GetSpatialRef().IsSame(
        template.GetSpatialRef()
    ):
        raise ValueError("Subcatchment and climate grids differ")
    ag = template.ReadAsArray()
    links = sub.ReadAsArray()
    groups = pd.read_csv(project / "reach_groups.csv").set_index("taudem_link")
    region = drainage_regions(
        pd.read_csv(project / "station_outputs.csv").set_index("station"),
        pd.read_csv(project / "channels.csv").set_index("link"),
    )
    names = list(ANCHORS.values())
    lookup = np.zeros(int(groups.index.max()) + 1, dtype=np.uint8)
    for i, name in enumerate(names, 1):
        lookup[groups.index[groups.group_link.map(region).eq(name)]] = i
    mask = (ag > 0) & (links > 0)
    zones = np.zeros(links.shape, dtype=np.uint8)
    zones[mask] = lookup[links[mask]]
    months = pd.date_range("2011-01-01", "2024-12-01", freq="MS")
    products, _, cm, cm_ids, _, _, _, valid, common = cmfd_grids(template, mask, months)
    years = months.year.unique()
    ag_ids, rain = annual_grid(DATA / "climate/daily_climate.nc", years)
    table = pd.read_csv(BULLETIN / "降水量2011-2024.csv", index_col=0)
    area = pd.read_csv(BULLETIN / "水资源二级区面积.csv", index_col=0).iloc[:, 0] * 1e4
    hru = pd.read_csv(project / "TxtInOut/hru.con", skiprows=1, sep=r"\s+")
    hru["region"] = hru.gis_id.map(region)
    records = []
    for i, name in enumerate(names, 1):
        selected = (zones == i) & common
        weights = np.bincount(ag[selected], minlength=ag_ids.max() + 1)[ag_ids]
        cm_weights = np.bincount(cm[selected], minlength=cm_ids.max() + 1)[cm_ids[valid]]
        if not weights.sum() or not weights.sum() == cm_weights.sum() == selected.sum():
            raise ValueError("Missing pixels on the common mask")
        frame = pd.DataFrame(index=years)
        frame["region"] = name
        frame["common_km2"] = weights.sum() * 0.09
        frame["excluded_km2"] = ((zones == i) & ~common).sum() * 0.09
        frame["agera5_grid_mm"] = np.average(rain, axis=1, weights=weights)
        wst = hru[hru.region.eq(name)].groupby("wst").area.sum()
        locs = pd.Index(ag_ids).get_indexer(wst.index.str[2:].astype(int))
        if (locs < 0).any():
            raise ValueError("Unknown station")
        frame["hru_mm"] = np.average(rain[:, locs], axis=1, weights=wst)
        for product, values in products.items():
            depth = np.average(values[:, valid], weights=cm_weights, axis=1)
            frame[f"cmfd_{product}_mm"] = pd.Series(depth).groupby(months.year).sum()
        frame["bulletin_area_km2"] = area[name]
        frame["bulletin_mm"] = table.loc[name, years.astype(str)].to_numpy() * 1e5 / area[name]
        records.append(frame)
    return pd.concat(records).rename_axis("year").reset_index()
