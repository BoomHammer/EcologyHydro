"""Prepare native AgERA5 virtual stations, SWAT+ inputs and reproducible QA.

References and assumptions are documented in data/DATA_CATALOG.md, section 2.
NetCDF reads use separate processes (HDF5 is not shared between threads).
"""

import argparse
import hashlib
import json
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from netCDF4 import Dataset, date2num, num2date
from osgeo import gdal, ogr, osr

ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "project/data_review/climate_stage2"
VARIABLES = {
    "prec": ("Precipitation_Flux", "mm d-1"),
    "tmax": ("Temperature_Air_2m_Max_24h", "K"),
    "tmin": ("Temperature_Air_2m_Min_24h", "K"),
    "sola": ("Solar_Radiation_Flux", "J m-2 d-1"),
    "rhmax": ("Derived_Relative_Humidity_2m_Max_24h", "%"),
    "rhmin": ("Derived_Relative_Humidity_2m_Min_24h", "%"),
    "wind": ("Wind_Speed_10m_Mean_24h", "m s-1"),
}
UNITS = {
    "pcp": "mm d-1",
    "tmax": "degree_Celsius",
    "tmin": "degree_Celsius",
    "slr": "MJ m-2 d-1",
    "hmd": "1",
    "wnd": "m s-1",
}
gdal.UseExceptions()
ogr.UseExceptions()


def write_json(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def raster(array, template, path=None):
    driver = gdal.GetDriverByName("GTiff" if path else "MEM")
    ds = driver.Create(
        str(path) if path else "",
        template.RasterXSize,
        template.RasterYSize,
        1,
        gdal.GDT_Int32,
        ["TILED=YES", "COMPRESS=DEFLATE"] if path else [],
    )
    ds.SetGeoTransform(template.GetGeoTransform())
    ds.SetProjection(template.GetProjection())
    ds.GetRasterBand(1).SetNoDataValue(0)
    ds.GetRasterBand(1).WriteArray(array)
    ds.FlushCache()
    return ds


def spatial_setup(cfg, sample, out):
    with Dataset(sample) as nc:
        lat, lon = np.array(nc["lat"][:]), np.array(nc["lon"][:])
    template = gdal.Open(str(ROOT / cfg["grid"]))
    dem = template.ReadAsArray()
    mask_ds = raster(np.zeros(dem.shape, np.int32), template)
    vectors = ogr.Open(str(ROOT / "data/Preprocessed/terrain/hydrography.gpkg"))
    gdal.RasterizeLayer(mask_ds, [1], vectors.GetLayerByName("reference_boundary"), burn_values=[1])
    basin = mask_ds.ReadAsArray() == 1
    if np.any(basin & (dem == template.GetRasterBand(1).GetNoDataValue())):
        raise ValueError("Reference basin has missing DEM")
    geographic = osr.SpatialReference()
    geographic.ImportFromEPSG(4326)
    native = gdal.GetDriverByName("MEM").Create("", len(lon), len(lat), 1, gdal.GDT_Int32)
    native.SetProjection(geographic.ExportToWkt())
    dx, dy = float(lon[1] - lon[0]), float(lat[1] - lat[0])
    if dx <= 0 or dy >= 0:
        raise ValueError("Expected increasing longitude and decreasing latitude")
    native.SetGeoTransform((lon[0] - dx / 2, dx, 0, lat[0] - dy / 2, 0, dy))
    native.GetRasterBand(1).WriteArray(
        np.arange(1, len(lat) * len(lon) + 1).reshape(len(lat), len(lon))
    )
    gt = template.GetGeoTransform()
    warped = gdal.Warp(
        "",
        native,
        format="MEM",
        dstSRS=template.GetProjection(),
        outputBounds=[gt[0], gt[3] + dem.shape[0] * gt[5], gt[0] + dem.shape[1] * gt[1], gt[3]],
        width=dem.shape[1],
        height=dem.shape[0],
        resampleAlg="near",
        dstNodata=0,
    )
    ids = warped.ReadAsArray()
    if np.any(ids[basin] == 0):
        raise ValueError("AgERA5 footprint does not cover reference basin")
    ids[~basin] = 0
    raster(ids, template, out / "climate_cells_300m.tif")
    selected, counts = np.unique(ids[basin], return_counts=True)
    rr, cc = np.divmod(selected - 1, len(lon))
    sums = np.bincount(ids[basin], weights=dem[basin], minlength=len(lat) * len(lon) + 1)
    table = pd.DataFrame(
        {
            "cell_id": selected,
            "station": [f"ag{x:05d}" for x in selected],
            "row": rr,
            "column": cc,
            "latitude": lat[rr],
            "longitude": lon[cc],
            "elevation_m": sums[selected] / counts,
            "basin_area_km2": counts * 0.09,
        }
    )
    # Elevation is a basin-intersection DEM mean, not AgERA5 native model orography.
    table.to_csv(out / "stations.csv", index=False)
    sub = gdal.Open(str(ROOT / "data/Preprocessed/terrain/subcatchments.tif")).ReadAsArray()
    covered = basin & (sub > 0)
    pairs, n = np.unique(sub[covered].astype(np.int64) * 100000 + ids[covered], return_counts=True)
    weights = pd.DataFrame(
        {"subcatchment_id": pairs // 100000, "cell_id": pairs % 100000, "area_km2": n * 0.09}
    )
    weights["fraction"] = weights.area_km2 / weights.groupby("subcatchment_id").area_km2.transform(
        "sum"
    )
    weights["station"] = [f"ag{x:05d}" for x in weights.cell_id]
    weights.to_csv(out / "subcatchment_climate_weights.csv", index=False)
    write_json(
        REVIEW / "spatial.json",
        {
            "stations": len(table),
            "reference_basin_km2": float(basin.sum() * 0.09),
            "covered_by_positive_subcatchment_km2": float(covered.sum() * 0.09),
            "unassigned_terrain_km2": float((basin & ~covered).sum() * 0.09),
            "climate_missing_cells": 0,
            "elevation_source": "basin-intersection DEM mean; lapse disabled",
        },
    )
    return table, lat, lon


def extract_variable(key, cfg, stations, lat, lon, out):
    started = time.monotonic()
    files = sorted((ROOT / cfg["source"]).glob(f"AgERA5_v2_{key}_*/*/*.nc"))
    dates = pd.date_range(cfg["start"], cfg["end"])
    mapping = {}
    for path in files:
        match = re.search(r"_(\d{8})_", path.name)
        if not match:
            raise ValueError(f"Date absent: {path}")
        day = pd.Timestamp(match[1])
        if day in mapping:
            raise ValueError(f"Duplicate {key} date {day}")
        mapping[day] = path
    if set(mapping) != set(dates):
        raise ValueError(f"{key}: dates differ from requested complete period")
    values = np.lib.format.open_memmap(
        out / f"_{key}.npy", mode="w+", dtype="float32", shape=(len(dates), len(stations))
    )
    inventory = []
    varname, units = VARIABLES[key]
    rr, cc = stations["row"].to_numpy(), stations["column"].to_numpy()
    for i, day in enumerate(dates):
        path = mapping[day]
        with Dataset(path) as ds:
            var = ds[varname]
            if var.units != units or var.dimensions != ("time", "lat", "lon"):
                raise ValueError(f"Unexpected variable metadata: {path}")
            if not np.allclose(ds["lat"][:], lat, atol=1e-8, rtol=0) or not np.allclose(
                ds["lon"][:], lon, atol=1e-8, rtol=0
            ):
                raise ValueError(f"Grid changed: {path}")
            date = num2date(ds["time"][0], ds["time"].units, ds["time"].calendar)
            if (date.year, date.month, date.day) != (day.year, day.month, day.day):
                raise ValueError(f"Time coordinate differs: {path}")
            a = var[0][rr, cc]
            if np.ma.getmaskarray(a).any() or not np.isfinite(a).all():
                raise ValueError(f"Missing data at a selected climate cell: {path}")
            values[i] = a
            if i == 0:
                write_json(
                    REVIEW / f"{key}_metadata.json",
                    {
                        "global": {k: str(ds.getncattr(k)) for k in ds.ncattrs()},
                        "variable": {k: str(var.getncattr(k)) for k in var.ncattrs()},
                    },
                )
        inventory.append(
            {
                "variable": key,
                "date": day.strftime("%Y-%m-%d"),
                "path": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": digest(path),
            }
        )
    values.flush()
    pd.DataFrame(inventory).to_csv(REVIEW / f"{key}_files.csv", index=False)
    print(
        f"{key}: {len(dates)} days x {len(stations)} cells, {time.monotonic() - started:.1f}s",
        flush=True,
    )


def saturation(t):
    return 0.6108 * np.exp(17.27 * t / (t + 237.3))


def quality_and_convert(cfg, stations, out):
    dates = pd.date_range(cfg["start"], cfg["end"])
    raw = {k: np.load(out / f"_{k}.npy", mmap_mode="r") for k in VARIABLES}
    limits = {
        "prec": (0, 1000),
        "tmax": (183.15, 333.15),
        "tmin": (183.15, 333.15),
        "sola": (0, 60e6),
        "rhmax": (0, 100),
        "rhmin": (0, 100),
        "wind": (0, 100),
    }
    qa = {}
    flat_rows = []
    for key, a in raw.items():
        low, high = limits[key]
        bad = int(np.count_nonzero((a < low) | (a > high)))
        if bad:
            raise ValueError(f"Physical-range check failed for {key}: {bad}")
        run = np.ones(a.shape[1], np.int32)
        maximum = run.copy()
        for i in range(1, len(dates)):
            # Zero rain/radiation and saturated humidity runs can be physical.
            run = np.where(a[i] == a[i - 1], run + 1, 1)
            maximum = np.maximum(maximum, run)
            if np.any(run == 7):
                for j in np.flatnonzero(run == 7):
                    expected = (key in {"prec", "sola"} and a[i, j] == 0) or (
                        key in {"rhmax", "rhmin"} and a[i, j] in {0, 100}
                    )
                    flat_rows.append(
                        {
                            "variable": key,
                            "station": stations.station.iloc[j],
                            "start": str(dates[i - 6].date()),
                            "value": float(a[i, j]),
                            "physical_boundary_or_dry_spell": bool(expected),
                        }
                    )
        qa[key] = {
            "min": float(a.min()),
            "max": float(a.max()),
            "missing": 0,
            "invalid_range": bad,
            "longest_equal_run_days": int(maximum.max()),
        }
    failures = {
        "tmin_above_tmax": int(np.count_nonzero(raw["tmin"] > raw["tmax"])),
        "rhmin_above_rhmax": int(np.count_nonzero(raw["rhmin"] > raw["rhmax"])),
    }
    if failures["rhmin_above_rhmax"]:
        raise ValueError(str(failures))
    qa["cross_variable"] = failures
    flat = pd.DataFrame(flat_rows)
    flat.groupby(["variable", "physical_boundary_or_dry_spell"]).size().rename("runs").to_csv(
        REVIEW / "constant_run_summary.csv"
    )
    flat[~flat.physical_boundary_or_dry_spell].to_csv(REVIEW / "constant_runs.csv", index=False)
    tx, tn = raw["tmax"] - 273.15, raw["tmin"] - 273.15
    ea = (saturation(tn) * raw["rhmax"] / 100 + saturation(tx) * raw["rhmin"] / 100) / 2
    inverted = tn > tx
    ii, jj = np.where(inverted)
    midpoint = (tx[inverted].astype(np.float64) + tn[inverted]) / 2
    pd.DataFrame(
        {
            "date": dates[ii],
            "station": stations.station.to_numpy()[jj],
            "original_tmax_C": tx[inverted],
            "original_tmin_C": tn[inverted],
            "corrected_both_C": midpoint,
        }
    ).to_csv(REVIEW / "temperature_corrections.csv", index=False)
    tx[inverted] = midpoint
    tn[inverted] = midpoint
    qa["cross_variable"]["after_correction_tmin_above_tmax"] = int((tn > tx).sum())
    rh_unbounded = ea / saturation((tx + tn) / 2)
    qa["humidity_estimate"] = {
        "method": "FAO56 Eq17 ea / es(Tmean); bound [0,1]",
        "above_one": int((rh_unbounded > 1).sum()),
        "swat_below_0_01": int((rh_unbounded < 0.01).sum()),
        "swat_above_0_99": int((rh_unbounded > 0.99).sum()),
    }
    arrays = {
        "pcp": raw["prec"],
        "tmax": tx,
        "tmin": tn,
        "slr": raw["sola"] / 1e6,
        "hmd": np.clip(rh_unbounded, 0, 1),
        "wnd": raw["wind"],
    }
    with Dataset(out / "daily_climate.nc", "w") as ds:
        ds.createDimension("time", len(dates))
        ds.createDimension("station", len(stations))
        t = ds.createVariable("time", "i4", ("time",))
        t.units = "days since 2011-01-01"
        t.calendar = "standard"
        t[:] = date2num(dates.to_pydatetime(), t.units, t.calendar)
        for key in ["cell_id", "latitude", "longitude", "elevation_m", "basin_area_km2"]:
            v = ds.createVariable(key, "i4" if key == "cell_id" else "f8", ("station",))
            v[:] = stations[key].to_numpy()
        ds.station_naming = "ag + five-digit cell_id; row-major original AgERA5 grid"
        ds.source = "AgERA5 final-v2.0.0; original local-time daily labels retained"
        ds.humidity_method = (
            "FAO56 extrema-based vapor pressure / saturation(Tmean); "
            "estimate, not observed daily mean"
        )
        ds.wind_height_m = 10
        ds.elevation_lapse_applied = "none"
        for key, a in arrays.items():
            v = ds.createVariable(
                key, "f4", ("time", "station"), zlib=True, complevel=2, chunksizes=(366, 32)
            )
            v.units = UNITS[key]
            v[:] = a
            qa[key + "_output"] = {"min": float(a.min()), "max": float(a.max())}
        flag = ds.createVariable(
            "temperature_adjusted", "u1", ("time", "station"), zlib=True, chunksizes=(366, 32)
        )
        flag.long_name = "1: inverted extrema projected to their midpoint; 0: unchanged"
        flag[:] = inverted.astype(np.uint8)
    weights = stations.basin_area_km2.to_numpy(copy=True)
    weights /= weights.sum()
    basin = pd.DataFrame(
        {k: np.asarray(a, dtype=np.float64) @ weights for k, a in arrays.items()}, index=dates
    )
    basin.index.name = "date"
    basin.to_csv(REVIEW / "basin_daily.csv")
    # Fixed screening thresholds identify events; they do not clip plausible extremes.
    qa["extreme_event_counts"] = {
        "prec_gt_100mm": int((raw["prec"] > 100).sum()),
        "tmax_gt_40C": int((tx > 40).sum()),
        "tmin_lt_minus40C": int((tn < -40).sum()),
        "wind_gt_15m_s": int((raw["wind"] > 15).sum()),
    }
    write_json(REVIEW / "quality.json", qa)
    return arrays, raw


def weather_generator(cfg, stations, arrays, out):
    dates = pd.date_range(cfg["start"], cfg["end"])
    training = dates <= pd.Timestamp(cfg["wgn_end"])
    n_years = len(set(dates[training].year))
    p = arrays["pcp"]
    wet = p >= cfg["wet_day_mm"]
    records = []
    for month in range(1, 13):
        mask = training & (dates.month == month)
        data = np.asarray(p[mask], dtype=np.float64)
        mean = data.mean(axis=0)
        sd = data.std(axis=0, ddof=1)
        skew = np.mean((data - mean) ** 3, axis=0) / np.maximum(data.std(axis=0) ** 3, 1e-12)
        days = wet[mask].sum(axis=0) / n_years
        current = np.flatnonzero(mask)
        current = current[current > 0]
        prev = wet[current - 1]
        now = wet[current]
        pwd = (now & ~prev).sum(axis=0) / np.maximum((~prev).sum(axis=0), 1)
        pww = (now & prev).sum(axis=0) / np.maximum(prev.sum(axis=0), 1)
        values = {
            "tmp_max_ave": arrays["tmax"][mask].mean(axis=0),
            "tmp_min_ave": arrays["tmin"][mask].mean(axis=0),
            "tmp_max_sd": arrays["tmax"][mask].std(axis=0, ddof=1),
            "tmp_min_sd": arrays["tmin"][mask].std(axis=0, ddof=1),
            "pcp_ave": data.sum(axis=0) / n_years,
            "pcp_sd": sd,
            "pcp_skew": skew,
            "wet_dry": pwd,
            "wet_wet": pww,
            "pcp_days": days,
            "pcp_hhr": data.max(axis=0) * cfg["half_hour_daily_max_fraction"],
            "slr_ave": arrays["slr"][mask].mean(axis=0),
            "dew_ave": arrays["hmd"][mask].mean(axis=0),
            "wnd_ave": arrays["wnd"][mask].mean(axis=0),
        }
        frame = pd.DataFrame(values)
        frame.insert(0, "station", stations.station.to_numpy())
        frame.insert(1, "month", month)
        records.append(frame)
    result = pd.concat(records).sort_values(["station", "month"])
    result.to_csv(out / "wgn_monthly.csv", index=False)
    swat = out / "swat"
    swat.mkdir(exist_ok=True)
    columns = list(values)
    with (swat / "weather-wgn.cli").open("w", encoding="ascii") as stream:
        stream.write("AgERA5 WGN; half-hour rain ASSUMED, daily-max fraction scenario\n")
        for station, (_, block) in zip(
            stations.itertuples(), result.groupby("station", sort=True), strict=True
        ):
            stream.write(
                f"{station.station} {station.latitude:.6f} {station.longitude:.6f} "
                f"{station.elevation_m:.3f} {n_years}\n"
            )
            stream.write(" ".join(columns) + "\n")
            np.savetxt(stream, block[columns].to_numpy(), fmt="%.6f")
    write_json(
        out / "climate_policy.json",
        {
            "period": [cfg["start"], cfg["end"]],
            "wgn_period": [cfg["start"], cfg["wgn_end"]],
            "validation_years_excluded_from_wgn": True,
            "temperature_correction": (
                "inverted extrema projected to their midpoint; original mean preserved; "
                "original values in temperature_corrections.csv and daily archive flag"
            ),
            "wet_day_threshold_mm": cfg["wet_day_mm"],
            "pcp_hhr": (
                "scenario fraction times maximum daily precipitation in each "
                "calendar month during WGN period; NOT measured 30-minute maximum"
            ),
            "half_hour_daily_max_fraction": cfg["half_hour_daily_max_fraction"],
            "half_hour_sensitivity_fractions": [1 / 48, 0.25, 0.5, 1],
            "rain_yrs": "number of years in daily proxy record; not observed subdaily years",
            "sediment_status": (
                "requires subdaily data or explicit intensity sensitivity "
                "before scientific inference"
            ),
            "wind": "10 m directly; SWAT+ et_pot internally adjusts to canopy height",
            "humidity": (
                "FAO56 extrema vapor-pressure estimate / saturation at mean "
                "temperature; clipped 0..1; SWAT internally clips 0.01..0.99"
            ),
            "day_boundary": (
                "AgERA5 00-00 local-time product date; no re-shift; not Beijing 08:00 gauge day"
            ),
            "lapse": "disabled; basin-intersection DEM mean is not AgERA5 native orography",
            "assignment": (
                "HRU representative point samples climate_cells_300m; "
                "subcatchment overlap weights supplied; "
                "final object wst links must be checked at stage3"
            ),
            "bias_correction": "none; CMFD comparison is diagnostic, no runoff-informed correction",
            "runtime": (
                "export only needed stations into a stage3 project; all "
                "climate series supplied here are reusable"
            ),
        },
    )


def export_block(nc_path, station_records, swat, start, end):
    dates = pd.date_range(start, end)
    yd = np.column_stack([dates.year, dates.dayofyear])
    with Dataset(nc_path) as ds:
        for index, station in station_records:
            for extension, keys in [
                ("pcp", ["pcp"]),
                ("tmp", ["tmax", "tmin"]),
                ("slr", ["slr"]),
                ("hmd", ["hmd"]),
                ("wnd", ["wnd"]),
            ]:
                values = np.column_stack([yd, *[ds[k][:, index].data for k in keys]])
                path = swat / f"{station['station']}.{extension}"
                with path.open("w", encoding="ascii", newline="\n") as stream:
                    stream.write(
                        f"AgERA5 {station['station']} {extension}; local day; derived SWAT input\n"
                    )
                    stream.write("nbyr tstep lat lon elev\n")
                    stream.write(
                        f"{len(set(dates.year))} 0 {station['latitude']:.6f} "
                        f"{station['longitude']:.6f} {station['elevation_m']:.3f}\n"
                    )
                    np.savetxt(stream, values, fmt=["%d", "%d", *(["%.5f"] * len(keys))])
    return len(station_records)


def export_swat(cfg, stations, out):
    swat = out / "swat"
    swat.mkdir(exist_ok=True)
    for ext in ["pcp", "tmp", "slr", "hmd", "wnd"]:
        (swat / f"{ext}.cli").write_text(
            f"AgERA5 {ext} files\nfilename\n" + "".join(f"{s}.{ext}\n" for s in stations.station),
            encoding="ascii",
        )
    lines = ["AgERA5 virtual weather stations", "name wgn pcp tmp slr hmd wnd wnd_dir atmo_dep"]
    lines += [
        f"{s} {s} {s}.pcp {s}.tmp {s}.slr {s}.hmd {s}.wnd null null" for s in stations.station
    ]
    (swat / "weather-sta.cli").write_text("\n".join(lines) + "\n", encoding="ascii")
    records = list(enumerate(stations.to_dict("records")))
    done = 0
    with ProcessPoolExecutor(max_workers=cfg["workers"]) as pool:
        jobs = [
            pool.submit(
                export_block,
                out / "daily_climate.nc",
                records[i : i + 128],
                swat,
                cfg["start"],
                cfg["end"],
            )
            for i in range(0, len(records), 128)
        ]
        for job in as_completed(jobs):
            done += job.result()
            if done % 1024 == 0 or done == len(records):
                print(f"SWAT export {done}/{len(records)} stations", flush=True)


def cmfd_grids(template, basin, months):
    """Map CMFD onto the existing 300 m mask without moving AgERA5 cell centres."""
    datasets = {}
    files = []
    for key in ["prec", "bcpr"]:
        path = next((ROOT / "data/Climate/Data_forcing_01mo_010deg").glob(f"{key}_*.nc"))
        with Dataset(path) as ds:
            lat, lon = np.array(ds["lat"][:]), np.array(ds["lon"][:])
            if ds[key].units != "kg m-2 s-1" or ds.frequency != "mon":
                raise ValueError("Unexpected CMFD unit or frequency")
            if key == "prec":
                native = gdal.GetDriverByName("MEM").Create(
                    "", len(lon), len(lat), 1, gdal.GDT_Int32
                )
                srs = osr.SpatialReference()
                srs.ImportFromEPSG(4326)
                native.SetProjection(srs.ExportToWkt())
                dx, dy = float(lon[1] - lon[0]), float(lat[1] - lat[0])
                native.SetGeoTransform((lon[0] - dx / 2, dx, 0, lat[0] - dy / 2, 0, dy))
                native.GetRasterBand(1).WriteArray(
                    np.arange(1, len(lat) * len(lon) + 1).reshape(len(lat), len(lon))
                )
                gt = template.GetGeoTransform()
                warped = gdal.Warp(
                    "",
                    native,
                    format="MEM",
                    dstSRS=template.GetProjection(),
                    outputBounds=[
                        gt[0],
                        gt[3] + template.RasterYSize * gt[5],
                        gt[0] + template.RasterXSize * gt[1],
                        gt[3],
                    ],
                    width=template.RasterXSize,
                    height=template.RasterYSize,
                    resampleAlg="near",
                    dstNodata=0,
                )
                cm_ids = warped.ReadAsArray()
                ids, counts = np.unique(cm_ids[basin], return_counts=True)
                if 0 in ids:
                    raise ValueError("CMFD footprint does not cover basin")
                rr, cc = np.divmod(ids - 1, len(lon))
                original_lat, original_lon = lat.copy(), lon.copy()
            elif not np.array_equal(lat, original_lat) or not np.array_equal(lon, original_lon):
                raise ValueError("CMFD precipitation grids differ")
            dates = num2date(ds["time"][:], ds["time"].units, ds["time"].calendar)
            rows = {}
            for i, day in enumerate(dates):
                date = pd.Timestamp(day.year, day.month, 1)
                if date in months:
                    values = ds[key][i][rr, cc].filled(np.nan).astype(np.float64)
                    if np.any(values < 0):
                        raise ValueError("Negative CMFD precipitation")
                    if date in rows:
                        raise ValueError("Duplicate CMFD month")
                    rows[date] = values * date.days_in_month * 86400
            if set(rows) != set(months):
                raise ValueError("Incomplete CMFD comparison months")
            datasets[key] = np.stack([rows[d] for d in months])
            files.append(
                {
                    "path": str(path.relative_to(ROOT)),
                    "sha256": digest(path),
                    "global": {k: str(ds.getncattr(k)) for k in ds.ncattrs()},
                }
            )
    complete = np.ones(len(ids), bool)
    for values in datasets.values():
        complete &= np.isfinite(values).all(axis=0)
    if not complete.any():
        raise ValueError("No common complete CMFD area")
    included = np.zeros(len(lat) * len(lon) + 1, bool)
    included[ids] = complete
    common = basin & included[cm_ids]
    return datasets, files, cm_ids, ids, counts, rr, cc, complete, common


def compare_cmfd(stations, cfg):
    """Compare both products on the identical complete-data 300 m area mask."""
    out = ROOT / cfg["outputs"]
    template = gdal.Open(str(out / "climate_cells_300m.tif"))
    ag_ids = template.ReadAsArray()
    basin = ag_ids > 0
    months = pd.date_range(cfg["start"], cfg["end"], freq="MS")
    datasets, files, _, _, counts, rr, cc, complete, common = cmfd_grids(template, basin, months)
    ag_weights = np.bincount(ag_ids[common], minlength=int(stations.cell_id.max()) + 1)[
        stations.cell_id
    ]
    with Dataset(out / "daily_climate.nc") as ds:
        daily = np.asarray(ds["pcp"][:], dtype=np.float64) @ (ag_weights / ag_weights.sum())
    series = pd.Series(daily, index=pd.date_range(cfg["start"], cfg["end"])).resample("MS").sum()
    records = [
        {"date": str(d.date()), "product": "agera5", "mm": float(v)} for d, v in series.items()
    ]
    for key, values in datasets.items():
        means = np.average(values[:, complete], weights=counts[complete], axis=1)
        records += [
            {"date": str(d.date()), "product": key, "mm": float(v)}
            for d, v in zip(months, means, strict=True)
        ]
    pd.DataFrame({"row": rr, "column": cc, "area_km2": counts * 0.09, "included": complete}).to_csv(
        REVIEW / "cmfd_area_weights.csv", index=False
    )
    write_json(
        REVIEW / "comparison_domain.json",
        {
            "reference_basin_km2": float(basin.sum() * 0.09),
            "common_valid_km2": float(common.sum() * 0.09),
            "excluded_cmfd_missing_km2": float((basin & ~common).sum() * 0.09),
            "method": (
                "same 300 m basin mask for both products; "
                "exclude CMFD missing cells in any month; no gap fill"
            ),
        },
    )
    write_json(REVIEW / "cmfd_sources.json", files)
    frame = pd.DataFrame(records)
    frame.to_csv(REVIEW / "precipitation_monthly_comparison.csv", index=False)
    frame["year"] = pd.to_datetime(frame.date).dt.year
    frame.groupby(["year", "product"], as_index=False).mm.sum().to_csv(
        REVIEW / "precipitation_annual_comparison.csv", index=False
    )
    frame["month"] = pd.to_datetime(frame.date).dt.month
    frame.groupby(["month", "product"], as_index=False).mm.mean().to_csv(
        REVIEW / "precipitation_seasonality.csv", index=False
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export-only",
        action="store_true",
        help="Export current checked daily_climate.nc to SWAT text",
    )
    args = parser.parse_args()
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))["climate"]
    out = ROOT / cfg["outputs"]
    out.mkdir(parents=True, exist_ok=True)
    REVIEW.mkdir(parents=True, exist_ok=True)
    if args.export_only:
        policy = json.loads((out / "climate_policy.json").read_text(encoding="utf-8"))
        if policy["period"] != [cfg["start"], cfg["end"]]:
            raise ValueError("Export dates differ from the prepared archive")
        export_swat(cfg, pd.read_csv(out / "stations.csv"), out)
        return
    sample = next((ROOT / cfg["source"]).rglob("*.nc"))
    stations, lat, lon = spatial_setup(cfg, sample, out)
    print(f"Selected {len(stations)} climate cells including basin-edge intersections", flush=True)
    with ProcessPoolExecutor(max_workers=cfg["workers"]) as pool:
        jobs = [pool.submit(extract_variable, k, cfg, stations, lat, lon, out) for k in VARIABLES]
        for job in as_completed(jobs):
            job.result()
    arrays, raw = quality_and_convert(cfg, stations, out)
    weather_generator(cfg, stations, arrays, out)
    del arrays, raw
    # These extraction arrays are fully represented in the final source files/daily archive.
    for key in VARIABLES:
        (out / f"_{key}.npy").unlink()
    compare_cmfd(stations, cfg)
    export_swat(cfg, stations, out)
    write_json(REVIEW / "configuration.json", cfg)
    write_json(
        REVIEW / "pipeline.json",
        {
            "script_sha256": digest(Path(__file__)),
            "config_sha256": digest(ROOT / "config.yaml"),
            "stations": len(stations),
            "days": len(pd.date_range(cfg["start"], cfg["end"])),
            "status": "complete",
        },
    )
    print("Climate preprocessing complete", flush=True)


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    main()
