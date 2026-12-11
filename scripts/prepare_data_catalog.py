"""Build traceable phase-1 inventories without changing source data.

Run with the project Python; raster scanning uses two bounded worker processes.
Manual bulletin transcriptions are reviewed inputs, not automatically inferred truth.
"""

import calendar
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = DATA / "Preprocessed/hydrology"
REVIEW = ROOT / "project/data_review/stage1"
KEY_DATA = {
    "annual_observations.csv",
    "station_master.csv",
    "regional_water_use.csv",
    "reservoir_inventory.csv",
}


def canonical(name):
    return {"贵得": "贵德"}.get(name, name)


def write_csv(rows, name):
    destination = OUT if name in KEY_DATA else REVIEW
    pd.DataFrame(rows).to_csv(destination / name, index=False, encoding="utf-8-sig")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def annual_records(frame, metric, reference):
    """Retain raw values and isolate relocation years and unverified source years."""
    records = []
    for _, row in frame.iterrows():
        station = canonical(row["测站"])
        for year in range(2011, 2025):
            raw = row[str(year)]
            ref = reference[metric].get(str(year))
            value = ref["values"][reference[f"{metric}_stations"].index(station)] if ref else raw
            moved = station == "唐乃亥" and year == 2024
            verified = ref is not None
            records.append(
                {
                    "station": station,
                    "original_station": row["测站"],
                    "metric": metric,
                    "year": year,
                    "raw_value": raw,
                    "reviewed_value": value,
                    "unit": reference[metric]["unit"],
                    "value_m3_or_t": value * 1e8,
                    "annual_mean_flow_m3_s": (
                        value * 1e8 / ((366 if calendar.isleap(year) else 365) * 86400)
                        if metric == "runoff"
                        else None
                    ),
                    "corrected": bool(not np.isclose(raw, value, rtol=0, atol=1e-8)),
                    "source_verified": verified,
                    "station_relocation_year": moved,
                    "eligible_after_spatial_validation": verified and not moved,
                    "status": "hold_relocation"
                    if moved
                    else ("bulletin_verified" if verified else "pending_original_bulletin"),
                    "evidence": (
                        f"{ref['pdf_year']}公报PDF{ref['page']}页；{ref['table']}"
                        if ref
                        else "原CSV；待原公报"
                    ),
                }
            )
    return records


def missing_runs(series):
    """Missing is unknown, never zero; return inclusive positional runs."""
    missing = series.isna().to_numpy()
    bounds = np.diff(np.r_[False, missing, False].astype(int))
    return list(zip(np.flatnonzero(bounds == 1), np.flatnonzero(bounds == -1), strict=True))


def raster_profile(path_string):
    from osgeo import gdal

    gdal.UseExceptions()
    gdal.SetCacheMax(64 * 1024 * 1024)
    path = Path(path_string)
    ds = gdal.Open(str(path))
    band = ds.GetRasterBand(1)
    nodata = band.GetNoDataValue()
    count, low, high = 0, float("inf"), float("-inf")
    classes = set()
    categorical = path.name.startswith(("vegetation", "ESA_", "Copernicus_Landcover"))
    for y in range(0, ds.RasterYSize, 128):
        arr = band.ReadAsArray(0, y, ds.RasterXSize, min(128, ds.RasterYSize - y))
        valid = np.isfinite(arr)
        if nodata is not None:
            valid &= arr != nodata
        vals = arr[valid]
        if vals.size:
            count += vals.size
            low, high = min(low, float(vals.min())), max(high, float(vals.max()))
            if categorical:
                classes.update(int(v) for v in np.unique(vals))
    return {
        "path": path.relative_to(DATA).as_posix(),
        "scope": "full raster, band 1, stored values",
        "shape": [ds.RasterYSize, ds.RasterXSize],
        "transform": ds.GetGeoTransform(),
        "crs": ds.GetProjection(),
        "nodata": nodata,
        "valid_count": int(count),
        "range": [low, high] if count else None,
        "classes": sorted(classes) or None,
        "scale": band.GetScale(),
        "offset": band.GetOffset(),
        "unit": band.GetUnitType(),
        "metadata": ds.GetMetadata(),
    }


def write_regional_water_use(annual_dir, ref):
    regional = pd.read_csv(OUT / "regional_consumption_pre2011.csv").to_dict("records")
    for metric, filename, scope in [
        ("surface_consumption", "地表水供耗水流域内外2011-2024.csv", "合计"),
        ("groundwater_consumption", "地下水供耗水流域内外2011-2024.csv", "流域内"),
        ("storage_change", "大中型水库年蓄水变化量2011-2024.csv", None),
    ]:
        frame = pd.read_csv(annual_dir / filename)
        if scope is not None:
            frame = frame.loc[(frame["指标"] == "耗水量") & (frame["范围"] == scope)]
            if sorted(frame["水资源二级区"]) != sorted(ref["regions"]):
                raise ValueError(f"Missing or duplicate region in {filename}")
        for _, row in frame.iterrows():
            for year in [c for c in frame if c.isdigit()]:
                value = row[year]
                record = ref["regional_2024"][metric]
                checked = year == "2024"
                if checked:
                    expected = record["values"][ref["regions"].index(row.iloc[0])]
                    if not np.isclose(value, expected, atol=1e-8, rtol=0):
                        raise ValueError(
                            f"Regional transcription mismatch: {metric}, {row.iloc[0]}"
                        )
                regional.append(
                    {
                        "region": row.iloc[0],
                        "metric": metric,
                        "year": int(year),
                        "value": value,
                        "unit": "亿m3",
                        "verified": checked,
                        "scope_2024": record["scope"],
                        "missing": pd.isna(value),
                    }
                )
    write_csv(regional, "regional_water_use.csv")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    REVIEW.mkdir(parents=True, exist_ok=True)
    paths = sorted(
        p
        for folder in ["Climate", "DEM", "LCLU", "Soil", "Hydrology"]
        for p in (DATA / folder).rglob("*")
        if p.is_file()
    )
    inventory = []
    for path in paths:
        stat = path.stat()
        inventory.append(
            {
                "path": path.relative_to(DATA).as_posix(),
                "bytes": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
                "sha256": digest(path) if path.suffix.lower() in {".csv", ".pdf", ".txt"} else "",
            }
        )
    write_csv(inventory, "file_inventory.csv")
    print(f"Inventoried {len(paths)} source files", flush=True)
    ref = json.loads((REVIEW / "reference_transcription.json").read_text(encoding="utf-8"))
    annual_dir = DATA / "Hydrology/黄河水文年报"
    daily_dir = DATA / "Hydrology/黄河水文站逐日数据"
    annual = []
    for metric, filename in [
        ("runoff", "实测年径流量2011-2024.csv"),
        ("sediment", "输沙量2011-2024.csv"),
    ]:
        annual.extend(annual_records(pd.read_csv(annual_dir / filename), metric, ref))
    write_csv(annual, "annual_observations.csv")
    write_csv([r for r in annual if r["corrected"]], "annual_corrections.csv")
    stations = {}
    for _, row in pd.read_csv(daily_dir / "站名与河名对应关系.csv").iterrows():
        name = canonical(row["站名"])
        stations[name] = {
            "station": name,
            "source_name": row["站名"],
            "river": row["河名"],
            "longitude": row["经度"],
            "latitude": row["纬度"],
        }
    for filename in ["测站控制面积.csv", "输沙量2011-2024.csv"]:
        for _, row in pd.read_csv(annual_dir / filename).iterrows():
            name = canonical(row["测站"])
            item = stations.setdefault(
                name,
                {
                    "station": name,
                    "source_name": row["测站"],
                    "river": "黄河",
                    "longitude": row["X"],
                    "latitude": row["Y"],
                },
            )
            item["area_km2"] = row["控制面积(平方千米)"]
    order = [
        "唐乃亥",
        "贵德",
        "兰州",
        "下河沿",
        "石嘴山",
        "头道拐",
        "龙门",
        "潼关",
        "三门峡",
        "小浪底",
        "花园口",
        "高村",
        "艾山",
        "利津",
    ]
    for name, item in stations.items():
        item.update(
            {
                "coordinate_crs": "未声明；不得直接视为已核实WGS84",
                "kind": "reservoir_record"
                if any(s in name for s in ["蓄水", "入库", "出库"])
                else "gauge",
                "area_validity": "2024-07-31以前旧址" if name == "唐乃亥" else "来源年份待核",
                "coordinate_status": "missing"
                if pd.isna(item["longitude"])
                else "pending_validation",
                "annual_runoff_unit": "亿m3/年",
                "annual_sediment_unit": "亿t/年（悬移质）",
                "daily_semantics": "按早8时定时水情使用；不是正式日均；年评价用公报",
            }
        )
        if name in order:
            idx = order.index(name)
            item["upstream_in_selected_mainstem_stations"] = order[idx - 1] if idx else ""
            item["downstream_in_selected_mainstem_stations"] = (
                order[idx + 1] if idx + 1 < len(order) else ""
            )
        records = [r for r in annual if r["station"] == name]
        item["annual_years"] = "2011-2024" if records else ""
        item["annual_quality"] = "2021-2024公报核对；唐乃亥2024隔离" if records else "无年表"
    profiles, yearly, gaps, flags, schemas = [], [], [], [], []
    for filename in [
        "流量_立方米每秒.csv",
        "含沙量_千克每立方米.csv",
        "水位_米.csv",
        "蓄水量_亿立方米.csv",
    ]:
        frame = pd.read_csv(daily_dir / filename)
        dates = pd.to_datetime(frame.iloc[:, 0], errors="raise")
        if dates.duplicated().any() or not dates.is_monotonic_increasing:
            raise ValueError(f"Duplicate or unordered date axis: {filename}")
        full_axis = pd.date_range(dates.min(), dates.max())
        frame.index = dates
        frame = frame.iloc[:, 1:].reindex(full_axis)
        schemas.append(
            {
                "file": filename,
                "dates": len(frame),
                "stations": len(frame.columns),
                "valid": int(frame.notna().sum().sum()),
                "all_missing_days": int(frame.isna().all(axis=1).sum()),
                "axis_start": str(full_axis[0].date()),
                "axis_end": str(full_axis[-1].date()),
            }
        )
        for name in frame:
            series = pd.to_numeric(frame[name], errors="raise")
            valid = series.dropna()
            runs = missing_runs(series)
            profiles.append(
                {
                    "station": name,
                    "file": filename,
                    "total_days": len(series),
                    "valid_days": len(valid),
                    "missing_days": int(series.isna().sum()),
                    "first_valid": str(valid.index.min().date()) if len(valid) else "",
                    "last_valid": str(valid.index.max().date()) if len(valid) else "",
                    "minimum": valid.min(),
                    "maximum": valid.max(),
                    "longest_missing_days": max((end - start for start, end in runs), default=0),
                    "time_semantics": "fixed_time_report_not_daily_mean",
                    "integration_allowed": False,
                }
            )
            for start, end in runs:
                gaps.append(
                    {
                        "station": name,
                        "file": filename,
                        "start": str(series.index[start].date()),
                        "end": str(series.index[end - 1].date()),
                        "days": int(end - start),
                    }
                )
            for year, values in series.groupby(series.index.year):
                expected = 366 if calendar.isleap(year) else 365
                yearly.append(
                    {
                        "station": name,
                        "file": filename,
                        "year": year,
                        "valid_days": int(values.count()),
                        "axis_days": len(values),
                        "calendar_days": expected,
                        "calendar_coverage": values.count() / expected,
                    }
                )
            negative = series < 0
            # Conservative screening, not a hydrologic validity test or deletion rule.
            prior = series.shift(1)
            jump = (
                (prior > 0)
                & (series > 0)
                & ((series / prior >= 5) | (prior / series >= 5))
                & ((series - prior).abs() > valid.quantile(0.95))
            )
            checks = [("negative_review", negative), ("jump_candidate", jump)]
            if filename == "水位_米.csv":
                checks.append(("level_step_over_5m_review", (series - prior).abs() > 5))
            for code, mask in checks:
                for date in series.index[mask]:
                    flags.append(
                        {
                            "station": name,
                            "file": filename,
                            "date": str(date.date()),
                            "value": series.loc[date],
                            "flag": code,
                            "action": "retain; manual review, no automatic correction",
                        }
                    )
    for name, item in stations.items():
        available = [r for r in profiles if r["station"] == name and r["valid_days"]]
        item["daily_first_valid"] = min((r["first_valid"] for r in available), default="")
        item["daily_last_valid"] = max((r["last_valid"] for r in available), default="")
        item["daily_quality_details"] = "daily_station_quality.csv; daily_year_coverage.csv"
    write_csv(stations.values(), "station_master.csv")
    write_csv(profiles, "daily_station_quality.csv")
    write_csv(yearly, "daily_year_coverage.csv")
    write_csv(gaps, "daily_missing_intervals.csv")
    write_csv(flags, "daily_quality_flags.csv")
    write_csv(schemas, "daily_file_summary.csv")
    write_regional_water_use(annual_dir, ref)
    write_csv(
        [
            {
                **r,
                "unit": "亿m3",
                "source": ref["reservoir_source"],
                "capacity_and_rules": "待补；实测蓄水量不能代替库容曲线和调度规则",
            }
            for r in ref["reservoirs_2024"]
        ],
        "reservoir_inventory.csv",
    )
    print("Observation inventories complete; scanning rasters with two processes", flush=True)
    raster_paths = [str(p) for p in paths if p.suffix.lower() in {".tif", ".bil"}]
    with ProcessPoolExecutor(max_workers=2) as pool:
        rasters = list(pool.map(raster_profile, raster_paths))
    (REVIEW / "raster_profiles.json").write_text(
        json.dumps(rasters, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    changed = []
    for item in inventory:
        path = DATA / item["path"]
        if (
            path.stat().st_size != item["bytes"]
            or path.stat().st_mtime_ns != item["mtime_ns"]
            or item["sha256"]
            and digest(path) != item["sha256"]
        ):
            changed.append(item["path"])
    if changed:
        raise ValueError(f"Source changed during audit: {changed}")
    summary = {
        "review_date": "2026-11-29",
        "source_files": len(paths),
        "source_bytes": sum(r["bytes"] for r in inventory),
        "source_unchanged": True,
        "source_check": "size+mtime all files; SHA256 CSV/PDF/TXT",
        "stations": len(stations),
        "annual_records": len(annual),
        "annual_verified": sum(r["source_verified"] for r in annual),
        "annual_corrected": sum(r["corrected"] for r in annual),
        "daily_flag_count": len(flags),
        "raster_count": len(rasters),
    }
    (REVIEW / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
