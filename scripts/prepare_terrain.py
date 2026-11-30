"""Prepare Yellow River terrain with HydroRIVERS and lake constraints.

Run in the project GDAL environment. Physical elevations and slopes are kept
separate from the DEM conditioned for routing. Review records go to project/.
"""

import argparse
import hashlib
import json
import os
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
import psutil
import shapely
import yaml
from osgeo import gdal, ogr, osr
from scipy.ndimage import distance_transform_edt
from shapely.strtree import STRtree

ROOT = Path(__file__).resolve().parents[1]
NODATA = -9999
CREATION = ["TILED=YES", "COMPRESS=DEFLATE", "BIGTIFF=IF_SAFER", "NUM_THREADS=4"]
gdal.UseExceptions()
ogr.UseExceptions()


def srs(definition):
    result = osr.SpatialReference()
    result.SetFromUserInput(definition)
    result.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return result


def json_write(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")


def raster_write(path, array, template, dtype=None, nodata=NODATA):
    dtype = dtype or gdal.GDT_Float32
    ds = gdal.GetDriverByName("GTiff").Create(
        str(path), template.RasterXSize, template.RasterYSize, 1, dtype, CREATION
    )
    ds.SetProjection(template.GetProjection())
    ds.SetGeoTransform(template.GetGeoTransform())
    band = ds.GetRasterBand(1)
    band.SetNoDataValue(nodata)
    band.WriteArray(array)
    ds.FlushCache()
    ds = None


def read_vector(path, target):
    ds = ogr.Open(str(path))
    layer = ds.GetLayer(0)
    source = layer.GetSpatialRef()
    if source is None:
        raise ValueError(f"Vector CRS missing: {path}")
    source.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    transform = osr.CoordinateTransformation(source, target)
    result = []
    for feature in layer:
        geometry = feature.GetGeometryRef().Clone()
        geometry.Transform(transform)
        shape = shapely.from_wkb(bytes(geometry.ExportToWkb()))
        repaired = not shape.is_valid
        if repaired:
            shape = shapely.make_valid(shape)
        if shape.is_empty:
            raise ValueError(f"Empty geometry {path}, FID {feature.GetFID()}")
        result.append({**feature.items(), "geometry": shape, "geom_fixed": int(repaired)})
    return result, source.ExportToWkt()


def vector_layer(ds, name, records, target, geometry_type):
    if ds.GetLayerByName(name):
        ds.DeleteLayer(name)
    layer = ds.CreateLayer(name, target, geometry_type)
    keys = sorted(set().union(*(set(r) for r in records)) - {"geometry"})
    for key in keys:
        values = [r[key] for r in records if r.get(key) is not None]
        value = values[0] if values else ""
        kind = (
            ogr.OFTInteger64
            if isinstance(value, (int, np.integer, bool))
            else (ogr.OFTReal if isinstance(value, (float, np.floating)) else ogr.OFTString)
        )
        layer.CreateField(ogr.FieldDefn(key, kind))
    layer.StartTransaction()
    for row in records:
        feature = ogr.Feature(layer.GetLayerDefn())
        for key in keys:
            value = row.get(key)
            if isinstance(value, (float, np.floating)) and not np.isfinite(value):
                continue
            if value is not None:
                if isinstance(value, (np.integer, bool)):
                    value = int(value)
                if isinstance(value, np.floating):
                    value = float(value)
                feature.SetField(key, value)
        feature.SetGeometry(ogr.CreateGeometryFromWkb(row["geometry"].wkb))
        layer.CreateFeature(feature)
    layer.CommitTransaction()
    return layer


def rasterize(layer, template, attribute=None, dtype=gdal.GDT_Int32):
    ds = gdal.GetDriverByName("MEM").Create(
        "", template.RasterXSize, template.RasterYSize, 1, dtype
    )
    ds.SetGeoTransform(template.GetGeoTransform())
    ds.SetProjection(template.GetProjection())
    layer.ResetReading()
    options = [f"ATTRIBUTE={attribute}"] if attribute else []
    gdal.RasterizeLayer(ds, [1], layer, burn_values=[1], options=options)
    return ds.ReadAsArray()


def run_taudem(name, arguments, outputs, cfg, review):
    executable = Path(cfg["taudem_directory"]) / (name + ".exe")
    command = [cfg["mpiexec"], "-n", str(cfg["processes"]), str(executable), *map(str, arguments)]
    started = time.monotonic()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["GDAL_NUM_THREADS"] = "1"
    env["PROJ_LIB"] = str(ROOT / ".venv/Library/share/proj")
    peak = 0
    log_path = review / (name + "_" + outputs[0].stem + ".log")
    with log_path.open("w", encoding="utf-8") as log:
        log.write(subprocess.list2cmdline(command) + "\n")
        log.flush()
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
        while process.poll() is None:
            try:
                children = psutil.Process(process.pid).children(recursive=True)
                peak = max(peak, sum(p.memory_info().rss for p in children if p.is_running()))
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
            if time.monotonic() - started > cfg["timeout_seconds"]:
                for child in psutil.Process(process.pid).children(recursive=True):
                    child.kill()
                process.kill()
                process.wait()
                raise TimeoutError(f"{name}; see {log_path}")
            time.sleep(0.5)
    result = {
        "command": command,
        "seconds": time.monotonic() - started,
        "peak_child_rss_mb": peak / 1024**2,
        "exit_code": process.returncode,
    }
    json_write(log_path.with_suffix(".json"), result)
    if process.returncode or not all(p.exists() and p.stat().st_size > 0 for p in outputs):
        raise RuntimeError(f"{name} failed: {log_path.read_text(encoding='utf-8')[-3000:]}")
    print(
        f"{name}: {result['seconds']:.1f}s; peak child RSS {result['peak_child_rss_mb']:.0f}MiB",
        flush=True,
    )
    return result


def prepare(cfg, out, review):
    target = srs(cfg["projection"])
    rivers, river_crs = read_vector(ROOT / cfg["rivers"], target)
    lakes, lake_crs = read_vector(ROOT / cfg["lakes"], target)
    basin, basin_crs = read_vector(ROOT / cfg["boundary"], target)
    rivers.sort(key=lambda r: r["UPLAND_SKM"])
    lookup = {r["HYRIV_ID"]: r for r in rivers}
    if len(lookup) != len(rivers):
        raise ValueError("HydroRIVERS IDs are not unique")
    # Check source directed graph without relying on numeric ID ordering.
    done = set()
    for start in lookup:
        path, node = set(), start
        while node in lookup and node not in done:
            if node in path:
                raise ValueError(f"HydroRIVERS cycle at {node}")
            path.add(node)
            node = lookup[node]["NEXT_DOWN"]
        done.update(path)
    tree = STRtree([r["geometry"] for r in rivers])
    for row in lakes:
        row["lake_id"] = row["OBJECTID"]
        hits = tree.query(row["geometry"], predicate="intersects")
        linked = [rivers[i] for i in hits]
        row["area_km2"] = row["geometry"].area / 1e6
        row["river_count"] = len(linked)
        row["endorheic_reaches"] = sum(r["ENDORHEIC"] == 1 for r in linked)
        row["lake_role"] = (
            "endorheic"
            if linked and all(r["ENDORHEIC"] == 1 for r in linked)
            else "river_connected"
            if linked
            else "no_mapped_connection"
        )
        row["HYRIV_IDs"] = ",".join(str(r["HYRIV_ID"]) for r in linked)
    gpkg = out / "hydrography.gpkg"
    if gpkg.exists():
        gpkg.unlink()
    ds = ogr.GetDriverByName("GPKG").CreateDataSource(str(gpkg))
    river_layer = vector_layer(ds, "hydrorivers", rivers, target, ogr.wkbUnknown)
    lake_layer = vector_layer(ds, "lakes", lakes, target, ogr.wkbUnknown)
    basin_layer = vector_layer(ds, "reference_boundary", basin, target, ogr.wkbUnknown)
    dem_path = out / "dem_300m.tif"
    print("Reprojecting full source DEM (no boundary clipping)", flush=True)
    dem = gdal.Warp(
        str(dem_path),
        str(ROOT / cfg["dem"]),
        dstSRS=target.ExportToWkt(),
        xRes=cfg["resolution_m"],
        yRes=cfg["resolution_m"],
        targetAlignedPixels=True,
        resampleAlg="average",
        outputType=gdal.GDT_Float32,
        dstNodata=NODATA,
        multithread=True,
        warpMemoryLimit=512,
        warpOptions=["NUM_THREADS=4"],
        creationOptions=CREATION,
    )
    dem.FlushCache()
    z = dem.ReadAsArray()
    valid = (z != NODATA) & np.isfinite(z)
    river_ids = rasterize(river_layer, dem, "HYRIV_ID")
    lake_ids = rasterize(lake_layer, dem, "lake_id")
    basin_mask = rasterize(basin_layer, dem, dtype=gdal.GDT_Byte)
    gt = dem.GetGeoTransform()
    conditioned = z.copy()
    depmask = np.zeros(z.shape, np.int16)
    # Lake water-surface flattening for routing only; not measured lake levels.
    for row in lakes:
        xmin, ymin, xmax, ymax = row["geometry"].bounds
        c0 = max(0, int((xmin - gt[0]) / gt[1]) - 1)
        c1 = min(z.shape[1], int((xmax - gt[0]) / gt[1]) + 2)
        r0 = max(0, int((gt[3] - ymax) / -gt[5]) - 1)
        r1 = min(z.shape[0], int((gt[3] - ymin) / -gt[5]) + 2)
        sl = np.s_[r0:r1, c0:c1]
        mask = (lake_ids[sl] == row["lake_id"]) & valid[sl]
        row["grid_cells"] = int(mask.sum())
        if mask.any():
            level = float(np.percentile(z[sl][mask], cfg["lake_level_percentile"]))
            conditioned[sl][mask] = level
            row["routing_level_m"] = level
            row["source_p10_m"] = float(np.percentile(z[sl][mask], 10))
            row["source_p90_m"] = float(np.percentile(z[sl][mask], 90))
            if row["lake_role"] == "endorheic":
                # Only documented endorheic networks justify a protected sink.
                rr, cc = np.where(mask)
                i = int(np.argmin(z[sl][mask]))
                depmask[r0 + rr[i], c0 + cc[i]] = 1
    burn = (river_ids > 0) & valid
    conditioned[burn] -= cfg["burn_depth_m"]
    # Also protect mapped endorheic river terminals even outside mapped lake polygons.
    for row in rivers:
        if row["ENDORHEIC"] == 1 and row["NEXT_DOWN"] == 0:
            line = row["geometry"]
            if line.geom_type == "MultiLineString":
                line = list(line.geoms)[-1]
            x, y = line.coords[-1][:2]
            c, r = int((x - gt[0]) / gt[1]), int((y - gt[3]) / gt[5])
            if 0 <= r < z.shape[0] and 0 <= c < z.shape[1] and valid[r, c]:
                depmask[r, c] = 1
    raster_write(out / "river_ids.tif", river_ids, dem, gdal.GDT_Int32, 0)
    raster_write(out / "lake_ids.tif", lake_ids, dem, gdal.GDT_Int16, 0)
    raster_write(out / "depression_mask.tif", depmask, dem, gdal.GDT_Int16, 0)
    raster_write(out / "dem_conditioned.tif", conditioned, dem)
    gdal.DEMProcessing(
        str(out / "slope_degrees.tif"),
        dem,
        "slope",
        format="GTiff",
        creationOptions=CREATION,
        computeEdges=True,
    )
    vector_layer(ds, "lakes", lakes, target, ogr.wkbUnknown)
    ds = None
    report = {
        "source_crs": {"rivers": river_crs, "lakes": lake_crs, "boundary": basin_crs},
        "river_count": len(rivers),
        "lake_count": len(lakes),
        "grid_shape": z.shape,
        "grid_transform": gt,
        "grid_valid_cells": int(valid.sum()),
        "reference_basin_missing_cells": int(((basin_mask == 1) & ~valid).sum()),
        "negative_cells_in_reference_basin": int(((basin_mask == 1) & valid & (z < 0)).sum()),
        "basin_elevation_range": [
            float(z[(basin_mask == 1) & valid].min()),
            float(z[(basin_mask == 1) & valid].max()),
        ],
        "burned_cells": int(burn.sum()),
        "protected_sink_cells": int((depmask == 1).sum()),
        "source_links_to_missing_downstream": [
            r["HYRIV_ID"] for r in rivers if r["NEXT_DOWN"] and r["NEXT_DOWN"] not in lookup
        ],
        "lake_roles": pd.Series([r["lake_role"] for r in lakes]).value_counts().to_dict(),
        "lakes_without_grid_cell": [r["lake_id"] for r in lakes if not r["grid_cells"]],
        "lake_grid_count": int((lake_ids > 0).sum()),
    }
    json_write(review / "preparation.json", report)
    pd.DataFrame([{k: v for k, v in r.items() if k != "geometry"} for r in lakes]).to_csv(
        review / "lake_processing.csv", index=False, encoding="utf-8-sig"
    )
    print(json.dumps(report, ensure_ascii=False, default=str), flush=True)


def route(cfg, out, review):
    fel, p, slope = out / "dem_filled.tif", out / "flow_direction.tif", out / "routing_slope.tif"
    run_taudem(
        "PitRemove",
        ["-z", out / "dem_conditioned.tif", "-depmask", out / "depression_mask.tif", "-fel", fel],
        [fel],
        cfg,
        review,
    )
    run_taudem("D8FlowDir", ["-fel", fel, "-p", p, "-sd8", slope], [p, slope], cfg, review)
    # Routing-only slope is not a physical HRU slope and is not reused.
    slope.unlink()
    ad8, strict = out / "contributing_cells.tif", review / "_area_edge_check.tif"
    run_taudem("AreaD8", ["-p", p, "-ad8", ad8, "-nc"], [ad8], cfg, review)
    run_taudem("AreaD8", ["-p", p, "-ad8", strict], [strict], cfg, review)
    area_ds = gdal.Open(str(ad8))
    a = area_ds.ReadAsArray()
    checked = gdal.Open(str(strict))
    edge = (checked.ReadAsArray() == checked.GetRasterBand(1).GetNoDataValue()) & (a > 0)
    raster_write(out / "edge_contamination.tif", edge.astype(np.uint8), area_ds, gdal.GDT_Byte, 255)
    checked = None
    strict.unlink()
    stream = ((a * cfg["resolution_m"] ** 2 / 1e6) >= cfg["channel_threshold_km2"]).astype(np.int16)
    raster_write(out / "channels.tif", stream, area_ds, gdal.GDT_Int16, -1)
    network(cfg, out, review)


def network(cfg, out, review):
    """Use the installed TauDEM's Shapefile writer, then convert to GeoPackage."""
    fel, p, ad8 = (
        out / name for name in ("dem_filled.tif", "flow_direction.tif", "contributing_cells.tif")
    )
    order, watershed = out / "stream_order.tif", out / "subcatchments.tif"
    run_taudem(
        "StreamNet",
        [
            "-fel",
            fel,
            "-p",
            p,
            "-ad8",
            ad8,
            "-src",
            out / "channels.tif",
            "-ord",
            order,
            "-tree",
            review / "network_tree.dat",
            "-coord",
            review / "network_coordinates.dat",
            "-net",
            review / "channels.shp",
            "-w",
            watershed,
        ],
        [order, watershed, review / "channels.shp"],
        cfg,
        review,
    )
    converted = gdal.VectorTranslate(
        str(out / "channels.gpkg"), str(review / "channels.shp"), format="GPKG"
    )
    if converted is None:
        raise RuntimeError("Channel conversion failed")
    converted = None


def named_river_paths(table, rivers, transform):
    """Infer named corridors from supplied station river names and directed topology.

    Anchor coordinates pick a source reach, never optimize against observed area.
    Tributaries stop at their receiving river; Yi and Luo split at their confluence.
    """
    lookup = {r["HYRIV_ID"]: r for r in rivers}
    tree = STRtree([r["geometry"] for r in rivers])

    def trace(node, stop=()):
        result, seen = [], set()
        while node in lookup and node not in stop:
            if node in seen:
                raise ValueError("Cycle in station river corridor")
            seen.add(node)
            result.append(node)
            node = lookup[node]["NEXT_DOWN"]
        return result

    paths = {"黄河": trace(40494177)}
    anchors = [
        ("渭河", "咸阳", "黄河"),
        ("泾河", "张家山", "渭河"),
        ("北洛河", "状头", "渭河"),
        ("汾河", "河津", "黄河"),
        ("洛河", "卢氏", "黄河"),
        ("伊河", "东湾", "黄河"),
        ("沁河", "五龙口", "黄河"),
        ("丹河", "山路坪", "沁河"),
        ("大汶河", "戴村坝", "黄河"),
    ]
    evidence = []
    for river, name, parent in anchors:
        row = table.loc[table.station == name].iloc[0]
        x, y, _ = transform.TransformPoint(row.longitude, row.latitude)
        point = shapely.Point(x, y)
        ref = rivers[int(tree.nearest(point))]
        paths[river] = trace(ref["HYRIV_ID"], set(paths[parent]))
        evidence.append(
            {
                "river": river,
                "anchor": name,
                "HYRIV_ID": ref["HYRIV_ID"],
                "distance_m": point.distance(ref["geometry"]),
                "method": "nearest source reach at named upstream station + NEXT_DOWN",
            }
        )
    shared = set(paths["伊河"]) & set(paths["洛河"])
    if not shared:
        raise ValueError("Named Yi/Luo corridors do not share a mapped confluence")
    paths["伊洛河"] = [node for node in paths["洛河"] if node in shared]
    paths["伊河"] = [node for node in paths["伊河"] if node not in shared]
    paths["洛河"] = [node for node in paths["洛河"] if node not in shared]
    return {name: [lookup[node] for node in nodes] for name, nodes in paths.items()}, evidence


def stations(cfg, out, review):
    target = srs(cfg["projection"])
    transform = osr.CoordinateTransformation(srs("EPSG:4326"), target)
    rivers, _ = read_vector(ROOT / cfg["rivers"], target)
    table = pd.read_csv(ROOT / "data/Preprocessed/hydrology/station_master.csv")
    relation = pd.read_csv(ROOT / cfg["station_rivers"]).set_index("站名")
    for idx, row in table.iterrows():
        if row.station in relation.index:
            supplied = relation.loc[row.station]
            table.loc[idx, ["river", "longitude", "latitude"]] = [
                supplied["河名"],
                supplied["经度"],
                supplied["纬度"],
            ]
    corridors, evidence = named_river_paths(table, rivers, transform)
    json_write(review / "river_name_anchors.json", evidence)
    lake_rows, _ = read_vector(ROOT / cfg["lakes"], target)
    lake_tree = STRtree([r["geometry"] for r in lake_rows])
    area_ds = gdal.Open(str(out / "contributing_cells.tif"))
    area = area_ds.ReadAsArray() * cfg["resolution_m"] ** 2 / 1e6
    edge = gdal.Open(str(out / "edge_contamination.tif")).ReadAsArray()
    ids = gdal.Open(str(out / "river_ids.tif")).ReadAsArray()
    gt = area_ds.GetGeoTransform()
    points, records = [], []
    for number, row in enumerate(table.itertuples(), 1):
        base = {
            "id": number,
            "station": row.station,
            "river": row.river,
            "source_lon": row.longitude,
            "source_lat": row.latitude,
            "reference_area_km2": row.area_km2,
            "coordinate_crs_assumption": "source lon/lat treated as WGS84",
        }
        if not np.isfinite(row.longitude) or not np.isfinite(row.latitude):
            records.append({**base, "status": "missing_coordinates"})
            continue
        x, y, _ = transform.TransformPoint(row.longitude, row.latitude)
        point = shapely.Point(x, y)
        if "蓄水量" in row.station:
            lake = lake_rows[int(lake_tree.nearest(point))]
            distance = point.distance(lake["geometry"])
            record = {
                **base,
                "lake_id": lake["OBJECTID"],
                "lake_distance_m": distance,
                "status": "lake_state_record"
                if distance <= cfg["station_search_m"]
                else "lake_location_review",
            }
            records.append(record)
            points.append({**record, "geometry": point})
            continue
        network = corridors[row.river]
        tree = STRtree([r["geometry"] for r in network])
        ref = network[int(tree.nearest(point))]
        line = ref["geometry"]
        projected = line.interpolate(line.project(point))
        xc, yr = int((projected.x - gt[0]) / gt[1]), int((projected.y - gt[3]) / gt[5])
        radius = int(cfg["station_search_m"] / gt[1])
        r0, r1 = max(0, yr - radius), min(area.shape[0], yr + radius + 1)
        c0, c1 = max(0, xc - radius), min(area.shape[1], xc + radius + 1)
        correct_river = np.isin(ids[r0:r1, c0:c1], [r["HYRIV_ID"] for r in network])
        # The DEM channel can deviate from the coarser HydroRIVERS centerline.
        # Require proximity to the named corridor AND comparable upstream scale;
        # never use the observed station control area to choose the pixel.
        distance = distance_transform_edt(~correct_river) * gt[1]
        local_area = area[r0:r1, c0:c1]
        plausible = (local_area >= max(cfg["channel_threshold_km2"], ref["UPLAND_SKM"] * 0.5)) & (
            local_area <= ref["UPLAND_SKM"] * 2
        )
        candidates = correct_river & plausible
        fallback = not candidates.any()
        if fallback and correct_river.any():
            candidates = (distance <= 2 * gt[1]) & plausible
        rr, cc = np.where(candidates)
        if not len(rr):
            records.append({**base, "status": "no_stream_candidate_on_named_river"})
            continue
        rr, cc = rr + r0, cc + c0
        xx, yy = gt[0] + (cc + 0.5) * gt[1], gt[3] + (rr + 0.5) * gt[5]
        i = int(np.argmin((xx - x) ** 2 + (yy - y) ** 2))
        r, c = int(rr[i]), int(cc[i])
        measured = float(area[r, c])
        error = (measured / row.area_km2 - 1) * 100
        record = {
            **base,
            "HYRIV_ID": ref["HYRIV_ID"],
            "source_upstream_area_km2": ref["UPLAND_SKM"],
            "corridor_offset_m": float(distance[r - r0, c - c0]),
            "corridor_buffer_fallback": int(fallback),
            "reference_area_km2": row.area_km2,
            "dem_area_km2": measured,
            "area_error_pct": error,
            "snap_distance_m": float(np.hypot(xx[i] - x, yy[i] - y)),
            "edge_contaminated": int(edge[r, c] == 1),
            "row": r,
            "col": c,
            "snap_x": float(xx[i]),
            "snap_y": float(yy[i]),
            "status": "review"
            if abs(error) > 5
            or fallback
            or edge[r, c]
            or float(np.hypot(xx[i] - x, yy[i] - y)) > cfg["station_search_m"]
            else "area_check_passed"
            if np.isfinite(error)
            else "river_match_no_reference_area",
            "coordinate_crs_assumption": "source lon/lat treated as WGS84",
            "site_epoch": "old site through 2024-07-31" if row.station == "唐乃亥" else "source",
        }
        records.append(record)
        points.append({**record, "geometry": shapely.Point(float(xx[i]), float(yy[i]))})
    ds = ogr.Open(str(out / "hydrography.gpkg"), 1)
    vector_layer(ds, "station_candidates", points, target, ogr.wkbPoint)
    vector_layer(ds, "yellow_mainstem", corridors["黄河"], target, ogr.wkbUnknown)
    named = [{**r, "assigned_river": name} for name, network in corridors.items() for r in network]
    vector_layer(ds, "named_river_corridors", named, target, ogr.wkbUnknown)
    ds = None
    pd.DataFrame(records).to_csv(out / "station_outlets.csv", index=False, encoding="utf-8-sig")
    # TauDEM GageWatershed's old executable accepts a shapefile only.
    outlet_path = review / "pilot_outlet.shp"
    if outlet_path.exists():
        ogr.GetDriverByName("ESRI Shapefile").DeleteDataSource(str(outlet_path))
    ds = ogr.GetDriverByName("ESRI Shapefile").CreateDataSource(str(outlet_path))
    pilot = next(r for r in points if r["station"] == "唐乃亥")
    vector_layer(
        ds, "pilot_outlet", [{"id": 1, "geometry": pilot["geometry"]}], target, ogr.wkbPoint
    )
    ds = None
    gw = out / "tangnaihai_catchment.tif"
    run_taudem(
        "GageWatershed",
        ["-p", out / "flow_direction.tif", "-o", outlet_path, "-gw", gw],
        [gw],
        cfg,
        review,
    )
    watershed = gdal.Open(str(gw))
    values = watershed.ReadAsArray()
    pilot_area = int((values == 1).sum()) * cfg["resolution_m"] ** 2 / 1e6
    if abs(pilot_area - pilot["dem_area_km2"]) > cfg["resolution_m"] ** 2 / 1e6 * 2:
        raise ValueError("Pilot delineation and contributing area do not agree")
    ds = ogr.Open(str(out / "hydrography.gpkg"), 1)
    if ds.GetLayerByName("tangnaihai_catchment"):
        ds.DeleteLayer("tangnaihai_catchment")
    layer = ds.CreateLayer("tangnaihai_catchment", target, ogr.wkbPolygon)
    layer.CreateField(ogr.FieldDefn("id", ogr.OFTInteger))
    band = watershed.GetRasterBand(1)
    gdal.Polygonize(band, band.GetMaskBand(), layer, 0)
    ds = None
    pd.DataFrame(records).to_csv(
        review / "station_area_check.csv", index=False, encoding="utf-8-sig"
    )
    print(
        pd.DataFrame(records)[["station", "dem_area_km2", "area_error_pct", "status"]].to_string(
            index=False
        ),
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--step", choices=["all", "prepare", "route", "network", "stations"], default="all"
    )
    args = parser.parse_args()
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))["terrain"]
    out, review = ROOT / cfg["outputs"], ROOT / "project/data_review/terrain"
    out.mkdir(parents=True, exist_ok=True)
    review.mkdir(parents=True, exist_ok=True)
    gdal.SetCacheMax(256 * 1024**2)
    gdal.SetConfigOption("OGR_CT_FORCE_TRADITIONAL_GIS_ORDER", "YES")
    gdal.SetConfigOption("GDAL_DATA", str(ROOT / ".venv/Library/share/gdal"))
    started = time.monotonic()
    json_write(review / "configuration.json", cfg)
    if args.step in {"all", "prepare"}:
        prepare(cfg, out, review)
    if args.step in {"all", "route"}:
        route(cfg, out, review)
    if args.step == "network":
        network(cfg, out, review)
    if args.step in {"all", "stations"}:
        stations(cfg, out, review)
    manifest = []
    sources = [
        ROOT / cfg["dem"],
        ROOT / cfg["rivers"],
        ROOT / cfg["lakes"],
        ROOT / cfg["boundary"],
        ROOT / cfg["station_rivers"],
        ROOT / "data/Preprocessed/hydrology/station_master.csv",
        ROOT / "scripts/prepare_terrain.py",
        ROOT / "config.yaml",
    ]
    for path in list(sources):
        if path.suffix == ".shp":
            sources.extend(path.with_suffix(ext) for ext in (".dbf", ".shx", ".prj"))
    for path in sources:
        with path.open("rb") as stream:
            checksum = hashlib.file_digest(stream, "sha256").hexdigest()
        manifest.append(
            {"path": str(path.relative_to(ROOT)), "sha256": checksum, "bytes": path.stat().st_size}
        )
    json_write(review / "source_files.json", manifest)
    print(f"Finished {args.step}: {time.monotonic() - started:.1f}s", flush=True)


if __name__ == "__main__":
    main()
