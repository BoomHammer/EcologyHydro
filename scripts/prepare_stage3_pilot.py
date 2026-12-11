"""Build spatial inputs for the old Tangnaihai outlet on the accepted stage-2 grid."""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
import yaml
from osgeo import gdal, ogr
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/Preprocessed"
OUT = DATA / "stage3/tangnaihai"
REPORT = OUT


def select_units(ledger, percent):
    """Redistribute minor soil/slope combinations within each reach, lake and class."""
    group = ["link", "lake_id", "fine_class"]
    area = ledger.groupby(group).area_km2
    keep = (ledger.area_km2 >= area.transform("sum") * percent / 100) | (
        ledger.area_km2 == area.transform("max")
    )
    units = ledger[keep].copy()
    retained = units.groupby(group).area_km2.transform("sum")
    units["assigned_km2"] = units.area_km2 * area.transform("sum")[keep] / retained
    if not np.allclose(units.groupby(group).assigned_km2.sum(), area.sum(), rtol=1e-8):
        raise ValueError("Threshold redistribution lost class area")
    return units


def upstream_network(source, outlet):
    """Follow reverse NEXT_DOWN links from the station reach in the supplied extract."""
    ds = ogr.Open(str(source))
    frame = pd.DataFrame(f.items() for f in ds.GetLayer())
    if frame.HYRIV_ID.duplicated().any() or outlet not in set(frame.HYRIV_ID):
        raise ValueError("Invalid HydroRIVERS IDs or missing outlet reach")
    parents = defaultdict(list)
    for row in frame.itertuples():
        parents[row.NEXT_DOWN].append(row.HYRIV_ID)
    pending, seen = [outlet], set()
    while pending:
        reach = pending.pop()
        if reach in seen:
            raise ValueError(f"Cycle at HydroRIVERS reach {reach}")
        seen.add(reach)
        pending.extend(parents[reach])
    return frame[frame.HYRIV_ID.isin(seen)].sort_values("HYRIV_ID")


def build():
    gdal.UseExceptions()
    ogr.UseExceptions()
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))
    gauges = pd.read_csv(DATA / "terrain/station_outlets.csv")
    outlet = gauges[gauges.station == "唐乃亥"].iloc[0]
    reaches = upstream_network(ROOT / cfg["terrain"]["rivers"], int(outlet.HYRIV_ID))
    reaches.to_csv(OUT / "hydrorivers_upstream.csv", index=False)
    grid = gdal.Open(str(DATA / "terrain/tangnaihai_catchment.tif"))
    rows, cols = np.where(grid.ReadAsArray() == 1)
    x, y = int(cols.min()), int(rows.min())
    window = (x, y, int(cols.max()) - x + 1, int(rows.max()) - y + 1)
    gt = grid.GetGeoTransform()
    pixel_km2 = abs(gt[1] * gt[5] - gt[2] * gt[4]) / 1e6

    def layer(name):
        ds = gdal.Open(str(DATA / (name + ".tif")))
        if (
            ds.GetGeoTransform() != gt
            or not ds.GetSpatialRef().IsSame(grid.GetSpatialRef())
            or (ds.RasterXSize, ds.RasterYSize) != (grid.RasterXSize, grid.RasterYSize)
        ):
            raise ValueError(f"Grid mismatch: {name}")
        return ds

    def values(name):
        return layer(name).ReadAsArray(*window)[rows - y, cols - x]

    sub = values("terrain/subcatchments")
    soil = values("soil/soil_mapping_units")
    slope = values("terrain/slope_degrees")
    if np.any(sub < 0) or np.any(soil <= 0) or not np.all((slope >= 0) & (slope <= 90)):
        raise ValueError("Invalid terrain or soil in pilot")
    climate = values("climate/climate_cells_300m")
    missing = climate == 0
    # Assign fringe cells to the closest covered cell on the projected pilot grid.
    coords = np.column_stack((rows, cols))
    distances, nearest = cKDTree(coords[~missing]).query(coords[missing], workers=4)
    climate[missing] = climate[~missing][nearest]
    if not np.isin(climate, pd.read_csv(DATA / "climate/stations.csv").cell_id).all():
        raise ValueError("Unregistered weather station")
    pd.DataFrame(
        dict(
            row=rows[missing],
            col=cols[missing],
            cell_id=climate[missing],
            distance_m=distances * gt[1],
        )
    ).to_csv(OUT / "climate_fringe.csv", index=False)
    base = pd.DataFrame(
        dict(
            link=sub,
            soil=soil,
            slope_band=np.digitize(slope, [5, 15]),
            lake_id=values("terrain/lake_ids"),
        )
    )
    groups = base.groupby(list(base), sort=True).ngroup().to_numpy()
    keys = base.drop_duplicates().sort_values(list(base)).reset_index(drop=True)
    fractions = layer("landcover/fine_fractions_300m")
    parts = []
    total = np.zeros(len(sub))
    for code in range(1, fractions.RasterCount + 1):
        band = fractions.GetRasterBand(code)
        if band.GetDescription() != f"fine_class_{code:02d}":
            raise ValueError("Unexpected fine class band")
        weights = band.ReadAsArray(*window)[rows - y, cols - x]
        total += weights
        area = np.bincount(groups, weights) * pixel_km2
        parts.append(keys[area > 0].assign(fine_class=code, area_km2=area[area > 0]))
    if not np.allclose(total, 1, rtol=0, atol=2e-6):
        raise ValueError("Fractional classes do not cover the accepted pilot footprint")
    ledger = pd.concat(parts, ignore_index=True)
    ledger.to_csv(OUT / "response_unit_areas.csv", index=False)
    pd.DataFrame(dict(link=sub, cell_id=climate)).value_counts().rename(
        "pixels"
    ).reset_index().assign(area_km2=lambda t: t.pixels * pixel_km2).to_csv(
        OUT / "weather_weights.csv", index=False
    )
    comparisons = []
    # Within each channel and lake, retain every class, merging minor soil/slope
    # combinations proportionally into retained combinations of the same class.
    for pct in (0, 1, 5):
        kept = select_units(ledger, pct)
        comparisons.append(
            dict(
                threshold_pct=pct,
                combinations=len(kept),
                redistributed_km2=ledger.area_km2.sum() - kept.area_km2.sum(),
            )
        )
        if pct == 5:
            kept.to_csv(OUT / "candidate_units_5pct.csv", index=False)
    pd.DataFrame(comparisons).to_csv(REPORT / "thresholds.csv", index=False)
    selected = (rows == int(outlet.row)) & (cols == int(outlet.col))
    if selected.sum() != 1:
        raise ValueError("Station outlet is outside pilot mask")
    channel_ds = ogr.Open(str(DATA / "terrain/channels.gpkg"))
    network = {
        f["LINKNO"]: (f["DSLINKNO"], f["Length"], bytes(f.GetGeometryRef().ExportToWkb()))
        for f in channel_ds.GetLayer()
    }
    # Sample only the cells previously snapped using the named-river constraints.
    # Retain storage records and unresolved candidates without inventing an outlet.
    gauge_links = gauges.copy()
    regions = layer("terrain/subcatchments")
    candidates = []
    for gauge in gauges.itertuples():
        if pd.isna(gauge.row) or pd.isna(gauge.col):
            candidates.append(None)
            continue
        link = int(regions.ReadAsArray(int(gauge.col), int(gauge.row), 1, 1)[0, 0])
        candidates.append(link if link in network else None)
    gauge_links["candidate_taudem_link"] = pd.array(candidates, dtype="Int64")
    gauge_links["swat_channel_id"] = pd.NA
    gauge_links.to_csv(ROOT / "data/Preprocessed/stage3/station_locations.csv", index=False)
    controlled = set(map(int, np.unique(sub)))
    terminal = int(sub[selected][0])
    routing = {}
    for reach in sorted(controlled):
        downstream, length, geometry = network[reach]
        if reach == terminal:
            # TauDEM writes the downstream end first. Cut the terminal reach at the gauge.
            line = shapely.from_wkb(geometry)
            point = shapely.Point(outlet.snap_x, outlet.snap_y)
            if line.distance(point) > 1:
                raise ValueError("Snapped outlet is off the terminal channel")
            length = line.length - line.project(point)
            downstream = -1
        passed = set()
        while downstream >= 0 and downstream not in controlled:
            if downstream in passed or network[downstream][1] != 0:
                raise ValueError(f"Unexpected external routing link {downstream}")
            passed.add(downstream)
            downstream = network[downstream][0]
        routing[reach] = downstream, length
    for reach in controlled:
        visited = set()
        while reach != terminal:
            if reach in visited or reach not in routing:
                raise ValueError("Disconnected or cyclic pilot network")
            visited.add(reach)
            reach = routing[reach][0]
    pd.DataFrame(
        [(k, *v) for k, v in routing.items()],
        columns=["taudem_link", "downstream_link", "length_m"],
    ).to_csv(OUT / "pilot_routing.csv", index=False)
    lake_areas = ledger[ledger.lake_id > 0].groupby("lake_id").area_km2.sum()
    lake_review = pd.read_csv(ROOT / "project/data_review/terrain/lake_processing.csv")
    river_next = reaches.set_index("HYRIV_ID").NEXT_DOWN.to_dict()
    lake_records = []
    # TauDEM codes increase counterclockwise from east. Identify every crossing
    # of a lake polygon, retaining alternative exits created by flat-water routing.
    lake_grid = layer("terrain/lake_ids").ReadAsArray()
    wet = lake_grid[rows, cols] > 0
    wet_rows, wet_cols = rows[wet], cols[wet]
    directions = values("terrain/flow_direction")[wet].astype(int)
    offsets = np.array(
        [(0, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0), (1, 1)]
    )
    if not np.isin(directions, range(1, 9)).all():
        raise ValueError("Invalid D8 direction inside a controlled lake")
    dr, dc = offsets[directions].T
    leaves = lake_grid[wet_rows, wet_cols] != lake_grid[wet_rows + dr, wet_cols + dc]
    crossings = pd.DataFrame(
        dict(
            lake_id=lake_grid[wet_rows, wet_cols][leaves],
            row=wet_rows[leaves],
            col=wet_cols[leaves],
            link=sub[wet][leaves],
            acc_cells=values("terrain/contributing_cells")[wet][leaves],
        )
    )
    crossings.sort_values(["lake_id", "acc_cells"], ascending=[True, False]).to_csv(
        OUT / "lake_d8_crossings.csv", index=False
    )
    main_exits = (
        crossings.sort_values("acc_cells", ascending=False)
        .drop_duplicates("lake_id")
        .set_index("lake_id")
    )
    for lake in lake_review[lake_review.lake_id.isin(lake_areas.index)].itertuples():
        ids = set(map(int, str(lake.HYRIV_IDs).split(","))) if pd.notna(lake.HYRIV_IDs) else set()
        upstream = ids.intersection(river_next)
        exits = sorted(k for k in upstream if river_next[k] not in upstream)
        lake_records.append(
            dict(
                lake_id=lake.lake_id,
                area_km2=lake_areas[lake.lake_id],
                source_role=lake.lake_role,
                source_reaches=len(upstream),
                candidate_outlets=len(exits),
                d8_exit_pixels=int((crossings.lake_id == lake.lake_id).sum()),
                largest_d8_exit_link=(
                    int(main_exits.loc[lake.lake_id, "link"])
                    if lake.lake_id in main_exits.index
                    else None
                ),
                outlet_hyriv_ids=",".join(map(str, exits)),
            )
        )
    pd.DataFrame(lake_records).to_csv(REPORT / "lake_connections.csv", index=False)
    summary = dict(
        hydrorivers_source=cfg["terrain"]["rivers"],
        outlet_hyriv_id=int(outlet.HYRIV_ID),
        hydrorivers_upstream_reaches=len(reaches),
        outlet_taudem_link=int(sub[selected][0]),
        pilot_pixels=len(sub),
        area_km2=len(sub) * pixel_km2,
        taudem_links=len(set(sub)),
        fine_classes=ledger.fine_class.nunique(),
        fringe_pixels=int(missing.sum()),
        max_fringe_distance_m=float(distances.max(initial=0) * gt[1]),
        slope_breaks_degrees=[5, 15],
    )
    (REPORT / "spatial.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    build()
