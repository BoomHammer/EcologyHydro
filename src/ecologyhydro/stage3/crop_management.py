"""Match crop area centroids to the nearest zone with a valid crop calendar."""

from datetime import date
from functools import cache
from pathlib import Path

import pandas as pd
from osgeo import gdal, ogr, osr

from ecologyhydro.stage3.crop_locations import prepare as prepare_crop_locations

SOURCE = Path(__file__).resolve().parents[3] / "data/LCLU/中国主要农作物种植生态区划与生育期数据库"
CROPS = {"corn": "玉米", "wwht": "小麦", "soyb": "大豆", "pota": "马铃薯", "cotp": "棉花"}


def write_crop_management(folder, units, classes, cells, stations):
    data = SOURCE.parents[1] / "Preprocessed"
    location_path = data / "stage3/basin/crop_locations.csv"
    if not location_path.exists():
        prepare_crop_locations()
    locations = pd.read_csv(location_path)
    groups = pd.read_csv(folder.parent / "reach_groups.csv").set_index("taudem_link")
    locations["link"] = locations.link.map(groups.group_link)
    locations = locations.groupby(["link", "fine_class"])[
        ["weight", "weighted_x", "weighted_y"]
    ].sum()
    grid = gdal.Open(str(data / "terrain/subcatchments.tif"))
    reference = grid.GetSpatialRef()
    reference.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    calendar = pd.read_csv(SOURCE / "crop_calendar.csv")
    calendar = calendar[calendar.status.eq("parsed")]
    layers = {
        name: ogr.Open(str(SOURCE / f"Shapefile/{name}/{name}_生态区.shp"))
        for name in CROPS.values()
    }
    evidence = []

    @cache
    def dates(plant, link, code, double):
        # Unmatched summer crops use a common rainfed diagnostic schedule.
        fallback = ("10-10", "06-05") if plant == "wwht" else ("05-01", "09-30")
        if double and plant == "corn":
            fallback = ("06-15", "09-30")
        name = CROPS.get(plant)
        if name is None:
            return *fallback, "assumed", "", float("nan")
        location = locations.loc[(link, code)]
        point = ogr.Geometry(ogr.wkbPoint)
        point.AddPoint_2D(
            location.weighted_x / location.weight, location.weighted_y / location.weight
        )
        layer = layers[name].GetLayer()
        layer.ResetReading()
        source_reference = layer.GetSpatialRef().Clone()
        source_reference.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        projection = osr.CoordinateTransformation(source_reference, reference)
        candidates = []
        for feature in layer:
            if plant == "wwht" and feature["TYPE"] != "冬小麦":
                continue
            if plant == "corn" and double and feature["TYPE"] != "夏玉米":
                continue
            if plant == "corn" and not double and feature["TYPE"] != "春玉米":
                continue
            subset = calendar[calendar.crop.eq(name) & calendar.eco_region.eq(feature["ZONE"])]
            values = []
            for options in (["播种期"], ["收获期", "完熟期（收获期）", "成熟期"]):
                for stage in options:
                    rows = subset[subset.stage.eq(stage)].drop_duplicates(
                        ["start_mmdd", "end_mmdd"]
                    )
                    if len(rows) == 1:
                        row = rows.iloc[0]
                        start = date.fromisoformat("2000-" + row.start_mmdd)
                        end = date.fromisoformat("2000-" + row.end_mmdd)
                        if end < start:
                            end = end.replace(year=2001)
                        values.append((start + (end - start) // 2).strftime("%m-%d"))
                        break
            if len(values) != 2 or (values[0] < values[1]) == (plant == "wwht"):
                continue
            geometry = feature.GetGeometryRef().Clone()
            geometry.Transform(projection)
            distance = geometry.Distance(point) / 1000
            candidates.append((distance, feature["ZONE"], values))
        if not candidates:
            return *fallback, "assumed_no_valid_calendar", "", float("nan")
        distance, zone, values = min(candidates)
        source = "ecozone_window" if distance == 0 else "nearest_ecozone"
        return *values, source, zone, distance

    crops = units[units.fine_class.between(1, 19)]
    land_path = folder / "landuse.lum"
    land = land_path.read_text().splitlines()
    original = {row.split()[0]: row.split() for row in land[2:]}
    schedules = ["Basin crop schedules", "name numb_ops numb_auto"]
    hrus = (folder / "hru-data.hru").read_text().splitlines()
    names = {}
    for unit in crops.itertuples():
        code = unit.fine_class
        plants = classes.at[code, "plant_sequence"].split(";")
        ops = []
        selected = [dates(plant, unit.link, code, len(plants) == 2) for plant in plants]
        if len(plants) == 2:
            wheat, maize = selected
            if not wheat[1] < maize[0] < maize[1] < wheat[0]:
                selected = [
                    ("10-10", "06-05", "rotation_assumed", wheat[3], wheat[4]),
                    ("06-15", "09-30", "rotation_assumed", maize[3], maize[4]),
                ]
        for plant, (start, end, source, zone, distance) in zip(plants, selected, strict=True):
            ops.extend([(start, "plnt", plant, "null"), (end, "hvkl", plant, "grain")])
            evidence.append((unit.hru_id, code, plant, zone, start, end, source, distance))
        key = (code, tuple(sorted(ops)))
        if key not in names:
            idx = len(names) + 1
            name = f"mg{idx}"
            names[key] = f"crop{idx}"
            schedules.append(f"{name} {len(ops) + 1} 0")
            for day, action, plant, arg in sorted(ops):
                month, dom = map(int, day.split("-"))
                schedules.append(f"{action} {month} {dom} 0 {plant} {arg} 0")
            schedules.append("skip 0 0 0 null null 0")
            fields = original[f"lu{code}"].copy()
            fields[0], fields[3] = names[key], name
            land.append(" ".join(fields))
        fields = hrus[unit.hru_id + 1].split()
        fields[5] = names[key]
        hrus[unit.hru_id + 1] = " ".join(fields)
    plant_path = folder / "plant.ini"
    community = plant_path.read_text().splitlines()[:2]
    for code in sorted(units.fine_class.unique()):
        plants = classes.at[code, "plant_sequence"].split(";")
        community.append(f"p{code} {len(plants)} 1")
        for plant in plants:
            state = "n 0 0 0 0 0 0" if code <= 19 else "y 2 2000 0 0 1 10000"
            community.append(f"{plant} {state}")
    for filename, rows in [
        ("management.sch", schedules),
        ("landuse.lum", land),
        ("hru-data.hru", hrus),
        ("plant.ini", community),
    ]:
        (folder / filename).write_text("\n".join(rows) + "\n")
    path = folder / "file.cio"
    lines = path.read_text().splitlines()
    for i, line in enumerate(lines):
        fields = line.split()
        if fields[:1] == ["lum"]:
            fields[2] = "management.sch"
            lines[i] = " ".join(fields)
    path.write_text("\n".join(lines) + "\n")
    pd.DataFrame(
        evidence,
        columns=[
            "hru",
            "fine_class",
            "plant",
            "zone",
            "plant_mmdd",
            "harvest_mmdd",
            "date_source",
            "distance_km",
        ],
    ).to_csv(folder.parent / "crop_operations.csv", index=False)
