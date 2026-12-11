"""Cross-check local water bodies against the official HydroLAKES v1 pour points."""

import hashlib
import json
from pathlib import Path

import pandas as pd
import shapely
from osgeo import ogr, osr

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/Preprocessed"
URL = "https://data.hydrosheds.org/file/hydrolakes/HydroLAKES_points_v10_shp.zip"


def prepare():
    ogr.UseExceptions()
    archive = ROOT / "data/Hydrology/HydroLAKES_points_v10_shp.zip"
    shp = "/vsizip/" + archive.as_posix() + "/HydroLAKES_points_v10_shp/HydroLAKES_points_v10.shp"
    source = ogr.Open(shp)
    points = source.GetLayer()
    local = ogr.Open(str(DATA / "terrain/hydrography.gpkg"))
    lakes = local.GetLayerByName("lakes")
    geographic = points.GetSpatialRef()
    geographic.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    transform = osr.CoordinateTransformation(geographic, lakes.GetSpatialRef())
    to_geo = osr.CoordinateTransformation(lakes.GetSpatialRef(), geographic)
    xmin, xmax, ymin, ymax = lakes.GetExtent()
    bounds = to_geo.TransformBounds(xmin, ymin, xmax, ymax, 31)
    points.SetSpatialFilterRect(bounds[0] - 0.1, bounds[1] - 0.1, bounds[2] + 0.1, bounds[3] + 0.1)
    records = []
    for f in points:
        item = f.items()
        item["x"], item["y"], _ = transform.TransformPoint(item["Pour_long"], item["Pour_lat"])
        records.append(item)
    table = pd.DataFrame(records)
    locs = shapely.points(table.x, table.y)
    index = shapely.STRtree(locs)
    matches = []
    for f in lakes:
        shape = shapely.from_wkb(bytes(f.GetGeometryRef().ExportToWkb()))
        for pos in index.query(shape, predicate="dwithin", distance=3000):
            pt = table.iloc[pos]
            ratio = pt.Lake_area / f["area_km2"]
            if 0.5 <= ratio <= 2:
                matches.append(
                    dict(
                        lake_id=f["lake_id"],
                        local_area_km2=f["area_km2"],
                        Hylak_id=pt.Hylak_id,
                        Lake_name=pt.Lake_name,
                        area_ratio=ratio,
                        distance_m=shape.distance(locs[pos]),
                        Lake_area=pt.Lake_area,
                        Vol_total=pt.Vol_total,
                        Depth_avg=pt.Depth_avg,
                        Vol_src=pt.Vol_src,
                        Pour_long=pt.Pour_long,
                        Pour_lat=pt.Pour_lat,
                    )
                )
    frame = pd.DataFrame(matches)
    eligible = frame.distance_m.le(1000) & frame.area_ratio.between(0.75, 1.333333)
    good = frame[eligible]
    frame["unique_match"] = (
        eligible
        & frame.lake_id.isin(good.lake_id.value_counts().loc[lambda x: x == 1].index)
        & frame.Hylak_id.isin(good.Hylak_id.value_counts().loc[lambda x: x == 1].index)
    )
    out = DATA / "stage3"
    frame.sort_values(["lake_id", "distance_m"]).to_csv(
        out / "hydrolakes_candidates.csv", index=False
    )
    table.to_csv(out / "hydrolakes_region.csv", index=False)
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    (out / "hydrolakes_source.json").write_text(
        json.dumps(
            dict(
                url=URL,
                sha256=digest,
                license="CC BY 4.0",
                citation="Messager et al. (2016), doi:10.1038/ncomms13603",
                volume_unit="million m3",
                depth_unit="m",
                bbox_wgs84=list(bounds),
                bbox_padding_degrees=0.1,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    prepare()
