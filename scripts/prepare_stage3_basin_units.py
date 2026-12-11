"""Aggregate fine land cover, soil and slope for the common basin routing domain."""

from pathlib import Path

import numpy as np
import pandas as pd
from osgeo import gdal
from prepare_stage3_pilot import select_units

DATA = Path(__file__).resolve().parents[1] / "data/Preprocessed"
KEYS = ["link", "soil", "slope_band", "lake_id", "fine_class"]


def prepare():
    gdal.UseExceptions()
    layers = {
        key: gdal.Open(str(DATA / path))
        for key, path in {
            "link": "terrain/subcatchments.tif",
            "soil": "soil/soil_mapping_units.tif",
            "slope": "terrain/slope_degrees.tif",
            "lake_id": "terrain/lake_ids.tif",
            "weather": "climate/climate_cells_300m.tif",
            "fine": "landcover/fine_fractions_300m.tif",
        }.items()
    }
    grid = layers["link"]
    width, height = grid.RasterXSize, grid.RasterYSize
    transform = grid.GetGeoTransform()
    cell_area = abs(transform[1] * transform[5] - transform[2] * transform[4]) / 1e6
    for dataset in layers.values():
        if (
            (dataset.RasterXSize, dataset.RasterYSize) != (width, height)
            or dataset.GetGeoTransform() != transform
            or not dataset.GetSpatialRef().IsSame(grid.GetSpatialRef())
        ):
            raise ValueError("Stage 2 rasters have different grids")
    pieces = []
    fine = layers["fine"]
    for y in range(0, height, 128):
        window = (0, y, width, min(128, height - y))
        links = grid.ReadAsArray(*window)
        mask = (links > 0) & (layers["weather"].ReadAsArray(*window) > 0)
        if not mask.any():
            continue
        slope = layers["slope"].ReadAsArray(*window)[mask]
        if not ((slope >= 0) & (slope <= 90)).all():
            raise ValueError("Missing physical slope inside mapped subcatchments")
        attrs = pd.DataFrame(
            dict(
                link=links[mask],
                soil=layers["soil"].ReadAsArray(*window)[mask],
                slope_band=np.digitize(slope, [5, 15]),
                lake_id=layers["lake_id"].ReadAsArray(*window)[mask],
            )
        )
        groups = attrs.groupby(list(attrs), sort=True).ngroup().to_numpy()
        keys = attrs.drop_duplicates().sort_values(list(attrs)).reset_index(drop=True)
        cover = np.zeros(len(groups))
        for code in range(1, fine.RasterCount + 1):
            band = fine.GetRasterBand(code)
            if band.GetDescription() != f"fine_class_{code:02d}":
                raise ValueError("Unexpected fine class band")
            fraction = band.ReadAsArray(*window)[mask]
            if fraction.min() < 0 or fraction.max() > 1.000002:
                raise ValueError("Invalid fractional cover")
            cover += fraction
            area = np.bincount(groups, fraction) * cell_area
            pieces.append(keys[area > 0].assign(fine_class=code, area_km2=area[area > 0]))
        if not np.allclose(cover, 1, atol=2e-6, rtol=0):
            raise ValueError("Missing fine land cover in mapped subcatchments")
    ledger = pd.concat(pieces).groupby(KEYS, as_index=False).area_km2.sum()
    units = select_units(ledger, 5)
    output = DATA / "stage3/basin"
    routing = pd.read_csv(output / "routing.csv").set_index("taudem_link")
    observed = units.groupby("link").assigned_km2.sum()
    check = observed.reindex(routing.index, fill_value=0)
    if not observed.index.isin(routing.index).all() or not np.allclose(
        check, routing.local_mapped_km2, rtol=0, atol=0.0001
    ):
        raise ValueError("Candidate HRU area differs from the common routing domain")
    units.to_csv(output / "candidate_units_5pct.csv", index=False)


if __name__ == "__main__":
    prepare()
